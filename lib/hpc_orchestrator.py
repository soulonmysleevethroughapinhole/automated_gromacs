"""
Unified HPC Slurm Job Orchestrator (`lib/hpc_orchestrator.py`).

Serves as the single HPC orchestration backbone instantiated directly inside Snakemake
`run:` blocks for:
  1. Molecular Dynamics production simulations (`job_type="md"`)
  2. Trajectory frame GROMACS energy minimization Slurm array jobs (`job_type="gmx_em"`)
  3. Trajectory frame MOPAC PM7 Heat of Formation Slurm array jobs (`job_type="mopac"`)
  4. Single canonical structure MOPAC PM7 Heat of Formation Slurm jobs (`job_type="mopac_single"`)
"""

import concurrent.futures
import glob
import logging
import os
import re
import shutil
import subprocess
import tarfile
import tempfile
import textwrap
import time
from pathlib import Path

VALID_MD_EXTENSIONS = (".xtc", ".tpr", ".cpt", ".edr", ".gro", ".log", ".txt")
MANDATORY_MD_EXTENSIONS = (".xtc", ".tpr", ".cpt", ".edr")


def parse_length_ns(protocol_str: str, cfg_dict: dict = None) -> float:
	"""Extracts simulation duration in nanoseconds from config or protocol name."""
	cfg_dict = cfg_dict or {}
	if "length_ns" in cfg_dict:
		return float(cfg_dict["length_ns"])

	match = re.search(r"(\d+(?:\.\d+)?)\s*(us|ns|ps)", protocol_str, re.IGNORECASE)
	if match:
		val, unit = float(match.group(1)), match.group(2).lower()
		if unit == "us":
			return val * 1000.0
		if unit == "ps":
			return val / 1000.0
		return val

	if protocol_str.startswith("standard"):
		return 100.0

	raise ValueError(f"Could not parse simulation length from protocol '{protocol_str}'")


def verify_local_tar(tar_path: str | Path) -> bool:
	"""Verifies that a local gzip tarball is non-empty, readable, and uncorrupted."""
	p = Path(tar_path)
	if not p.exists() or p.stat().st_size == 0:
		return False
	try:
		with tarfile.open(p, "r:gz") as tar:
			for _ in tar:
				pass
		return True
	except (tarfile.TarError, EOFError, OSError):
		return False


def count_frames_in_tar(tar_path: str | Path) -> int:
	"""Counts .pdb frame files inside a compressed tar archive."""
	with tarfile.open(tar_path, "r:*") as tar:
		count = sum(1 for member in tar if member.name.endswith(".pdb"))
		if count == 0:
			raise ValueError(f"No .pdb frames found inside archive '{tar_path}'.")
		return count


def parse_heat_of_formation(filepath: str | Path) -> float | None:
	"""Extracts Heat of Formation in KJ/MOL from a MOPAC .arc or .out file."""
	try:
		with open(filepath, "r", encoding="utf-8", errors="ignore") as f:
			content = f.read().replace("\xa0", " ")

		for line in content.splitlines():
			if "HEAT OF FORMATION" in line:
				match_kj = re.search(
					r"([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)\s*KJ(?:/MOL)?", line, re.IGNORECASE
				)
				if match_kj:
					return float(match_kj.group(1))

				match_kcal = re.search(
					r"([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)\s*KCAL(?:/MOL)?", line, re.IGNORECASE
				)
				if match_kcal:
					return float(match_kcal.group(1)) * 4.184
	except Exception:
		return None
	return None


def extract_frame_num(filename: str | Path) -> int:
	"""Extracts integer frame index from strings like 'frame_100.arc' or 'frame100.mop'."""
	match = re.search(r"\d+", os.path.basename(str(filename)))
	return int(match.group(0)) if match else -1


class SlurmJobOrchestrator:
	"""
	Unified HPC Slurm orchestrator for MD simulations, trajectory frame energy
	minimizations (array jobs), and MOPAC Heat of Formation calculations.
	"""

	def __init__(
		self,
		job_name: str,
		remote_host: str,
		remote_dir: str | Path,
		local_inputs: list[str | Path],
		local_outputs: list[str | Path],
		slurm_params: dict = None,
		local_dir: str | Path = None,
		log_path: str | Path = None,
		hpc_user: str = None,
		env: dict = None,
	):
		self.env = env if env is not None else os.environ
		self.job_name = job_name[:60] if len(job_name) > 60 else job_name
		self.remote_host = remote_host or self.env.get("SSH_TARGET", "")
		self.remote_dir = Path(remote_dir) if remote_dir else Path(".")
		self.local_inputs = [Path(p) for p in (local_inputs or [])]
		self.local_outputs = [Path(p) for p in (local_outputs or [])]
		self.slurm_params = slurm_params or {}
		self.hpc_user = hpc_user or self.env.get("HPC_USER") or self.env.get("USER", "")
		self.job_id: str | None = None
		self._short_circuited: bool = False

		if local_dir:
			self.local_dir = Path(os.path.abspath(local_dir))
		elif self.local_outputs:
			self.local_dir = Path(os.path.abspath(self.local_outputs[0].parent))
		else:
			self.local_dir = Path(os.path.abspath("."))

		if log_path:
			self.log_path = Path(os.path.abspath(log_path))
		else:
			self.log_path = self.local_dir / f"{self.job_name}.log"

		self.logger = self._setup_logger()
		self.local_status_file = self.local_dir / "job_execution_status.log"
		self.step_log_file = Path(
			self.slurm_params.get("step_log_file", self.local_dir / "simulation_steps.log")
		)

	def _setup_logger(self) -> logging.Logger:
		os.makedirs(self.log_path.parent, exist_ok=True)
		logger = logging.getLogger(f"orchestrator_{self.job_name}")
		logger.setLevel(logging.INFO)
		logger.handlers.clear()

		fmt = logging.Formatter("[%(asctime)s][%(levelname)s] %(message)s", datefmt="%Y-%m-%d %H:%M:%S")
		fh = logging.FileHandler(self.log_path, mode="a")
		fh.setFormatter(fmt)
		logger.addHandler(fh)

		ch = logging.StreamHandler()
		ch.setFormatter(fmt)
		logger.addHandler(ch)
		return logger

	def _log_step(self, step_name: str, details: str = ""):
		os.makedirs(self.step_log_file.parent, exist_ok=True)
		timestamp = time.strftime("%Y-%m-%d %H:%M:%S")
		with open(self.step_log_file, "a") as f:
			f.write(f"[{timestamp}] [STEP: {step_name}] {details}\n")

	def _run_ssh(self, command: str, capture_output: bool = True, check: bool = False) -> subprocess.CompletedProcess:
		cmd = ["ssh", "-o", "BatchMode=yes", self.remote_host, command]
		return subprocess.run(cmd, capture_output=capture_output, text=True, check=check)

	@property
	def job_type(self) -> str:
		return self.slurm_params.get("job_type", "md")

	@property
	def completion_sentinel(self) -> str:
		if "completion_sentinel" in self.slurm_params:
			return self.slurm_params["completion_sentinel"]
		if self.job_type == "gmx_em":
			return "EM_COMPLETE.txt"
		if self.job_type == "mopac":
			return "MOPAC_COMPLETE.txt"
		prefix = self.slurm_params.get("prefix", "md")
		return f"{prefix}.gro"

	def is_remote_finished(self, sentinel: str = None) -> bool:
		sentinel = sentinel or self.completion_sentinel
		check_cmd = f"[ -f '{self.remote_dir}/{sentinel}' ] && echo YES || echo NO"
		res = self._run_ssh(check_cmd)
		if res.returncode == 0 and "YES" in res.stdout:
			return True
		legacy_prefix = self.slurm_params.get("legacy_prefix")
		if self.job_type == "md" and legacy_prefix:
			legacy_cmd = f"[ -f '{self.remote_dir}/{legacy_prefix}.gro' ] && echo YES || echo NO"
			res_leg = self._run_ssh(legacy_cmd)
			if res_leg.returncode == 0 and "YES" in res_leg.stdout:
				return True
		return False

	def has_remote_checkpoint(self) -> bool:
		check_cmd = f"ls '{self.remote_dir}'/*.cpt 2>/dev/null | wc -l"
		res = self._run_ssh(check_cmd)
		try:
			return int(res.stdout.strip()) > 0
		except ValueError:
			return False

	def get_active_job_id(self) -> str | None:
		search_prefix = self.job_name[:50]
		squeue_cmd = f"squeue -u {self.hpc_user} -h -o '%i %t %j'"
		res = self._run_ssh(squeue_cmd)
		if not res or not res.stdout:
			return None

		for line in res.stdout.strip().splitlines():
			parts = line.split()
			if len(parts) >= 3:
				job_id_raw, status, name = parts[0], parts[1], parts[2]
				if name.startswith(search_prefix) and status in ("PD", "R", "CG"):
					base_job_id = job_id_raw.split("_")[0]
					self.logger.info("Found active Slurm job %s (Status: %s) for %s", base_job_id, status, self.job_name)
					return base_job_id
		return None

	# ------------------------------------------------------------------
	# Core 5-Stage HPC Pipeline
	# ------------------------------------------------------------------

	def execute_pipeline(self):
		"""Main execution flow invoked by Snakemake."""
		if self._check_local_short_circuit():
			self.logger.info("All local outputs already present and verified for %s. Short-circuiting.", self.job_name)
			return

		self.stage_inputs_atomic()
		self.submit_or_attach_job()
		self.monitor_slurm_queue()
		self.retrieve_outputs_atomic()
		self.verify_output_integrity()

	def _check_local_short_circuit(self) -> bool:
		"""Checks if all local outputs already exist (including migrating legacy standard_100ns names)."""
		if self.job_type == "md":
			results_dir = self.local_outputs[0].parent if self.local_outputs else self.local_dir
			prefix = self.slurm_params.get("prefix", "")
			legacy_prefix = self.slurm_params.get("legacy_prefix")
			self._normalize_md_artifacts_in_dir(results_dir, prefix, legacy_prefix)

		if self.local_outputs and all(p.exists() and p.stat().st_size > 0 for p in self.local_outputs):
			self._short_circuited = True
			return True
		return False

	def stage_inputs_atomic(self):
		"""Sync inputs to HPC using temporary staging / archive transfer to prevent partial writes."""
		if self.is_remote_finished():
			self.logger.info("Remote sentinel (%s) already present on HPC; skipping input staging.", self.completion_sentinel)
			return

		active_id = self.get_active_job_id()
		if active_id:
			self.job_id = active_id
			self.logger.info("Job %s already active in Slurm queue (%s); skipping input staging.", self.job_name, active_id)
			return

		self._run_ssh(f"mkdir -p '{self.remote_dir}'", check=True)

		if self.job_type == "md":
			submit_hpc = str(self.env.get("SUBMIT_HPC", "1")).strip() == "1"
			if not submit_hpc:
				raise ValueError(
					f"HPC submission disabled for {self.job_name} (SUBMIT_HPC={self.env.get('SUBMIT_HPC')}). "
					f"Set SUBMIT_HPC=1 in .env to enable."
				)
			job_dir = Path(self.slurm_params.get("job_dir", self.local_inputs[0].parent))
			job_targz = Path(f"{job_dir}.tar.gz")
			self.logger.info("Archiving MD JOB directory '%s' into '%s'...", job_dir, job_targz)
			with tarfile.open(job_targz, "w:gz") as tar:
				for fn in sorted(os.listdir(job_dir)):
					p = job_dir / fn
					tar.add(p, arcname=p.name)

			remote_tmp = f"{self.remote_dir}/JOB.tar.gz.tmp"
			remote_final = f"{self.remote_dir}/JOB.tar.gz"
			subprocess.run(
				["rsync", "-e", "ssh -o BatchMode=yes", "-avz", str(job_targz), f"{self.remote_host}:{remote_tmp}"],
				check=True,
				capture_output=True,
				text=True,
			)
			self._run_ssh(f"mv '{remote_tmp}' '{remote_final}' && tar -xzf '{remote_final}' -C '{self.remote_dir}'", check=True)
			self.logger.info("Atomically staged and unpacked JOB.tar.gz at %s:%s", self.remote_host, self.remote_dir)
		else:
			# Array / single jobs (gmx_em, mopac, mopac_single): atomically rsync each input file via .tmp rename
			for inp in self.local_inputs:
				remote_tmp = f"{self.remote_dir}/{inp.name}.tmp"
				remote_final = f"{self.remote_dir}/{inp.name}"
				subprocess.run(
					["rsync", "-e", "ssh -o BatchMode=yes", "-avz", str(inp), f"{self.remote_host}:{remote_tmp}"],
					check=True,
					capture_output=True,
					text=True,
				)
				self._run_ssh(f"mv '{remote_tmp}' '{remote_final}'", check=True)

			if self.job_type == "gmx_em":
				unpack_cmd = (
					f"cd '{self.remote_dir}' && "
					f"if [ -f FRAMES_compressed.tar.gz ] && [ ! -d FRAMES ]; then tar -xzf FRAMES_compressed.tar.gz; fi"
				)
				self._run_ssh(unpack_cmd, check=True)
			elif self.job_type == "mopac":
				unpack_cmd = (
					f"cd '{self.remote_dir}' && mkdir -p EM_FRAMES && "
					f"if [ -f EM_FRAMES_compressed.tar.gz ]; then "
					f"tar -xzf EM_FRAMES_compressed.tar.gz -C EM_FRAMES --strip-components=1 2>/dev/null || "
					f"tar -xzf EM_FRAMES_compressed.tar.gz -C EM_FRAMES; fi"
				)
				self._run_ssh(unpack_cmd, check=True)

	def submit_or_attach_job(self):
		"""Idempotent submission: attach to existing squeue job if present, else sbatch."""
		if self.is_remote_finished():
			self.logger.info("Task already completed on HPC (%s present).", self.completion_sentinel)
			return

		if not self.job_id:
			self.job_id = self.get_active_job_id()

		if self.job_id:
			self.logger.info("Attached to existing Slurm job %s for %s.", self.job_id, self.job_name)
			return

		self.job_id = self._submit_sbatch()

	def _submit_sbatch(self) -> str:
		job_script = self.slurm_params.get("job_script")
		if not job_script:
			for inp in self.local_inputs:
				if inp.suffix in (".job", ".sh", ".txt"):
					job_script = inp.name
					break
		script_name = os.path.basename(str(job_script))
		remote_target = str(self.remote_dir).strip()

		prep_cmd = (
			f"cd '{remote_target}' && "
			f"if [ -f '{script_name}' ]; then sbatch '{script_name}'; "
			f"elif [ -f 'JOB/{script_name}' ]; then cd JOB && sbatch '{script_name}'; "
			f"else echo \"Error: Script '{script_name}' not found in $(pwd)\" >&2; exit 1; fi"
		)

		max_retries = 6
		retry_delay = 300

		for attempt in range(1, max_retries + 1):
			res = self._run_ssh(prep_cmd)
			clean_stderr = "\n".join([
				line for line in res.stderr.splitlines()
				if not line.startswith("Lmod is automatically")
				and not line.startswith("Due to MODULEPATH")
				and not line.startswith("The following have been reloaded")
				and not line.strip().startswith("1)")
				and not line.strip().startswith("2)")
			]).strip()

			if res.returncode == 0 and "Submitted batch job" in res.stdout:
				job_id = res.stdout.strip().split()[-1]
				self.logger.info("Slurm job submitted for %s! Assigned Job ID: %s", self.job_name, job_id)
				return job_id

			if "AssocGrpSubmitJobsLimit" in clean_stderr or "submit limit" in clean_stderr:
				self.logger.warning(
					"HPC Queue limit reached. Waiting %d minutes before retrying (%d/%d)...",
					retry_delay // 60, attempt, max_retries,
				)
				time.sleep(retry_delay)
			else:
				err_msg = clean_stderr if clean_stderr else res.stderr
				raise RuntimeError(f"Slurm sbatch submission failed for {self.job_name}: {err_msg}")

		raise RuntimeError(f"Failed to submit {self.job_name} after {max_retries} attempts due to queue limits.")

	def monitor_slurm_queue(self):
		"""Polls squeue until job completion, automatically resubmitting MD runs on walltime if .cpt exists."""
		if self.is_remote_finished() or not self.job_id:
			return

		poll_interval = int(self.slurm_params.get("poll_interval_sec", 300 if self.job_type == "md" else 120))
		self.logger.info("Monitoring Slurm Job %s (poll interval: %ds)...", self.job_id, poll_interval)

		while True:
			if str(self.job_id).isdigit():
				q_check = self._run_ssh(f"squeue -j {self.job_id} -h -o '%t'")
				stdout_clean = q_check.stdout.strip()
				job_state = stdout_clean.split()[0] if stdout_clean else ""

				if not job_state:
					self.logger.info("Job %s left the Slurm queue. Verifying completion...", self.job_id)
					time.sleep(10)

					if self.is_remote_finished():
						self.logger.info("Job %s finished on HPC (%s verified)!", self.job_id, self.completion_sentinel)
						break

					if self.job_type == "md" and self.has_remote_checkpoint():
						self.logger.warning(
							"Job %s exited (walltime reached), but checkpoint (.cpt) exists. Resubmitting...",
							self.job_id,
						)
						self.job_id = self._submit_sbatch()
						continue
					else:
						raise RuntimeError(
							f"Job {self.job_id} ({self.job_name}) left Slurm queue without producing {self.completion_sentinel}."
						)

				timestamp = time.strftime("%Y-%m-%d %H:%M:%S")
				os.makedirs(self.local_status_file.parent, exist_ok=True)
				if job_state == "R":
					status_msg = f"[{timestamp}][JOB {self.job_id} RUNNING]\n"
				else:
					status_msg = f"[{timestamp}][JOB {self.job_id} QUEUED] State: {job_state}\n"
				with open(self.local_status_file, "a") as f:
					f.write(status_msg + "-" * 50 + "\n")

			time.sleep(poll_interval)

	def retrieve_outputs_atomic(self):
		"""Syncs remote outputs back to local disk via temporary staging files/directories."""
		if self.job_type == "md":
			staging_dir = self.local_dir / "md_results_HPC"
			os.makedirs(staging_dir, exist_ok=True)
			remote_path = str(self.remote_dir).strip()
			if not remote_path.startswith("/") and not remote_path.startswith("~"):
				remote_path = "/" + remote_path

			rsync_cmd = [
				"rsync", "-e", "ssh -o BatchMode=yes", "-avz",
				"--exclude=JOB", "--exclude=JOB.tar.gz",
				f"{self.remote_host}:{remote_path}/",
				f"{staging_dir}/",
			]
			subprocess.run(rsync_cmd, check=True, capture_output=True, text=True)
			self._stage_and_verify_md_size(staging_dir)

			results_dir = self.local_outputs[0].parent
			os.makedirs(results_dir, exist_ok=True)
			for root, _, files in os.walk(staging_dir):
				for fn in files:
					ext = os.path.splitext(fn)[1].lower()
					if ext in VALID_MD_EXTENSIONS:
						shutil.move(os.path.join(root, fn), os.path.join(results_dir, fn))
			shutil.rmtree(staging_dir, ignore_errors=True)

			prefix = self.slurm_params.get("prefix", "")
			legacy_prefix = self.slurm_params.get("legacy_prefix")
			self._normalize_md_artifacts_in_dir(results_dir, prefix, legacy_prefix)

			fallback_tpr = self.slurm_params.get("fallback_tpr")
			tpr_dest = results_dir / f"{prefix}.tpr"
			if not tpr_dest.exists() and fallback_tpr and Path(fallback_tpr).exists():
				shutil.copy2(fallback_tpr, tpr_dest)

		elif self.job_type == "gmx_em":
			pack_cmd = (
				f"cd '{self.remote_dir}' && "
				f"if [ -f EM_COMPLETE.txt ]; then "
				f"  if [ ! -f EM_FRAMES_compressed.tar.gz ]; then "
				f"    tar -czf EM_FRAMES_compressed.tar.gz.tmp EM_FRAMES && mv EM_FRAMES_compressed.tar.gz.tmp EM_FRAMES_compressed.tar.gz; "
				f"  fi; "
				f"  echo YES; "
				f"else echo NO; fi"
			)
			res = self._run_ssh(pack_cmd)
			if "YES" not in res.stdout:
				raise RuntimeError(f"Remote archive EM_FRAMES_compressed.tar.gz could not be prepared in {self.remote_dir}")

			local_tar = self.local_outputs[0]
			os.makedirs(local_tar.parent, exist_ok=True)
			local_tmp = Path(f"{local_tar}.tmp")
			rsync_cmd = [
				"rsync", "-e", "ssh -o BatchMode=yes", "-avz",
				f"{self.remote_host}:{self.remote_dir}/EM_FRAMES_compressed.tar.gz",
				str(local_tmp),
			]
			res_pull = subprocess.run(rsync_cmd, capture_output=True, text=True)
			if res_pull.returncode not in (0, 24):
				raise subprocess.CalledProcessError(res_pull.returncode, rsync_cmd, res_pull.stdout, res_pull.stderr)
			os.replace(local_tmp, local_tar)

		elif self.job_type == "mopac":
			pack_cmd = (
				f"cd '{self.remote_dir}' && "
				f"if [ -f MOPAC_COMPLETE.txt ]; then "
				f"  if [ ! -f mopac_results.tar.gz ]; then "
				f"    tar -czf mopac_results.tar.gz.tmp MOPAC_STAGED && mv mopac_results.tar.gz.tmp mopac_results.tar.gz; "
				f"  fi; "
				f"  echo YES; "
				f"else echo NO; fi"
			)
			res = self._run_ssh(pack_cmd)
			if "YES" not in res.stdout:
				raise RuntimeError(f"Remote archive mopac_results.tar.gz could not be prepared in {self.remote_dir}")

			output_csv = self.local_outputs[0]
			os.makedirs(output_csv.parent, exist_ok=True)
			local_tar = output_csv.parent / "mopac_results.tar.gz"
			local_tmp = Path(f"{local_tar}.tmp")
			rsync_cmd = [
				"rsync", "-e", "ssh -o BatchMode=yes", "-avz",
				f"{self.remote_host}:{self.remote_dir}/mopac_results.tar.gz",
				str(local_tmp),
			]
			res_pull = subprocess.run(rsync_cmd, capture_output=True, text=True)
			if res_pull.returncode not in (0, 24):
				raise subprocess.CalledProcessError(res_pull.returncode, rsync_cmd, res_pull.stdout, res_pull.stderr)
			os.replace(local_tmp, local_tar)

	def verify_output_integrity(self):
		"""Validates byte sizes, archive headers, or extracted CSV data before Snakemake completes."""
		if self.job_type == "md":
			results_dir = self.local_outputs[0].parent
			prefix = self.slurm_params.get("prefix", "")
			done_sentinel = self.slurm_params.get("done_sentinel")
			missing = [
				ext for ext in MANDATORY_MD_EXTENSIONS
				if not (results_dir / f"{prefix}{ext}").exists()
			]
			if missing:
				raise FileNotFoundError(
					f"MD output verification failed for {self.job_name}: missing {[prefix + e for e in missing]} in {results_dir}"
				)
			if done_sentinel:
				Path(done_sentinel).write_text(f"MD simulation (HPC) finalized for {self.job_name}\n")
			self._log_step("DONE", f"MD pipeline finished for {self.job_name}")

		elif self.job_type == "gmx_em":
			local_tar = self.local_outputs[0]
			if not verify_local_tar(local_tar):
				if local_tar.exists():
					local_tar.unlink()
				raise ValueError(f"Downloaded EM archive {local_tar} failed gzip integrity check!")
			if len(self.local_outputs) > 1:
				self.local_outputs[1].write_text(f"Energy minimization completed for {self.job_name}.\n")

		elif self.job_type == "mopac":
			output_csv = self.local_outputs[0]
			local_tar = output_csv.parent / "mopac_results.tar.gz"
			if not verify_local_tar(local_tar):
				if local_tar.exists():
					local_tar.unlink()
				raise ValueError(f"Downloaded MOPAC archive {local_tar} failed gzip integrity check!")
			self._extract_mopac_hof_csv(local_tar, output_csv)

	# ------------------------------------------------------------------
	# Internal Helpers for Size Verification and MOPAC Parsing
	# ------------------------------------------------------------------

	def _normalize_md_artifacts_in_dir(self, directory: Path, prefix: str, legacy_prefix: str = None):
		if not directory.is_dir() or not prefix:
			return
		stems = []
		if legacy_prefix and legacy_prefix != prefix:
			stems.append(legacy_prefix)
		stems.append("md")
		for ext in VALID_MD_EXTENSIONS:
			target = directory / f"{prefix}{ext}"
			if target.exists():
				continue
			for stem in stems:
				cand = directory / f"{stem}{ext}"
				if cand.exists():
					shutil.copy2(cand, target)
					break

	def _stage_and_verify_md_size(self, staging_dir: Path):
		staged_files = os.listdir(staging_dir) if staging_dir.exists() else []
		if not staged_files:
			raise FileNotFoundError(f"rsync completed for {self.job_name}, but staging dir '{staging_dir}' is empty.")

		prefix = self.slurm_params.get("prefix", "")
		legacy_prefix = self.slurm_params.get("legacy_prefix")
		self._normalize_md_artifacts_in_dir(staging_dir, prefix, legacy_prefix)

		local_xtc = staging_dir / f"{prefix}.xtc"
		if local_xtc.exists():
			local_size = local_xtc.stat().st_size
			candidates = [f"{prefix}.xtc"]
			if legacy_prefix:
				candidates.append(f"{legacy_prefix}.xtc")
			candidates.append("md.xtc")

			probes = []
			for fn in candidates:
				probes.append(f"stat -c %s '{self.remote_dir}/JOB/{fn}' 2>/dev/null")
				probes.append(f"stat -c %s '{self.remote_dir}/{fn}' 2>/dev/null")
			res = self._run_ssh(" || ".join(probes) + " || echo 0")
			remote_size = 0
			if res and res.stdout:
				last = res.stdout.strip().splitlines()[-1].strip()
				if last.isdigit():
					remote_size = int(last)

			if remote_size > 0 and local_size < remote_size:
				local_xtc.unlink()
				raise ValueError(
					f"Incomplete trajectory sync for {self.job_name}: local ({local_size} B) < remote ({remote_size} B)."
				)

	def _extract_mopac_hof_csv(self, local_tar: Path, output_csv: Path):
		import pandas as pd

		protocol = self.slurm_params.get("protocol", "standard_100ns")
		length_ns = parse_length_ns(protocol)

		missing_hof_files = []
		parsed_records = []

		with tempfile.TemporaryDirectory() as temp_dir:
			with tarfile.open(local_tar, "r:gz") as tar:
				for member in tar.getmembers():
					if member.name.endswith(".arc"):
						member.name = os.path.basename(member.name)
						tar.extract(member, path=temp_dir, filter="data")

			arc_files = glob.glob(os.path.join(temp_dir, "*.arc"))
			if not arc_files:
				raise FileNotFoundError(f"No .arc files found inside {local_tar}")

			for arc_path in sorted(arc_files, key=extract_frame_num):
				fn = os.path.basename(arc_path)
				frame_num = extract_frame_num(arc_path)
				hof_val = parse_heat_of_formation(arc_path)
				if frame_num < 0 or hof_val is None:
					missing_hof_files.append(fn)
				else:
					parsed_records.append((frame_num, hof_val))

		if missing_hof_files:
			raise RuntimeError(
				f"MOPAC Heat of Formation extraction failed for {len(missing_hof_files)} file(s): {', '.join(missing_hof_files)}"
			)

		num_records = len(parsed_records)
		min_frame = min(r[0] for r in parsed_records)
		max_frame = max(r[0] for r in parsed_records)
		if num_records > 1 and max_frame > min_frame:
			frame_stride = (max_frame - min_frame) / (num_records - 1)
			total_nominal_frames = max_frame + frame_stride - min_frame
			time_step_ns = length_ns / total_nominal_frames
		else:
			time_step_ns = 0.0

		data_hof = [
			{
				"frame": frame_num,
				"time_ns": round(float((frame_num - min_frame) * time_step_ns), 2),
				"hof": hof_val,
			}
			for frame_num, hof_val in parsed_records
		]
		df = pd.DataFrame(data_hof).sort_values(by="frame").reset_index(drop=True)
		df.to_csv(output_csv, index=False)

	# ------------------------------------------------------------------
	# Job Script & TPR Preparation Helpers for Snakemake Rules
	# ------------------------------------------------------------------

	@staticmethod
	def generate_md_slurm_script(
		pdb: str,
		source: str,
		model_id: str,
		protocol: str,
		env: dict = None,
	) -> str:
		"""Generates the Slurm batch script for an MD run branching from the minimized structure."""
		env = env or os.environ
		hpc_account = env.get("HPC_ACCOUNT", "")
		hpc_partition = env.get("HPC_PARTITION", "")
		hpc_gmx_home = env.get("HPC_GMX_HOME", "")
		hpc_time = env.get("HPC_TIME", "24:00:00")

		protocol_stem = protocol.split("_")[0]
		job_name = f"md_{pdb}_{source}_{model_id}_{protocol}"
		deffnm = f"{pdb}_{source}_{model_id}_{protocol}_md"
		time_limit = (hpc_time or "24:00:00") if protocol == "standard_100ns" else "7-00:00:00"

		sbatch_nodes = 2
		sbatch_ntasks_per_node = 16
		sbatch_cpus_per_task = 8
		omp_num_threads = 8
		omp_proc_bind = "close"

		if protocol_stem in ("simulated-annealing", "simulated"):
			sbatch_ntasks_per_node = 32
			sbatch_cpus_per_task = 4
			omp_num_threads = 4
			omp_proc_bind = "spread"

		return f"""#! /bin/bash
# Komondor Slurm Template for Gromacs 2025.4 (Compiled: MPI noCUDA)
#SBATCH --job-name={job_name}
#SBATCH --output={deffnm}_%j.out
#SBATCH --error={deffnm}_%j.err
#SBATCH --account={hpc_account}
#SBATCH --partition={hpc_partition}
#SBATCH --nodes={sbatch_nodes}
#SBATCH --ntasks-per-node={sbatch_ntasks_per_node}
#SBATCH --cpus-per-task={sbatch_cpus_per_task}
#SBATCH --time={time_limit}
#SBATCH --no-requeue
#SBATCH --exclusive

module --force purge
module load PrgEnv-gnu/8.6.0
module load gcc/12.2.0
module load cray-mpich
module load cray-fftw

export OMP_NUM_THREADS={omp_num_threads}
export OMP_PLACES=cores
export OMP_PROC_BIND={omp_proc_bind}

export MPICH_SMP_SINGLE_COPY_MODE=CMA
export FI_PROVIDER=cxi
export MPICH_OFI_STARTUP_CONNECT=1

export gmxhome={hpc_gmx_home}
export PATH="${{gmxhome}}/bin:${{PATH}}"
export LD_LIBRARY_PATH="${{gmxhome}}/lib64:${{gmxhome}}/lib:${{LD_LIBRARY_PATH}}"

run_md() {{
	local name="$1"
	if [ -f "${{name}}.cpt" ]; then
		echo "--> Resuming ${{name}} from checkpoint..."
		srun --nodes={sbatch_nodes} \\
			--ntasks-per-node={sbatch_ntasks_per_node} \\
			--cpus-per-task={sbatch_cpus_per_task} \\
			--cpu-bind=cores \\
			gmx_mpi mdrun -v -deffnm "${{name}}" \\
				-dds 0.8 \\
				-ntomp {omp_num_threads} \\
				-rcon 0 \\
				-dlb yes \\
				-cpi "${{name}}.cpt"
	else
		echo "--> Starting ${{name}}..."
		srun --nodes={sbatch_nodes} \\
			--ntasks-per-node={sbatch_ntasks_per_node} \\
			--cpus-per-task={sbatch_cpus_per_task} \\
			--cpu-bind=cores \\
			gmx_mpi mdrun -v -deffnm "${{name}}" \\
				-ntomp {omp_num_threads} \\
				-dds 0.8 \\
				-rcon 0 \\
				-dlb yes
	fi
}}

if [ ! -f "{deffnm}.gro" ]; then
	run_md "{deffnm}"
fi
"""

	@classmethod
	def prepare_md_job(
		cls,
		pdb: str,
		source: str,
		model_id: str,
		protocol: str,
		in_gro: str,
		in_top: str,
		in_mdp: str,
		out_mdp: str,
		out_tpr: str,
		out_job: str,
		log_path: str,
		env: dict = None,
	):
		"""Stages static template .mdp, compiles .tpr from common minimized structure, and writes .job script."""
		os.makedirs(os.path.dirname(os.path.abspath(out_mdp)), exist_ok=True)
		job_dir = os.path.dirname(os.path.abspath(out_job))
		os.makedirs(job_dir, exist_ok=True)
		os.makedirs(os.path.dirname(os.path.abspath(log_path)), exist_ok=True)

		if not os.path.exists(in_mdp):
			raise FileNotFoundError(
				f"MDP template not found at '{in_mdp}' for protocol '{protocol}'. "
				f"Ensure a template resides in config/gromacs_settings/."
			)
		shutil.copy2(in_mdp, out_mdp)

		tpr_abs = os.path.abspath(out_tpr)
		log_abs = os.path.abspath(log_path)
		if not os.path.exists(tpr_abs):
			gro_local = os.path.join(job_dir, os.path.basename(in_gro))
			top_local = os.path.join(job_dir, os.path.basename(in_top))
			mdp_local = os.path.join(job_dir, os.path.basename(out_mdp))
			shutil.copy2(in_gro, gro_local)
			shutil.copy2(in_top, top_local)
			shutil.copy2(out_mdp, mdp_local)
			try:
				cmd = [
					"gmx", "grompp",
					"-f", os.path.basename(mdp_local),
					"-o", os.path.basename(tpr_abs),
					"-c", os.path.basename(gro_local),
					"-r", os.path.basename(gro_local),
					"-p", os.path.basename(top_local),
					"-maxwarn", "1",
				]
				res = subprocess.run(cmd, cwd=job_dir, capture_output=True, text=True)
				with open(log_abs, "a") as lf:
					lf.write(res.stdout + "\n" + res.stderr + "\n")
				if res.returncode != 0:
					raise RuntimeError(f"gmx grompp failed for {pdb}/{source}/{model_id}/{protocol}: {res.stderr}")
			finally:
				for tmp_f in (gro_local, top_local, mdp_local):
					if os.path.exists(tmp_f):
						os.remove(tmp_f)

		slurm_script = cls.generate_md_slurm_script(pdb, source, model_id, protocol, env=env)
		with open(out_job, "w") as f:
			f.write(slurm_script)

	@staticmethod
	def prepare_gmx_em_array_job(
		input_tar: str,
		output_job: str,
		prefix: str,
		env: dict = None,
	):
		"""Generates the Slurm array batch script for trajectory frame energy minimization."""
		env = env or os.environ
		hpc_account = env.get("HPC_ACCOUNT", "")
		hpc_partition = env.get("HPC_PARTITION", "")
		hpc_gmx_home = env.get("HPC_GMX_HOME", "")

		total_frames = count_frames_in_tar(input_tar)
		target_frames = min(total_frames, 500)
		max_array_index = max(0, target_frames - 1)
		raw_job_name = f"em_{prefix}"
		job_name = raw_job_name[:60] if len(raw_job_name) > 60 else raw_job_name

		slurm_script = textwrap.dedent(f"""\
#!/bin/bash
#SBATCH --job-name={job_name}
#SBATCH --output=em_%a_%j.out
#SBATCH --error=em_%a_%j.err
#SBATCH --account={hpc_account}
#SBATCH --partition={hpc_partition}
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --array=0-{max_array_index}%32
#SBATCH --time="00:15:00"
#SBATCH --no-requeue

module --force purge
module load PrgEnv-gnu/8.6.0
module load cray-mpich
module load cray-fftw
module load gcc/12.2.0

export OMP_NUM_THREADS=4
export OMP_PLACES=cores
export OMP_PROC_BIND=close

export gmxhome={hpc_gmx_home}
export PATH="${{gmxhome}}/bin:${{PATH}}"
export LD_LIBRARY_PATH="${{gmxhome}}/lib64:${{gmxhome}}/lib:${{LD_LIBRARY_PATH}}"

if [ -f "FRAMES_compressed.tar.gz" ] && [ ! -d "FRAMES" ]; then
	if mkdir FRAMES.lock 2>/dev/null; then
		if [ ! -d "FRAMES" ]; then
			mkdir -p FRAMES
			tar -xzf FRAMES_compressed.tar.gz -C .
		fi
		rm -rf FRAMES.lock
	else
		while [ ! -d "FRAMES" ] || [ -d FRAMES.lock ]; do
			sleep 1
		done
	fi
fi

shopt -s extglob nullglob
FRAME_FILES=($(ls -v FRAMES/*.pdb 2>/dev/null))
TOTAL_FRAMES=${{#FRAME_FILES[@]}}

if [ $TOTAL_FRAMES -eq 0 ]; then
	echo "ERROR: No PDB frame files found in FRAMES/"
	exit 1
fi

TARGET_TASKS={target_frames}
FRAME_IDX=$(( SLURM_ARRAY_TASK_ID * TOTAL_FRAMES / TARGET_TASKS ))
INPUT_PDB="${{FRAME_FILES[${{FRAME_IDX}}]}}"

if [ -z "$INPUT_PDB" ] || [ ! -f "$INPUT_PDB" ]; then
	exit 0
fi

FRAME_NAME=$(basename "$INPUT_PDB" .pdb)
WORK_DIR="work_${{FRAME_NAME}}"

mkdir -p "$WORK_DIR"
cd "$WORK_DIR"
set -e

cat << 'EOF' > emw_steep_hydr.mdp
cpp                 =  /lib/cpp
define              =  -DFLEXIBLE -DPOSRES
constraints         =  none
integrator          =  steep
dt                  =  0.002
nsteps              =  250000
nstlist             =  10
ns_type             =  grid
rlist               =  0.9
coulombtype         =  PME
rcoulomb            =  0.9
rvdw                =  0.9
fourierspacing      =  0.12
pme_order           =  4
ewald_rtol          =  1e-5
optimize_fft        =  yes
emtol               =  100
emstep              =  0.5
EOF

cat << 'EOF' > emw_cg_hydr.mdp
cpp                 =  /lib/cpp
define              =  -DFLEXIBLE -DPOSRES
constraints         =  none
integrator          =  cg
dt                  =  0.001
nsteps              =  50000
nstlist             =  10
ns_type             =  grid
rlist               =  0.9
coulombtype         =  PME
rcoulomb            =  0.9
rvdw                =  0.9
fourierspacing      =  0.12
pme_order           =  4
ewald_rtol          =  1e-5
optimize_fft        =  yes
emtol               =  10
emstep              =  0.05
EOF

gmx_mpi pdb2gmx -f "../$INPUT_PDB" -o "${{FRAME_NAME}}_processed.gro" -p "topol.top" -ff amber99sb-ildn -water tip3p -ignh >> em_frame.log 2>&1
gmx_mpi editconf -f "${{FRAME_NAME}}_processed.gro" -o "${{FRAME_NAME}}_newbox.gro" -d 1.0 -bt cubic >> em_frame.log 2>&1
gmx_mpi solvate -cp "${{FRAME_NAME}}_newbox.gro" -cs spc216.gro -o "${{FRAME_NAME}}_solv.gro" -p topol.top >> em_frame.log 2>&1

gmx_mpi grompp -v -f emw_steep_hydr.mdp -c "${{FRAME_NAME}}_solv.gro" -r "${{FRAME_NAME}}_solv.gro" -o ion_prep.tpr -p topol.top -maxwarn 2 >> em_frame.log 2>&1
echo "SOL" | gmx_mpi genion -s ion_prep.tpr -o ion_b4em.gro -p topol.top -pname NA -nname CL -neutral >> em_frame.log 2>&1

gmx_mpi grompp -v -f emw_steep_hydr.mdp -c ion_b4em.gro -r ion_b4em.gro -o st.tpr -p topol.top -maxwarn 2 >> em_frame.log 2>&1
gmx_mpi mdrun -v -s st.tpr -o st.trr -c after_st.gro -g st.log -ntomp 4 >> em_frame.log 2>&1

gmx_mpi grompp -v -f emw_cg_hydr.mdp -c after_st.gro -r after_st.gro -o cg.tpr -p topol.top -maxwarn 2 >> em_frame.log 2>&1
gmx_mpi mdrun -v -s cg.tpr -o cg.trr -c after_cg.gro -g cg.log -ntomp 4 >> em_frame.log 2>&1

mkdir -p ../EM_FRAMES
echo "Protein" | gmx_mpi trjconv -s cg.tpr -f after_cg.gro -o "../EM_FRAMES/${{FRAME_NAME}}.pdb" -pbc mol -ur compact >> em_frame.log 2>&1

cd ..
rm -rf "$WORK_DIR"

COMPLETED_COUNT=$(ls -1 EM_FRAMES/*.pdb 2>/dev/null | wc -l | tr -d ' ')
if [ "$COMPLETED_COUNT" -ge "{target_frames}" ]; then
	touch EM_COMPLETE.txt
fi
""")
		os.makedirs(os.path.dirname(os.path.abspath(output_job)), exist_ok=True)
		with open(output_job, "w") as f:
			f.write(slurm_script)

	@staticmethod
	def prepare_mopac_array_job(
		input_tar: str,
		output_job: str,
		prefix: str,
		env: dict = None,
	):
		"""Generates the Slurm array batch script for MOPAC Heat of Formation frame calculations."""
		env = env or os.environ
		hpc_account = env.get("HPC_ACCOUNT", "")
		hpc_partition = env.get("HPC_PARTITION", "cpu")
		hpc_mopac_home = env.get("HPC_MOPAC_HOME", "")

		total_frames = count_frames_in_tar(input_tar)
		target_frames = total_frames
		max_array_index = max(0, target_frames - 1)
		raw_job_name = f"mopac_{prefix}"
		job_name = raw_job_name[:60] if len(raw_job_name) > 60 else raw_job_name

		slurm_script = textwrap.dedent(f"""\
#!/bin/bash
#SBATCH --job-name={job_name}
#SBATCH --output=mopac_%a_%j.out
#SBATCH --error=mopac_%a_%j.err
#SBATCH --account={hpc_account}
#SBATCH --partition={hpc_partition}
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --array=0-{max_array_index}%32
#SBATCH --time="00:15:00"
#SBATCH --no-requeue

module --force purge
module load gcc/12.2.0 intel/tbb intel/compiler-rt intel/mkl 2>/dev/null || true

export mopachome={hpc_mopac_home}
export PATH="${{mopachome}}/bin:${{PATH}}"
export LD_LIBRARY_PATH="${{mopachome}}/lib64:${{mopachome}}/lib:${{LD_LIBRARY_PATH}}"

if [ ! -d "EM_FRAMES" ]; then
	if mkdir EM_FRAMES.lock 2>/dev/null; then
		if [ ! -d "EM_FRAMES" ]; then
			mkdir -p EM_FRAMES
			TAR_FILE=$(ls *.tar.gz 2>/dev/null | head -n 1)
			if [ -n "$TAR_FILE" ]; then
				tar -xzf "$TAR_FILE" -C EM_FRAMES --strip-components=1 2>/dev/null || tar -xzf "$TAR_FILE" -C EM_FRAMES
			fi
		fi
		rm -rf EM_FRAMES.lock
	else
		while [ ! -d "EM_FRAMES" ] || [ -d EM_FRAMES.lock ]; do
			sleep 1
		done
	fi
fi

shopt -s extglob nullglob
FRAME_FILES=($(ls -v EM_FRAMES/*.pdb 2>/dev/null))
TOTAL_FRAMES=${{#FRAME_FILES[@]}}

if [ $TOTAL_FRAMES -eq 0 ]; then
	echo "ERROR: No PDB frame files found in EM_FRAMES/"
	exit 1
fi

TARGET_TASKS={target_frames}
if [ "$TARGET_TASKS" -eq "$TOTAL_FRAMES" ]; then
	FRAME_IDX=$SLURM_ARRAY_TASK_ID
else
	FRAME_IDX=$(( SLURM_ARRAY_TASK_ID * (TOTAL_FRAMES - 1) / (TARGET_TASKS - 1) ))
fi

INPUT_PDB="${{FRAME_FILES[${{FRAME_IDX}}]}}"
if [ -z "$INPUT_PDB" ] || [ ! -f "$INPUT_PDB" ]; then
	exit 0
fi

FRAME_NAME=$(basename "$INPUT_PDB" .pdb)
mkdir -p MOPAC_STAGED
MOP_FILE="MOPAC_STAGED/${{FRAME_NAME}}.mop"

cat << EOF > "$MOP_FILE"
PM7 1SCF EPS=78.3 MOZYME GEO-OK
MOPAC Single-Point Heat of Formation for ${{FRAME_NAME}}

EOF

grep -E "^ATOM|^HETATM" "$INPUT_PDB" >> "$MOP_FILE"

cd MOPAC_STAGED
mopac "${{FRAME_NAME}}.mop" > "${{FRAME_NAME}}_mopac_exec.log" 2>&1
cd ..

COMPLETED_COUNT=$(ls -1 MOPAC_STAGED/*.out 2>/dev/null | wc -l | tr -d ' ')
if [ "$COMPLETED_COUNT" -ge "{target_frames}" ]; then
	touch MOPAC_COMPLETE.txt
fi
""")
		os.makedirs(os.path.dirname(os.path.abspath(output_job)), exist_ok=True)
		with open(output_job, "w") as f:
			f.write(slurm_script)

	@staticmethod
	def stage_single_pdb_to_mop(input_pdb: str, output_mop: str):
		"""Converts a single energy-minimized PDB into a MOPAC .mop input file for local single-point calculation."""
		if not os.path.exists(input_pdb):
			raise FileNotFoundError(f"Input PDB file not found: {input_pdb}")

		os.makedirs(os.path.dirname(os.path.abspath(output_mop)), exist_ok=True)
		lines = [
			"PM7 1SCF EPS=78.3 MOZYME\n",
			f"Canonical EM baseline for {os.path.basename(input_pdb)}\n",
			"Generated via SlurmJobOrchestrator.stage_single_pdb_to_mop\n",
		]
		atom_count = 0
		with open(input_pdb, "r") as f:
			for line in f:
				if line.startswith(("ATOM", "HETATM")):
					element = line[76:78].strip() or line[12:16].strip()[0]
					x = float(line[30:38])
					y = float(line[38:46])
					z = float(line[46:54])
					lines.append(f"{element:<2} {x:12.6f} 0 {y:12.6f} 0 {z:12.6f} 0\n")
					atom_count += 1

		if atom_count == 0:
			raise ValueError(f"No valid ATOM/HETATM records found in {input_pdb}")

		with open(output_mop, "w") as f:
			f.writelines(lines)

	@staticmethod
	def run_local_mopac_single(mop_input: str, csv_output: str, log_path: str = None):
		"""Executes single-point MOPAC calculation locally on `mop_input` and writes `csv_output`."""
		import pandas as pd

		mop_abs = os.path.abspath(mop_input)
		csv_abs = os.path.abspath(csv_output)
		if not os.path.exists(mop_abs):
			raise FileNotFoundError(f"Input MOP file not found: {mop_abs}")

		os.makedirs(os.path.dirname(csv_abs), exist_ok=True)
		if log_path:
			os.makedirs(os.path.dirname(os.path.abspath(log_path)), exist_ok=True)

		res = subprocess.run(["mopac", mop_abs], capture_output=True, text=True)
		if log_path:
			with open(log_path, "a") as lf:
				lf.write(res.stdout + "\n" + res.stderr + "\n")
		if res.returncode != 0:
			raise RuntimeError(f"Local MOPAC execution failed for {mop_abs}: {res.stderr}")

		mop_dir = os.path.dirname(mop_abs)
		base_name = os.path.splitext(os.path.basename(mop_abs))[0]
		out_file = os.path.join(mop_dir, f"{base_name}.out")
		arc_file = os.path.join(mop_dir, f"{base_name}.arc")
		target_parse_file = out_file if os.path.exists(out_file) else arc_file

		hof_kj = parse_heat_of_formation(target_parse_file)
		if hof_kj is None:
			raise ValueError(f"Could not extract HEAT OF FORMATION from {target_parse_file}")
		hof_kcal = hof_kj / 4.184

		df = pd.DataFrame([{
			"file": os.path.basename(mop_input),
			"heat_of_formation_kcal_mol": hof_kcal,
			"heat_of_formation_kj_mol": hof_kj,
		}])
		df.to_csv(csv_abs, index=False)

	@staticmethod
	def run_local_mopac_frames(
		input_em_tar: str,
		output_csv: str,
		protocol: str,
		max_workers: int = 8,
		log_path: str = None,
	):
		"""
		Executes MOPAC PM7 1SCF MOZYME Heat of Formation calculations locally across all
		frames in `input_em_tar` using a parallel pool of single-threaded workers
		(OMP_NUM_THREADS=1, MKL_NUM_THREADS=1, OPENBLAS_NUM_THREADS=1) and writes
		`output_csv` (`frame,time_ns,hof`).
		"""
		import pandas as pd

		tar_abs = os.path.abspath(input_em_tar)
		csv_abs = os.path.abspath(output_csv)
		if not os.path.exists(tar_abs):
			raise FileNotFoundError(f"Input EM frames archive not found: {tar_abs}")

		os.makedirs(os.path.dirname(csv_abs), exist_ok=True)
		if log_path:
			os.makedirs(os.path.dirname(os.path.abspath(log_path)), exist_ok=True)

		length_ns = parse_length_ns(protocol)
		worker_env = {
			**os.environ,
			"OMP_NUM_THREADS": "1",
			"MKL_NUM_THREADS": "1",
			"OPENBLAS_NUM_THREADS": "1",
		}

		def _run_one_frame(pdb_path: str, work_dir: str) -> tuple[int, float]:
			frame_name = Path(pdb_path).stem
			frame_num = extract_frame_num(frame_name)
			if frame_num < 0:
				raise ValueError(f"Could not extract frame index from '{frame_name}'")

			mop_path = os.path.join(work_dir, f"{frame_name}.mop")
			with open(pdb_path, "r") as pf, open(mop_path, "w") as mf:
				mf.write("PM7 1SCF EPS=78.3 MOZYME GEO-OK\n")
				mf.write(f"MOPAC Single-Point Heat of Formation for {frame_name}\n\n")
				for line in pf:
					if line.startswith(("ATOM", "HETATM")):
						mf.write(line)

			res = subprocess.run(
				["mopac", mop_path],
				cwd=work_dir,
				env=worker_env,
				capture_output=True,
				text=True,
			)
			if res.returncode != 0:
				raise RuntimeError(f"Local MOPAC failed for {frame_name}: {res.stderr}")

			arc_path = os.path.join(work_dir, f"{frame_name}.arc")
			out_path = os.path.join(work_dir, f"{frame_name}.out")
			parse_target = arc_path if os.path.exists(arc_path) else out_path
			hof_val = parse_heat_of_formation(parse_target)
			if hof_val is None:
				raise RuntimeError(f"Heat of Formation not found in {parse_target}")
			return frame_num, hof_val

		with tempfile.TemporaryDirectory(prefix="local_mopac_") as temp_dir:
			frames_dir = os.path.join(temp_dir, "EM_FRAMES")
			work_dir = os.path.join(temp_dir, "MOPAC_STAGED")
			os.makedirs(frames_dir, exist_ok=True)
			os.makedirs(work_dir, exist_ok=True)

			with tarfile.open(tar_abs, "r:*") as tar:
				for member in tar.getmembers():
					if member.name.endswith(".pdb"):
						member.name = os.path.basename(member.name)
						tar.extract(member, path=frames_dir, filter="data")

			pdb_files = sorted(glob.glob(os.path.join(frames_dir, "*.pdb")), key=extract_frame_num)
			if not pdb_files:
				raise FileNotFoundError(f"No .pdb frames found inside {tar_abs}")

			parsed_records: list[tuple[int, float]] = []
			failures: list[str] = []

			with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, int(max_workers))) as pool:
				future_map = {
					pool.submit(_run_one_frame, pdb_path, work_dir): os.path.basename(pdb_path)
					for pdb_path in pdb_files
				}
				for fut in concurrent.futures.as_completed(future_map):
					fname = future_map[fut]
					try:
						parsed_records.append(fut.result())
					except Exception as exc:
						failures.append(f"{fname}: {exc}")

			if failures:
				err_msg = f"Local MOPAC failed for {len(failures)} frame(s): " + "; ".join(failures[:5])
				if log_path:
					with open(log_path, "a") as lf:
						lf.write(err_msg + "\n")
				raise RuntimeError(err_msg)

		num_records = len(parsed_records)
		min_frame = min(r[0] for r in parsed_records)
		max_frame = max(r[0] for r in parsed_records)
		if num_records > 1 and max_frame > min_frame:
			frame_stride = (max_frame - min_frame) / (num_records - 1)
			total_nominal_frames = max_frame + frame_stride - min_frame
			time_step_ns = length_ns / total_nominal_frames
		else:
			time_step_ns = 0.0

		data_hof = [
			{
				"frame": frame_num,
				"time_ns": round(float((frame_num - min_frame) * time_step_ns), 2),
				"hof": hof_val,
			}
			for frame_num, hof_val in parsed_records
		]
		df = pd.DataFrame(data_hof).sort_values(by="frame").reset_index(drop=True)
		df.to_csv(csv_abs, index=False)

		if log_path:
			with open(log_path, "a") as lf:
				lf.write(
					f"Completed local MOPAC ({max_workers} workers, OMP_NUM_THREADS=1) "
					f"for {num_records} frames -> {csv_abs}\n"
				)

	@staticmethod
	def compute_relative_and_delta_hof(single_csv: str, frames_csv: str, output_csv: str):
		"""Computes relative and delta Heat of Formation between canonical EM baseline and trajectory frames."""
		import pandas as pd

		df_em_empirical = pd.read_csv(single_csv)
		df_frames = pd.read_csv(frames_csv)

		em_empirical_hof = float(df_em_empirical["heat_of_formation_kj_mol"].iloc[0])
		frame_0_hof = float(df_frames["hof"].iloc[0])

		df_frames["em_canonical_hof_metadata"] = em_empirical_hof
		df_frames["frame_0_hof_kj_mol"] = frame_0_hof
		df_frames["canonical_relative_dH_f"] = df_frames["hof"] - em_empirical_hof
		df_frames["traj_relative_dH_f"] = df_frames["hof"] - frame_0_hof

		out_path = Path(output_csv)
		out_path.parent.mkdir(parents=True, exist_ok=True)
		df_frames.to_csv(out_path, index=False)
