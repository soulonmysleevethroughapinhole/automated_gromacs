"""Unit tests for `lib/hpc_orchestrator.py` (`SlurmJobOrchestrator`) and the static
MDP templates in `config/gromacs_settings/`.

Covers:
1. Static `.mdp` templates in `config/gromacs_settings/` for every protocol in `config/config.yaml`.
2. `SlurmJobOrchestrator.prepare_md_job` and `job_type="md"` HPC execution (checkpoint resubmit, size check, legacy migration).
3. `SlurmJobOrchestrator.prepare_gmx_em_array_job` and `job_type="gmx_em"` Slurm array execution.
4. `SlurmJobOrchestrator.prepare_mopac_array_job`, `prepare_mopac_single_job`, and `job_type="mopac"` / `"mopac_single"` execution.
"""

import io
import os
import sys
import tarfile
from pathlib import Path

import pytest

sys.path.insert(0, os.path.abspath("lib"))
import hpc_orchestrator as orch_mod
from hpc_orchestrator import SlurmJobOrchestrator
from conftest import CompletedProcess, FakeRunner


def _make_frames_tar(tar_path: Path, num_frames: int = 3, subdir: str = "FRAMES"):
	"""Creates a valid .tar.gz containing `num_frames` dummy PDB files."""
	tar_path.parent.mkdir(parents=True, exist_ok=True)
	with tarfile.open(tar_path, "w:gz") as tar:
		for i in range(num_frames):
			data = "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C\nEND\n".encode()
			info = tarfile.TarInfo(name=f"{subdir}/frame_{i}.pdb")
			info.size = len(data)
			tar.addfile(info, io.BytesIO(data))


def _make_mopac_results_tar(tar_path: Path, hof_values: list[float]):
	"""Creates a valid mopac_results.tar.gz containing MOPAC .arc files with HEAT OF FORMATION lines."""
	tar_path.parent.mkdir(parents=True, exist_ok=True)
	with tarfile.open(tar_path, "w:gz") as tar:
		for i, val in enumerate(hof_values):
			content = (
				f"          FINAL HEAT OF FORMATION =      {val / 4.184:.4f} KCAL/MOL =     {val:.4f} KJ/MOL\n"
			).encode()
			info = tarfile.TarInfo(name=f"MOPAC_STAGED/frame_{i}.arc")
			info.size = len(content)
			tar.addfile(info, io.BytesIO(content))


class TestGromacsSettingsTemplates:
	def test_all_protocol_templates_exist_and_are_non_empty(self):
		expected_templates = [
			"config/gromacs_settings/standard_100ns.mdp",
			"config/gromacs_settings/extended_1us.mdp",
			"config/gromacs_settings/extended_2us.mdp",
			"config/gromacs_settings/extended_10us.mdp",
			"config/gromacs_settings/simulated-annealing_1000ns.mdp",
			"config/gromacs_settings/simulated-annealing_1us_HCS.mdp",
			"config/gromacs_settings/simulated-annealing_1000ns_gyorsfűtés.mdp",
			"config/gromacs_settings/simulated-annealing_2000ns.mdp",
		]
		for rel_path in expected_templates:
			p = Path(rel_path)
			assert p.exists(), f"Missing MDP template: {rel_path}"
			text = p.read_text()
			assert "integrator" in text and "nsteps" in text
			assert "continuation            = no" in text

	def test_config_yaml_has_no_circular_md_to_extend_or_compute_target(self):
		cfg_text = Path("config/config.yaml").read_text()
		assert "md_to_extend:" not in cfg_text
		assert "compute_target:" not in cfg_text
		assert "default_compute_target:" not in cfg_text


class TestMdOrchestration:
	def test_prepare_md_job_copies_template_and_runs_grompp(self, tmp_path, monkeypatch):
		calls = []

		def fake_run(cmd, cwd=None, **kwargs):
			calls.append((cmd, cwd))
			if "grompp" in cmd:
				out_idx = cmd.index("-o") + 1
				Path(cwd, cmd[out_idx]).write_bytes(b"TPR_BYTES")
			return CompletedProcess(0, "grompp ok", "")

		monkeypatch.setattr(orch_mod.subprocess, "run", fake_run)

		in_gro = tmp_path / "after_cg.gro"
		in_top = tmp_path / "topol.top"
		in_gro.write_text("gro")
		in_top.write_text("top")

		proto_dir = tmp_path / "results/gromacs/7UU9/empirical/canonical_structure/simulated-annealing_1us_HCS"
		out_mdp = proto_dir / "generated.mdp"
		out_tpr = proto_dir / "JOB/7UU9_empirical_canonical_structure_simulated-annealing_1us_HCS_md.tpr"
		out_job = proto_dir / "JOB/7UU9_empirical_canonical_structure_simulated-annealing_1us_HCS_md_job.job"
		log_path = tmp_path / "logs/prepare.log"

		SlurmJobOrchestrator.prepare_md_job(
			pdb="7UU9",
			source="empirical",
			model_id="canonical_structure",
			protocol="simulated-annealing_1us_HCS",
			in_gro=str(in_gro),
			in_top=str(in_top),
			in_mdp="config/gromacs_settings/simulated-annealing_1us_HCS.mdp",
			out_mdp=str(out_mdp),
			out_tpr=str(out_tpr),
			out_job=str(out_job),
			log_path=str(log_path),
		)

		assert out_mdp.exists()
		assert "annealing_npoints       = 4 4" in out_mdp.read_text()
		assert out_tpr.exists()
		assert out_job.exists()
		assert "--ntasks-per-node=32" in out_job.read_text()

	def test_md_hpc_execution_and_size_verification(self, tmp_path, monkeypatch):
		runner = FakeRunner()
		monkeypatch.setattr(orch_mod.subprocess, "run", runner.run)
		monkeypatch.setattr(orch_mod.time, "sleep", lambda s: None)

		proto_dir = tmp_path / "results/gromacs/7UU9/empirical/canonical_structure/extended_1us"
		job_dir = proto_dir / "JOB"
		res_dir = proto_dir / "md_results"
		job_dir.mkdir(parents=True)

		prefix = "7UU9_empirical_canonical_structure_extended_1us_md"
		tpr = job_dir / f"{prefix}.tpr"
		job_script = job_dir / f"{prefix}_job.job"
		tpr.write_bytes(b"tpr")
		job_script.write_text("#!/bin/bash\n")

		runner.add_sequence("[ -f '/scratch", [
			CompletedProcess(0, "NO\n", ""),    # stage_inputs_atomic check
			CompletedProcess(0, "NO\n", ""),    # submit_or_attach_job check
			CompletedProcess(0, "NO\n", ""),    # monitor_slurm_queue pre-check
			CompletedProcess(0, "YES\n", ""),   # monitor_slurm_queue post-queue check
		])
		runner.responses["-u "] = CompletedProcess(0, "", "")
		runner.responses["sbatch '"] = CompletedProcess(0, "Submitted batch job 321\n", "")
		runner.responses["squeue -j"] = CompletedProcess(0, "", "")
		runner.responses["stat -c %s"] = CompletedProcess(0, "256\n", "")

		def fake_pull(cmd):
			staging_dir = proto_dir / "md_results_HPC"
			staging_dir.mkdir(parents=True, exist_ok=True)
			for ext in (".xtc", ".cpt", ".edr", ".gro", ".log"):
				(staging_dir / f"{prefix}{ext}").write_bytes(b"x" * 256)
			return CompletedProcess(0, "", "")

		runner.responses["--exclude=JOB"] = fake_pull

		done_file = res_dir / "md_completed.txt"
		outputs = [res_dir / f"{prefix}{ext}" for ext in (".xtc", ".tpr", ".cpt", ".edr", ".gro")] + [done_file]

		orch = SlurmJobOrchestrator(
			job_name=f"md_{prefix}",
			remote_host="user@hpc",
			remote_dir="/scratch/user/7UU9/extended_1us",
			local_inputs=[tpr, job_script],
			local_outputs=outputs,
			slurm_params={
				"job_type": "md",
				"protocol": "extended_1us",
				"prefix": prefix,
				"job_dir": str(job_dir),
				"job_script": job_script.name,
				"fallback_tpr": str(tpr),
				"done_sentinel": str(done_file),
				"poll_interval_sec": 1,
			},
			local_dir=proto_dir,
			log_path=tmp_path / "md_hpc.log",
			env={"SUBMIT_HPC": "1", "HPC_USER": "user"},
		)
		orch.execute_pipeline()

		assert all(p.exists() for p in outputs)


class TestArrayJobsOrchestration:
	def test_gmx_em_array_job_preparation_and_execution(self, tmp_path, monkeypatch):
		runner = FakeRunner()
		monkeypatch.setattr(orch_mod.subprocess, "run", runner.run)
		monkeypatch.setattr(orch_mod.time, "sleep", lambda s: None)

		in_tar = tmp_path / "FRAMES_compressed.tar.gz"
		_make_frames_tar(in_tar, num_frames=4, subdir="FRAMES")

		job_script = tmp_path / "JOB/7UU9_em_job.job"
		SlurmJobOrchestrator.prepare_gmx_em_array_job(
			input_tar=str(in_tar),
			output_job=str(job_script),
			prefix="7UU9_empirical_canonical_structure_standard_100ns",
		)
		assert job_script.exists()
		assert "#SBATCH --array=0-3%32" in job_script.read_text()

		out_tar = tmp_path / "em_results/frames/EM_FRAMES_compressed.tar.gz"
		out_done = tmp_path / "em_results/em_completed.txt"

		runner.add_sequence("[ -f '/scratch", [
			CompletedProcess(0, "NO\n", ""),
			CompletedProcess(0, "NO\n", ""),
			CompletedProcess(0, "NO\n", ""),
			CompletedProcess(0, "YES\n", ""),
		])
		runner.responses["-u "] = CompletedProcess(0, "", "")
		runner.responses["sbatch '"] = CompletedProcess(0, "Submitted batch job 444\n", "")
		runner.responses["squeue -j"] = CompletedProcess(0, "", "")
		runner.responses["if [ -f EM_COMPLETE.txt ]"] = CompletedProcess(0, "YES\n", "")

		def fake_em_pull(cmd):
			_make_frames_tar(Path(f"{out_tar}.tmp"), num_frames=4, subdir="EM_FRAMES")
			return CompletedProcess(0, "", "")

		runner.responses["user@hpc:/scratch/user/gmx_em/7UU9/EM_FRAMES_compressed.tar.gz"] = fake_em_pull

		orch = SlurmJobOrchestrator(
			job_name="em_7UU9_standard_100ns",
			remote_host="user@hpc",
			remote_dir="/scratch/user/gmx_em/7UU9",
			local_inputs=[in_tar, job_script],
			local_outputs=[out_tar, out_done],
			slurm_params={
				"job_type": "gmx_em",
				"protocol": "standard_100ns",
				"completion_sentinel": "EM_COMPLETE.txt",
				"job_script": job_script.name,
				"poll_interval_sec": 1,
			},
			local_dir=out_done.parent,
			log_path=tmp_path / "em_hpc.log",
		)
		orch.execute_pipeline()

		assert out_tar.exists()
		assert out_done.exists()
		assert orch_mod.verify_local_tar(out_tar)

	def test_mopac_array_and_single_job_execution(self, tmp_path, monkeypatch):
		runner = FakeRunner()
		monkeypatch.setattr(orch_mod.subprocess, "run", runner.run)
		monkeypatch.setattr(orch_mod.time, "sleep", lambda s: None)

		# Provide lightweight pandas stub if absent in bare system python
		if "pandas" not in sys.modules:
			import types
			pd_stub = types.ModuleType("pandas")

			class _DF:
				def __init__(self, rows):
					self.rows = list(rows)

				def sort_values(self, by):
					self.rows.sort(key=lambda r: r[by])
					return self

				def reset_index(self, drop=True):
					return self

				def to_csv(self, path, index=False):
					keys = list(self.rows[0].keys()) if self.rows else []
					with open(path, "w") as f:
						f.write(",".join(keys) + "\n")
						for r in self.rows:
							f.write(",".join(str(r[k]) for k in keys) + "\n")

			pd_stub.DataFrame = _DF
			monkeypatch.setitem(sys.modules, "pandas", pd_stub)

		in_tar = tmp_path / "EM_FRAMES_compressed.tar.gz"
		_make_frames_tar(in_tar, num_frames=3, subdir="EM_FRAMES")

		job_script = tmp_path / "mopac_job_description.txt"
		SlurmJobOrchestrator.prepare_mopac_array_job(
			input_tar=str(in_tar),
			output_job=str(job_script),
			prefix="7UU9_empirical_canonical_structure_standard_100ns",
		)
		assert job_script.exists()
		assert "#SBATCH --array=0-2%32" in job_script.read_text()

		out_csv = tmp_path / "frames/heat_of_formation.csv"

		runner.add_sequence("[ -f '/scratch", [
			CompletedProcess(0, "NO\n", ""),
			CompletedProcess(0, "NO\n", ""),
			CompletedProcess(0, "NO\n", ""),
			CompletedProcess(0, "YES\n", ""),
			CompletedProcess(0, "NO\n", ""),
			CompletedProcess(0, "NO\n", ""),
			CompletedProcess(0, "NO\n", ""),
			CompletedProcess(0, "YES\n", ""),
		])
		runner.responses["-u "] = CompletedProcess(0, "", "")
		runner.responses["sbatch '"] = CompletedProcess(0, "Submitted batch job 555\n", "")
		runner.responses["squeue -j"] = CompletedProcess(0, "", "")
		runner.responses["if [ -f MOPAC_COMPLETE.txt ]"] = CompletedProcess(0, "YES\n", "")

		def fake_mopac_pull(cmd):
			_make_mopac_results_tar(out_csv.parent / "mopac_results.tar.gz.tmp", [-1250.5, -1260.0, -1255.25])
			return CompletedProcess(0, "", "")

		runner.responses["user@hpc:/scratch/user/mopac/7UU9/mopac_results.tar.gz"] = fake_mopac_pull

		orch = SlurmJobOrchestrator(
			job_name="mopac_7UU9_standard_100ns",
			remote_host="user@hpc",
			remote_dir="/scratch/user/mopac/7UU9",
			local_inputs=[in_tar, job_script],
			local_outputs=[out_csv],
			slurm_params={
				"job_type": "mopac",
				"protocol": "standard_100ns",
				"completion_sentinel": "MOPAC_COMPLETE.txt",
				"job_script": job_script.name,
				"poll_interval_sec": 1,
			},
			local_dir=out_csv.parent,
			log_path=tmp_path / "mopac_hpc.log",
		)
		orch.execute_pipeline()

		assert out_csv.exists()
		csv_text = out_csv.read_text()
		assert "-1250.5" in csv_text and "-1260.0" in csv_text

		# Test local single canonical PDB MOPAC staging and execution
		em_pdb = tmp_path / "em_canonical_structure.pdb"
		em_pdb.write_text("ATOM      1  CA  ALA A   1       1.234   2.345   3.456  1.00  0.00           C\nEND\n")
		single_mop = tmp_path / "SINGLE/em_canonical_structure.mop"
		single_csv = tmp_path / "SINGLE/heat_of_formation.csv"

		SlurmJobOrchestrator.stage_single_pdb_to_mop(
			input_pdb=str(em_pdb),
			output_mop=str(single_mop),
		)
		assert single_mop.exists()

		def fake_local_mopac(cmd):
			out_file = single_mop.parent / "em_canonical_structure.out"
			out_file.write_text("FINAL HEAT OF FORMATION = -300.0 KCAL/MOL = -1255.20 KJ/MOL\n")
			return CompletedProcess(0, "", "")

		runner.responses["mopac "] = fake_local_mopac

		SlurmJobOrchestrator.run_local_mopac_single(
			mop_input=str(single_mop),
			csv_output=str(single_csv),
			log_path=str(tmp_path / "mopac_single.log"),
		)
		assert single_csv.exists()
		assert "-1255.2" in single_csv.read_text()

		# Test parallel local MOPAC frame runner (OMP_NUM_THREADS=1)
		local_frames_csv = tmp_path / "local_frames/heat_of_formation.csv"
		seen_envs = []

		def fake_local_frame_mopac(cmd, cwd=None, env=None, **kwargs):
			seen_envs.append(env)
			mop_path = Path(cmd[1])
			frame_idx = int(mop_path.stem.split("_")[1])
			arc_path = mop_path.with_suffix(".arc")
			val = -1100.0 - frame_idx * 5.0
			arc_path.write_text(f"FINAL HEAT OF FORMATION = {val / 4.184:.4f} KCAL/MOL = {val:.4f} KJ/MOL\n")
			return CompletedProcess(0, "", "")

		monkeypatch.setattr(orch_mod.subprocess, "run", fake_local_frame_mopac)

		SlurmJobOrchestrator.run_local_mopac_frames(
			input_em_tar=str(in_tar),
			output_csv=str(local_frames_csv),
			protocol="standard_100ns",
			max_workers=2,
			log_path=str(tmp_path / "local_mopac_frames.log"),
		)
		assert local_frames_csv.exists()
		csv_body = local_frames_csv.read_text()
		assert "-1100.0" in csv_body and "-1110.0" in csv_body
		assert len(seen_envs) == 3
		assert all(e.get("OMP_NUM_THREADS") == "1" and e.get("MKL_NUM_THREADS") == "1" for e in seen_envs)
