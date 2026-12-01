"""
LocalColabFold (`colabfold_batch`) runner utilities (`workflow/lib/local_colabfold.py`).

Handles:
1. Generating and caching a single `.a3m` MSA per PDB via `colabfold_batch --msa-only`.
2. Running `colabfold_batch` locally on GPU with config-driven settings and atomically
   packaging its output into `results/predictions_raw/{pdb}/{source}_raw.zip` so
   downstream `extract_organize_models` works identically for local and manual archives.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import tempfile
import zipfile
from pathlib import Path
from typing import Any

from config_resolver import build_colabfold_msa_cmd, build_colabfold_predict_cmd


def resolve_colabfold_bin(env: dict[str, str] = None) -> str:
	"""Resolves the `colabfold_batch` executable path from `COLABFOLD_BIN` env var or PATH."""
	env = env if env is not None else os.environ
	candidate = env.get("COLABFOLD_BIN", "colabfold_batch").strip()
	if os.path.isabs(candidate) or os.sep in candidate:
		if os.path.isfile(candidate) and os.access(candidate, os.X_OK):
			return candidate
		raise FileNotFoundError(
			f"Configured COLABFOLD_BIN='{candidate}' does not exist or is not executable. "
			f"Install LocalColabFold and set COLABFOLD_BIN in .env."
		)

	found = shutil.which(candidate)
	if not found:
		raise FileNotFoundError(
			f"'{candidate}' not found in PATH. Install LocalColabFold (colabfold_batch) "
			f"and either add it to PATH or set COLABFOLD_BIN=/path/to/colabfold_batch in .env."
		)
	return found


def generate_cached_msa(
	fasta_path: str | Path,
	output_a3m: str | Path,
	settings: dict[str, Any] = None,
	log_path: str | Path = None,
	colabfold_bin: str = None,
) -> Path:
	"""Runs `colabfold_batch --msa-only` on `fasta_path` and writes the resulting `.a3m` atomically."""
	binary = colabfold_bin or resolve_colabfold_bin()
	fasta_abs = Path(os.path.abspath(fasta_path))
	out_a3m_abs = Path(os.path.abspath(output_a3m))
	out_a3m_abs.parent.mkdir(parents=True, exist_ok=True)
	if log_path:
		Path(os.path.abspath(log_path)).parent.mkdir(parents=True, exist_ok=True)

	with tempfile.TemporaryDirectory(prefix="colabfold_msa_") as tmp_dir:
		cmd = build_colabfold_msa_cmd(fasta_abs, tmp_dir, settings=settings, colabfold_bin=binary)
		res = subprocess.run(cmd, capture_output=True, text=True)
		if log_path:
			with open(log_path, "a") as lf:
				lf.write(f"CMD: {' '.join(cmd)}\n")
				lf.write(res.stdout + "\n" + res.stderr + "\n")
		if res.returncode != 0:
			raise RuntimeError(f"colabfold_batch --msa-only failed: {res.stderr or res.stdout}")

		a3m_files = sorted(Path(tmp_dir).rglob("*.a3m"))
		if not a3m_files:
			raise FileNotFoundError(f"colabfold_batch --msa-only finished without producing an .a3m file in {tmp_dir}")

		tmp_dst = Path(f"{out_a3m_abs}.tmp")
		shutil.copy2(a3m_files[0], tmp_dst)
		os.replace(tmp_dst, out_a3m_abs)

	return out_a3m_abs


def run_local_colabfold_to_zip(
	input_path: str | Path,
	output_zip: str | Path,
	pdb: str,
	source: str,
	settings: dict[str, Any] = None,
	log_path: str | Path = None,
	colabfold_bin: str = None,
) -> Path:
	"""
	Runs `colabfold_batch` locally on `input_path` (cached `.a3m` or `.fasta`) and packages
	the output directory atomically into `output_zip` (`{source}_raw.zip`).
	"""
	binary = colabfold_bin or resolve_colabfold_bin()
	input_abs = Path(os.path.abspath(input_path))
	out_zip_abs = Path(os.path.abspath(output_zip))
	out_zip_abs.parent.mkdir(parents=True, exist_ok=True)
	if log_path:
		Path(os.path.abspath(log_path)).parent.mkdir(parents=True, exist_ok=True)

	with tempfile.TemporaryDirectory(prefix=f"colabfold_{pdb}_{source}_") as tmp_dir:
		run_dir = Path(tmp_dir) / f"{pdb}_{source}"
		run_dir.mkdir(parents=True, exist_ok=True)

		cmd = build_colabfold_predict_cmd(input_abs, run_dir, settings=settings, colabfold_bin=binary)
		res = subprocess.run(cmd, capture_output=True, text=True)
		if log_path:
			with open(log_path, "a") as lf:
				lf.write(f"CMD: {' '.join(cmd)}\n")
				lf.write(res.stdout + "\n" + res.stderr + "\n")
		if res.returncode != 0:
			raise RuntimeError(f"colabfold_batch failed for {pdb}/{source}: {res.stderr or res.stdout}")

		pdb_outputs = list(run_dir.rglob("*.pdb"))
		if not pdb_outputs:
			raise RuntimeError(f"colabfold_batch produced no .pdb structures for {pdb}/{source} in {run_dir}")

		tmp_zip = Path(f"{out_zip_abs}.tmp")
		with zipfile.ZipFile(tmp_zip, "w", compression=zipfile.ZIP_DEFLATED) as zf:
			for root, _, files in os.walk(run_dir):
				for fname in sorted(files):
					fpath = Path(root) / fname
					rel = fpath.relative_to(tmp_dir)
					zf.write(fpath, arcname=str(rel))

		os.replace(tmp_zip, out_zip_abs)

	return out_zip_abs
