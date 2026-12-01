"""Unit tests for variable-count model extraction in `workflow/rules/prep.smk`."""

import ast
import json
import os
import sys
import types
import zipfile
from pathlib import Path

sys.path.insert(0, os.path.abspath("workflow/lib"))
import local_colabfold as lcf
from conftest import CompletedProcess


def _load_extract_fn():
	"""Loads `extract_and_organize_models` from `workflow/rules/prep.smk`."""
	if "dotenv" not in sys.modules:
		stub_dotenv = types.ModuleType("dotenv")
		stub_dotenv.load_dotenv = lambda *a, **k: None
		sys.modules["dotenv"] = stub_dotenv

	with open("workflow/rules/prep.smk", "r") as f:
		src = f.read()

	py_lines = []
	for line in src.splitlines():
		if line.startswith("# rule 1:"):
			break
		py_lines.append(line)

	py_code = "\n".join(py_lines)
	ast.parse(py_code)
	ns = {}
	exec(py_code, ns)
	return ns["extract_and_organize_models"]


class TestExtractAndOrganizeModels:
	def test_colabfold_25_models_multiseed_indexed_by_rank(self, tmp_path):
		extract_fn = _load_extract_fn()

		zip_path = tmp_path / "colabfold_7UU9_raw.zip"
		with zipfile.ZipFile(zip_path, "w") as zf:
			# Nested 2-level directory structure matching ColabFold .result archives
			prefix = "7UU9_run.result/7UU9_run/7UU9_run"
			zf.writestr("7UU9_run.result/7UU9_run/config.json", json.dumps({"num_models": 5, "num_seeds": 5}))

			# Generate 25 models across 5 seeds and 5 AF2 model weights in arbitrary rank order
			rank = 1
			for seed in range(5):
				for af_model in (3, 1, 5, 2, 4):
					rank_str = f"{rank:03d}"
					seed_str = f"{seed:03d}"
					pdb_name = f"{prefix}_unrelaxed_rank_{rank_str}_alphafold2_ptm_model_{af_model}_seed_{seed_str}.pdb"
					json_name = f"{prefix}_scores_rank_{rank_str}_alphafold2_ptm_model_{af_model}_seed_{seed_str}.json"
					zf.writestr(pdb_name, f"REMARK rank={rank} model={af_model} seed={seed}\nATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 90.00           C\nEND\n")
					zf.writestr(json_name, json.dumps({"plddt": [90.0 - rank], "ptm": 0.85}))
					rank += 1

		out_dir = tmp_path / "structures/7UU9/colabfold_ensemblesampling"
		meta_out = out_dir / "model_metadata.json"

		extract_fn(
			zip_archive=str(zip_path),
			pdb="7UU9",
			source="colabfold_ensemblesampling",
			out_dir=str(out_dir),
			metadata_out=str(meta_out),
			source_type="colabfold",
		)

		assert meta_out.exists()
		meta = json.loads(meta_out.read_text())

		# Verify all 25 models were extracted and indexed by rank_001..rank_025 -> model_1..model_25
		for r in range(1, 26):
			model_key = f"model_{r}"
			pdb_file = out_dir / f"{model_key}.pdb"
			assert pdb_file.exists()
			assert f"REMARK rank={r} " in pdb_file.read_text()
			assert meta[model_key]["rank"] == r
			assert meta[model_key]["metadata_scores"]["plddt"] == [90.0 - r]

		# Specifically check rank 1 (which was af_model=3, seed=0)
		assert meta["model_1"]["alphafold_model_num"] == 3
		assert meta["model_1"]["seed"] == 0

	def test_alphafold_models_sorted_and_converted(self, tmp_path):
		extract_fn = _load_extract_fn()

		zip_path = tmp_path / "alphafold_7UU9_raw.zip"
		with zipfile.ZipFile(zip_path, "w") as zf:
			zf.writestr("fold_7uu9_job_request.json", json.dumps({"name": "7uu9"}))
			for i in range(8):
				zf.writestr(f"fold_7uu9_model_{i}.cif", f"data_model_{i}\n")
				zf.writestr(f"fold_7uu9_full_data_{i}.json", json.dumps({"idx": i}))
				zf.writestr(f"fold_7uu9_summary_confidences_{i}.json", json.dumps({"ptm": 0.9 - i * 0.01}))

		out_dir = tmp_path / "structures/7UU9/alphafold"
		meta_out = out_dir / "model_metadata.json"

		def fake_cif_converter(src_cif, dst_pdb):
			Path(dst_pdb).write_text(Path(src_cif).read_text())

		extract_fn(
			zip_archive=str(zip_path),
			pdb="7UU9",
			source="alphafold",
			out_dir=str(out_dir),
			metadata_out=str(meta_out),
			cif_converter_fn=fake_cif_converter,
		)

		assert meta_out.exists()
		meta = json.loads(meta_out.read_text())
		for i in range(8):
			model_key = f"model_{i + 1}"
			assert (out_dir / f"{model_key}.pdb").exists()
			assert meta[model_key]["metadata_full_data"]["idx"] == i

	def test_local_colabfold_msa_predict_zip_and_extract_roundtrip(self, tmp_path, monkeypatch):
		extract_fn = _load_extract_fn()

		fasta = tmp_path / "1J8I_canonical.fasta"
		fasta.write_text(">1J8I\nMKTAYIAKQRQISFVKSHFSRQ\n")
		a3m_out = tmp_path / "1J8I.a3m"
		zip_out = tmp_path / "colabfold_ensemblesampling_raw.zip"

		def fake_cf_run(cmd, capture_output=True, text=True, **kwargs):
			out_dir = Path(cmd[-1])
			out_dir.mkdir(parents=True, exist_ok=True)
			if "--msa-only" in cmd:
				(out_dir / "1J8I.a3m").write_text(">1J8I\nMKTAYIAKQRQISFVKSHFSRQ\n")
				return CompletedProcess(0, "msa ok", "")

			# Simulate colabfold_batch writing config.json + 15 multi-seed PDBs + score JSONs
			(out_dir / "config.json").write_text(json.dumps({"num_models": 5, "num_seeds": 3}))
			rank = 1
			for seed in range(3):
				for af_m in range(1, 6):
					r_str = f"{rank:03d}"
					s_str = f"{seed:03d}"
					(out_dir / f"1J8I_unrelaxed_rank_{r_str}_alphafold2_ptm_model_{af_m}_seed_{s_str}.pdb").write_text(
						f"REMARK rank={rank}\nATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 85.00           C\nEND\n"
					)
					(out_dir / f"1J8I_scores_rank_{r_str}_alphafold2_ptm_model_{af_m}_seed_{s_str}.json").write_text(
						json.dumps({"plddt": [85.0 - rank], "ptm": 0.8})
					)
					rank += 1
			return CompletedProcess(0, "predict ok", "")

		monkeypatch.setattr(lcf.subprocess, "run", fake_cf_run)

		lcf.generate_cached_msa(
			fasta_path=fasta,
			output_a3m=a3m_out,
			log_path=tmp_path / "msa.log",
			colabfold_bin="colabfold_batch",
		)
		assert a3m_out.exists()

		lcf.run_local_colabfold_to_zip(
			input_path=a3m_out,
			output_zip=zip_out,
			pdb="1J8I",
			source="colabfold_ensemblesampling",
			settings={"max_msa": "16:32", "use_dropout": True, "num_seeds": 3},
			log_path=tmp_path / "cf.log",
			colabfold_bin="colabfold_batch",
		)
		assert zip_out.exists()

		# Verify extract_and_organize_models consumes the locally generated zip cleanly
		struct_dir = tmp_path / "structures/1J8I/colabfold_ensemblesampling"
		meta_out = struct_dir / "model_metadata.json"
		extract_fn(
			zip_archive=str(zip_out),
			pdb="1J8I",
			source="colabfold_ensemblesampling",
			out_dir=str(struct_dir),
			metadata_out=str(meta_out),
			source_type="colabfold",
		)
		assert meta_out.exists()
		meta = json.loads(meta_out.read_text())
		assert len([k for k in meta if k.startswith("model_")]) == 15
		assert (struct_dir / "model_15.pdb").exists()
