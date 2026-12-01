"""Unit tests for `workflow/lib/config_resolver.py`."""

import json
import os
import sys
from pathlib import Path

import pytest

sys.path.insert(0, os.path.abspath("workflow/lib"))
import config_resolver as cr


def _sample_config():
	return {
		"defaults": {
			"empirical_protocols": ["standard_100ns"],
			"prediction_protocols": ["standard_100ns"],
			"rmsd_min_threshold": 1.5,
			"model_selection": "screened",
			"run_energy_rerun": True,
		},
		"sources": {
			"alphafold": {
				"type": "alphafold",
				"archive_dir": "data/manual_predictions/alphafold",
			},
			"colabfold_base": {
				"type": "colabfold",
				"archive_dir": "data/manual_predictions/colabfold",
			},
			"colabfold_ensemblesampling": {
				"type": "colabfold",
				"archive_dir": "data/manual_predictions/colabfold_ensemblesampling",
			},
		},
		"protocols": {
			"standard_50ns": {"mdp_file": "config/gromacs_settings/standard_50ns.mdp", "length_ns": 50},
			"standard_100ns": {"mdp_file": "config/gromacs_settings/standard_100ns.mdp", "length_ns": 100},
			"extended_1us": {"mdp_file": "config/gromacs_settings/extended_1us.mdp", "length_ns": 1000},
		},
		"targets": {
			"7UU9": {},
			"1J8I": {
				"empirical": ["standard_100ns", "extended_1us"],
				"predictions": {
					"colabfold_ensemblesampling": {
						"protocols": ["standard_50ns"],
						"models": "screened",
						"rmsd_min_threshold": 2.0,
					},
					"alphafold": {
						"protocols": ["standard_100ns"],
						"models": ["model_1"],
					},
				},
			},
		},
	}


class TestConfigValidation:
	def test_valid_config_and_mdp_files_pass(self):
		cfg = _sample_config()
		cr.validate_config(cfg, check_mdp_files=True)

	def test_unknown_protocol_raises_helpful_error(self):
		cfg = _sample_config()
		cfg["targets"]["7UU9"] = {"empirical": ["std_100ns"]}
		with pytest.raises(cr.ConfigValidationError, match="Unknown empirical protocol 'std_100ns'"):
			cr.validate_config(cfg, check_mdp_files=False)

	def test_unknown_source_raises_helpful_error(self):
		cfg = _sample_config()
		cfg["targets"]["7UU9"] = {"predictions": {"boltz_v2": {"protocols": ["standard_100ns"]}}}
		with pytest.raises(cr.ConfigValidationError, match="Unknown prediction source 'boltz_v2'"):
			cr.validate_config(cfg, check_mdp_files=False)

	def test_invalid_models_option_raises(self):
		cfg = _sample_config()
		cfg["targets"]["1J8I"]["predictions"]["alphafold"]["models"] = "random_subset"
		with pytest.raises(cr.ConfigValidationError, match="Invalid `models: random_subset`"):
			cr.validate_config(cfg, check_mdp_files=False)

	def test_local_mode_rejected_for_alphafold_source(self):
		cfg = _sample_config()
		cfg["sources"]["alphafold"]["mode"] = "local"
		with pytest.raises(cr.ConfigValidationError, match="mode='local'"):
			cr.validate_config(cfg, check_mdp_files=False)

	def test_build_colabfold_commands(self):
		msa_cmd = cr.build_colabfold_msa_cmd(
			"1J8I.fasta",
			"/tmp/msa_out",
			settings={"msa_mode": "mmseqs2_uniref_env", "pair_mode": "unpaired"},
			colabfold_bin="/opt/cf/colabfold_batch",
		)
		assert msa_cmd == [
			"/opt/cf/colabfold_batch",
			"--msa-only",
			"--msa-mode", "mmseqs2_uniref_env",
			"--pair-mode", "unpaired",
			"1J8I.fasta",
			"/tmp/msa_out",
		]

		pred_cmd = cr.build_colabfold_predict_cmd(
			"results/predictions_raw/1J8I/1J8I.a3m",
			"/tmp/cf_out",
			settings={
				"model_type": "alphafold2_ptm",
				"max_msa": "16:32",
				"use_dropout": True,
				"num_recycles": 3,
				"num_seeds": 5,
				"random_seed": 0,
				"use_amber": False,
				"templates": False,
			},
			colabfold_bin="/opt/cf/colabfold_batch",
		)
		assert "--max-msa" in pred_cmd and "16:32" in pred_cmd
		assert "--use-dropout" in pred_cmd
		assert "--num-seeds" in pred_cmd and "5" in pred_cmd
		assert "--stop-at-score" in pred_cmd and "100" in pred_cmd
		assert "--msa-mode" not in pred_cmd  # omitted when feeding cached .a3m
		assert "--amber" not in pred_cmd and "--templates" not in pred_cmd


class TestSourceAndProtocolHelpers:
	def test_source_type_and_archive_path_resolution(self):
		cfg = _sample_config()
		assert cr.get_source_type(cfg, "alphafold") == "alphafold"
		assert cr.get_source_type(cfg, "colabfold_base") == "colabfold"
		assert cr.get_source_type(cfg, "colabfold_ensemblesampling") == "colabfold"
		assert cr.get_archive_path(cfg, "1J8I", "colabfold_ensemblesampling") == (
			"data/manual_predictions/colabfold_ensemblesampling/1J8I/colabfold_ensemblesampling_1J8I_raw.zip"
		)

	def test_rmsd_threshold_prefers_per_source_override(self):
		cfg = _sample_config()
		assert cr.get_rmsd_threshold(cfg, "1J8I", "colabfold_ensemblesampling") == 2.0
		assert cr.get_rmsd_threshold(cfg, "1J8I", "alphafold") == 1.5
		assert cr.get_rmsd_threshold(cfg, "7UU9", "colabfold_base") == 1.5

	def test_local_mopac_defaults_false_and_respects_per_source_override(self):
		cfg = _sample_config()
		assert cr.is_local_mopac(cfg, "1J8I", "empirical") is False
		assert cr.is_local_mopac(cfg, "1J8I", "colabfold_ensemblesampling") is False
		assert cr.is_local_mopac(cfg, "1J8I", "alphafold") is False

		cfg["targets"]["1J8I"]["predictions"]["colabfold_ensemblesampling"]["local_mopac"] = True
		assert cr.is_local_mopac(cfg, "1J8I", "colabfold_ensemblesampling") is True
		assert cr.is_local_mopac(cfg, "1J8I", "alphafold") is False
		assert cr.is_local_mopac(cfg, "1J8I", "empirical") is False
		assert cr.get_local_mopac_workers(cfg, "1J8I", "colabfold_ensemblesampling") == 8


class TestTargetResolution:
	def test_empirical_only_pdb_never_triggers_prediction_checkpoint(self, tmp_path):
		cfg = _sample_config()
		cfg["targets"] = {"7UU9": {}}
		checkpoint_calls = []

		def fake_checkpoint(pdb, source):
			checkpoint_calls.append((pdb, source))
			return tmp_path

		targets = cr.resolve_all_targets(
			cfg,
			checkpoint_eval_dir_fn=fake_checkpoint,
			include_rerun_energies=False,
		)
		assert checkpoint_calls == []
		assert targets == [
			"results/analysis/plots/7UU9/empirical/canonical_structure/standard_100ns/analysis_complete.txt"
		]

	def test_screened_all_and_explicit_model_selection(self, tmp_path):
		cfg = _sample_config()
		eval_cf = tmp_path / "1J8I_cf_eval"
		eval_af = tmp_path / "1J8I_af_eval"
		eval_cf.mkdir()
		eval_af.mkdir()

		# model_1 (0.8 A < 2.0), model_2 (2.5 A >= 2.0), model_10 (4.1 A >= 2.0)
		(eval_cf / "model_1.json").write_text(json.dumps({"model": "model_1", "rmsd": 0.8}))
		(eval_cf / "model_2.json").write_text(json.dumps({"model": "model_2", "rmsd": 2.5}))
		(eval_cf / "model_10.json").write_text(json.dumps({"model": "model_10", "rmsd": 4.1}))

		# AlphaFold model_1 has RMSD 0.3 A, but is explicitly listed in `models: [model_1]`
		(eval_af / "model_1.json").write_text(json.dumps({"model": "model_1", "rmsd": 0.3}))

		def fake_checkpoint(pdb, source):
			if source == "colabfold_ensemblesampling":
				return eval_cf
			return eval_af

		targets = cr.resolve_all_targets(
			cfg,
			checkpoint_eval_dir_fn=fake_checkpoint,
			include_rerun_energies=False,
		)

		assert "results/analysis/plots/7UU9/empirical/canonical_structure/standard_100ns/analysis_complete.txt" in targets
		assert "results/analysis/plots/1J8I/empirical/canonical_structure/standard_100ns/analysis_complete.txt" in targets
		assert "results/analysis/plots/1J8I/empirical/canonical_structure/extended_1us/analysis_complete.txt" in targets
		assert "results/analysis/plots/1J8I/colabfold_ensemblesampling/model_2/standard_50ns/analysis_complete.txt" in targets
		assert "results/analysis/plots/1J8I/colabfold_ensemblesampling/model_10/standard_50ns/analysis_complete.txt" in targets
		assert "results/analysis/plots/1J8I/colabfold_ensemblesampling/model_1/standard_50ns/analysis_complete.txt" not in targets
		assert "results/analysis/plots/1J8I/alphafold/model_1/standard_100ns/analysis_complete.txt" in targets

		# Switching to `models: all` includes model_1 as well
		cfg["targets"]["1J8I"]["predictions"]["colabfold_ensemblesampling"]["models"] = "all"
		targets_all = cr.resolve_all_targets(
			cfg,
			checkpoint_eval_dir_fn=fake_checkpoint,
			include_rerun_energies=False,
		)
		assert "results/analysis/plots/1J8I/colabfold_ensemblesampling/model_1/standard_50ns/analysis_complete.txt" in targets_all

	def test_rerun_energy_targets_respect_toggle_and_completed_files(self, tmp_path):
		cfg = _sample_config()
		done = tmp_path / "7UU9/empirical/canonical_structure/standard_100ns/md_results/md_completed.txt"
		done.parent.mkdir(parents=True)
		done.write_text("done\n")

		rerun_targets = cr.resolve_rerun_energy_targets(cfg, results_root=tmp_path)
		assert rerun_targets == [
			"results/analysis/7UU9/empirical/canonical_structure/standard_100ns/scored_united_data.csv"
		]

		cfg["defaults"]["run_energy_rerun"] = False
		assert cr.resolve_rerun_energy_targets(cfg, results_root=tmp_path) == []
