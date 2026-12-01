"""
Declarative configuration parser, validator, and Snakemake target resolver
(`workflow/lib/config_resolver.py`).

Isolates all config parsing and target resolution outside `workflow/Snakefile`
so `Snakefile` stays minimal and every config behavior can be unit-tested with pytest.
"""

from __future__ import annotations

import json
import os
import re
from pathlib import Path
from typing import Any, Callable


VALID_SOURCE_TYPES = ("alphafold", "colabfold")
VALID_SOURCE_MODES = ("manual", "local")
VALID_MODEL_SELECTIONS = ("screened", "all")


class ConfigValidationError(ValueError):
	"""Raised when config/config.yaml contains unknown protocols, sources, or malformed entries."""


def _model_sort_key(model_id: str) -> tuple[int, int | str]:
	m = re.match(r"^model_(\d+)$", str(model_id))
	if m:
		return (0, int(m.group(1)))
	return (1, str(model_id))


def _ensure_list(val: Any) -> list[str]:
	if val is None:
		return []
	if isinstance(val, str):
		return [val]
	return list(val)


def get_defaults(config: dict[str, Any]) -> dict[str, Any]:
	"""Returns normalized global defaults from `defaults:` (with legacy top-level fallbacks)."""
	raw = config.get("defaults") or {}
	return {
		"empirical_protocols": _ensure_list(raw.get("empirical_protocols") or ["standard_100ns"]),
		"prediction_protocols": _ensure_list(raw.get("prediction_protocols") or ["standard_100ns"]),
		"rmsd_min_threshold": float(
			raw.get("rmsd_min_threshold", config.get("rmsd_min_threshold", 1.5))
		),
		"model_selection": raw.get("model_selection", "screened"),
		"run_energy_rerun": bool(raw.get("run_energy_rerun", True)),
		"local_mopac": bool(raw.get("local_mopac", False)),
		"local_mopac_workers": int(raw.get("local_mopac_workers", 8)),
	}


def get_sources(config: dict[str, Any]) -> dict[str, dict[str, Any]]:
	"""Returns the normalized prediction source registry from `sources:` (or legacy `manual_prediction_dirs`)."""
	sources = config.get("sources")
	if isinstance(sources, dict) and sources:
		return sources

	# Backwards-compatible fallback for older configs
	legacy_dirs = config.get("manual_prediction_dirs") or {}
	resolved: dict[str, dict[str, Any]] = {}
	for name, archive_dir in legacy_dirs.items():
		stype = "alphafold" if "alphafold" in name.lower() else "colabfold"
		resolved[name] = {
			"type": stype,
			"archive_dir": str(archive_dir).rstrip("/"),
			"settings": {},
		}
	return resolved


def get_source_config(config: dict[str, Any], source: str) -> dict[str, Any]:
	sources = get_sources(config)
	if source not in sources:
		valid = ", ".join(sorted(sources.keys())) or "(none)"
		raise ConfigValidationError(
			f"Unknown prediction source '{source}'. Configured sources: {valid}."
		)
	return sources[source]


def get_source_type(config: dict[str, Any], source: str) -> str:
	src_cfg = get_source_config(config, source)
	stype = str(src_cfg.get("type", "")).strip().lower()
	if stype not in VALID_SOURCE_TYPES:
		raise ConfigValidationError(
			f"Source '{source}' has invalid type '{stype}'. Expected one of: {', '.join(VALID_SOURCE_TYPES)}."
		)
	return stype


def get_source_mode(config: dict[str, Any], source: str) -> str:
	"""Returns 'local' or 'manual' for `source` (defaults to 'manual')."""
	src_cfg = get_source_config(config, source)
	mode = str(src_cfg.get("mode", "manual")).strip().lower()
	if mode not in VALID_SOURCE_MODES:
		raise ConfigValidationError(
			f"Source '{source}' has invalid mode '{mode}'. Expected one of: {', '.join(VALID_SOURCE_MODES)}."
		)
	return mode


def is_local_prediction(config: dict[str, Any], source: str) -> bool:
	return get_source_mode(config, source) == "local"


def get_archive_path(config: dict[str, Any], pdb: str, source: str) -> str:
	src_cfg = get_source_config(config, source)
	archive_dir = str(src_cfg.get("archive_dir", "")).strip()
	if not archive_dir:
		raise ConfigValidationError(f"Source '{source}' is missing 'archive_dir' in config.yaml.")
	return os.path.join(archive_dir, pdb, f"{source}_{pdb}_raw.zip")


def build_colabfold_msa_cmd(
	fasta_path: str | Path,
	out_dir: str | Path,
	settings: dict[str, Any] = None,
	colabfold_bin: str = "colabfold_batch",
) -> list[str]:
	"""Builds the `colabfold_batch --msa-only` CLI command to generate a cached `.a3m` MSA."""
	settings = settings or {}
	msa_mode = str(settings.get("msa_mode", "mmseqs2_uniref_env"))
	pair_mode = str(settings.get("pair_mode", "unpaired"))
	return [
		colabfold_bin,
		"--msa-only",
		"--msa-mode", msa_mode,
		"--pair-mode", pair_mode,
		str(fasta_path),
		str(out_dir),
	]


def build_colabfold_predict_cmd(
	input_path: str | Path,
	out_dir: str | Path,
	settings: dict[str, Any] = None,
	colabfold_bin: str = "colabfold_batch",
) -> list[str]:
	"""Maps a ColabFold source's `settings:` dictionary to a `colabfold_batch` CLI command."""
	settings = settings or {}
	cmd = [
		colabfold_bin,
		"--model-type", str(settings.get("model_type", "alphafold2_ptm")),
		"--num-recycle", str(int(settings.get("num_recycles", 3))),
		"--num-seeds", str(int(settings.get("num_seeds", 1))),
		"--random-seed", str(int(settings.get("random_seed", 0))),
		"--stop-at-score", str(settings.get("stop_at_score", 100)),
	]

	# Only pass --msa-mode / --pair-mode when starting from a raw FASTA (not a cached .a3m)
	if not str(input_path).lower().endswith(".a3m"):
		cmd.extend(["--msa-mode", str(settings.get("msa_mode", "mmseqs2_uniref_env"))])
		cmd.extend(["--pair-mode", str(settings.get("pair_mode", "unpaired"))])

	max_msa = settings.get("max_msa")
	if max_msa is not None and str(max_msa).strip().lower() not in ("", "none"):
		cmd.extend(["--max-msa", str(max_msa).strip()])

	if bool(settings.get("use_dropout", False)):
		cmd.append("--use-dropout")

	if bool(settings.get("use_amber", False)):
		cmd.append("--amber")

	templates = settings.get("templates", False)
	if isinstance(templates, str):
		use_templates = templates.strip().lower() not in ("", "none", "false", "0", "no")
	else:
		use_templates = bool(templates)
	if use_templates:
		cmd.append("--templates")

	cmd.extend([str(input_path), str(out_dir)])
	return cmd


def get_protocol_mdp_file(config: dict[str, Any], protocol: str) -> str:
	protocols = config.get("protocols") or {}
	if protocol in protocols and "mdp_file" in protocols[protocol]:
		return protocols[protocol]["mdp_file"]
	return f"config/gromacs_settings/{protocol}.mdp"


def get_targets_map(config: dict[str, Any]) -> dict[str, dict[str, Any]]:
	"""Returns `{pdb: entry_dict}` from `targets:` (with fallback to legacy `pdbs:`)."""
	if "targets" in config and config["targets"] is not None:
		raw_targets = config["targets"]
		if not isinstance(raw_targets, dict):
			raise ConfigValidationError("`targets:` in config.yaml must be a mapping of PDB IDs to settings.")
		return {str(pdb): (entry or {}) for pdb, entry in raw_targets.items()}

	# Legacy fallback: `pdbs:` list
	return {str(pdb): {} for pdb in (config.get("pdbs") or [])}


def get_pdbs(config: dict[str, Any]) -> list[str]:
	return list(get_targets_map(config).keys())


def get_empirical_protocols(config: dict[str, Any], pdb: str) -> list[str]:
	defaults = get_defaults(config)
	entry = get_targets_map(config).get(pdb, {})
	if "empirical" in entry and entry["empirical"] is not None:
		return _ensure_list(entry["empirical"])
	return list(defaults["empirical_protocols"])


def get_enabled_prediction_sources(config: dict[str, Any], pdb: str) -> dict[str, dict[str, Any]]:
	"""
	Returns `{source_name: normalized_spec}` for prediction sources explicitly opted into
	under `targets[pdb].predictions`. Returns `{}` when a PDB only requests the empirical reference.
	"""
	defaults = get_defaults(config)
	entry = get_targets_map(config).get(pdb, {})
	raw_preds = entry.get("predictions") or {}
	if not isinstance(raw_preds, dict):
		raise ConfigValidationError(
			f"`targets.{pdb}.predictions` must be a mapping of source names to options."
		)

	normalized: dict[str, dict[str, Any]] = {}
	pdb_local_mopac = entry.get("local_mopac", defaults["local_mopac"])
	pdb_local_workers = entry.get("local_mopac_workers", defaults["local_mopac_workers"])

	for source, spec in raw_preds.items():
		if spec is False:
			continue
		spec_dict = {} if (spec is None or spec is True) else dict(spec)
		protocols = _ensure_list(spec_dict.get("protocols") or defaults["prediction_protocols"])
		models = spec_dict.get("models", defaults["model_selection"])
		rmsd_threshold = float(spec_dict.get("rmsd_min_threshold", defaults["rmsd_min_threshold"]))
		local_mopac = spec_dict.get("local_mopac", pdb_local_mopac)
		local_mopac_workers = spec_dict.get("local_mopac_workers", pdb_local_workers)
		normalized[source] = {
			"protocols": protocols,
			"models": models,
			"rmsd_min_threshold": rmsd_threshold,
			"local_mopac": local_mopac,
			"local_mopac_workers": local_mopac_workers,
		}
	return normalized


def get_rmsd_threshold(config: dict[str, Any], pdb: str, source: str) -> float:
	enabled = get_enabled_prediction_sources(config, pdb)
	if source in enabled:
		return enabled[source]["rmsd_min_threshold"]
	return get_defaults(config)["rmsd_min_threshold"]


def is_local_mopac(config: dict[str, Any], pdb: str, source: str) -> bool:
	"""Returns True if frame MOPAC calculations for (pdb, source) should run locally instead of on HPC."""
	defaults = get_defaults(config)
	entry = get_targets_map(config).get(pdb, {})
	if source == "empirical":
		return bool(entry.get("local_mopac", defaults["local_mopac"]))
	enabled = get_enabled_prediction_sources(config, pdb)
	if source in enabled:
		return bool(enabled[source]["local_mopac"])
	return bool(entry.get("local_mopac", defaults["local_mopac"]))


def get_local_mopac_workers(config: dict[str, Any], pdb: str, source: str) -> int:
	"""Returns the number of 1-thread parallel workers to use when `local_mopac` is enabled."""
	defaults = get_defaults(config)
	entry = get_targets_map(config).get(pdb, {})
	if source != "empirical":
		enabled = get_enabled_prediction_sources(config, pdb)
		if source in enabled:
			return int(enabled[source]["local_mopac_workers"])
	return int(entry.get("local_mopac_workers", defaults["local_mopac_workers"]))


def validate_config(config: dict[str, Any], check_mdp_files: bool = True) -> None:
	"""
	Validates `config.yaml` fail-fast at workflow startup so non-technical lab members
	get clear, actionable error messages instead of cryptic Snakemake DAG failures.
	"""
	protocols = config.get("protocols") or {}
	if not isinstance(protocols, dict) or not protocols:
		raise ConfigValidationError("`protocols:` catalog in config.yaml cannot be empty.")

	for proto_name, proto_cfg in protocols.items():
		if not isinstance(proto_cfg, dict) or "mdp_file" not in proto_cfg:
			raise ConfigValidationError(f"Protocol '{proto_name}' must specify 'mdp_file'.")
		if check_mdp_files and not os.path.exists(proto_cfg["mdp_file"]):
			raise ConfigValidationError(
				f"Protocol '{proto_name}' points to missing MDP template: {proto_cfg['mdp_file']}."
			)

	valid_protocols = set(protocols.keys())
	sources = get_sources(config)
	for src_name, src_cfg in sources.items():
		stype = str(src_cfg.get("type", "")).strip().lower()
		if stype not in VALID_SOURCE_TYPES:
			raise ConfigValidationError(
				f"Source '{src_name}' has invalid type '{stype}'. Expected one of: {', '.join(VALID_SOURCE_TYPES)}."
			)
		mode = str(src_cfg.get("mode", "manual")).strip().lower()
		if mode not in VALID_SOURCE_MODES:
			raise ConfigValidationError(
				f"Source '{src_name}' has invalid mode '{mode}'. Expected one of: {', '.join(VALID_SOURCE_MODES)}."
			)
		if mode == "local" and stype != "colabfold":
			raise ConfigValidationError(
				f"Source '{src_name}' has mode='local' with type='{stype}'. "
				f"Local model generation is currently supported only for type='colabfold'."
			)
		if mode == "manual" and not src_cfg.get("archive_dir"):
			raise ConfigValidationError(f"Manual source '{src_name}' must define 'archive_dir'.")

	defaults = get_defaults(config)
	for key in ("empirical_protocols", "prediction_protocols"):
		for proto in defaults[key]:
			if proto not in valid_protocols:
				raise ConfigValidationError(
					f"Unknown protocol '{proto}' in defaults.{key}. Valid protocols: {', '.join(sorted(valid_protocols))}."
				)

	if defaults["model_selection"] not in VALID_MODEL_SELECTIONS:
		raise ConfigValidationError(
			f"Invalid defaults.model_selection '{defaults['model_selection']}'. Expected 'screened' or 'all'."
		)

	targets = get_targets_map(config)
	for pdb, _ in targets.items():
		for proto in get_empirical_protocols(config, pdb):
			if proto not in valid_protocols:
				raise ConfigValidationError(
					f"Unknown empirical protocol '{proto}' for PDB '{pdb}'. "
					f"Valid protocols: {', '.join(sorted(valid_protocols))}."
				)

		for source, spec in get_enabled_prediction_sources(config, pdb).items():
			if source not in sources:
				raise ConfigValidationError(
					f"Unknown prediction source '{source}' for PDB '{pdb}'. "
					f"Registered sources: {', '.join(sorted(sources.keys()))}."
				)
			for proto in spec["protocols"]:
				if proto not in valid_protocols:
					raise ConfigValidationError(
						f"Unknown protocol '{proto}' for {pdb}/{source}. "
						f"Valid protocols: {', '.join(sorted(valid_protocols))}."
					)
			models = spec["models"]
			if isinstance(models, str):
				if models not in VALID_MODEL_SELECTIONS:
					raise ConfigValidationError(
						f"Invalid `models: {models}` for {pdb}/{source}. "
						f"Use 'screened', 'all', or an explicit list like [model_1, model_2]."
					)
			elif isinstance(models, list):
				if not all(isinstance(m, str) and m.strip() for m in models):
					raise ConfigValidationError(
						f"Explicit `models` list for {pdb}/{source} must contain non-empty model names."
					)
			else:
				raise ConfigValidationError(
					f"Invalid `models` value for {pdb}/{source}: expected 'screened', 'all', or list of model IDs."
				)
			if not isinstance(spec["local_mopac"], bool):
				raise ConfigValidationError(
					f"Invalid `local_mopac` value for {pdb}/{source}: expected true or false."
				)
			if int(spec["local_mopac_workers"]) < 1:
				raise ConfigValidationError(
					f"Invalid `local_mopac_workers` value for {pdb}/{source}: must be >= 1."
				)


def resolve_prediction_models(
	eval_dir: str | Path,
	model_selection: str | list[str] = "screened",
	rmsd_threshold: float = 1.5,
) -> list[str]:
	"""
	Selects candidate model IDs from `eval_dir/*.json` according to `model_selection`:
	  - list[str]: explicit model IDs (bypasses RMSD filter)
	  - 'all': every evaluated model in `eval_dir`
	  - 'screened': models with `rmsd >= rmsd_threshold` (or `structural_evaluation == 'divergent'`)
	"""
	if isinstance(model_selection, list):
		return list(model_selection)

	eval_path = Path(eval_dir)
	if not eval_path.is_dir():
		return []

	selected: list[str] = []
	for json_file in sorted(eval_path.glob("*.json")):
		with json_file.open("r") as f:
			eval_data = json.load(f)

		model_id = eval_data.get("model") or json_file.stem
		if model_selection == "all":
			selected.append(model_id)
		else:
			rmsd_val = eval_data.get("rmsd")
			if rmsd_val is not None:
				is_divergent = float(rmsd_val) >= float(rmsd_threshold)
			else:
				is_divergent = eval_data.get("structural_evaluation") == "divergent"
			if is_divergent:
				selected.append(model_id)

	return sorted(selected, key=_model_sort_key)


def resolve_rerun_energy_targets(config: dict[str, Any], results_root: str | Path = "results/gromacs") -> list[str]:
	"""
	Scans completed simulations on disk (`md_results/md_completed.txt`) for configured PDBs
	and returns `scored_united_data.csv` targets when `defaults.run_energy_rerun` is enabled.
	"""
	if not get_defaults(config)["run_energy_rerun"]:
		return []

	root = Path(results_root)
	targets: list[str] = []

	for pdb in get_pdbs(config):
		# Empirical runs
		for proto in get_empirical_protocols(config, pdb):
			done_file = root / pdb / "empirical" / "canonical_structure" / proto / "md_results" / "md_completed.txt"
			if done_file.exists():
				targets.append(
					f"results/analysis/{pdb}/empirical/canonical_structure/{proto}/scored_united_data.csv"
				)

		# Opted-in prediction sources
		for source in get_enabled_prediction_sources(config, pdb):
			src_dir = root / pdb / source
			if not src_dir.is_dir():
				continue
			for model_dir in sorted(src_dir.iterdir()):
				if not model_dir.is_dir():
					continue
				for proto_dir in sorted(model_dir.iterdir()):
					done_file = proto_dir / "md_results" / "md_completed.txt"
					if done_file.exists():
						targets.append(
							f"results/analysis/{pdb}/{source}/{model_dir.name}/{proto_dir.name}/scored_united_data.csv"
						)

	return targets


def resolve_all_targets(
	config: dict[str, Any],
	checkpoint_eval_dir_fn: Callable[[str, str], str | Path],
	include_rerun_energies: bool = True,
	results_root: str | Path = "results/gromacs",
) -> list[str]:
	"""
	Resolves the complete list of terminal Snakemake targets for `rule all`.

	- Always queues empirical reference protocols (`defaults.empirical_protocols` unless overridden).
	- Only triggers `checkpoint evaluate_predictions` and downstream MD/analysis for
	  prediction sources explicitly opted into under `targets.<PDB>.predictions`.
	"""
	targets: list[str] = []

	if include_rerun_energies:
		targets.extend(resolve_rerun_energy_targets(config, results_root=results_root))

	for pdb in get_pdbs(config):
		# 1. Empirical reference structure (always runs default or overridden protocols)
		for proto in get_empirical_protocols(config, pdb):
			targets.append(
				f"results/analysis/plots/{pdb}/empirical/canonical_structure/{proto}/analysis_complete.txt"
			)

		# 2. Opt-in predicted structures
		for source, spec in get_enabled_prediction_sources(config, pdb).items():
			eval_dir = checkpoint_eval_dir_fn(pdb, source)
			selected_models = resolve_prediction_models(
				eval_dir=eval_dir,
				model_selection=spec["models"],
				rmsd_threshold=spec["rmsd_min_threshold"],
			)
			for model_id in selected_models:
				for proto in spec["protocols"]:
					targets.append(
						f"results/analysis/plots/{pdb}/{source}/{model_id}/{proto}/analysis_complete.txt"
					)

	return targets
