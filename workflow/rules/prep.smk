import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import urllib.request
import zipfile
from pathlib import Path

from dotenv import load_dotenv

load_dotenv()

sys.path.insert(0, os.path.abspath("workflow/lib"))
from config_resolver import (
	get_archive_path,
	get_rmsd_threshold,
	get_source_config,
	get_source_mode,
	get_source_type,
	is_local_prediction,
)
from local_colabfold import (
	generate_cached_msa,
	run_local_colabfold_to_zip,
)


def extract_and_organize_models(
	zip_archive: str,
	pdb: str,
	source: str,
	out_dir: str,
	metadata_out: str,
	source_type: str = None,
	cif_converter_fn=None,
):
	"""
	Extracts a variable number of predicted structures (e.g., 5 AlphaFold models or
	20-50 multi-seed ColabFold models) from `zip_archive` into `out_dir/model_1.pdb .. model_N.pdb`
	and writes `metadata_out` (`model_metadata.json`).

	- `source_type="colabfold"` (e.g., `colabfold_base`, `colabfold_ensemblesampling`):
	  indexes models by rank (`rank_001` -> `model_1`, ..., `rank_0NN` -> `model_N`).
	- `source_type="alphafold"`:
	  sorts models numerically by `_model_<idx>` (`model_0` -> `model_1`, ...).
	"""
	resolved_type = (source_type or ("alphafold" if "alphafold" in source.lower() else "colabfold")).lower()
	if resolved_type == "alphafold":
		str_ext = ".cif"
	elif resolved_type == "colabfold":
		str_ext = ".pdb"
	else:
		raise ValueError(f"Unknown source type '{resolved_type}' for source '{source}'")

	os.makedirs(out_dir, exist_ok=True)
	tmp_extract = Path(tempfile.mkdtemp(prefix=f"{pdb}_{source}_"))

	try:
		with zipfile.ZipFile(zip_archive, "r") as zip_ref:
			zip_ref.extractall(tmp_extract)

		found_models = []
		json_files = []
		for root, dirs, files in os.walk(tmp_extract):
			dirs[:] = [d for d in dirs if d.lower() not in ("msas", "__macosx") and not d.startswith(".")]
			for fname in files:
				if fname.startswith("."):
					continue
				full_path = os.path.join(root, fname)
				lower = fname.lower()
				if lower.endswith(str_ext):
					found_models.append(full_path)
				elif lower.endswith(".json"):
					json_files.append(full_path)

		json_files = sorted(json_files)
		metrics_summary = {}

		job_request = None
		for json_pth in list(json_files):
			name = os.path.basename(json_pth).lower()
			if name.endswith("config.json") or name.endswith("job_request.json"):
				job_request = json_pth
				json_files.remove(json_pth)
				break

		if job_request is not None:
			with open(job_request, "r") as f:
				metrics_summary["job_request"] = json.load(f)
		else:
			raise RuntimeError(f"No job_request.json or config.json found in archive {zip_archive}")

		if not found_models:
			raise RuntimeError(f"No model files ({str_ext}) found in archive {zip_archive}")

		if resolved_type == "colabfold":
			by_rank = {}
			for src_path in found_models:
				stem = Path(src_path).stem
				m = re.search(r"^(.*?)_(unrelaxed|relaxed)_rank_(\d+)_(.*)$", stem)
				if not m:
					raise RuntimeError(
						f"Could not parse ColabFold rank from filename '{os.path.basename(src_path)}'."
					)
				base_prefix, relax_state, rank_str, tail_suffix = m.groups()
				rank_int = int(rank_str)
				if rank_int not in by_rank or relax_state == "unrelaxed":
					by_rank[rank_int] = (src_path, base_prefix, rank_str, tail_suffix)

			for idx, rank_int in enumerate(sorted(by_rank.keys())):
				model_num = idx + 1
				src_path, base_prefix, rank_str, tail_suffix = by_rank[rank_int]
				orig_name = os.path.basename(src_path)
				target_path = os.path.join(out_dir, f"model_{model_num}.pdb")
				shutil.copy2(src_path, target_path)

				model_match = re.search(r"model_(\d+)", tail_suffix)
				seed_match = re.search(r"seed_(\d+)", tail_suffix)

				expected_json_stem = f"{base_prefix}_scores_rank_{rank_str}_{tail_suffix}"
				matching_json = next(
					(p for p in json_files if Path(p).stem == expected_json_stem),
					None,
				)
				if not matching_json:
					raise RuntimeError(
						f"No JSON found matching stem '{expected_json_stem}' for ColabFold model {orig_name}."
					)

				model_key = f"model_{model_num}"
				with open(matching_json, "r") as f:
					scores_data = json.load(f)

				metrics_summary[model_key] = {
					"original_file": orig_name,
					"rank": rank_int,
					"alphafold_model_num": int(model_match.group(1)) if model_match else None,
					"seed": int(seed_match.group(1)) if seed_match else None,
					"metadata_scores": scores_data,
				}

		elif resolved_type == "alphafold":
			parsed_af = []
			for src_path in found_models:
				orig_name = os.path.basename(src_path)
				match = re.search(r"^(.*?)_model_(\d+)$", Path(orig_name).stem)
				if not match:
					raise RuntimeError(
						f"Could not extract model number from filename '{orig_name}' for AlphaFold source."
					)
				base_name = match.group(1)
				extracted_num = int(match.group(2))
				parsed_af.append((extracted_num, base_name, src_path, orig_name))

			parsed_af.sort(key=lambda item: item[0])

			for idx, (extracted_model_num, base_name, src_path, orig_name) in enumerate(parsed_af):
				model_num = idx + 1
				target_path = os.path.join(out_dir, f"model_{model_num}.pdb")
				if cif_converter_fn is not None:
					cif_converter_fn(src_path, target_path)
				else:
					subprocess.check_call([
						"python", "scripts/smk/structure_prep/convert_cif_to_pdb.py",
						"--input", src_path,
						"--output", target_path,
					])

				model_key = f"model_{model_num}"
				metrics_summary[model_key] = {"original_file": orig_name}

				fd_target_stem = f"{base_name}_full_data_{extracted_model_num}"
				matching_fd = next((p for p in json_files if Path(p).stem == fd_target_stem), None)
				if not matching_fd:
					raise RuntimeError(
						f"No JSON found matching stem '{fd_target_stem}' for AlphaFold model {extracted_model_num}."
					)
				with open(matching_fd, "r") as f:
					metrics_summary[model_key]["metadata_full_data"] = json.load(f)

				sc_target_stem = f"{base_name}_summary_confidences_{extracted_model_num}"
				matching_sc = next((p for p in json_files if Path(p).stem == sc_target_stem), None)
				if not matching_sc:
					raise RuntimeError(
						f"No JSON found matching stem '{sc_target_stem}' for AlphaFold model {extracted_model_num}."
					)
				with open(matching_sc, "r") as f:
					metrics_summary[model_key]["metadata_summary_confidences"] = json.load(f)

		os.makedirs(os.path.dirname(os.path.abspath(metadata_out)), exist_ok=True)
		with open(metadata_out, "w") as f:
			json.dump(metrics_summary, f, indent=4, sort_keys=True)

	finally:
		if tmp_extract.exists():
			shutil.rmtree(tmp_extract, ignore_errors=True)


# rule 1: GET the empirical pdb from rcsb
rule get_empirical_structure:
	output:
		cif_file = protected('results/structures/{pdb}/empirical/native.cif')
	log:
		'logs/{pdb}/rcsb_download.log'
	run:
		url = f'https://files.rcsb.org/download/{wildcards.pdb}.cif'
		try:
			print(f'fetching {wildcards.pdb} from {url}')
			urllib.request.urlretrieve(url, output.cif_file)
		except Exception as e:
			with open(log[0], 'w') as log_file:
				log_file.write(f"Error fetching {wildcards.pdb}: {e}\n")
			raise e


# rule 1.25: fetch the sequence from rcsb
rule fetch_pdb_fasta:
	output:
		seq_file = "data/sequences/{pdb}_rcsb.fasta"
	log:
		"logs/{pdb}/fetch_fasta.log"
	run:
		url = f"https://www.rcsb.org/fasta/entry/{wildcards.pdb}"
		data = urllib.request.urlopen(url).read().decode("utf-8")
		with open(output.seq_file, "w") as f:
			f.write(data)
		with open(log[0], "w") as logf:
			logf.write(f"Fetched {wildcards.pdb} FASTA from RCSB\n")


# rule 1.5: extract data from cif file to get the sequence and other metadata
rule extract_cif_data:
	input:
		cif_file = 'results/structures/{pdb}/empirical/native.cif'
	output:
		metadata = 'results/structures/{pdb}/empirical/metadata.json'
	log:
		'logs/{pdb}/extract_cif_data.log'
	shell:
		"python scripts/smk/structure_prep/extract_cif_data.py -i {input.cif_file} -m {output.metadata} > {log} 2>&1"


# rule 1.75: convert cif to pdb for downstream processing
rule convert_cif_to_pdb:
	input:
		cif_file = 'results/structures/{pdb}/empirical/native.cif'
	output:
		pdb_file = 'results/structures/{pdb}/empirical/native.pdb'
	log:
		'logs/{pdb}/convert_cif_to_pdb.log'
	shell:
	   "python scripts/smk/structure_prep/convert_cif_to_pdb.py --input {input.cif_file} --output {output.pdb_file} > {log} 2>&1"


# rule 1.875: reconstruct canonical sequence from cif and metadata
rule reconstruct_sequence:
	input:
		cif = 'results/structures/{pdb}/empirical/native.cif',
		metadata = 'results/structures/{pdb}/empirical/metadata.json'
	output:
		canonical_seq = 'results/structures/{pdb}/empirical/{pdb}_canonical.fasta',
		residue_table = 'results/structures/{pdb}/empirical/{pdb}_canonical_residues.json'
	log:
		'logs/{pdb}/reconstruct_sequence.log'
	shell:
		"python scripts/smk/structure_prep/reconstruct_sequence.py "
		"--input {input.cif} "
		"--metadata {input.metadata} "
		"--output {output.canonical_seq} "
		"--table-out {output.residue_table} > {log} 2>&1"


# rule 2: isolate single biological chain, insert missing AAs, preserve structural metals
rule clean_pdb_structure:
	input:
		cif_file = 'results/structures/{pdb}/empirical/native.cif',
		canonical_seq = 'results/structures/{pdb}/empirical/{pdb}_canonical.fasta',
		residue_table = 'results/structures/{pdb}/empirical/{pdb}_canonical_residues.json'
	output:
		clean_pdb = 'results/structures/{pdb}/empirical/canonical_structure.pdb'
	log:
		'logs/{pdb}/clean_structure.log'
	shell:
		"python scripts/smk/structure_prep/clean_structure.py "
		"--input {input.cif_file} "
		"--sequence {input.canonical_seq} "
		"--residue-table {input.residue_table} "
		"--output {output.clean_pdb} > {log} 2>&1"


rule validate_str_seq_match:
	input:
		fixed_pdb = 'results/structures/{pdb}/empirical/canonical_structure.pdb',
		fasta = "data/sequences/{pdb}_rcsb.fasta"
	output:
		flag = "results/structures/{pdb}/empirical/sequence_validation.ok"
	run:
		AA_3TO1 = {
			'ALA':'A', 'CYS':'C', 'ASP':'D', 'GLU':'E', 'PHE':'F', 'GLY':'G', 'HIS':'H',
			'ILE':'I', 'LYS':'K', 'LEU':'L', 'MET':'M', 'ASN':'N', 'PRO':'P', 'GLN':'Q',
			'ARG':'R', 'SER':'S', 'THR':'T', 'VAL':'V', 'TRP':'W', 'TYR':'Y'
		}

		fasta_seq = ""
		with open(input.fasta, "r") as f:
			for line in f:
				if not line.startswith(">"):
					fasta_seq += line.strip()

		pdb_seq = []
		last_residue_id = None

		with open(input.fixed_pdb, "r") as f:
			for line in f:
				if line.startswith("ATOM"):
					atom_name = line[12:16].strip()
					if atom_name == "CA":
						res_name = line[17:20].strip()
						chain_id = line[21]
						res_seq = line[22:26].strip()
						residue_id = f"{chain_id}_{res_seq}"
						if residue_id != last_residue_id:
							pdb_seq.append(AA_3TO1.get(res_name, "X"))
							last_residue_id = residue_id

		pdb_seq_str = "".join(pdb_seq)

		if fasta_seq == pdb_seq_str:
			print(f"[SUCCESS] {wildcards.pdb} structure sequence matches canonical FASTA ({len(fasta_seq)} residues).")
			with open(output.flag, "w") as out:
				out.write(f"VALIDATED: Length={len(fasta_seq)}\n")
				out.write(f"FASTA: {fasta_seq}\n")
				out.write(f"PDB:   {pdb_seq_str}\n")
		else:
			if len(fasta_seq) == len(pdb_seq_str):
				for i, (f_aa, p_aa) in enumerate(zip(fasta_seq, pdb_seq_str)):
					if f_aa != p_aa:
						print(f"   Mismatch at index {i+1}: FASTA='{f_aa}' vs PDB='{p_aa}'")
			raise ValueError(
				f"Sequence of fixed structure {input.fixed_pdb} does not match {input.fasta}."
			)


rule prepare_prediction_data:
	input:
		clean_pdb = 'results/structures/{pdb}/empirical/canonical_structure.pdb',
		canonical_seq = 'results/structures/{pdb}/empirical/{pdb}_canonical.fasta',
		flag = "results/structures/{pdb}/empirical/sequence_validation.ok"
	output:
		metadata = 'results/predictions_raw/{pdb}/{source}_raw_settings.txt'
	log:
		'logs/{pdb}/api_query_{source}.log'
	run:
		src_cfg = get_source_config(config, wildcards.source)
		src_type = get_source_type(config, wildcards.source)

		with open(input.canonical_seq, "r") as handle:
			sequence = "".join(line.strip() for line in handle if not line.startswith(">"))

		settings = {
			"source": wildcards.source,
			"source_type": src_type,
			"pdb": wildcards.pdb,
			"manual_prediction_dir": src_cfg.get("archive_dir"),
			"sequence_length": len(sequence),
			**(src_cfg.get("settings") or {}),
		}

		os.makedirs(os.path.dirname(output.metadata), exist_ok=True)
		with open(output.metadata, "w") as handle:
			handle.write(f"sequence:\n{sequence}\n\nsettings:\n")
			for key, value in settings.items():
				handle.write(f"{key}: {value}\n")


rule generate_colabfold_msa:
	input:
		canonical_seq = "results/structures/{pdb}/empirical/{pdb}_canonical.fasta",
		flag = "results/structures/{pdb}/empirical/sequence_validation.ok",
	output:
		a3m = "results/predictions_raw/{pdb}/{pdb}.a3m",
	log:
		"logs/{pdb}/generate_colabfold_msa.log"
	run:
		generate_cached_msa(
			fasta_path=input.canonical_seq,
			output_a3m=output.a3m,
			log_path=log[0],
		)


def get_prediction_archive_inputs(wildcards):
	deps = {
		"metadata": f"results/predictions_raw/{wildcards.pdb}/{wildcards.source}_raw_settings.txt",
		"canonical_seq": f"results/structures/{wildcards.pdb}/empirical/{wildcards.pdb}_canonical.fasta",
	}
	if is_local_prediction(config, wildcards.source):
		src_cfg = get_source_config(config, wildcards.source)
		manual_path = get_archive_path(config, wildcards.pdb, wildcards.source) if src_cfg.get("archive_dir") else ""
		msa_mode = str((src_cfg.get("settings") or {}).get("msa_mode", "mmseqs2_uniref_env")).lower()
		# Only depend on the cached .a3m when running locally without a manual zip override and not single_sequence
		if not (manual_path and os.path.exists(manual_path)) and msa_mode != "single_sequence":
			deps["a3m"] = f"results/predictions_raw/{wildcards.pdb}/{wildcards.pdb}.a3m"
	return deps


rule check_pred_archive:
	input:
		unpack(get_prediction_archive_inputs)
	output:
		zip_archive = "results/predictions_raw/{pdb}/{source}_raw.zip"
	log:
		"logs/{pdb}/check_{source}_archive.log"
	resources:
		gpu = lambda wildcards: 1 if is_local_prediction(config, wildcards.source) else 0
	run:
		src_cfg = get_source_config(config, wildcards.source)
		mode = get_source_mode(config, wildcards.source)
		manual_path = get_archive_path(config, wildcards.pdb, wildcards.source) if src_cfg.get("archive_dir") else ""

		# Manual zip override: if a pre-generated zip exists on disk, reuse it directly
		if manual_path and os.path.exists(manual_path):
			os.makedirs(os.path.dirname(output.zip_archive), exist_ok=True)
			shutil.copy(manual_path, output.zip_archive)
		elif mode == "local":
			cf_input = getattr(input, "a3m", input.canonical_seq)
			run_local_colabfold_to_zip(
				input_path=cf_input,
				output_zip=output.zip_archive,
				pdb=wildcards.pdb,
				source=wildcards.source,
				settings=src_cfg.get("settings") or {},
				log_path=log[0],
			)
		else:
			raise WorkflowError(
				f"{wildcards.source} archive not found at {manual_path}.\n"
				"Please generate it (or set `mode: local` for ColabFold sources in config/config.yaml) and rerun.\n"
			)


# rule 5: dynamically extract and organize any number of models from {source}_raw.zip
rule extract_organize_models:
	input:
		zip_archive = 'results/predictions_raw/{pdb}/{source}_raw.zip',
	output:
		metadata = 'results/structures/{pdb}/{source}/model_metadata.json'
	run:
		out_dir = f'results/structures/{wildcards.pdb}/{wildcards.source}'
		extract_and_organize_models(
			zip_archive=input.zip_archive,
			pdb=wildcards.pdb,
			source=wildcards.source,
			out_dir=out_dir,
			metadata_out=output.metadata,
			source_type=get_source_type(config, wildcards.source),
		)


# rule 6: rmsd screening across all dynamically extracted models
checkpoint evaluate_predictions:
	input:
		clean_empirical = 'results/structures/{pdb}/empirical/canonical_structure.pdb',
		metadata = 'results/structures/{pdb}/{source}/model_metadata.json',
	output:
		eval_dir = directory("results/structures/{pdb}/{source}/evaluations")
	run:
		os.makedirs(output.eval_dir, exist_ok=True)

		with open(input.metadata, "r") as f:
			meta = json.load(f)

		model_keys = sorted(
			[k for k in meta.keys() if re.match(r"^model_\d+$", k)],
			key=lambda k: int(k.split("_")[1]),
		)
		out_dir = os.path.dirname(input.metadata)
		model_paths = [os.path.join(out_dir, f"{k}.pdb") for k in model_keys]

		if not model_paths:
			raise WorkflowError(f"No extracted models listed in {input.metadata}")

		threshold = get_rmsd_threshold(config, wildcards.pdb, wildcards.source)
		cmd = [
			"python", "scripts/smk/structure_prep/screen_rmsd.py",
			"--input-emp", input.clean_empirical,
			"--output-dir", output.eval_dir,
			"--threshold", str(threshold),
		]
		cmd.extend(model_paths)
		subprocess.check_call(cmd)
