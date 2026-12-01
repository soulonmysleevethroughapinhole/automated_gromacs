import os
import sys
from dotenv import load_dotenv

load_dotenv()

sys.path.insert(0, os.path.abspath("lib"))
sys.path.insert(0, os.path.abspath("workflow/lib"))
from hpc_orchestrator import SlurmJobOrchestrator
from config_resolver import get_local_mopac_workers, is_local_mopac


rule create_frame_mopac_hof_calc_job:
	input:
		em_framestar = "results/gmx_em/{pdb}/{source}/{model_id}/{protocol}/em_results/frames/EM_FRAMES_compressed.tar.gz",
		em_completed = "results/gmx_em/{pdb}/{source}/{model_id}/{protocol}/em_results/em_completed.txt"
	output:
		job_description = "results/mopac/{pdb}/{source}/{model_id}/{protocol}/frames/mopac_job_description.txt"
	log:
		"logs/{pdb}/{source}/{model_id}/{protocol}/mopac/create_mopac_job.log"
	run:
		prefix = f"{wildcards.pdb}_{wildcards.source}_{wildcards.model_id}_{wildcards.protocol}"
		SlurmJobOrchestrator.prepare_mopac_array_job(
			input_tar=input.em_framestar,
			output_job=output.job_description,
			prefix=prefix,
		)


rule run_mopac_hof_calc:
	input:
		em_framestar = "results/gmx_em/{pdb}/{source}/{model_id}/{protocol}/em_results/frames/EM_FRAMES_compressed.tar.gz",
		job_description = "results/mopac/{pdb}/{source}/{model_id}/{protocol}/frames/mopac_job_description.txt"
	output:
		heat_of_formation = "results/mopac/{pdb}/{source}/{model_id}/{protocol}/frames/heat_of_formation.csv",
	log:
		"logs/{pdb}/{source}/{model_id}/{protocol}/mopac/run_mopac_hof_calc.log"
	threads:
		lambda wildcards: (
			get_local_mopac_workers(config, wildcards.pdb, wildcards.source)
			if is_local_mopac(config, wildcards.pdb, wildcards.source)
			else 1
		)
	run:
		if is_local_mopac(config, wildcards.pdb, wildcards.source):
			workers = get_local_mopac_workers(config, wildcards.pdb, wildcards.source)
			SlurmJobOrchestrator.run_local_mopac_frames(
				input_em_tar=input.em_framestar,
				output_csv=output.heat_of_formation,
				protocol=wildcards.protocol,
				max_workers=workers,
				log_path=log[0],
			)
		else:
			prefix = f"{wildcards.pdb}_{wildcards.source}_{wildcards.model_id}_{wildcards.protocol}"
			remote_base = os.getenv("HPC_REMOTE_BASE", "")
			remote_dir = os.path.join(remote_base, "mopac", wildcards.pdb, wildcards.source, wildcards.model_id, wildcards.protocol)

			orchestrator = SlurmJobOrchestrator(
				job_name=f"mopac_{prefix}",
				remote_host=os.getenv("SSH_TARGET", ""),
				remote_dir=remote_dir,
				local_inputs=[input.em_framestar, input.job_description],
				local_outputs=[output.heat_of_formation],
				slurm_params={
					"job_type": "mopac",
					"protocol": wildcards.protocol,
					"completion_sentinel": "MOPAC_COMPLETE.txt",
					"job_script": os.path.basename(input.job_description),
					"poll_interval_sec": 120,
				},
				local_dir=os.path.dirname(os.path.abspath(output.heat_of_formation)),
				log_path=log[0],
			)
			orchestrator.execute_pipeline()


# Cheap local single-point MOPAC calculation on the canonical EM structure
rule stage_em_pdb_for_mopac:
	input:
		em_structure = "results/gmx_em/{pdb}/{source}/em_{model_id}.pdb",
	output:
		canonical_mop = "results/mopac/{pdb}/{source}/{model_id}/SINGLE/em_{model_id}.mop",
	log:
		"logs/{pdb}/{source}/{model_id}/mopac/stage_em_canonical_pdb_for_mopac.log"
	run:
		SlurmJobOrchestrator.stage_single_pdb_to_mop(
			input_pdb=input.em_structure,
			output_mop=output.canonical_mop,
		)


rule calculate_hof_for_pdb:
	input:
		canonical_mop = "results/mopac/{pdb}/{source}/{model_id}/SINGLE/em_{model_id}.mop",
	output:
		heat_of_formation = "results/mopac/{pdb}/{source}/{model_id}/SINGLE/heat_of_formation.csv"
	log:
		"logs/{pdb}/{source}/{model_id}/mopac/calculate_hof_for_mop.log"
	run:
		SlurmJobOrchestrator.run_local_mopac_single(
			mop_input=input.canonical_mop,
			csv_output=output.heat_of_formation,
			log_path=log[0],
		)


rule hof_relative_and_delta:
	input:
		single_heat_of_formation = "results/mopac/{pdb}/{source}/{model_id}/SINGLE/heat_of_formation.csv",
		heat_of_formation = "results/mopac/{pdb}/{source}/{model_id}/{protocol}/frames/heat_of_formation.csv",
	output:
		hofcsv = "data/simulations/mopac/{pdb}/{source}/{model_id}/{protocol}/frames/heat_of_formation_relative_and_delta.csv"
	log:
		"logs/{pdb}/{source}/{model_id}/{protocol}/mopac/hof_relative_and_delta.log"
	run:
		SlurmJobOrchestrator.compute_relative_and_delta_hof(
			single_csv=input.single_heat_of_formation,
			frames_csv=input.heat_of_formation,
			output_csv=output.hofcsv,
		)
