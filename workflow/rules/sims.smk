import os
import sys
from dotenv import load_dotenv

load_dotenv()

sys.path.insert(0, os.path.abspath("lib"))
sys.path.insert(0, os.path.abspath("workflow/lib"))
from hpc_orchestrator import SlurmJobOrchestrator
from config_resolver import get_protocol_mdp_file

wildcard_constraints:
	pdb = "[^/]+",
	source = "[^/]+",
	model_id = "[^/]+",
	protocol = "[^/]+"


# Rule 1.75: Prepare protein and generate topology (cheap local prep)
rule prepare_system:
	input:
		pdb_file = "results/structures/{pdb}/{source}/{model_id}.pdb",
	output:
		gro_processed = "results/gromacs/{pdb}/{source}/{model_id}/standard_100ns/{pdb}_{source}_{model_id}_processed.gro",
		gro_box       = "results/gromacs/{pdb}/{source}/{model_id}/standard_100ns/{pdb}_{source}_{model_id}_newbox.gro",
		gro_solv      = "results/gromacs/{pdb}/{source}/{model_id}/standard_100ns/{pdb}_{source}_{model_id}_solv.gro",
		top           = "results/gromacs/{pdb}/{source}/{model_id}/standard_100ns/topol.top",
	params:
		water = "tip3p",
		ff = "amber99sb-ildn",
		pdb_abs = lambda wildcards: os.path.abspath(
			f"results/structures/{wildcards.pdb}/{wildcards.source}/{wildcards.model_id}.pdb"
		),
		log_abs = lambda wildcards: os.path.abspath(
			f"logs/{wildcards.pdb}/{wildcards.source}/{wildcards.model_id}/pdb2gmx.log"
		)
	log:
		"logs/{pdb}/{source}/{model_id}/pdb2gmx.log"
	shell:
		"""
		mkdir -p results/gromacs/{wildcards.pdb}/{wildcards.source}/{wildcards.model_id}/standard_100ns
		cd results/gromacs/{wildcards.pdb}/{wildcards.source}/{wildcards.model_id}/standard_100ns

		gmx pdb2gmx -water {params.water} -ff {params.ff} -ignh \
			-f {params.pdb_abs} \
			-o $(basename {output.gro_processed}) \
			-p $(basename {output.top}) >> {params.log_abs} 2>&1

		gmx editconf -f $(basename {output.gro_processed}) -o $(basename {output.gro_box}) -d 1.0 -bt cubic >> {params.log_abs} 2>&1
		gmx solvate -cp $(basename {output.gro_box}) -cs spc216.gro -o $(basename {output.gro_solv}) -p $(basename {output.top}) >> {params.log_abs} 2>&1
		"""


# Rule 2.1: Add ions to neutralize (cheap local prep)
rule add_ions:
	input:
		gro_solv = "results/gromacs/{pdb}/{source}/{model_id}/standard_100ns/{pdb}_{source}_{model_id}_solv.gro",
		top = "results/gromacs/{pdb}/{source}/{model_id}/standard_100ns/topol.top",
		mdp = "config/gromacs_settings/interruptable_config_ultimate/emw_steep.mdp"
	output:
		tpr_em = "results/gromacs/{pdb}/{source}/{model_id}/standard_100ns/em_setup.tpr",
		gro_ions = "results/gromacs/{pdb}/{source}/{model_id}/standard_100ns/ion_b4em.gro",
	log:
		"logs/{pdb}/{source}/{model_id}/genion.log"
	params:
		mdp_abs = lambda wildcards, input: os.path.abspath(input.mdp),
		log_abs = lambda wildcards: os.path.abspath(
			f"logs/{wildcards.pdb}/{wildcards.source}/{wildcards.model_id}/genion.log"
		)
	shell:
		"""
		cd $(dirname {output.gro_ions})

		gmx grompp -v -f {params.mdp_abs} \
			-c $(basename {input.gro_solv}) \
			-o $(basename {output.tpr_em}) \
			-p $(basename {input.top}) -maxwarn 1 >> {params.log_abs} 2>&1
			
		echo "SOL" | gmx genion -s $(basename {output.tpr_em}) \
			-o $(basename {output.gro_ions}) \
			-p $(basename {input.top}) -pname NA -nname CL -neutral >> {params.log_abs} 2>&1
		"""


# Rule 3: Steepest descent minimization (cheap local prep)
rule minimize_steepest:
	input:
		gro_ions = "results/gromacs/{pdb}/{source}/{model_id}/standard_100ns/ion_b4em.gro",
		top = "results/gromacs/{pdb}/{source}/{model_id}/standard_100ns/topol.top",
		mdp = "config/gromacs_settings/interruptable_config_ultimate/emw_steep.mdp",
	output:
		gro_st = "results/gromacs/{pdb}/{source}/{model_id}/standard_100ns/after_st.gro",
		tpr_st = "results/gromacs/{pdb}/{source}/{model_id}/standard_100ns/st.tpr",
		trr_st = "results/gromacs/{pdb}/{source}/{model_id}/standard_100ns/st.trr",
		log_st = "results/gromacs/{pdb}/{source}/{model_id}/standard_100ns/st.log",
	log:
		"logs/{pdb}/{source}/{model_id}/gmx_mdrun_steep.log"
	params:
		mdp_abs = lambda wildcards, input: os.path.abspath(input.mdp),
		log_abs = lambda wildcards: os.path.abspath(
			f"logs/{wildcards.pdb}/{wildcards.source}/{wildcards.model_id}/gmx_mdrun_steep.log"
		)
	shell:
		"""
		cd results/gromacs/{wildcards.pdb}/{wildcards.source}/{wildcards.model_id}/standard_100ns

		gmx grompp -v -f {params.mdp_abs} \
			-c $(basename {input.gro_ions}) \
			-o $(basename {output.tpr_st}) \
			-p $(basename {input.top}) -maxwarn 1 >> {params.log_abs} 2>&1
		
		gmx mdrun -v -ntmpi 1 -s $(basename {output.tpr_st}) \
			-o $(basename {output.trr_st}) \
			-c $(basename {output.gro_st}) \
			-g $(basename {output.log_st}) >> {params.log_abs} 2>&1
		"""


# Rule 4: Conjugate gradient minimization (common minimized structure for all MD runs)
rule minimize_conjugate:
	input:
		gro_st = "results/gromacs/{pdb}/{source}/{model_id}/standard_100ns/after_st.gro",
		top = "results/gromacs/{pdb}/{source}/{model_id}/standard_100ns/topol.top",
		mdp = "config/gromacs_settings/interruptable_config_ultimate/emw_cg.mdp",
	output:
		tpr_cg = "results/gromacs/{pdb}/{source}/{model_id}/standard_100ns/cg.tpr",
		gro_cg = "results/gromacs/{pdb}/{source}/{model_id}/standard_100ns/after_cg.gro",
		trr_cg = "results/gromacs/{pdb}/{source}/{model_id}/standard_100ns/cg.trr",
		log_cg = "results/gromacs/{pdb}/{source}/{model_id}/standard_100ns/cg.log",
	log:
		"logs/{pdb}/{source}/{model_id}/gmx_mdrun_cg.log"
	params:
		mdp_abs = lambda wildcards, input: os.path.abspath(input.mdp),
		log_abs = lambda wildcards: os.path.abspath(
			f"logs/{wildcards.pdb}/{wildcards.source}/{wildcards.model_id}/gmx_mdrun_cg.log"
		)
	shell:
		"""
		cd $(dirname {output.tpr_cg})

		gmx grompp -v -f {params.mdp_abs} \
			-c $(basename {input.gro_st}) \
			-o $(basename {output.tpr_cg}) \
			-p $(basename {input.top}) -maxwarn 1 >> {params.log_abs} 2>&1
		
		gmx mdrun -v -ntmpi 1 -s $(basename {output.tpr_cg}) \
			-o $(basename {output.trr_cg}) \
			-c $(basename {output.gro_cg}) \
			-g $(basename {output.log_cg}) >> {params.log_abs} 2>&1
		"""


# ---------------------------------------------------------------------------
# Unified HPC MD Pipeline (All Protocols Branch Directly from Minimized Structure)
# ---------------------------------------------------------------------------

def get_protocol_mdp_template(wildcards):
	"""Resolves the static .mdp template inside config/gromacs_settings/ for {protocol}."""
	return get_protocol_mdp_file(config, wildcards.protocol)


rule prepare_md_job:
	input:
		gro_cg = "results/gromacs/{pdb}/{source}/{model_id}/standard_100ns/after_cg.gro",
		top = "results/gromacs/{pdb}/{source}/{model_id}/standard_100ns/topol.top",
	output:
		mdp = "results/gromacs/{pdb}/{source}/{model_id}/{protocol}/generated.mdp",
		tpr_file = "results/gromacs/{pdb}/{source}/{model_id}/{protocol}/JOB/{pdb}_{source}_{model_id}_{protocol}_md.tpr",
		job_description = "results/gromacs/{pdb}/{source}/{model_id}/{protocol}/JOB/{pdb}_{source}_{model_id}_{protocol}_md_job.job",
	params:
		mdp_template = get_protocol_mdp_template,
	log:
		"logs/{pdb}/{source}/{model_id}/{protocol}/prepare_md_job.log"
	run:
		SlurmJobOrchestrator.prepare_md_job(
			pdb=wildcards.pdb,
			source=wildcards.source,
			model_id=wildcards.model_id,
			protocol=wildcards.protocol,
			in_gro=input.gro_cg,
			in_top=input.top,
			in_mdp=params.mdp_template,
			out_mdp=output.mdp,
			out_tpr=output.tpr_file,
			out_job=output.job_description,
			log_path=log[0],
		)


rule run_md:
	input:
		mdp = "results/gromacs/{pdb}/{source}/{model_id}/{protocol}/generated.mdp",
		tpr_file = "results/gromacs/{pdb}/{source}/{model_id}/{protocol}/JOB/{pdb}_{source}_{model_id}_{protocol}_md.tpr",
		job_description = "results/gromacs/{pdb}/{source}/{model_id}/{protocol}/JOB/{pdb}_{source}_{model_id}_{protocol}_md_job.job",
	output:
		done = "results/gromacs/{pdb}/{source}/{model_id}/{protocol}/md_results/md_completed.txt",
		xtc_md = protected("results/gromacs/{pdb}/{source}/{model_id}/{protocol}/md_results/{pdb}_{source}_{model_id}_{protocol}_md.xtc"),
		tpr_md = protected("results/gromacs/{pdb}/{source}/{model_id}/{protocol}/md_results/{pdb}_{source}_{model_id}_{protocol}_md.tpr"),
		cpt_md = protected("results/gromacs/{pdb}/{source}/{model_id}/{protocol}/md_results/{pdb}_{source}_{model_id}_{protocol}_md.cpt"),
		edr_md = protected("results/gromacs/{pdb}/{source}/{model_id}/{protocol}/md_results/{pdb}_{source}_{model_id}_{protocol}_md.edr"),
	log:
		"logs/{pdb}/{source}/{model_id}/{protocol}/run_md.log"
	resources:
		mem_mb = 500
	run:
		prefix = f"{wildcards.pdb}_{wildcards.source}_{wildcards.model_id}_{wildcards.protocol}_md"
		legacy_prefix = (
			f"{wildcards.pdb}_{wildcards.source}_{wildcards.model_id}_md"
			if wildcards.protocol == "standard_100ns"
			else None
		)
		protocol_dir = os.path.abspath(
			f"results/gromacs/{wildcards.pdb}/{wildcards.source}/{wildcards.model_id}/{wildcards.protocol}"
		)
		remote_base = os.getenv("HPC_REMOTE_BASE", "")
		remote_dir = os.path.join(remote_base, wildcards.pdb, wildcards.source, wildcards.model_id, wildcards.protocol)

		orchestrator = SlurmJobOrchestrator(
			job_name=f"md_{wildcards.pdb}_{wildcards.source}_{wildcards.model_id}_{wildcards.protocol}",
			remote_host=os.getenv("SSH_TARGET", ""),
			remote_dir=remote_dir,
			local_inputs=[input.tpr_file, input.job_description],
			local_outputs=[output.xtc_md, output.tpr_md, output.cpt_md, output.edr_md, output.done],
			slurm_params={
				"job_type": "md",
				"protocol": wildcards.protocol,
				"prefix": prefix,
				"legacy_prefix": legacy_prefix,
				"job_dir": os.path.dirname(os.path.abspath(input.job_description)),
				"job_script": os.path.basename(input.job_description),
				"fallback_tpr": os.path.abspath(input.tpr_file),
				"done_sentinel": os.path.abspath(output.done),
				"poll_interval_sec": 600 if wildcards.protocol == "standard_100ns" else 900,
			},
			local_dir=protocol_dir,
			log_path=log[0],
		)
		orchestrator.execute_pipeline()


# --- STEP 6: TRAJECTORY CLEANING & PBC WRAPPING CORRECTION ---

rule pbc_correction_and_extract:
	input:
		done = "results/gromacs/{pdb}/{source}/{model_id}/{protocol}/md_results/md_completed.txt",
		xtc = "results/gromacs/{pdb}/{source}/{model_id}/{protocol}/md_results/{pdb}_{source}_{model_id}_{protocol}_md.xtc",
		tpr = "results/gromacs/{pdb}/{source}/{model_id}/{protocol}/md_results/{pdb}_{source}_{model_id}_{protocol}_md.tpr",
	output:
		tar = "results/gromacs/{pdb}/{source}/{model_id}/{protocol}/md_results/frames/FRAMES_compressed.tar.gz"
	log:
		"logs/{pdb}/{source}/{model_id}/{protocol}/trjconv_pbc.log"
	params:
		log_abs = lambda wildcards: os.path.abspath(
			f"logs/{wildcards.pdb}/{wildcards.source}/{wildcards.model_id}/{wildcards.protocol}/trjconv_pbc.log"
		),
		tar_abs = lambda wildcards: os.path.abspath(
			f"results/gromacs/{wildcards.pdb}/{wildcards.source}/{wildcards.model_id}/{wildcards.protocol}/md_results/frames/FRAMES_compressed.tar.gz"
		)
	shell: 
		"""
		LOG_ABS="{params.log_abs}"
		TAR_ABS="{params.tar_abs}"

		mkdir -p $(dirname "$LOG_ABS")
		mkdir -p $(dirname "$TAR_ABS")
		cd $(dirname {input.xtc})
		# 1. Recenter molecular unity boundaries (Output: System)
		echo "System" | gmx trjconv \
			-f $(basename {input.xtc}) \
			-s $(basename {input.tpr}) \
			-o md_whole.xtc \
			-pbc mol -ur compact > "$LOG_ABS" 2>&1

		# 2a. Center protein in box (Center: Protein, Output: System)
		(echo "Protein"; echo "System") | gmx trjconv \
			-f md_whole.xtc \
			-s $(basename {input.tpr}) \
			-o md_centered.xtc \
			-center >> "$LOG_ABS" 2>&1

		# 2b. Fit rotational and translational drift (Fit: Protein, Output: System)
		(echo "Protein"; echo "System") | gmx trjconv \
			-f md_centered.xtc \
			-s $(basename {input.tpr}) \
			-o md_clean.xtc \
			-fit rot+trans >> "$LOG_ABS" 2>&1

		# 3. Dynamic frame extraction (~500 frames target, Output: Protein)
		mkdir -p FRAMES

		RAW_TIME=$(gmx check -f md_clean.xtc 2>&1 | grep -i "Step" | tail -n 1 | awk 'NF{{print int($NF)}}')
		if [ -z "$RAW_TIME" ] || [ "$RAW_TIME" -le 0 ]; then
			TOTAL_PS=1000000
		else
			TOTAL_PS=$RAW_TIME
		fi
		
		TARGET_FRAMES=500
		DT_PS=$(( TOTAL_PS / TARGET_FRAMES ))
		if [ "$DT_PS" -lt 10 ]; then DT_PS=10; fi

		echo "Protein" | gmx trjconv \
			-f md_clean.xtc \
			-s $(basename {input.tpr}) \
			-o FRAMES/frame.pdb \
			-dt "$DT_PS" \
			-sep >> "$LOG_ABS" 2>&1

		# 4. Compress coordinate frames safely
		if [ -d "FRAMES" ] && [ "$(ls -A FRAMES)" ]; then
			tar -czf "$TAR_ABS" FRAMES >> "$LOG_ABS" 2>&1
		else
			echo "ERROR: trjconv failed to produce frames in FRAMES/" >> "$LOG_ABS"
			exit 1
		fi

		# 5. Clean up temporary files
		rm -f md_whole.xtc md_centered.xtc md_clean.xtc
		rm -rf FRAMES
		"""
