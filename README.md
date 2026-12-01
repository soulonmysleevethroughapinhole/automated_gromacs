# Automated GROMACS & MOPAC Conformational Stability Pipeline

A Snakemake-based workflow for evaluating protein structures and AI-predicted conformational ensembles through **molecular dynamics (GROMACS)**, **semi-empirical quantum chemistry (MOPAC PM7/MOZYME)**, and **structural trajectory analysis (PyMOL & GROMACS tools)**.

Cheap local preparation steps (structure cleaning, topology/box setup, single-structure minimization, and optional local ColabFold / local MOPAC runs) execute on your workstation, while heavy MD production runs and frame-level Slurm array jobs are orchestrated automatically on an HPC cluster over SSH via [`lib/hpc_orchestrator.py`](lib/hpc_orchestrator.py).

---

## Project Overview

```text
Empirical PDB (RCSB) ──► Clean single chain + repair loops (PyRosetta) + retain structural metals
                                  │
       ┌──────────────────────────┴──────────────────────────┐
       ▼                                                     ▼
Empirical Reference                               Prediction Sources (Opt-in)
(standard_100ns default)                          (LocalColabFold or manual .zip)
       │                                                     │
       │                                          Extract variable models (rank_001..N)
       │                                          Screen Cα RMSD vs. empirical (PyMOL)
       └──────────────────────────┬──────────────────────────┘
                                  ▼
           Local System Prep (pdb2gmx → solvate → genion → Steepest Descent → CG EM)
                                  │
                                  ▼
      Stage MD Job (static .mdp template from config/gromacs_settings/ → gmx grompp → .job)
                                  │
                                  ▼
             Run MD on HPC (SlurmJobOrchestrator: stage → sbatch → monitor → rsync)
                                  │
                                  ▼
          PBC Correction & Frame Extraction (up to 500 frames → FRAMES_compressed.tar.gz)
                                  │
          ┌───────────────────────┴───────────────────────┐
          ▼                                               ▼
Trajectory Frame EM (HPC Slurm Array)           GROMACS Trajectory Analysis
  └─► EM_FRAMES_compressed.tar.gz               (RMSD, RMSF, Rg, SASA, DSSP, MM Energies)
        │
        ├─► Trajectory Frame MOPAC HoF (HPC Slurm Array or opt-in local_mopac pool)
        ├─► Single Canonical Structure MOPAC HoF (local baseline)
        └─► Relative/Delta ΔHf + PyMOL RMSD + Movies + Summary Plots
```

### Repository Layout
- [`config/`](config): Central [`config/config.yaml`](config/config.yaml) and static `.mdp` templates in [`config/gromacs_settings/`](config/gromacs_settings) and [`config/gmx_em/`](config/gmx_em).
- [`workflow/`](workflow): [`Snakefile`](workflow/Snakefile), modular Snakemake rules ([`workflow/rules/`](workflow/rules)), and pure-Python config/prediction helpers ([`workflow/lib/config_resolver.py`](workflow/lib/config_resolver.py), [`workflow/lib/local_colabfold.py`](workflow/lib/local_colabfold.py)).
- [`lib/`](lib): [`lib/hpc_orchestrator.py`](lib/hpc_orchestrator.py) (`SlurmJobOrchestrator`), the unified HPC Slurm orchestration backbone for MD simulations, frame EM array jobs, and frame MOPAC array jobs.
- [`scripts/`](scripts): Structure preparation, PyMOL, and analysis scripts ([`scripts/smk/`](scripts/smk)) plus terminal progress monitors ([`scripts/TUI/`](scripts/TUI)).
- [`tests/`](tests): `pytest` unit test suite covering HPC orchestration, config resolution, local ColabFold roundtrips, variable model extraction, and structural metal preservation.

---

## Prerequisites & Environment Setup

### 1. Required Software
- **Local workstation**:
  - Conda / Mamba with `snakemake`, `biopython`, `pyrosetta`, `pymol`, `pandas`, `numpy`, `pyyaml`, `python-dotenv`
  - **GROMACS** (`gmx`) in `PATH`
  - **MOPAC** (`mopac`) in `PATH` (used for single-structure baselines and opt-in `local_mopac: true` runs)
  - **LocalColabFold** (`colabfold_batch`) in an isolated environment if using `mode: local` prediction generation
- **HPC cluster (Slurm)**:
  - Passwordless SSH access (SSH key + optional ControlMaster session kept open during Snakemake execution)
  - MPI-enabled GROMACS (`gmx_mpi`) and MOPAC (`mopac`) installed on the cluster

### 2. Configure `.env`
Create a `.env` file in the repository root with your cluster and local tool paths:

```dotenv
# SSH / Slurm HPC configuration
SSH_TARGET=username@cluster.example.edu
HPC_USER=username
HPC_ACCOUNT=your_slurm_account
HPC_PARTITION=cpu
HPC_REMOTE_BASE=/scratch/username/automated_gromacs
HPC_GMX_HOME=/path/to/gromacs-2025.4
HPC_MOPAC_HOME=/path/to/mopac
HPC_TIME=24:00:00
SUBMIT_HPC=1

# Optional: path to LocalColabFold binary (if not on default PATH)
COLABFOLD_BIN=/path/to/localcolabfold/colabfold-conda/bin/colabfold_batch
```

### 3. Configure Targets in [`config/config.yaml`](config/config.yaml)
Lab members only need to edit the top `targets:` section of [`config/config.yaml`](config/config.yaml):
- Adding a PDB with `{}` runs **only** the empirical reference (`standard_100ns`).
- Prediction sources (`colabfold_ensemblesampling`, `colabfold_base`, `alphafold`) and extra protocols are strictly **opt-in per PDB**.
- Config entries are validated automatically at Snakemake startup by [`workflow/lib/config_resolver.py`](workflow/lib/config_resolver.py).

```yaml
targets:
  7UU9: {}                                 # Runs empirical standard_100ns ONLY

  1J8I:
    predictions:
      colabfold_ensemblesampling:
        protocols: [standard_100ns]        # or [standard_50ns]
        models: screened                   # 'screened' | 'all' | [model_1, model_3]
        rmsd_min_threshold: 1.5            # optional per-source override (Angstroms)
        local_mopac: true                  # opt-in local parallel MOPAC (default: false -> HPC array)
```

---

## Protocol 1: Staging and Running Molecular Dynamics (MD) Simulations

All MD protocols (e.g., `standard_50ns`, `standard_100ns`, `extended_1us`) branch independently from a **common energy-minimized structure** (`after_cg.gro` + `topol.top`) and use explicit, static `.mdp` templates stored in [`config/gromacs_settings/`](config/gromacs_settings).

### Step 1 — Empirical Structure Acquisition & Cleaning ([`workflow/rules/prep.smk`](workflow/rules/prep.smk))
1. **`get_empirical_structure` & `fetch_pdb_fasta`**: Downloads `{pdb}.cif` and the canonical FASTA sequence from RCSB.
2. **`extract_cif_data` & `reconstruct_sequence`**: Extracts missing/modified residue metadata and builds a single-chain canonical residue table (`{pdb}_canonical_residues.json`).
3. **`clean_pdb_structure`**: Runs [`scripts/smk/structure_prep/clean_structure.py`](scripts/smk/structure_prep/clean_structure.py) to:
   - Isolate a single biological protein chain (model 0).
   - Mutate modified residues back to canonical amino acids (`HETATM` → `ATOM`) and repair missing loops/termini via PyRosetta.
   - Strip crystallographic waters (`HOH`, `WAT`) and buffer/crystallization ions (`SO4`, `PO4`, `CL`, `NA`, `GOL`, `EDO`, `ACT`, etc.) while **retaining structural/catalytic metal ions** (`ZN`, `MG`, `FE`, `CA`, `MN`, `CU`, etc.) coordinated to the isolated chain.
4. **`validate_str_seq_match`**: Confirms that the cleaned structure's `ATOM` Cα sequence matches the canonical RCSB FASTA sequence before proceeding.

### Step 2 — Candidate Ensemble Generation & RMSD Screening ([`workflow/rules/prep.smk`](workflow/rules/prep.smk))
*(Executed only for prediction sources enabled under `targets.<PDB>.predictions`)*
1. **`generate_colabfold_msa`**: For `mode: local` ColabFold sources, runs `colabfold_batch --msa-only` once per PDB and caches `results/predictions_raw/{pdb}/{pdb}.a3m`.
2. **`check_pred_archive`**:
   - If a manual archive already exists at `archive_dir/{pdb}/{source}_{pdb}_raw.zip`, copies it directly.
   - Otherwise, if `mode: local`, runs `colabfold_batch` locally on GPU (`resources: gpu=1`) using the cached `.a3m` and the source's `settings:` (`max_msa`, `use_dropout`, `num_seeds`, `num_recycles`, `--stop-at-score 100`) and zips the output into `results/predictions_raw/{pdb}/{source}_raw.zip`.
3. **`extract_organize_models`**: Unpacks any number of candidate models (e.g., 5 AlphaFold models or 15–50 multi-seed ColabFold decoys) into `results/structures/{pdb}/{source}/model_1.pdb .. model_N.pdb` (indexing ColabFold outputs by `rank_001`..`rank_0NN`) and writes `model_metadata.json`.
4. **`checkpoint evaluate_predictions`**: Computes Cα RMSD of every extracted model against `canonical_structure.pdb` via [`scripts/smk/structure_prep/screen_rmsd.py`](scripts/smk/structure_prep/screen_rmsd.py) and writes per-model JSON reports into `evaluations/`.

### Step 3 — Local System Preparation ([`workflow/rules/sims.smk`](workflow/rules/sims.smk))
For each target structure (`empirical/canonical_structure` and selected predicted models):
1. **`prepare_system`**: Runs `gmx pdb2gmx` (`amber99sb-ildn`, `tip3p`, `-ignh`), `gmx editconf` (`-d 1.0 -bt cubic`), and `gmx solvate` (`spc216.gro`).
2. **`add_ions`**: Runs `gmx grompp` + `gmx genion` (`-pname NA -nname CL -neutral`) to neutralize the solvated system.
3. **`minimize_steepest` → `minimize_conjugate`**: Runs local steepest-descent (`emw_steep.mdp`) followed by conjugate-gradient (`emw_cg.mdp`) energy minimization, producing the common starting structure `after_cg.gro` and `topol.top`.

### Step 4 — Staging the MD Job (`prepare_md_job` in [`workflow/rules/sims.smk`](workflow/rules/sims.smk))
Calls `SlurmJobOrchestrator.prepare_md_job(...)` locally:
1. Resolves the static `.mdp` template for `{protocol}` from `config/gromacs_settings/` and copies it to `results/gromacs/{pdb}/{source}/{model_id}/{protocol}/generated.mdp`.
2. Compiles `JOB/{pdb}_{source}_{model_id}_{protocol}_md.tpr` locally using `gmx grompp` against `after_cg.gro` and `topol.top`.
3. Generates the Komondor/Slurm MPI batch script `JOB/{pdb}_{source}_{model_id}_{protocol}_md_job.job` (configured to auto-resume from `{prefix}.cpt` if restarted after walltime).

### Step 5 — Executing & Finalizing MD on HPC (`run_md` in [`workflow/rules/sims.smk`](workflow/rules/sims.smk))
Instantiates `SlurmJobOrchestrator(..., slurm_params={"job_type": "md", ...})` and runs its 5-stage pipeline:
1. **Local Short-Circuit**: If all finalized outputs (`.xtc`, `.tpr`, `.cpt`, `.edr`, `md_completed.txt`) already exist locally and are non-empty, exits immediately with zero HPC traffic.
2. **Atomic Staging (`stage_inputs_atomic`)**: Skips staging if the remote completion file (`{prefix}.gro`) or an active Slurm job already exists; otherwise tars `JOB/` into `JOB.tar.gz`, transfers it via `rsync` to `JOB.tar.gz.tmp`, atomically renames it, and unpacks it in `{HPC_REMOTE_BASE}/{pdb}/{source}/{model_id}/{protocol}/`.
3. **Idempotent Submission (`submit_or_attach_job`)**: Attaches to an existing `squeue` job if running/queued, or submits via `sbatch` (filtering Lmod noise and retrying on `AssocGrpSubmitJobsLimit`).
4. **Queue Monitoring (`monitor_slurm_queue`)**: Polls `squeue` and automatically resubmits from `.cpt` if Slurm walltime expires before `{prefix}.gro` is produced.
5. **Atomic Retrieval & Integrity Verification (`retrieve_outputs_atomic` + `verify_output_integrity`)**: Syncs results to `md_results_HPC/`, compares local `.xtc` byte size against remote `stat -c %s`, moves verified artifacts into `md_results/` (marked `protected(...)` in Snakemake), and writes `md_results/md_completed.txt`.

### Step 6 — Trajectory Cleaning & Frame Extraction (`pbc_correction_and_extract`)
1. Applies `gmx trjconv` (`-pbc mol -ur compact` → `-center` → `-fit rot+trans`) to remove periodic boundary artifacts and drift.
2. Dynamically computes stride `DT_PS` to extract up to **500 protein frames** (`FRAMES/frame*.pdb`) and compresses them into `md_results/frames/FRAMES_compressed.tar.gz`.

---

## Protocol 2: Staging and Running MOPAC Heat of Formation Calculations

Heat of Formation ($\Delta H_f$, `PM7 1SCF EPS=78.3 MOZYME GEO-OK`) is computed along two tracks—**trajectory frames** (after frame-level relaxation) and a **single canonical baseline**—which are combined into relative/delta energies (`canonical_relative_dH_f` and `traj_relative_dH_f`).

### Step 1 — Prerequisite: Frame-Level Energy Minimization ([`workflow/rules/gmx_energy_minimization.smk`](workflow/rules/gmx_energy_minimization.smk))
Before semi-empirical QM evaluation, raw MD frames are geometry-relaxed in solvent so thermal bond-length noise does not distort PM7 energies:
1. **`create_gmx_em_job`**: Calls `SlurmJobOrchestrator.prepare_gmx_em_array_job(...)` to count frames in `FRAMES_compressed.tar.gz` and write a Slurm array script (`--array=0-(N-1)%32`) that runs `pdb2gmx` → solvation → neutralization → steepest descent → conjugate gradient per frame and touches `EM_COMPLETE.txt`.
2. **`run_HPC_gmx_em`**: Instantiates `SlurmJobOrchestrator(..., job_type="gmx_em")` to stage `FRAMES_compressed.tar.gz` + the array script to `{HPC_REMOTE_BASE}/gmx_em/...`, submit/monitor the Slurm array, atomically archive `EM_FRAMES_compressed.tar.gz` on HPC, pull it locally, verify gzip integrity, and write `em_completed.txt`.

### Step 2 — Track A: Trajectory Frame MOPAC Calculations ([`workflow/rules/mopac.smk`](workflow/rules/mopac.smk))
1. **`create_frame_mopac_hof_calc_job`**: Calls `SlurmJobOrchestrator.prepare_mopac_array_job(...)` to inspect `EM_FRAMES_compressed.tar.gz` and generate `results/mopac/{pdb}/{source}/{model_id}/{protocol}/frames/mopac_job_description.txt` (`--array=0-(N-1)%32`, `PM7 1SCF EPS=78.3 MOZYME GEO-OK`).
2. **`run_mopac_hof_calc`** executes in one of two modes controlled by `local_mopac` in [`config/config.yaml`](config/config.yaml):
   - **Default — HPC Slurm Array (`local_mopac: false`)**:
     1. Instantiates `SlurmJobOrchestrator(..., job_type="mopac")`.
     2. Atomically syncs `EM_FRAMES_compressed.tar.gz` and `mopac_job_description.txt` to `{HPC_REMOTE_BASE}/mopac/{pdb}/{source}/{model_id}/{protocol}/` and unpacks `EM_FRAMES/`.
     3. Submits/attaches the Slurm array job and monitors until `MOPAC_COMPLETE.txt` appears.
     4. Atomically compresses `MOPAC_STAGED/` into `mopac_results.tar.gz` on HPC, retrieves it locally via `.tmp` rename, verifies gzip integrity, parses `HEAT OF FORMATION` (kJ/mol) from every `.arc` file, computes `time_ns`, and writes `results/mopac/.../frames/heat_of_formation.csv`.
   - **Opt-In — Local Parallel Pool (`local_mopac: true`)**:
     1. Calls `SlurmJobOrchestrator.run_local_mopac_frames(...)` using `local_mopac_workers` threads (default `8`).
     2. Unpacks `EM_FRAMES_compressed.tar.gz` into a temporary directory, stages each `.pdb` as a `.mop` input (`PM7 1SCF EPS=78.3 MOZYME GEO-OK`), and runs `mopac` concurrently with `OMP_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, and `OPENBLAS_NUM_THREADS=1` (avoiding OpenMP thread contention).
     3. Parses `.arc`/`.out` outputs and writes the identical `frame,time_ns,hof` CSV at `results/mopac/.../frames/heat_of_formation.csv`.

### Step 3 — Track B: Single Canonical Baseline MOPAC Calculation (Local)
Because a single-point `MOZYME` calculation finishes locally in ~1–5 minutes (faster than waiting in a Slurm queue), the canonical reference structure is evaluated locally:
1. **`energy_minimize_structure_single`** ([`workflow/rules/gmx_energy_minimization.smk`](workflow/rules/gmx_energy_minimization.smk), `resources: gpu=1`): Minimizes `results/structures/{pdb}/{source}/{model_id}.pdb` locally to produce `results/gmx_em/{pdb}/{source}/em_{model_id}.pdb`.
2. **`stage_em_pdb_for_mopac`**: Calls `SlurmJobOrchestrator.stage_single_pdb_to_mop(...)` to write `results/mopac/{pdb}/{source}/{model_id}/SINGLE/em_{model_id}.mop`.
3. **`calculate_hof_for_pdb`**: Calls `SlurmJobOrchestrator.run_local_mopac_single(...)` to execute `mopac` locally and write `results/mopac/{pdb}/{source}/{model_id}/SINGLE/heat_of_formation.csv`.

### Step 4 — Relative & Delta Heat of Formation (`hof_relative_and_delta`)
Calls `SlurmJobOrchestrator.compute_relative_and_delta_hof(...)` to combine the baseline CSV (`SINGLE/heat_of_formation.csv`) and the trajectory CSV (`frames/heat_of_formation.csv`), writing:
- `data/simulations/mopac/{pdb}/{source}/{model_id}/{protocol}/frames/heat_of_formation_relative_and_delta.csv`
  - `canonical_relative_dH_f` $= H_f(t) - H_f(\text{canonical EM})$
  - `traj_relative_dH_f` $= H_f(t) - H_f(t=0)$

---

## Running the Workflow

```bash
conda activate snakemake

# 1. Dry-run to validate config.yaml and inspect planned jobs
snakemake -n

# 2. Run workflow (serialize local GPU tasks with --resources gpu=1)
snakemake --cores 8 --resources gpu=1

# 3. If code/rules changed and you want to preserve existing completed outputs
#    without triggering ProtectedOutputException on finalized trajectories:
snakemake --rerun-triggers mtime --cores 8 --resources gpu=1
```

### Running Unit Tests
```bash
pytest -v
```
