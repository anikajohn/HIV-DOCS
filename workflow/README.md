# Running the pipeline

### 0. Local path configuration

`input_dir`/`result_dir`/`reference_sequence` in the config files (see below) are stored as paths relative to `PROJECT_ROOT` - the machine-specific root directory of your project, which is never committed. Set it up once:

```bash
cp .env.example .env   # workflow/.env is gitignored
# edit .env: set PROJECT_ROOT (and MAIL_USER, used by run_pipeline.sh)
```

`run_pipeline.sh` sources `.env` automatically. For a manual/dry-run `snakemake` invocation, load it into your shell first:

```bash
set -a; source .env; set +a
```

### 1. Kraken2 database

The `kraken2_db` config key must point to a local copy of the pre-built Kraken2 "Standard" database — it is **not** included in this repo (it's ~100GB uncompressed) and must be downloaded once before running the pipeline:

```bash
mkdir -p standard_db && cd standard_db
sbatch ../download_kraken2_db.sbatch
```

This fetches and extracts `k2_standard_20250714.tar.gz` from `genome-idx.s3.amazonaws.com`. Point `kraken2_db` in your config file at the resulting directory.

### 2. Sample file

A TSV with three columns: `sample`, `subtype`, `lib`. `lib` determines which adapter file is used for trimming (see top-level `README.md`) and must be one of `InHouse`, `Agilent`, `Twist`, `AmpliSeq`.

Sample sheets live under:
- `samples_files/<Protocol_V1|V2>/samples_<Subtype>.tsv` for the standard kraken2 classification pipeline
- `samples_files/low_level_protocol/<Protocol_V2>/samples_<Subtype>.tsv` for the low viral load (LLV) variant

### 3. Config file

A YAML file (see the top-level `README.md` for the full list of required keys), stored under:
- `config_files/kraken2/V1/` or `config_files/kraken2/V2/` for the standard pipeline
- `config_files/low_level/V2/` for the LLV variant

Naming convention: `config_<job_name>.yaml`, where `<job_name>` is what you pass to `run_pipeline.sh` (see below).

### 4. Running the pipeline

The conda environment (`envs/pipeline.yml`) is created and activated automatically per rule via Snakemake's `--use-conda` flag — no manual `conda activate` needed for the commands below.

**Locally / dry run**, from the `workflow/` directory:

```bash
snakemake --dryrun --rerun-triggers mtime --rerun-incomplete \
  --configfile config_files/kraken2/V1/config_pre_optimized_A.yaml
```

Drop `--dryrun` and add `--use-conda --cores <N>` to actually execute.

**On the cluster (SLURM/Euler)**, use the `run_pipeline.sh` wrapper:

```bash
bash run_pipeline.sh <job_name> <protocol_dir> [extra snakemake args]

# e.g.
bash run_pipeline.sh pre_optimized_A kraken2/V1
```

`<job_name>` + `<protocol_dir>` are combined into `config_files/<protocol_dir>/config_<job_name>.yaml`. This submits a single `sbatch` job that wraps `snakemake --profile profile_simple/ --use-conda --cores 200 ...`, which then dispatches each rule as its own SLURM job via `profile_simple/config.yaml` (executor: `slurm`, default `mem_mb_per_cpu: 20000`, up to 200 concurrent jobs, 3 retries). Logs go to `snake.out_<job_name>_<protocol_dir>` / `snake.err_<job_name>_<protocol_dir>` in `workflow/`.

Per-rule `resources: runtime=...` values in `rules/standard.smk` are tuned individually; if a rule times out on larger samples, bump its `runtime` there rather than the SLURM job's overall `--time`.

### Legacy / unused code

`rules/blast_zoom.smk`, `rules/standard_diamond.smk`, and `rules/original/` implement an older diamond/BLAST-based classification approach that's no longer part of the active pipeline (only `rules/standard.smk` is included by the `Snakefile`). They're kept on disk for reference but are gitignored, not part of this repo's history going forward.
