#!/bin/bash
# Marker validation on a SLURM compute node (cores reserved for this job).
# Submit from the repository root with the contam-bench environment active
# (SLURM passes the environment on to the job):
#   conda activate contam-bench
#   sbatch workflow/slurm/validate.sbatch
#SBATCH --job-name=contam-validate
#SBATCH --account=caeg
#SBATCH --partition=compregular
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --time=24:00:00
#SBATCH --output=slurm-%x-%j.out

set -euo pipefail
command -v contam-filter > /dev/null || { echo "contam-filter not found: activate the contam-bench env before sbatch"; exit 1; }
cd "$SLURM_SUBMIT_DIR"

snakemake -s workflow/validate.smk --configfile config/validate.yaml \
    -c "$SLURM_CPUS_PER_TASK" \
    --set-resources download_genome:ncbi=1 --resources ncbi=2 \
    --retries 3 --keep-going --rerun-incomplete
