#!/usr/bin/env bash
#SBATCH --job-name=CSMI-example
#SBATCH --partition=bsbc
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=00:30:00
#SBATCH --output=CSMI-example-%j.out
#SBATCH --error=CSMI-example-%j.err
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?}"
export CSMI_DAVIS_THREADS=4
Rscript scripts/prepare_cosmx_example.R
