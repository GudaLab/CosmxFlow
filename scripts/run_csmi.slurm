#!/usr/bin/env bash
#SBATCH --job-name=CosmxFlow
#SBATCH --partition=bsbc
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=2-00:00:00
#SBATCH --output=CosmxFlow-%j.out
#SBATCH --error=CosmxFlow-%j.err
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?Submit from CosmxFlow}"
export CSMI_DAVIS_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export OMP_NUM_THREADS="$CSMI_DAVIS_THREADS" OPENBLAS_NUM_THREADS="$CSMI_DAVIS_THREADS"
export CSMI_DAVIS_HOST=127.0.0.1
export CSMI_DAVIS_PORT="${CSMI_DAVIS_PORT:-3838}"
node=$(hostname -f)
echo "CosmxFlow on $node, port $CSMI_DAVIS_PORT"
echo "From your computer: ssh -N -L 8787:127.0.0.1:$CSMI_DAVIS_PORT ${USER}@$node"
echo "Then open http://127.0.0.1:8787"
exec Rscript run_app.R
