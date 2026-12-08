#!/bin/bash
# Speed-up check (phase 4): split vs whole-file AUGUSTUS on a reference that already has whole-file outputs.
#   sbatch -A <account> -p cpu -o <log> scripts/pegasus/verify_augustus_split.slurm REFERENCE.fna SPECIES WORKDIR
#SBATCH --job-name=aug_split_check
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=4:00:00
set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"
source scripts/pegasus/common.sh
activate_pipeline_env
python scripts/verify_augustus_split.py "$@"
