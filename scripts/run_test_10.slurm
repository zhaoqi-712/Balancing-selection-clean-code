#!/bin/bash
# SLURM wrapper for scripts/run_test_10.sh. Submit from the repository root, for example:
#   mkdir -p /scratch/martinlab/zhaoqi/balancing_selection/test/logs
#   sbatch -p <partition> -o /scratch/martinlab/zhaoqi/balancing_selection/test/logs/%x_%j.out \
#          scripts/run_test_10.slurm
# Resource request: see docs/phase2_test_run/README.md (estimate for N=10, ~29 Mb genome).
#SBATCH --job-name=balsel_test10
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=24:00:00
set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"
echo "Job ${SLURM_JOB_ID} on $(hostname), started $(date -Is)"
rc=0
bash scripts/run_test_10.sh || rc=$?
echo "Finished $(date -Is) with status ${rc}"
sacct -j "${SLURM_JOB_ID}" --format=JobID,Elapsed,TotalCPU,MaxRSS,ReqMem,AllocCPUS,State 2>/dev/null || true
exit ${rc}
