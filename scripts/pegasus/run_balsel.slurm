#!/bin/bash
# Run balsel on Pegasus. Submit from the repository root:
#   sbatch -o <log dir>/%x_%j.out scripts/pegasus/run_balsel.slurm config/aspergillus_fumigatus_test10.yml [extra balsel args]
# Memory: up to 4 InterProScan JVMs (-Xmx15G each) at the end; 80 GB is enough (phase 2 peak 27 GB).
#SBATCH --job-name=balsel
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=80G
#SBATCH --time=24:00:00
set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"
config="${1:?usage: run_balsel.slurm CONFIG [balsel run options]}"
shift
source scripts/pegasus/common.sh
activate_pipeline_env
export PYTHONPATH="${SLURM_SUBMIT_DIR}/src${PYTHONPATH:+:${PYTHONPATH}}"
export PYTHONHASHSEED=0
echo "Job ${SLURM_JOB_ID} on $(hostname), started $(date -Is)"
echo "git commit: $(git rev-parse HEAD) ($(git status --porcelain | wc -l) changed files)"
python -c "import yaml, balsel; print('balsel', balsel.__version__)"
log_dir=$(python -c "import sys; from balsel.config import load_config; from balsel.paths import Paths; print(Paths.from_config(load_config(sys.argv[1])).log_dir)" "${config}")
mkdir -p "${log_dir}"
rc=0
/usr/bin/time -v -o "${log_dir}/time_v_${SLURM_JOB_ID}.txt" python -m balsel run -c "${config}" "$@" || rc=$?
echo "Finished $(date -Is) with status ${rc}"
sacct -j "${SLURM_JOB_ID}" --format=JobID,Elapsed,TotalCPU,MaxRSS,ReqMem,AllocCPUS,State 2>/dev/null || true
exit ${rc}
