#!/bin/bash
# Re-run the InterPro stage of the phase 2 baseline with the P2-07..P2-09 fixes.
# Submit from the repository root:
#   sbatch -o /scratch/martinlab/zhaoqi/balancing_selection/test/logs/%x_%j.out \
#          scripts/pegasus/rerun_interpro_stage.slurm
# Memory: up to 4 InterProScan JVMs at -Xmx15G each (the 48G baseline job hit OOM).
#SBATCH --job-name=balsel_interpro_rerun
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=80G
#SBATCH --time=06:00:00
set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"
source scripts/pegasus/common.sh
activate_pipeline_env

: "${BASE_PATH:=/scratch/martinlab/zhaoqi/balancing_selection/test}"
: "${SPECIES:=aspergillus_fumigatus}"
: "${OUT_DIR:=${BASE_PATH}/${SPECIES}/interpro_rerun_$(date +%Y%m%d_%H%M%S)}"
export PYTHONHASHSEED=0
mkdir -p "${OUT_DIR}"
# InterProScan writes its temp dir into the working directory; keep it with the outputs.
cd "${OUT_DIR}"
echo "Job ${SLURM_JOB_ID} on $(hostname), started $(date -Is)"
echo "git commit: $(git -C "${SLURM_SUBMIT_DIR}" rev-parse HEAD)"
rc=0
/usr/bin/time -v -o "${OUT_DIR}/time_v.txt" \
    python "${SLURM_SUBMIT_DIR}/scripts/pegasus/rerun_interpro_stage.py" \
    --main_path "${BASE_PATH}/${SPECIES}" --species "${SPECIES}" --out_dir "${OUT_DIR}" \
    2>&1 | tee "${OUT_DIR}/rerun.log" || rc=$?
echo "Finished $(date -Is) with status ${rc}"
sacct -j "${SLURM_JOB_ID}" --format=JobID,Elapsed,TotalCPU,MaxRSS,ReqMem,AllocCPUS,State 2>/dev/null || true
exit ${rc}
