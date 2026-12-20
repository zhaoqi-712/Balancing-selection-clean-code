#!/bin/bash
# Run the reads mode of balsel (input_type: reads, test branch) on Pegasus. Submit from the repository root:
#   sbatch -o <log dir>/%x_%j.out scripts/pegasus/run_balsel_reads.slurm config/<species>_reads.yml [balsel run options]
# Needs the environments balsel-legacy, balsel-augustus and balsel-reads (envs/reads.yml; override with READS_ENV).
# Resources: A. fumigatus (30 Mb), 50 samples at 30-50x: a few hours on 8 CPUs, under 16 GB. D. melanogaster
# (140 Mb): the per-base table of the depth step is read into memory, plan 64 GB.
#SBATCH --job-name=balsel_reads
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=24:00:00
set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"
config="${1:?usage: run_balsel_reads.slurm CONFIG [balsel run options]}"
shift
source scripts/pegasus/common.sh
activate_pipeline_env
: "${READS_ENV:=balsel-reads}"
reads_prefix="${MAMBA_ROOT_PREFIX}/envs/${READS_ENV}"
if [ ! -d "${reads_prefix}/bin" ]; then
    echo "ERROR: environment ${READS_ENV} not found; create it with: micromamba create -f envs/reads.yml" >&2
    exit 2
fi
export PATH="${PATH}:${reads_prefix}/bin"
for tool in fastp bwa-mem2 samtools mosdepth bedtools augustus; do
    command -v "${tool}" >/dev/null 2>&1 || { echo "ERROR: ${tool} not on PATH" >&2; exit 2; }
done
export PYTHONPATH="${SLURM_SUBMIT_DIR}/src${PYTHONPATH:+:${PYTHONPATH}}"
export PYTHONHASHSEED=0
echo "Job ${SLURM_JOB_ID} on $(hostname), started $(date -Is)"
echo "git commit: $(git rev-parse HEAD) ($(git status --porcelain | wc -l) changed files)"
log_dir=$(python -c "import sys; from balsel.config import load_config; from balsel.paths import Paths; print(Paths.from_config(load_config(sys.argv[1])).log_dir)" "${config}")
mkdir -p "${log_dir}"
rc=0
/usr/bin/time -v -o "${log_dir}/time_v_${SLURM_JOB_ID}.txt" python -m balsel run -c "${config}" "$@" || rc=$?
echo "Finished $(date -Is) with status ${rc}"
sacct -j "${SLURM_JOB_ID}" --format=JobID,Elapsed,TotalCPU,MaxRSS,ReqMem,AllocCPUS,State 2>/dev/null || true
exit ${rc}
