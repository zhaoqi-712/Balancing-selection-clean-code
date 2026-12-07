#!/usr/bin/env bash
# Phase 2 test run: the legacy (thesis) pipeline on 10 A. fumigatus assemblies against the
# Af293 RefSeq reference. Run it inside a SLURM job (run_test_10.slurm), not on a login node.
#
# Every setting can be overridden from the environment, e.g.
#   BASE_PATH=/scratch/.../test RUN_LABEL=no_fixes CODE_DIR=/path/to/other/checkout bash run_test_10.sh
set -euo pipefail

REPO_DIR="${REPO_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
CODE_DIR="${CODE_DIR:-${REPO_DIR}/legacy/input_merged_region}"   # code that is run
BASE_PATH="${BASE_PATH:-/scratch/martinlab/zhaoqi/balancing_selection/test}"
SPECIES="${SPECIES:-aspergillus_fumigatus}"
REFERENCE="${REFERENCE:-GCF_000002655.1}"                        # Af293 RefSeq (verified in phase 2)
AUGUSTUS_SPECIES="${AUGUSTUS_SPECIES:-aspergillus_fumigatus}"
ACCESSIONS="${ACCESSIONS:-${REPO_DIR}/data/accessions/aspergillus_fumigatus_test10.txt}"
SEED="${SEED:-42}"
RUN_LABEL="${RUN_LABEL:-baseline}"

source "${REPO_DIR}/scripts/pegasus/common.sh"

stamp() { perl -MPOSIX -ne 'BEGIN { $| = 1 } print strftime("[%Y-%m-%d %H:%M:%S] ", localtime), $_'; }

RUN_DIR="${BASE_PATH}/runs/${RUN_LABEL}_$(date +%Y%m%d_%H%M%S)"
mkdir -p "${RUN_DIR}" "${BASE_PATH}/genome_accessions"
exec > >(tee -a "${RUN_DIR}/launcher.log") 2>&1

echo "Run directory: ${RUN_DIR}"
echo "Host: $(hostname)  SLURM job: ${SLURM_JOB_ID:-none}  CPUs: ${SLURM_CPUS_PER_TASK:-?}  Mem: ${SLURM_MEM_PER_NODE:-?} MB"

# --- environment -------------------------------------------------------------------------------
activate_pipeline_env
export PYTHONHASHSEED=0     # set() iteration order feeds the seeded sampling (see legacy/README.md)
export PYTHONUNBUFFERED=1

missing=0
for t in python datasets minimap2 samtools bedtools augustus clinker interproscan.sh java perl; do
    if ! command -v "$t" >/dev/null 2>&1; then echo "MISSING TOOL: $t"; missing=1; fi
done
[ "$missing" -eq 0 ] || { echo "Aborting: tools missing"; exit 2; }
ls "${AUGUSTUS_CONFIG_PATH}/species/${AUGUSTUS_SPECIES}" >/dev/null \
    || { echo "AUGUSTUS species ${AUGUSTUS_SPECIES} not found in ${AUGUSTUS_CONFIG_PATH}"; exit 2; }

# --- inputs ------------------------------------------------------------------------------------
target_list="${BASE_PATH}/genome_accessions/${SPECIES}.txt"
if [ -f "${target_list}" ] && ! cmp -s "${ACCESSIONS}" "${target_list}"; then
    echo "ERROR: ${target_list} exists and differs from ${ACCESSIONS}; refusing to overwrite"; exit 2
fi
cp "${ACCESSIONS}" "${target_list}"
n_genomes=$(grep -c . "${target_list}")
echo "Assemblies (N=${n_genomes}):"; cat "${target_list}"

# --- provenance ----------------------------------------------------------------------------------
{
    echo "run_label: ${RUN_LABEL}"
    echo "date: $(date -Is)"
    echo "host: $(hostname)"
    echo "cpu_model: $(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2 | sed 's/^ *//')"
    echo "cpu_flags: $(grep -m1 -o -w -E 'avx2|avx512f' /proc/cpuinfo | sort -u | tr '\n' ' ')"
    echo "slurm_job_id: ${SLURM_JOB_ID:-none}"
    echo "repo_commit: $(git -C "${REPO_DIR}" rev-parse HEAD 2>/dev/null || echo unknown)"
    echo "code_dir: ${CODE_DIR}"
    echo "code_commit: $(git -C "${CODE_DIR}" rev-parse HEAD 2>/dev/null || echo unknown)"
    echo "code_dirty: $(git -C "${CODE_DIR}" status --porcelain 2>/dev/null | wc -l) changed files"
    echo "base_path: ${BASE_PATH}"
    echo "species: ${SPECIES}"
    echo "reference: ${REFERENCE}"
    echo "augustus_species: ${AUGUSTUS_SPECIES}"
    echo "n_genomes: ${n_genomes}"
    echo "seed: ${SEED}"
    echo "PYTHONHASHSEED: ${PYTHONHASHSEED}"
    echo "versions:"
    echo "  python: $(python --version 2>&1)"
    echo "  datasets: $(datasets --version 2>&1)"
    echo "  minimap2: $(minimap2 --version 2>&1)"
    echo "  samtools: $(samtools --version 2>&1 | head -1)"
    echo "  bedtools: $(bedtools --version 2>&1)"
    echo "  augustus: $(augustus --version 2>&1 | head -1)"
    echo "  clinker: $(clinker --version 2>&1 | tail -1)"
    echo "  interproscan: $(interproscan.sh --version 2>&1 | grep -m1 -i version)"
    echo "  java: $(java -version 2>&1 | head -1)"
    python -c "import pysam, Bio, pandas, openpyxl; print(f'  pysam: {pysam.__version__}\n  biopython: {Bio.__version__}\n  pandas: {pandas.__version__}\n  openpyxl: {openpyxl.__version__}')"
} > "${RUN_DIR}/run_info.yml"
cat "${RUN_DIR}/run_info.yml"
micromamba env export > "${RUN_DIR}/environment.export.yml" 2>/dev/null || true
cp "${target_list}" "${RUN_DIR}/accessions.txt"

# --- run -----------------------------------------------------------------------------------------
cmd=(python -u "${CODE_DIR}/run_analysis.py"
     --reference_genome "${REFERENCE}"
     --species "${SPECIES}"
     --augustus_species "${AUGUSTUS_SPECIES}"
     --base_path "${BASE_PATH}"
     --seed "${SEED}")
echo "Command: ${cmd[*]}"
start=$(date +%s)
set +e
if [ -x /usr/bin/time ]; then
    /usr/bin/time -v -o "${RUN_DIR}/time_v.txt" "${cmd[@]}" 2>&1 | stamp | tee "${RUN_DIR}/pipeline.log"
else
    "${cmd[@]}" 2>&1 | stamp | tee "${RUN_DIR}/pipeline.log"
fi
status=${PIPESTATUS[0]}
set -e
end=$(date +%s)
echo "exit_status: ${status}" >> "${RUN_DIR}/run_info.yml"
echo "wall_seconds: $((end - start))" >> "${RUN_DIR}/run_info.yml"
echo "Pipeline exit status ${status} after $((end - start)) s"

# File timestamps of intermediate outputs give the time at which each step finished.
find "${BASE_PATH}/${SPECIES}" -maxdepth 2 -printf "%TY-%Tm-%Td %TH:%TM:%TS\t%s\t%p\n" 2>/dev/null \
    | sort > "${RUN_DIR}/output_timestamps.tsv" || true
du -sh "${BASE_PATH}/${SPECIES}" 2>/dev/null | tee "${RUN_DIR}/disk_usage.txt" || true
exit "${status}"
