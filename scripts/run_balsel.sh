#!/usr/bin/env bash
# Run balsel on any Linux machine, directly or as a SLURM job. The same file works both ways.
#
#   Directly (workstation, server, interactive node), from the repository root:
#     bash scripts/run_balsel.sh config/my_species.yml [balsel run options]
#
#   As a SLURM job, also from the repository root (the #SBATCH lines below are defaults;
#   options given to sbatch override them):
#     sbatch -A <account> -p <partition> -o logs/%x_%j.out \
#         scripts/run_balsel.sh config/my_species.yml [balsel run options]
#
# balsel run options: --dry-run, --from-step STEP, --to-step STEP, --force (see `balsel run --help`).
#
# Environment (all optional; set them before calling, or with `sbatch --export=ALL,NAME=value`):
#   BALSEL_ENV            conda/micromamba environment to activate (e.g. balsel-legacy). Unset: use the
#                         tools already on PATH.
#   AUGUSTUS_ENV          separate environment that holds AUGUSTUS (e.g. balsel-augustus); its bin/ is
#                         added to PATH and its config/ becomes AUGUSTUS_CONFIG_PATH if that is unset.
#   AUGUSTUS_CONFIG_PATH  AUGUSTUS config folder, if AUGUSTUS is not taken from AUGUSTUS_ENV.
#   INTERPROSCAN_DIR      folder that contains interproscan.sh, added to PATH.
#   BALSEL_REPO           repository root, if the script cannot find it (rarely needed).
#
# Resources: the defaults below fit 11 to 100 fungal genomes of about 30 Mb (measured peak about 25 GB;
# the limit leaves room for up to 4 InterProScan JVMs of 15 GB each; about 3 h on 8 CPUs).
#SBATCH --job-name=balsel
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=80G
#SBATCH --time=24:00:00
set -euo pipefail

usage() { sed -n '2,21p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'; }
if [ $# -lt 1 ] || [ "$1" = "-h" ] || [ "$1" = "--help" ]; then
    usage
    exit $([ $# -lt 1 ] && echo 2 || echo 0)
fi
config="$1"
shift

# --- where we are ---------------------------------------------------------------------------------
# Under SLURM the script runs from a spool copy, so the repository is the folder sbatch was called from.
if [ -n "${SLURM_JOB_ID:-}" ] && [ -n "${SLURM_SUBMIT_DIR:-}" ]; then
    cd "${SLURM_SUBMIT_DIR}"
    repo="${BALSEL_REPO:-${SLURM_SUBMIT_DIR}}"
else
    repo="${BALSEL_REPO:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
fi
if [ ! -f "${repo}/src/balsel/__init__.py" ]; then
    echo "ERROR: ${repo} is not the balsel repository; run from its root or set BALSEL_REPO" >&2
    exit 2
fi
if [ ! -f "${config}" ]; then
    echo "ERROR: config file not found: ${config} (relative paths start at $(pwd))" >&2
    exit 2
fi

# --- environment ----------------------------------------------------------------------------------
activate_env() {
    local name="$1" exe
    for exe in micromamba mamba conda; do
        if command -v "${exe}" >/dev/null 2>&1; then
            eval "$("${exe}" shell hook -s bash 2>/dev/null || "${exe}" shell.bash hook)"
            "${exe}" activate "${name}" && return 0
        fi
    done
    echo "ERROR: cannot activate environment '${name}': no micromamba, mamba or conda on PATH" >&2
    return 1
}
env_prefix() {   # prefix of a named environment, from conda or micromamba
    local name="$1" exe
    for exe in micromamba mamba conda; do
        if command -v "${exe}" >/dev/null 2>&1; then
            "${exe}" env list 2>/dev/null | awk -v n="${name}" '$1 == n {print $NF; exit}'
            return 0
        fi
    done
}

if [ -n "${BALSEL_ENV:-}" ]; then
    set +u; activate_env "${BALSEL_ENV}"; set -u
fi
if [ -n "${AUGUSTUS_ENV:-}" ]; then
    aug_prefix="$(env_prefix "${AUGUSTUS_ENV}")"
    if [ -z "${aug_prefix}" ] || [ ! -d "${aug_prefix}/bin" ]; then
        echo "ERROR: AUGUSTUS environment '${AUGUSTUS_ENV}' not found" >&2
        exit 2
    fi
    export PATH="${PATH}:${aug_prefix}/bin"
    if [ -z "${AUGUSTUS_CONFIG_PATH:-}" ] && [ -d "${aug_prefix}/config" ]; then
        export AUGUSTUS_CONFIG_PATH="${aug_prefix}/config"
    fi
fi
if [ -n "${INTERPROSCAN_DIR:-}" ]; then
    export PATH="${PATH}:${INTERPROSCAN_DIR}"
fi
export PYTHONPATH="${repo}/src${PYTHONPATH:+:${PYTHONPATH}}"
export PYTHONHASHSEED=0

# --- check the tools before anything runs ---------------------------------------------------------
missing=()
for tool in python minimap2 samtools bedtools augustus clinker datasets; do
    command -v "${tool}" >/dev/null 2>&1 || missing+=("${tool}")
done
if [ ${#missing[@]} -gt 0 ]; then
    echo "ERROR: not found on PATH: ${missing[*]}" >&2
    echo "Activate the environment first, or set BALSEL_ENV / AUGUSTUS_ENV (see the top of this script)." >&2
    exit 2
fi
if ! python -c "import yaml, pysam, Bio, pandas, openpyxl" 2>/dev/null; then
    echo "ERROR: $(command -v python) lacks balsel's Python packages (pyyaml, pysam, biopython, pandas," >&2
    echo "openpyxl); activate the environment made from envs/legacy.yml, or set BALSEL_ENV" >&2
    exit 2
fi
if [ -z "${AUGUSTUS_CONFIG_PATH:-}" ]; then
    echo "WARNING: AUGUSTUS_CONFIG_PATH is not set; AUGUSTUS may not find its species models" >&2
fi
interpro_on=$(python - "${config}" <<'EOF'
import sys
from balsel.config import load_config
print("yes" if load_config(sys.argv[1])["interpro"]["enabled"] else "no")
EOF
)
if [ "${interpro_on}" = "yes" ] && ! command -v interproscan.sh >/dev/null 2>&1; then
    echo "ERROR: interproscan.sh not found on PATH; set INTERPROSCAN_DIR, or set interpro.enabled: false" >&2
    exit 2
fi

# --- run -------------------------------------------------------------------------------------------
job="${SLURM_JOB_ID:-local_$(date +%Y%m%d_%H%M%S)}"
echo "balsel run, job ${job} on $(hostname), started $(date -Is)"
echo "repository: ${repo}"
if git -C "${repo}" rev-parse HEAD >/dev/null 2>&1; then
    echo "git commit: $(git -C "${repo}" rev-parse HEAD) ($(git -C "${repo}" status --porcelain | wc -l) changed files)"
fi
python -c "import balsel; print('balsel', balsel.__version__)"
log_dir=$(python - "${config}" <<'EOF'
import sys
from balsel.config import load_config
from balsel.paths import Paths
print(Paths.from_config(load_config(sys.argv[1])).log_dir)
EOF
)
mkdir -p "${log_dir}"

rc=0
if [ -x /usr/bin/time ] && /usr/bin/time -v true >/dev/null 2>&1; then
    /usr/bin/time -v -o "${log_dir}/time_v_${job}.txt" python -m balsel run -c "${config}" "$@" || rc=$?
else
    python -m balsel run -c "${config}" "$@" || rc=$?
fi
echo "Finished $(date -Is) with status ${rc}"
if [ -n "${SLURM_JOB_ID:-}" ] && command -v sacct >/dev/null 2>&1; then
    sacct -j "${SLURM_JOB_ID}" --format=JobID,Elapsed,TotalCPU,MaxRSS,ReqMem,AllocCPUS,State || true
fi
exit ${rc}
