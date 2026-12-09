#!/usr/bin/env bash
# Create the two micromamba environments and export their solved versions.
# Usage: bash scripts/pegasus/setup_env.sh   (from the repository root)
# Solving and downloading packages is network/IO work; if the login node policy forbids it,
# run it inside a short SLURM job instead.
set -euo pipefail
REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "${REPO_DIR}/scripts/pegasus/common.sh"
# Solve for x86-64-v3 (AVX2) even on an AVX-512 login node. Without this, micromamba 2.10 detects
# __archspec=x86_64_v4, and the "_x86_64-microarch-level<=3" pin in envs/augustus.yml cannot be solved
# (it fails with 'Error parsing version "1.*^"'). See docs/phase2_test_run/bug_log.md (P2-04).
export CONDA_OVERRIDE_ARCHSPEC="${CONDA_OVERRIDE_ARCHSPEC:-x86_64_v3}"
MAMBA_EXE="$(find_micromamba)"
echo "micromamba: ${MAMBA_EXE} ($("${MAMBA_EXE}" --version)); root prefix: ${MAMBA_ROOT_PREFIX}"

for spec in legacy augustus; do
    name=$(awk '/^name:/{print $2}' "${REPO_DIR}/envs/${spec}.yml")
    if [ -d "${MAMBA_ROOT_PREFIX}/envs/${name}" ]; then
        echo "Environment ${name} exists; updating from envs/${spec}.yml"
        "${MAMBA_EXE}" install -y -n "${name}" -f "${REPO_DIR}/envs/${spec}.yml"
    else
        "${MAMBA_EXE}" create -y -f "${REPO_DIR}/envs/${spec}.yml"
    fi
    "${MAMBA_EXE}" env export -n "${name}" > "${REPO_DIR}/envs/${spec}.lock.yml"
    echo "Wrote envs/${spec}.lock.yml"
done

activate_pipeline_env
echo "== tool check"
for t in python minimap2 samtools bedtools augustus clinker datasets java; do
    printf "%-10s %s\n" "$t" "$(command -v "$t" || echo MISSING)"
done
python -c "import pysam, Bio, pandas, openpyxl; print('pysam', pysam.__version__, 'biopython', Bio.__version__, 'pandas', pandas.__version__)"
echo "AUGUSTUS_CONFIG_PATH=${AUGUSTUS_CONFIG_PATH:-unset}"
ls "${AUGUSTUS_CONFIG_PATH:-/nonexistent}/species" 2>/dev/null | grep -x aspergillus_fumigatus || echo "WARNING: AUGUSTUS species aspergillus_fumigatus not found"
