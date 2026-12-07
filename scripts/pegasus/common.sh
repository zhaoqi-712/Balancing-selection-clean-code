# Shared settings for Pegasus (GWU) scripts. Source this file; do not run it.
# Every value can be overridden from the environment before sourcing.

: "${MAMBA_ROOT_PREFIX:=/CCAS/home/g40849218/micromamba}"
: "${MAIN_ENV:=balsel-legacy}"
: "${AUGUSTUS_ENV:=balsel-augustus}"
: "${TOOLS_DIR:=/scratch/martinlab/zhaoqi/tools}"
: "${INTERPROSCAN_VERSION:=5.78-109.0}"
: "${INTERPROSCAN_DIR:=${TOOLS_DIR}/interproscan-${INTERPROSCAN_VERSION}}"
export MAMBA_ROOT_PREFIX

# Find the micromamba executable.
find_micromamba() {
    if [ -n "${MAMBA_EXE:-}" ] && [ -x "${MAMBA_EXE}" ]; then
        echo "${MAMBA_EXE}"; return 0
    fi
    local c
    for c in "$(command -v micromamba 2>/dev/null || true)" \
             "${MAMBA_ROOT_PREFIX}/bin/micromamba" \
             "${HOME}/.local/bin/micromamba" \
             "${HOME}/bin/micromamba" \
             "${MAMBA_ROOT_PREFIX}/micromamba"; do
        if [ -n "$c" ] && [ -x "$c" ]; then echo "$c"; return 0; fi
    done
    echo "ERROR: micromamba not found (set MAMBA_EXE)" >&2
    return 1
}

# Activate the main environment and add AUGUSTUS and InterProScan to PATH.
activate_pipeline_env() {
    MAMBA_EXE="$(find_micromamba)"
    export MAMBA_EXE
    eval "$("${MAMBA_EXE}" shell hook -s bash)"
    micromamba activate "${MAIN_ENV}"

    local aug_prefix="${MAMBA_ROOT_PREFIX}/envs/${AUGUSTUS_ENV}"
    if [ -d "${aug_prefix}/bin" ]; then
        export PATH="${PATH}:${aug_prefix}/bin"
        if [ -z "${AUGUSTUS_CONFIG_PATH:-}" ] && [ -d "${aug_prefix}/config" ]; then
            export AUGUSTUS_CONFIG_PATH="${aug_prefix}/config"
        fi
    fi
    if [ -x "${INTERPROSCAN_DIR}/interproscan.sh" ]; then
        export PATH="${PATH}:${INTERPROSCAN_DIR}"
    fi
}
