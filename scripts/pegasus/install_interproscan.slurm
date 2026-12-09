#!/bin/bash
# Download and unpack InterProScan 5.78-109.0 (the final InterProScan 5 release, June 2026).
# The pipeline calls the v5 command line (interproscan.sh ... -appl Pfam), so v6 is not a drop-in.
# Docs: https://interproscan-docs.readthedocs.io/en/v5/HowToDownload.html
# Submit from the repository root:  sbatch scripts/pegasus/install_interproscan.slurm
#SBATCH --job-name=balsel_iprscan_install
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=06:00:00
set -euo pipefail
REPO_DIR="${SLURM_SUBMIT_DIR:-$(pwd)}"
source "${REPO_DIR}/scripts/pegasus/common.sh"
mkdir -p "${TOOLS_DIR}"
cd "${TOOLS_DIR}"
base="https://ftp.ebi.ac.uk/pub/software/unix/iprscan/5/${INTERPROSCAN_VERSION}"
tarball="interproscan-${INTERPROSCAN_VERSION}-64-bit.tar.gz"
date -Is; df -h "${TOOLS_DIR}"
wget -c -q "${base}/${tarball}"
wget -q -O "${tarball}.md5" "${base}/${tarball}.md5"
md5sum -c "${tarball}.md5"
ls -lh "${tarball}"
tar -pxzf "${tarball}"
du -sh "${INTERPROSCAN_DIR}"
rm -f "${tarball}"   # keep only the unpacked copy
# Smoke test with the bundled example, Pfam only
activate_pipeline_env
cd "${INTERPROSCAN_DIR}"
./interproscan.sh -i test_all_appl.fasta -f tsv -appl Pfam -dp -o /tmp/iprscan_smoke_${SLURM_JOB_ID:-0}.tsv
wc -l /tmp/iprscan_smoke_${SLURM_JOB_ID:-0}.tsv
./interproscan.sh --version | head -3
date -Is
