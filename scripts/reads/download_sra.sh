#!/usr/bin/env bash
# Download Illumina runs from SRA and write a sample table for the reads mode (input_type: reads).
#
#   bash scripts/reads/download_sra.sh RUNS.tsv OUT_DIR [THREADS]
#
# RUNS.tsv: tab-separated, header "sample  run", one SRA run (SRR/ERR/DRR) per line; a sample may have several
# runs (lines with the same sample), they are concatenated. Writes OUT_DIR/<sample>_R1.fastq.gz,
# OUT_DIR/<sample>_R2.fastq.gz (paired runs) or OUT_DIR/<sample>.fastq.gz (single-end), and OUT_DIR/samples.tsv.
# Needs fasterq-dump (sra-tools) and gzip (or pigz) on PATH and internet access (run on a node that has it).
set -euo pipefail
runs="${1:?usage: download_sra.sh RUNS.tsv OUT_DIR [THREADS]}"
out="${2:?usage: download_sra.sh RUNS.tsv OUT_DIR [THREADS]}"
threads="${3:-4}"
mkdir -p "${out}/tmp"
zip=gzip; command -v pigz >/dev/null 2>&1 && zip="pigz -p ${threads}"
tail -n +2 "${runs}" | while IFS=$'\t' read -r sample run; do
    [ -z "${sample}" ] && continue
    if [ -e "${out}/done/${run}" ]; then echo "${run}: done before"; continue; fi
    echo "${sample}: ${run}"
    fasterq-dump --split-3 --threads "${threads}" --temp "${out}/tmp" --outdir "${out}/tmp" "${run}"
    if [ -f "${out}/tmp/${run}_1.fastq" ]; then
        ${zip} -c "${out}/tmp/${run}_1.fastq" >> "${out}/${sample}_R1.fastq.gz"
        ${zip} -c "${out}/tmp/${run}_2.fastq" >> "${out}/${sample}_R2.fastq.gz"
    else
        ${zip} -c "${out}/tmp/${run}.fastq" >> "${out}/${sample}.fastq.gz"
    fi
    rm -f "${out}/tmp/${run}"*.fastq
    mkdir -p "${out}/done"; touch "${out}/done/${run}"
done
{
    printf "sample\tr1\tr2\n"
    tail -n +2 "${runs}" | cut -f1 | awk 'NF && !seen[$1]++' | while read -r sample; do
        if [ -f "${out}/${sample}_R1.fastq.gz" ]; then
            printf "%s\t%s\t%s\n" "${sample}" "${sample}_R1.fastq.gz" "${sample}_R2.fastq.gz"
        else
            printf "%s\t%s\t\n" "${sample}" "${sample}.fastq.gz"
        fi
    done
} > "${out}/samples.tsv"
echo "Sample table: ${out}/samples.tsv"
