#!/usr/bin/env bash
# Build artificial diploid samples ("F1") from two haploid or inbred samples by joining their reads.
#
#   bash scripts/reads/make_f1.sh PAIRS.tsv SAMPLES.tsv OUT_DIR
#
# PAIRS.tsv: tab-separated, header "f1  parent1  parent2" (sample IDs of SAMPLES.tsv, a table of the reads mode).
# Writes OUT_DIR/<f1>_R1.fastq.gz / _R2.fastq.gz (gzip files can be joined with cat) and OUT_DIR/samples.tsv.
# Both parents should have about the same depth, so each haplotype gets half of the F1's reads.
set -euo pipefail
pairs="${1:?usage: make_f1.sh PAIRS.tsv SAMPLES.tsv OUT_DIR}"
samples="${2:?usage: make_f1.sh PAIRS.tsv SAMPLES.tsv OUT_DIR}"
out="${3:?usage: make_f1.sh PAIRS.tsv SAMPLES.tsv OUT_DIR}"
base="$(cd "$(dirname "${samples}")" && pwd)"
mkdir -p "${out}"
col() {  # read file of a sample: col SAMPLE r1|r2
    awk -F'\t' -v s="$1" -v c="$2" 'NR == 1 {for (i = 1; i <= NF; i++) h[$i] = i; next} $1 == s {print $h[c]}' "${samples}"
}
abs() { case "$1" in /*) echo "$1" ;; *) echo "${base}/$1" ;; esac; }
printf "sample\tr1\tr2\n" > "${out}/samples.tsv"
tail -n +2 "${pairs}" | while IFS=$'\t' read -r f1 p1 p2; do
    [ -z "${f1}" ] && continue
    cat "$(abs "$(col "${p1}" r1)")" "$(abs "$(col "${p2}" r1)")" > "${out}/${f1}_R1.fastq.gz"
    cat "$(abs "$(col "${p1}" r2)")" "$(abs "$(col "${p2}" r2)")" > "${out}/${f1}_R2.fastq.gz"
    printf "%s\t%s\t%s\n" "${f1}" "${f1}_R1.fastq.gz" "${f1}_R2.fastq.gz" >> "${out}/samples.tsv"
    echo "${f1} = ${p1} + ${p2}"
done
