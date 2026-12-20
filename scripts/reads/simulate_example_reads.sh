#!/usr/bin/env bash
# Simulate Illumina reads (2 x 150 bp, 30x) from the example assemblies, for a quick test of the reads mode.
#
#   python example/build/make_example.py           # once: builds example/assemblies and example/reference
#   bash scripts/reads/simulate_example_reads.sh OUT_DIR [DEPTH]
#
# Writes OUT_DIR/<assembly>_R1.fq.gz / _R2.fq.gz and OUT_DIR/samples.tsv. Needs wgsim (envs/reads.yml).
set -euo pipefail
out="${1:?usage: simulate_example_reads.sh OUT_DIR [DEPTH]}"
depth="${2:-30}"
repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
mkdir -p "${out}"
printf "sample\tr1\tr2\n" > "${out}/samples.tsv"
for f in "${repo}"/example/assemblies/*.fna; do
    n="$(basename "${f}" .fna)"
    len=$(grep -v '>' "${f}" | tr -d '\n' | wc -c)
    pairs=$(( len * depth / 300 ))
    wgsim -S 1 -N "${pairs}" -1 150 -2 150 -e 0.002 -r 0.0005 -R 0 "${f}" "${out}/${n}_R1.fq" "${out}/${n}_R2.fq" > /dev/null 2>&1
    gzip -f "${out}/${n}_R1.fq" "${out}/${n}_R2.fq"
    printf "%s\t%s\t%s\n" "${n}" "${n}_R1.fq.gz" "${n}_R2.fq.gz" >> "${out}/samples.tsv"
done
echo "Sample table: ${out}/samples.tsv"
