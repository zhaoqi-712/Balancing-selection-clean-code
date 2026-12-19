"""Re-run only the InterPro stage (step 5) of the legacy pipeline on an existing run.

Reads the clinker comparison data and AUGUSTUS gff3 files of a finished run, and writes the
transformed clinker tables, protein FASTA files, InterProScan results and interpro_annotation.xlsx
into a new directory, so the original outputs stay unchanged.

Usage:
    python rerun_interpro_stage.py --main_path /scratch/.../test/aspergillus_fumigatus \
        --species aspergillus_fumigatus --out_dir /scratch/.../test/aspergillus_fumigatus/interpro_rerun_X
"""

import argparse
import os
import sys

REPO_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(REPO_DIR, "legacy", "input_merged_region"))

from load_clinker_csv import analysis_interpro  # noqa: E402

# Same values as legacy/input_merged_region/run_analysis.py, step 5.
HIGH_THRESHOLD = 0.85
BASIC_THRESHOLD = 0.4
RATIO_THRESHOLD = 0.6


def main():
    """Re-run the legacy InterPro stage on the run given on the command line, into a new folder."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--main_path", required=True, help="<base_path>/<species> of the finished run")
    parser.add_argument("--species", required=True)
    parser.add_argument("--out_dir", required=True, help="new directory for the re-run outputs")
    args = parser.parse_args()

    main_path = args.main_path
    clinker_data_path = f"{main_path}/interpro_analysis/clinker_comparison"
    sequence_interpro = f"{main_path}/extract_sequences/clinker_interpro"
    summary_out_file = f"{main_path}/results/{args.species}_final_candidates.xlsx"
    for p in (clinker_data_path, sequence_interpro, summary_out_file):
        if not os.path.exists(p):
            sys.exit(f"ERROR: missing input {p}")

    transformed_data_path = f"{args.out_dir}/transformed_clinker_data"
    protein_path = f"{args.out_dir}/protein_extraction"
    # InterProScan is skipped when a .tsv already exists, so never reuse an old output directory.
    if os.path.exists(protein_path) or os.path.exists(transformed_data_path):
        sys.exit(f"ERROR: {args.out_dir} already holds re-run outputs; use a new --out_dir")
    annotation_path = f"{protein_path}/interpro_annotation"
    final_output = f"{args.out_dir}/interpro_annotation.xlsx"
    os.makedirs(transformed_data_path, exist_ok=True)

    analysis_interpro(
        clinker_data_path,
        transformed_data_path,
        sequence_interpro,
        protein_path,
        HIGH_THRESHOLD,
        BASIC_THRESHOLD,
        RATIO_THRESHOLD,
        annotation_path,
        summary_out_file,
        final_output,
    )


if __name__ == "__main__":
    main()
