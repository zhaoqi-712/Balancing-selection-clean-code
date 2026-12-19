#!/usr/bin/env python3
"""Rank NCBI genome assemblies of one species and pick N for a test run.

Input: the JSON-lines report of
    datasets summary genome taxon "Aspergillus fumigatus" --as-json-lines > af_report.jsonl

Rules (applied in this order; every rejected assembly keeps its reason in the output table):
  1. Drop the reference strain (all assemblies of --exclude-strain, plus the accessions in
     --exclude-accession) unless --keep-reference-strain is given.
  2. Drop assemblies NCBI flags as atypical, or whose ANI taxonomy check failed.
  3. Drop assemblies whose total length is outside --min-length/--max-length (Mb).
  4. Drop assemblies with CheckM completeness below --min-completeness (when reported).
     NCBI reports CheckM and ANI only for some taxa; for A. fumigatus (datasets 18.42.0, Dec 2026) neither field is
     present, so rules 2 (ANI part) and 4 do nothing there. The script prints a warning when that happens.
  5. Keep one assembly per strain/isolate: GenBank (GCA) before RefSeq (GCF), then the best rank.
  6. Rank by assembly level (Complete Genome > Chromosome > Scaffold > Contig), then contig N50
     (descending), then accession, and take the first --n.

--add-accession appends accessions to the list after the ranked selection (status "added"), e.g. the
GenBank copy of the reference, which the thesis-era lists included so that it counts towards depth.

Outputs: a TSV with every assembly, its metrics, status and reason, and a plain list of the
selected accessions (one per line), which is the pipeline's genome_accessions/{species}.txt.
"""

import argparse
import csv
import json
import sys

LEVEL_RANK = {"Complete Genome": 0, "Chromosome": 1, "Scaffold": 2, "Contig": 3}


def strain_of(rec):
    """Strain (or isolate) name of an assembly, from the organism record or else from the BioSample attributes.

    Args:
        rec: one record of the datasets JSON-lines report.

    Returns:
        The name, or "".
    """
    org = rec.get("organism", {})
    names = org.get("infraspecific_names", {}) or {}
    name = names.get("strain") or names.get("isolate")
    if not name:
        for attr in rec.get("assembly_info", {}).get("biosample", {}).get("attributes", []) or []:
            if attr.get("name") in ("strain", "isolate") and attr.get("value"):
                name = attr["value"]
                break
    return (name or "").strip()


def norm_strain(name):
    """Strain name reduced to lower-case letters and digits, so that "Af 293" and "AF293" are the same strain.

    Args:
        name: the strain name.
    """
    return "".join(ch for ch in name.lower() if ch.isalnum())


def to_int(value, default=0):
    """The value as int, or ``default`` when it is not a number.

    Args:
        value: the value.
        default: returned for a missing or non-numeric value.
    """
    try:
        return int(value)
    except (TypeError, ValueError):
        return default


def to_float(value):
    """The value as float, or None when it is not a number.

    Args:
        value: the value.
    """
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def parse(path):
    """Read the datasets JSON-lines report into one row per assembly with the fields used for the selection.

    Args:
        path: the report file.
    """
    rows = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            rec = json.loads(line)
            info = rec.get("assembly_info", {})
            stats = rec.get("assembly_stats", {})
            checkm = rec.get("checkm_info", {}) or {}
            ani = rec.get("average_nucleotide_identity", {}) or {}
            atypical = (info.get("atypical", {}) or {}).get("is_atypical", False)
            rows.append(
                {
                    "accession": rec.get("accession", ""),
                    "paired_accession": rec.get("paired_accession", ""),
                    "source": "GenBank" if rec.get("accession", "").startswith("GCA_") else "RefSeq",
                    "organism": rec.get("organism", {}).get("organism_name", ""),
                    "strain": strain_of(rec),
                    "assembly_name": info.get("assembly_name", ""),
                    "assembly_level": info.get("assembly_level", ""),
                    "release_date": info.get("release_date", ""),
                    "bioproject": info.get("bioproject_accession", ""),
                    "total_length_mb": round(to_int(stats.get("total_sequence_length")) / 1e6, 2),
                    "contigs": to_int(stats.get("number_of_contigs")),
                    "contig_n50": to_int(stats.get("contig_n50")),
                    "scaffold_n50": to_int(stats.get("scaffold_n50")),
                    "checkm_completeness": to_float(checkm.get("completeness")),
                    "ani_status": ani.get("taxonomy_check_status", ""),
                    "atypical": bool(atypical),
                    "status": "",
                    "reason": "",
                }
            )
    return rows


def main(argv=None):
    """Select the assemblies and write the table and the accession list.

    Args:
        argv: command line arguments; None takes them from ``sys.argv``.
    """
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("report", help="datasets summary JSON-lines file")
    p.add_argument("--n", type=int, default=10)
    p.add_argument(
        "--exclude-strain", action="append", default=[], help="strain name to exclude (repeatable)"
    )
    p.add_argument(
        "--exclude-accession", action="append", default=[], help="accession to exclude (repeatable)"
    )
    p.add_argument(
        "--keep-reference-strain",
        action="store_true",
        help="do not apply --exclude-strain/--exclude-accession",
    )
    p.add_argument(
        "--add-accession",
        action="append",
        default=[],
        help="accession appended to the list after the selection (repeatable)",
    )
    p.add_argument("--min-length", type=float, default=26.0, help="minimum total length, Mb")
    p.add_argument("--max-length", type=float, default=33.0, help="maximum total length, Mb")
    p.add_argument("--min-completeness", type=float, default=90.0, help="minimum CheckM completeness, %%")
    p.add_argument("--table", required=True, help="output TSV with all assemblies")
    p.add_argument("--list", required=True, help="output accession list")
    a = p.parse_args(argv)

    rows = parse(a.report)
    excl_strains = {norm_strain(s) for s in a.exclude_strain}
    excl_acc = set(a.exclude_accession)

    def reject(row, reason):
        """Mark a row as rejected, unless an earlier rule already did (the first reason is kept).

        Args:
            row: the assembly row.
            reason: why it is rejected.
        """
        if not row["status"]:
            row["status"], row["reason"] = "rejected", reason

    for r in rows:
        if not a.keep_reference_strain and (
            norm_strain(r["strain"]) in excl_strains
            or r["accession"] in excl_acc
            or r["paired_accession"] in excl_acc
        ):
            reject(r, "reference strain")
        if r["atypical"]:
            reject(r, "NCBI atypical")
        if r["ani_status"].lower() == "failed":
            reject(r, "ANI taxonomy check failed")
        if not (a.min_length <= r["total_length_mb"] <= a.max_length):
            reject(r, f"total length {r['total_length_mb']} Mb outside {a.min_length}-{a.max_length}")
        if r["checkm_completeness"] is not None and r["checkm_completeness"] < a.min_completeness:
            reject(r, f"CheckM completeness {r['checkm_completeness']} < {a.min_completeness}")
        if not r["strain"]:
            reject(r, "no strain/isolate name")

    def rank_key(r):
        """Sort key: assembly level, then contig N50 (descending), then accession.

        Args:
            r: the assembly row.
        """
        return (LEVEL_RANK.get(r["assembly_level"], 9), -r["contig_n50"], r["accession"])

    # one assembly per strain: GenBank first, then best rank
    best = {}
    for r in sorted(
        (r for r in rows if not r["status"]), key=lambda r: (r["source"] != "GenBank",) + rank_key(r)
    ):
        key = norm_strain(r["strain"])
        if key in best:
            reject(r, f"duplicate strain (kept {best[key]['accession']})")
        else:
            best[key] = r

    ranked = sorted(best.values(), key=rank_key)
    for i, r in enumerate(ranked):
        if i < a.n:
            r["status"], r["reason"] = "selected", f"rank {i + 1}"
        else:
            r["status"], r["reason"] = "eligible", f"rank {i + 1}"

    for acc in a.add_accession:
        match = [r for r in rows if r["accession"] == acc]
        if not match:
            sys.exit(f"--add-accession {acc} is not in the report")
        match[0]["status"], match[0]["reason"] = "added", "added with --add-accession"

    order = {"selected": 0, "added": 1, "eligible": 2, "rejected": 3}
    rows.sort(key=lambda r: (order[r["status"]],) + rank_key(r))
    with open(a.table, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    selected = [r["accession"] for r in rows if r["status"] == "selected"] + list(a.add_accession)
    with open(a.list, "w") as f:
        f.write("\n".join(selected) + "\n")

    if all(r["checkm_completeness"] is None for r in rows):
        print(
            "WARNING: no assembly has CheckM completeness; the completeness filter was not applied",
            file=sys.stderr,
        )
    if all(not r["ani_status"] for r in rows):
        print(
            "WARNING: no assembly has an ANI taxonomy check; the ANI filter was not applied", file=sys.stderr
        )
    counts = {s: sum(r["status"] == s for r in rows) for s in order}
    print(f"{len(rows)} assemblies: {counts}", file=sys.stderr)
    if len(selected) < a.n + len(a.add_accession):
        print(f"WARNING: only {len(selected)} assemblies selected (asked for {a.n})", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
