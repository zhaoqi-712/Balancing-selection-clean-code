"""AUGUSTUS gene prediction. Ported from legacy ``make_outputs.run_augustus_on_fasta`` and
``prepare_alignment.prepare_augustus_reference``."""
from __future__ import annotations

import os
import re
import shutil
from concurrent.futures import ThreadPoolExecutor

from . import tools
from .log import get_logger

log = get_logger("augustus")


def augustus_output_path(fa_path: str, gff3: bool, suffix: str = "") -> str:
    base = os.path.splitext(os.path.basename(fa_path))[0]
    ext = "gff3" if gff3 else "gff"
    return os.path.join(os.path.dirname(fa_path), f"{base}{suffix}.{ext}")


def run_augustus(fa_path: str, species: str, gff3: bool = False, suffix: str = "") -> str:
    """Run AUGUSTUS on one FASTA file; the output goes next to it. An existing output is kept."""
    output_path = augustus_output_path(fa_path, gff3, suffix)
    if os.path.exists(output_path):
        log.info("AUGUSTUS output exists, skipped: %s", output_path)
        return output_path
    tools.require("augustus")
    log.debug("Running AUGUSTUS on %s", fa_path)
    tmp = f"{output_path}.part"
    try:
        tools.run(["augustus", f"--species={species}", f"--gff3={'on' if gff3 else 'off'}", fa_path],
                  stdout_path=tmp, capture_stderr=True)
    except BaseException:
        if os.path.exists(tmp):
            os.remove(tmp)
        raise
    os.replace(tmp, output_path)
    return output_path


def annotate_reference(ref_assembly: str, species: str, parallel: bool = True, split: bool = False,
                       workers: int = 1) -> tuple[str, str]:
    """Predict genes on the whole reference twice, once in GFF and once in GFF3 format (the thesis code
    uses both). With ``parallel`` the two runs start at the same time; with ``split`` (speed-up, phase 4)
    every sequence is predicted in its own process and the outputs are joined (see
    :func:`annotate_reference_split`). The output is the same in all cases."""
    if split:
        return annotate_reference_split(ref_assembly, species, workers)
    log.info("AUGUSTUS on the reference %s (GFF and GFF3%s)", ref_assembly, ", in parallel" if parallel else "")
    if parallel:
        with ThreadPoolExecutor(max_workers=2) as pool:
            f_gff = pool.submit(run_augustus, ref_assembly, species, False, "_AUGUSTUS")
            f_gff3 = pool.submit(run_augustus, ref_assembly, species, True, "_AUGUSTUS")
            return f_gff.result(), f_gff3.result()
    return (run_augustus(ref_assembly, species, False, "_AUGUSTUS"),
            run_augustus(ref_assembly, species, True, "_AUGUSTUS"))


def annotate_directory(input_dir: str, species: str, gff3: bool = True, workers: int = 1) -> None:
    """Run AUGUSTUS on every .fa file below ``input_dir`` (sorted). Failures are logged, as in the
    thesis code, and do not stop the run. Speed-up (phase 4): the files are independent, so up to
    ``workers`` of them are processed at the same time; every output file is the same as before."""
    fa_files = []
    for root, _, files in os.walk(input_dir):
        fa_files.extend(os.path.join(root, f) for f in files if f.endswith(".fa"))

    def one(fa_path):
        try:
            run_augustus(fa_path, species, gff3)
        except tools.subprocess.CalledProcessError as err:
            log.error("AUGUSTUS failed on %s: %s", fa_path, err)

    log.info("AUGUSTUS on %d files in %s (%d in parallel)", len(fa_files), input_dir, workers)
    tools.parallel_map(one, sorted(fa_files), workers)


# --- speed-up (phase 4): reference annotation split by sequence --------------------------------------------
#
# The reference is split into one file per sequence, the parts are predicted in parallel, and the outputs
# are joined: sequence numbers and gene numbers are shifted back, and the input path in the comments is the
# original one. tests/unit/test_augustus_split.py checks the joining.
#
# NOT the default (augustus.split_reference: false). On real data (A. fumigatus, Pegasus 2026-12-08,
# scripts/verify_augustus_split.py) the predicted genes, coordinates and IDs were identical, but the
# posterior scores (GFF column 6) differed from the 2nd sequence on: AUGUSTUS estimates them by sampling,
# and its random state runs on across the sequences of one run but restarts in every split run. The
# scores end up in the gene_info column of the final candidates table, so the split changes an output.

_PREDICTION = "# ----- prediction on sequence number "
_GENE_ID = re.compile(r"(?<![A-Za-z0-9_])g(\d+)(?=\.t\d|[\";\s]|$)")


def split_fasta(fasta: str, out_dir: str) -> list[str]:
    """Write every record of ``fasta`` unchanged to ``out_dir/<index>.fa``; return the paths in order."""
    os.makedirs(out_dir, exist_ok=True)
    paths, out = [], None
    with open(fasta) as fh:
        for line in fh:
            if line.startswith(">"):
                if out:
                    out.close()
                path = os.path.join(out_dir, f"{len(paths) + 1:06d}.fa")
                paths.append(path)
                out = open(path, "w")
            if out:
                out.write(line)
    if out:
        out.close()
    return paths


def _renumber_genes(line: str, offset: int) -> str:
    def shift(m):
        return f"g{int(m.group(1)) + offset}"
    if line.startswith("# start gene g") or line.startswith("# end gene g"):
        head, gene = line.rsplit(" ", 1)
        return f"{head} {_GENE_ID.sub(shift, gene)}"
    if line.startswith("#") or "\t" not in line:
        return line
    cols = line.split("\t")
    if len(cols) >= 9:
        cols[8] = _GENE_ID.sub(shift, cols[8])
    return "\t".join(cols)


def join_augustus_outputs(parts: list[str], part_fastas: list[str], whole_fasta: str) -> str:
    """Join the AUGUSTUS outputs of the per-sequence runs into the text of a run on ``whole_fasta``."""
    header, bodies, tail = None, [], None
    offset = 0
    for number, (part, part_fa) in enumerate(zip(parts, part_fastas), start=1):
        with open(part) as fh:
            lines = fh.read().split("\n")
        start = next(i for i, l in enumerate(lines) if l.startswith(_PREDICTION))
        end = next(i for i, l in enumerate(lines) if l == "# command line:")
        if header is None:
            # the comment line before the prediction header ("#") belongs to the body
            header = [l.replace(f"# Looks like {part_fa} is in fasta format.",
                                f"# Looks like {whole_fasta} is in fasta format.") for l in lines[:start - 1]]
            tail = lines[end:]
        body = lines[start - 1:end]
        genes = 0
        for line in body:
            if line.startswith("# start gene g"):
                genes += 1
                if line != f"# start gene g{genes}":
                    raise ValueError(f"unexpected gene numbering in {part}: {line}")
        body = [l.replace(f"{_PREDICTION}1 (", f"{_PREDICTION}{number} (")
                 .replace("# Predicted genes for sequence number 1 on", f"# Predicted genes for sequence number {number} on")
                for l in body]
        bodies.extend(_renumber_genes(l, offset) for l in body)
        offset += genes
    # the command line names the input file
    tail = [l.replace(part_fastas[0], whole_fasta) if l.startswith("# augustus ") else l for l in tail]
    return "\n".join(header + bodies + tail)


def annotate_reference_split(ref_assembly: str, species: str, workers: int) -> tuple[str, str]:
    outputs = (augustus_output_path(ref_assembly, False, "_AUGUSTUS"),
               augustus_output_path(ref_assembly, True, "_AUGUSTUS"))
    if all(os.path.exists(o) for o in outputs):
        log.info("AUGUSTUS output exists, skipped: %s", ", ".join(outputs))
        return outputs
    tools.require("augustus")
    work = f"{ref_assembly}.augustus_split"
    if os.path.exists(work):
        shutil.rmtree(work)
    parts = split_fasta(ref_assembly, work)
    log.info("AUGUSTUS on the reference %s: %d sequences, GFF and GFF3, %d in parallel", ref_assembly,
             len(parts), workers)
    jobs = [(fa, gff3) for gff3 in (False, True) for fa in parts]
    tools.parallel_map(lambda job: run_augustus(job[0], species, job[1]), jobs, workers)
    for gff3, out in zip((False, True), outputs):
        if os.path.exists(out):
            continue
        text = join_augustus_outputs([augustus_output_path(fa, gff3) for fa in parts], parts, ref_assembly)
        with open(f"{out}.part", "w") as fh:
            fh.write(text)
        os.replace(f"{out}.part", out)
    shutil.rmtree(work)
    return outputs
