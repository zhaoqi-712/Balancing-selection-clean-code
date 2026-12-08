"""clinker plots and pairwise comparison tables. Ported from legacy ``visualization_clinker.py``.

Change from the thesis code: folders and GFF3 files are processed in sorted order (the thesis code used
``os.listdir`` order, which depends on the file system). The order of the GFF3 files decides the order of
the comparisons in clinker's output.
"""
from __future__ import annotations

import os

from . import tools
from .log import get_logger

log = get_logger("clinker")


def _valid_gff3_files(folder: str) -> list[str]:
    files = []
    for name in sorted(os.listdir(folder)):
        if not name.endswith(".gff3"):
            continue
        path = os.path.join(folder, name)
        with open(path) as fh:
            n = sum(1 for line in fh if not line.startswith("#"))
        if n > 0:
            files.append(path)
        else:
            log.info("Skipping empty or header-only file: %s", path)
    return files


def run_clinker(sequence_path: str, output_path: str, identity: float, mode: str, workers: int = 1) -> list[str]:
    """Run clinker once per region folder with >= 2 non-empty GFF3 files.

    mode "plot": HTML plot ``<region>_plot.html``; mode "data": comparison table ``<region>_data.txt``.

    Regions run one after another, each with ``workers`` alignment processes (``-j``). Running regions
    in parallel with one process each was slower on Pegasus (a few large regions dominate), so it is not
    used. clinker keeps the order of its pairwise alignments (``Pool.starmap``) for any ``-j``, so the
    outputs are the same as with its default (all CPUs of the node)."""
    tools.require("clinker")
    os.makedirs(output_path, exist_ok=True)
    jobs = []
    for region in sorted(os.listdir(sequence_path)):
        folder = os.path.join(sequence_path, region)
        if not os.path.isdir(folder):
            continue
        gff_files = _valid_gff3_files(folder)
        if len(gff_files) < 2:
            log.warning("Less than two valid GFF3 files in %s, no clinker run", folder)
            continue
        if mode == "plot":
            out = os.path.join(output_path, f"{region}_plot.html")
            cmd = ["clinker", "--force", *gff_files, "-p", out, "-i", str(identity)]
        else:
            out = os.path.join(output_path, f"{region}_data.txt")
            cmd = ["clinker", "--force", *gff_files, "-o", out, "-i", str(identity)]
        cmd += ["-j", str(max(1, workers))]
        jobs.append((folder, cmd, out))

    def one(job):
        folder, cmd, out = job
        try:
            tools.run(cmd)
            return out
        except tools.subprocess.CalledProcessError as err:
            log.error("clinker failed for %s: %s", folder, err)
            return None

    outputs = [out for out in map(one, jobs) if out]
    log.info("clinker (%s): %d regions, outputs in %s", mode, len(outputs), output_path)
    return outputs
