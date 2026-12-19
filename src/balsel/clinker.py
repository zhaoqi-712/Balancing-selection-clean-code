"""clinker plots and pairwise comparison tables. Ported from legacy ``visualization_clinker.py``.

Change from the thesis code: folders and GFF3 files are processed in sorted order (the thesis code used
``os.listdir`` order, which depends on the file system). The order of the GFF3 files decides the order of
the comparisons in clinker's output.
"""

from __future__ import annotations

import os
import subprocess

from . import tools
from .log import get_logger

log = get_logger("clinker")


def _valid_gff3_files(folder: str) -> list[str]:
    """GFF3 files of a folder that have at least one line that is not a comment, sorted by name.

    Args:
        folder: a region folder of extracted sequences.
    """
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


def run_clinker(sequence_path: str, output_path: str, identity: float, mode: str) -> list[str]:
    """Run clinker once per region folder that holds at least two non-empty GFF3 files.

    A failed run is logged and skipped.

    Args:
        sequence_path: folder with one subfolder per region (FASTA and GFF3 files).
        output_path: output folder.
        identity: minimum identity of the links clinker draws or reports (``-i``).
        mode: "plot" writes ``<region>_plot.html``; "data" writes the comparison table ``<region>_data.txt``.

    Returns:
        The output files written.
    """
    tools.require("clinker")
    os.makedirs(output_path, exist_ok=True)
    outputs = []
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
        try:
            tools.run(cmd)
            outputs.append(out)
        except subprocess.CalledProcessError as err:
            log.error("clinker failed for %s: %s", folder, err)
    log.info("clinker (%s): %d regions, outputs in %s", mode, len(outputs), output_path)
    return outputs
