"""Shared helpers. ``legacy`` imports a module of the thesis code (legacy/input_merged_region) so the
refactored functions can be compared with the originals on the same inputs."""
import importlib
import os
import random
import sys

import pytest

LEGACY_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "legacy", "input_merged_region"))


@pytest.fixture
def legacy():
    if LEGACY_DIR not in sys.path:
        sys.path.insert(0, LEGACY_DIR)
    return importlib.import_module


def make_annotation(n_genes=20, seq="chr1", spacing=1000, length=500, prefix="g"):
    """n non-overlapping features g1..gN on one sequence, sorted, with ranks."""
    genes = []
    for i in range(n_genes):
        genes.append({"seq_ID": seq, "start": spacing * (i + 1), "end": spacing * (i + 1) + length,
                      "id": f"{prefix}{i + 1}.t1", "rank": i + 1})
    return {seq: genes}


def random_annotation(rng: random.Random, seqs=("chr1", "chr2"), n=40):
    ann = {}
    for seq in seqs:
        pos, genes = 1, []
        for i in range(n):
            pos += rng.randint(1, 3000)
            length = rng.randint(200, 4000)
            genes.append({"seq_ID": seq, "start": pos, "end": pos + length, "id": f"{seq}_g{i + 1}.t1",
                          "rank": i + 1})
            pos += length // rng.randint(1, 4)   # some overlap
        genes.sort(key=lambda g: g["start"])
        for i, g in enumerate(genes, 1):
            g["rank"] = i
        ann[seq] = genes
    return ann
