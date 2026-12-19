"""Synthetic annotations shared by the unit tests."""

import random


def make_annotation(n_genes=20, seq="chr1", spacing=1000, length=500, prefix="g"):
    """N non-overlapping features g1..gN on one sequence, sorted, with ranks.

    Args:
        n_genes: number of features.
        seq: sequence name.
        spacing: distance between the starts of neighbouring features.
        length: feature length (end - start).
        prefix: start of the feature IDs.

    Returns:
        {seq: [feature, ...]}.
    """
    genes = []
    for i in range(n_genes):
        genes.append(
            {
                "seq_ID": seq,
                "start": spacing * (i + 1),
                "end": spacing * (i + 1) + length,
                "id": f"{prefix}{i + 1}.t1",
                "rank": i + 1,
            }
        )
    return {seq: genes}


def random_annotation(rng: random.Random, seqs=("chr1", "chr2"), n=40):
    """Random features on several sequences, some of them overlapping, sorted and ranked.

    Args:
        rng: the random generator.
        seqs: sequence names.
        n: features per sequence.

    Returns:
        {seq: [feature, ...]}.
    """
    ann = {}
    for seq in seqs:
        pos, genes = 1, []
        for i in range(n):
            pos += rng.randint(1, 3000)
            length = rng.randint(200, 4000)
            genes.append(
                {"seq_ID": seq, "start": pos, "end": pos + length, "id": f"{seq}_g{i + 1}.t1", "rank": i + 1}
            )
            pos += length // rng.randint(1, 4)  # some overlap
        genes.sort(key=lambda g: g["start"])
        for i, g in enumerate(genes, 1):
            g["rank"] = i
        ann[seq] = genes
    return ann
