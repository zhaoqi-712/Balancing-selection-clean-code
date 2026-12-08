"""Speed-up (phase 4, optional): joining per-sequence AUGUSTUS outputs gives the layout of one run on the
whole FASTA (numbering, comments). Real AUGUSTUS scores still differ (see augustus.py), so the split is off
by default. A stand-in ``augustus`` script writes output in AUGUSTUS's layout (header naming the
input file, one block per sequence, gene numbers running on across sequences, command line at the end)."""
import os
import stat
import sys
import textwrap

import pytest

from balsel import augustus

FAKE = textwrap.dedent(r'''
    #!PYTHON
    import sys
    args = sys.argv[1:]
    gff3 = "--gff3=on" in args
    path = args[-1]
    seqs = []
    for line in open(path):
        if line.startswith(">"):
            seqs.append([line[1:].split()[0], 0])
        else:
            seqs[-1][1] += len(line.strip())
    out = []
    if gff3:
        out.append("##gff-version 3")
    out += ["# This output was generated with AUGUSTUS (version 3.5.0).",
            "# Initializing the parameters using config directory /cfg/ ...",
            f"# Looks like {path} is in fasta format.",
            "# We have hints for 0 sequences and for 0 of the sequences in the input set."]
    gene = 0
    for n, (name, length) in enumerate(seqs, start=1):
        out += ["#", f"# ----- prediction on sequence number {n} (length = {length}, name = {name}) -----", "#",
                f"# Predicted genes for sequence number {n} on both strands"]
        k = length % 4
        if k == 0:
            out.append("# (none)")
        for i in range(k):
            gene += 1
            g = f"g{gene}"
            s, e = 100 + i * 300, 300 + i * 300
            out.append(f"# start gene {g}")
            if gff3:
                out += [f"{name}\tAUGUSTUS\tgene\t{s}\t{e}\t0.9\t+\t.\tID={g};",
                        f"{name}\tAUGUSTUS\tmRNA\t{s}\t{e}\t0.9\t+\t.\tID={g}.t1;Parent={g}",
                        f"{name}\tAUGUSTUS\tCDS\t{s}\t{e}\t0.9\t+\t0\tID={g}.t1.cds;Parent={g}.t1"]
            else:
                out += [f"{name}\tAUGUSTUS\tgene\t{s}\t{e}\t0.9\t+\t.\t{g}",
                        f"{name}\tAUGUSTUS\ttranscript\t{s}\t{e}\t0.9\t+\t.\t{g}.t1",
                        f"{name}\tAUGUSTUS\tCDS\t{s}\t{e}\t0.9\t+\t0\ttranscript_id \"{g}.t1\"; gene_id \"{g}\";"]
            out += ["# protein sequence = [MAGIC]", f"# end gene {g}", "###"]
    out += ["# command line:", "# augustus " + " ".join(args)]
    print("\n".join(out))
''').replace("#!PYTHON", "#!" + sys.executable)


@pytest.fixture
def fake_augustus(tmp_path, monkeypatch):
    bindir = tmp_path / "bin"
    bindir.mkdir()
    exe = bindir / "augustus"
    exe.write_text(FAKE.lstrip())
    exe.chmod(exe.stat().st_mode | stat.S_IEXEC)
    monkeypatch.setenv("PATH", f"{bindir}{os.pathsep}{os.environ['PATH']}")


def write_reference(path, lengths):
    with open(path, "w") as fh:
        for i, n in enumerate(lengths):
            fh.write(f">NC_{i:06d}.1 chromosome {i}\n")
            seq = "ACGT" * (n // 4) + "A" * (n % 4)
            for j in range(0, len(seq), 60):
                fh.write(seq[j:j + 60] + "\n")


@pytest.mark.parametrize("workers", [1, 3])
def test_split_reference_equals_whole_run(tmp_path, fake_augustus, workers):
    lengths = [1201, 1000, 1203, 1302, 999, 1, 1802]   # 1, 0, 3, 2, 3, 1, 2 genes
    whole_dir, split_dir = tmp_path / "whole", tmp_path / "split"
    whole_dir.mkdir()
    split_dir.mkdir()
    # the same path string in both runs, as in the pipeline (the output names the input file)
    ref_whole = whole_dir / "ref.fna"
    write_reference(ref_whole, lengths)
    gff, gff3 = augustus.annotate_reference(str(ref_whole), "x", parallel=True, split=False)
    expected = (open(gff).read(), open(gff3).read())
    os.remove(gff)
    os.remove(gff3)
    gff_s, gff3_s = augustus.annotate_reference(str(ref_whole), "x", split=True, workers=workers)
    assert (gff_s, gff3_s) == (gff, gff3)
    assert (open(gff_s).read(), open(gff3_s).read()) == expected
    assert "g12" in expected[1] and not os.path.exists(f"{ref_whole}.augustus_split")


def test_renumber_only_gene_ids():
    line = "scaffold_g1\tAUGUSTUS\tCDS\t1\t9\t.\t+\t0\ttranscript_id \"g2.t1\"; gene_id \"g2\";"
    assert augustus._renumber_genes(line, 10) == \
        "scaffold_g1\tAUGUSTUS\tCDS\t1\t9\t.\t+\t0\ttranscript_id \"g12.t1\"; gene_id \"g12\";"
    assert augustus._renumber_genes("# start gene g3", 4) == "# start gene g7"
    assert augustus._renumber_genes("# protein sequence = [MGGG]", 4) == "# protein sequence = [MGGG]"
