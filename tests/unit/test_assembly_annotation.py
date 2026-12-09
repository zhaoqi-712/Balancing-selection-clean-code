"""assembly_annotation: the assemblies' own GFF3/GTF annotations instead of AUGUSTUS."""
import os
import random
import shutil
import subprocess

import pytest
from Bio.Seq import Seq

from balsel import assembly_annotation as aa
from balsel import sequences
from balsel.config import ConfigError, load_config
from balsel.interpro import protein_from_augustus

CODONS = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in ("TAA", "TAG", "TGA")]


def random_cds(rng, n_codons):
    return "ATG" + "".join(rng.choice(CODONS) for _ in range(n_codons)) + "TAA"


def make_case(tmp_path, rng=None):
    """A 20 kb contig with three genes:
    geneA (+, two exons, 1001-1300 and 1401-1700), geneB (-, two exons, 5001-5300 and 5501-5800),
    geneC (+, one exon at 15001-15600). Returns (fasta path, gff path, {gene: protein})."""
    rng = rng or random.Random(1)
    contig = [rng.choice("ACGT") for _ in range(20000)]
    proteins = {}

    def place(cds, exons, strand):
        seq = cds if strand == "+" else str(Seq(cds).reverse_complement())
        i = 0
        for s, e in exons:
            contig[s - 1:e] = list(seq[i:i + (e - s + 1)])
            i += e - s + 1

    a = random_cds(rng, 198)                      # 600 bp
    place(a, [(1001, 1300), (1401, 1700)], "+")
    proteins["geneA"] = str(Seq(a).translate())[:-1]
    b = random_cds(rng, 198)
    place(b, [(5001, 5300), (5501, 5800)], "-")
    proteins["geneB"] = str(Seq(b).translate())[:-1]
    c = random_cds(rng, 198)
    place(c, [(15001, 15600)], "+")
    proteins["geneC"] = str(Seq(c).translate())[:-1]

    fasta = tmp_path / "asm.fna"
    fasta.write_text(">ctg1 some description\n" + "".join(contig) + "\n")
    gff = tmp_path / "asm.gff3"
    lines = ["##gff-version 3",
             "ctg1\tsrc\tgene\t950\t1750\t.\t+\t.\tID=gene-AFUB_001;locus_tag=AFUB_001",
             "ctg1\tsrc\tmRNA\t950\t1750\t.\t+\t.\tID=rna-XM_1.1;Parent=gene-AFUB_001",
             "ctg1\tsrc\texon\t950\t1300\t.\t+\t.\tID=exon-1;Parent=rna-XM_1.1",
             "ctg1\tsrc\tCDS\t1001\t1300\t.\t+\t0\tID=cds-XP_1.1;Parent=rna-XM_1.1;product=kinase%3B putative",
             "ctg1\tsrc\tCDS\t1401\t1700\t.\t+\t0\tID=cds-XP_1.1;Parent=rna-XM_1.1;product=kinase%3B putative",
             # a second, shorter isoform: not used
             "ctg1\tsrc\tmRNA\t1001\t1300\t.\t+\t.\tID=rna-XM_1.2;Parent=gene-AFUB_001",
             "ctg1\tsrc\tCDS\t1001\t1300\t.\t+\t0\tID=cds-XP_1.2;Parent=rna-XM_1.2",
             "ctg1\tsrc\tgene\t5001\t5800\t.\t-\t.\tID=g2;Name=hetB.1",
             "ctg1\tsrc\tmRNA\t5001\t5800\t.\t-\t.\tID=g2.t1;Parent=g2",
             # BRAKER-style: one ID per CDS part
             "ctg1\tsrc\tCDS\t5001\t5300\t.\t-\t0\tID=g2.t1.CDS2;Parent=g2.t1",
             "ctg1\tsrc\tCDS\t5501\t5800\t.\t-\t0\tID=g2.t1.CDS1;Parent=g2.t1",
             "ctg1\tsrc\tgene\t15001\t15600\t.\t+\t.\tID=g3",
             "ctg1\tsrc\tCDS\t15001\t15600\t.\t+\t0\tID=g3.cds;Parent=g3",
             "##FASTA", ">ctg1", "ACGT"]
    gff.write_text("\n".join(lines) + "\n")
    return str(fasta), str(gff), proteins


def test_parse_gff3(tmp_path):
    _, gff, _ = make_case(tmp_path)
    genes = aa.parse_annotation(gff)["ctg1"]
    assert [g.label for g in genes] == ["AFUB_001", "g2", "g3"]
    a, b, c = genes
    assert a.cds == [(1001, 1300, 0), (1401, 1700, 0)]       # longest isoform
    assert a.original_id == "gene-AFUB_001" and a.product == "kinase; putative"
    assert b.strand == "-" and b.cds == [(5001, 5300, 0), (5501, 5800, 0)]
    assert c.cds == [(15001, 15600, 0)]


def test_parse_gtf_same_models(tmp_path):
    _, gff, _ = make_case(tmp_path)
    gtf = tmp_path / "asm.gtf.gz"
    import gzip
    with gzip.open(gtf, "wt") as fh:
        fh.write('ctg1\tsrc\tCDS\t1001\t1300\t.\t+\t0\tgene_id "AFUB_001"; transcript_id "t1";\n')
        fh.write('ctg1\tsrc\tCDS\t1401\t1700\t.\t+\t0\tgene_id "AFUB_001"; transcript_id "t1";\n')
        fh.write('ctg1\tsrc\tCDS\t5001\t5300\t.\t-\t0\tgene_id "g2"; transcript_id "g2.t1";\n')
        fh.write('ctg1\tsrc\tCDS\t5501\t5800\t.\t-\t0\tgene_id "g2"; transcript_id "g2.t1";\n')
    from_gtf = aa.parse_annotation(str(gtf))["ctg1"]
    from_gff = aa.parse_annotation(gff)["ctg1"][:2]
    assert [(g.label, g.strand, g.cds) for g in from_gtf] == [(g.label, g.strand, g.cds) for g in from_gff]


@pytest.mark.parametrize("orientation", ["forward", "reverse"])
def test_region_gff3_and_proteins(tmp_path, orientation):
    fasta, gff, proteins = make_case(tmp_path)
    store = aa.AnnotationStore({"GCA_1.1": gff}, str(tmp_path / "cache"))
    out = tmp_path / "region"
    out.mkdir()
    # window 900-6000: geneA and geneB complete, geneC outside
    sequences.extract_sequence(fasta, "GCA_1.1", "r1", "ctg1", 900, 6000, orientation, str(out / "x.fa"))
    rec_id = open(out / "x.fa").readline()[1:].strip()
    seq = "".join(open(out / "x.fa").read().split("\n")[1:])
    n = aa.annotate_extracted(store, "GCA_1.1", "ctg1", str(out / "x.fa"), rec_id, seq, 900, 6000,
                              orientation == "reverse")
    assert n == 2
    gff3 = str(out / "x.gff3")
    assert protein_from_augustus(gff3, "AFUB_001") == proteins["geneA"]
    assert protein_from_augustus(gff3, "g2") == proteins["geneB"]
    rows = [l.split("\t") for l in open(gff3) if not l.startswith("#")]
    assert {r[0] for r in rows} == {rec_id}
    cds_a = [(int(r[3]), int(r[4]), r[6]) for r in rows if r[2] == "CDS" and r[8].startswith("ID=AFUB_001.")]
    if orientation == "forward":
        assert cds_a == [(102, 401, "+"), (502, 801, "+")]
    else:
        assert cds_a == [(4301, 4600, "-"), (4701, 5000, "-")]
    # the written coordinates give the same protein when read back from the region sequence
    cds = "".join(seq[s - 1:e] for s, e, _ in sorted(cds_a))
    cds = cds if cds_a[0][2] == "+" else str(Seq(cds).reverse_complement())
    assert str(Seq(cds).translate())[:-1] == proteins["geneA"]
    assert "original_id=gene-AFUB_001;product=kinase%3B putative" in open(gff3).read()


def test_window_beyond_contig_end_reverse(tmp_path):
    fasta, gff, proteins = make_case(tmp_path)
    store = aa.AnnotationStore({"A": gff}, str(tmp_path / "cache"))
    sequences.extract_sequence(fasta, "A", "r1", "ctg1", 14000, 25000, "reverse", str(tmp_path / "y.fa"))
    rec_id = open(tmp_path / "y.fa").readline()[1:].strip()
    seq = "".join(open(tmp_path / "y.fa").read().split("\n")[1:])
    assert len(seq) == 6001
    n = aa.annotate_extracted(store, "A", "ctg1", str(tmp_path / "y.fa"), rec_id, seq, 14000, 14000 + len(seq) - 1,
                              True)
    assert n == 1
    assert protein_from_augustus(str(tmp_path / "y.gff3"), "g3") == proteins["geneC"]


def test_empty_region_left_to_augustus(tmp_path):
    fasta, gff, _ = make_case(tmp_path)
    store = aa.AnnotationStore({"A": gff}, str(tmp_path / "cache"))
    sequences.extract_sequence(fasta, "A", "r1", "ctg1", 7000, 9000, "forward", str(tmp_path / "z.fa"))
    assert aa.annotate_extracted(store, "A", "ctg1", str(tmp_path / "z.fa"), "id", "N" * 2001, 7000, 9000,
                                 False) == 0
    assert not os.path.exists(tmp_path / "z.gff3")


def test_cache_is_reused(tmp_path):
    _, gff, _ = make_case(tmp_path)
    store = aa.AnnotationStore({"A": gff}, str(tmp_path / "cache"))
    store.genes("A")
    files = os.listdir(tmp_path / "cache")
    assert len(files) == 1
    store2 = aa.AnnotationStore({"A": gff}, str(tmp_path / "cache"))
    store2.genes("A")
    assert os.listdir(tmp_path / "cache") == files


def test_resolve_by_folder_and_table(tmp_path):
    folder = tmp_path / "ann"
    folder.mkdir()
    for name in ("GCA_1.1_genomic.gff.gz", "GCA_1.10.gff3", "strainX.gtf", "notes.txt"):
        (folder / name).write_text("x")
    cfg = {"folder": str(folder), "table": None}
    got = aa.resolve(cfg, ["GCA_1.1", "GCA_1.10", "GCA_2.1"])
    assert got == {"GCA_1.1": str(folder / "GCA_1.1_genomic.gff.gz"), "GCA_1.10": str(folder / "GCA_1.10.gff3")}
    # local assemblies: matched by FASTA file name
    got = aa.resolve(cfg, ["LOC_000001.1"], {"LOC_000001.1": "strainX.fasta.gz"})
    assert got == {"LOC_000001.1": str(folder / "strainX.gtf")}

    table = tmp_path / "map.tsv"
    table.write_text("assembly\tannotation\n# comment\nGCA_2.1\tstrainX.gtf\nstrainY.fna\t" +
                     str(folder / "GCA_1.10.gff3") + "\n")
    got = aa.resolve({"folder": str(folder), "table": str(table)}, ["GCA_2.1", "LOC_000002.1"],
                     {"LOC_000002.1": "strainY.fna"})
    assert got == {"GCA_2.1": str(folder / "strainX.gtf"), "LOC_000002.1": str(folder / "GCA_1.10.gff3")}
    table.write_text("GCA_9.1\tstrainX.gtf\n")
    with pytest.raises(ValueError, match="not an assembly"):
        aa.resolve({"folder": str(folder), "table": str(table)}, ["GCA_2.1"])
    table.write_text("GCA_2.1\tmissing.gff3\n")
    with pytest.raises(ValueError, match="file not found"):
        aa.resolve({"folder": str(folder), "table": str(table)}, ["GCA_2.1"])


def test_check_contigs(tmp_path):
    fasta, gff, _ = make_case(tmp_path)
    store = aa.AnnotationStore({"A": gff}, str(tmp_path / "cache"))
    prefixed = tmp_path / "A_genomic.fna"
    prefixed.write_text(open(fasta).read().replace(">ctg1", ">A_ctg1"))
    from balsel.download import header_prefix
    aa.check_contigs(store, {"A": str(prefixed)}, header_prefix)         # passes
    prefixed.write_text(open(fasta).read().replace(">ctg1", ">A_chr9"))
    with pytest.raises(ValueError, match="names none"):
        aa.check_contigs(store, {"A": str(prefixed)}, header_prefix)


def test_config(tmp_path):
    base = {"species": "s", "augustus_species": "a", "base_path": str(tmp_path), "reference_genome": "GCF_1.1"}
    cfg_file = tmp_path / "c.yml"
    import yaml
    cfg_file.write_text(yaml.safe_dump({**base, "assembly_annotation": {"enabled": True}}))
    with pytest.raises(ConfigError, match="needs a table"):
        load_config(str(cfg_file))
    cfg_file.write_text(yaml.safe_dump({**base, "assembly_annotation": {"enabled": True, "folder": "nope"}}))
    with pytest.raises(ConfigError, match="folder not found"):
        load_config(str(cfg_file))
    cfg = load_config(None, base)
    assert cfg["assembly_annotation"]["enabled"] is False


@pytest.mark.skipif(shutil.which("clinker") is None, reason="clinker not installed")
def test_clinker_reads_written_gff3(tmp_path):
    """clinker joins the CDS parts of each gene and names the gene <label>.t1.cds, as for AUGUSTUS."""
    fasta, gff, proteins = make_case(tmp_path)
    store = aa.AnnotationStore({"A": gff}, str(tmp_path / "cache"))
    region = tmp_path / "r1"
    region.mkdir()
    for orientation, name in (("forward", "f"), ("reverse", "r")):
        path = region / f"r1__A__ctg1__900-6000__{name}.fa"
        sequences.extract_sequence(fasta, "A", "r1", "ctg1", 900, 6000, orientation, str(path))
        rec_id = open(path).readline()[1:].strip()
        seq = "".join(open(path).read().split("\n")[1:])
        aa.annotate_extracted(store, "A", "ctg1", str(path), rec_id, seq, 900, 6000, orientation == "reverse")
    out = tmp_path / "data.txt"
    subprocess.run(["clinker", *sorted(str(p) for p in region.glob("*.gff3")), "-o", str(out), "-i", "0.3"],
                   check=True, capture_output=True)
    rows = [l.split() for l in open(out) if l.strip() and len(l.split()) == 4 and not l.startswith("Query")]
    pairs = {(q, t) for q, t, _, _ in rows}
    assert ("AFUB_001.t1.cds", "AFUB_001.t1.cds") in pairs and ("g2.t1.cds", "g2.t1.cds") in pairs
    assert all(float(i) == 1.0 for q, t, i, _ in rows if q == t)


def test_extract_group_uses_own_annotation(tmp_path):
    """Assemblies with an annotation get a GFF3 next to the FASTA file (so AUGUSTUS skips them); the
    others are listed as AUGUSTUS in annotation_sources.tsv."""
    fasta, gff, proteins = make_case(tmp_path)
    asm_dir = tmp_path / "genome_assemblies"
    asm_dir.mkdir()
    for acc in ("GCA_1.1", "GCA_2.1"):
        prefix = f"{acc}_"
        (asm_dir / f"{acc}_genomic.fna").write_text(open(fasta).read().replace(">ctg1", f">{prefix}ctg1"))
    store = aa.AnnotationStore({"GCA_1.1": gff}, str(tmp_path / "cache"))
    pos = {"start": 1000, "end": 1700, "orientation": "reverse"}
    info = {acc: {"seq_chromosome": {f"{acc}_ctg1": 1},
                  "upstream_read_position": {f"{acc}_ctg1": pos},
                  "downstream_read_position": {f"{acc}_ctg1": {**pos, "start": 5000, "end": 5800}}}
            for acc in ("GCA_1.1", "GCA_2.1")}
    out = tmp_path / "seqs"
    sequences.extract_group(info, "r1", "diver_allele", str(asm_dir), str(out), 100, 7, store=store)
    files = sorted(os.listdir(out / "r1"))
    assert files == ["r1__GCA_1.1__ctg1__900-5900__diver_allele.fa", "r1__GCA_1.1__ctg1__900-5900__diver_allele.gff3",
                     "r1__GCA_2.1__ctg1__900-5900__diver_allele.fa"]
    gff3 = str(out / "r1" / files[1])
    assert protein_from_augustus(gff3, "AFUB_001") == proteins["geneA"]
    assert protein_from_augustus(gff3, "g2") == proteins["geneB"]
    table = open(out / aa.SOURCES_TABLE).read().splitlines()
    assert table == ["region\tassembly\tallele_group\tannotation\tgenes",
                     "r1\tGCA_1.1\tdiver_allele\tassembly_annotation\t2",
                     "r1\tGCA_2.1\tdiver_allele\tAUGUSTUS\t"]


def test_fingerprint_unchanged_when_off(tmp_path):
    """With assembly_annotation off, the steps keep the fingerprint of earlier versions (no rerun)."""
    import copy
    from balsel import pipeline
    lst = tmp_path / "list.txt"
    lst.write_text("GCA_1.1\n")
    cfg = load_config(None, {"species": "s", "augustus_species": "a", "base_path": str(tmp_path),
                             "reference_genome": "GCF_1.1", "assembly_list": str(lst)})
    for step in pipeline.STEPS:
        if "assembly_annotation" in step.config_keys:
            old = copy.copy(step)
            old.config_keys = [k for k in step.config_keys if k != "assembly_annotation"]
            assert pipeline.step_fingerprint(step, cfg) == pipeline.step_fingerprint(old, cfg)
            on = copy.deepcopy(cfg)
            folder = tmp_path / "ann"
            folder.mkdir(exist_ok=True)
            (folder / "GCA_1.1.gff3").write_text("x")
            on["assembly_annotation"].update(enabled=True, folder=str(folder))
            assert pipeline.step_fingerprint(step, on) != pipeline.step_fingerprint(step, cfg)
