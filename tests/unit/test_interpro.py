"""interpro.py: clinker table parsing, anchor/idiomorph genes and protein files, compared with the
thesis code; plus the phase 2 protein fixes (P2-07, P2-08).
"""

import random

import pandas as pd
import pytest
from Bio import SeqIO

from balsel import interpro
from balsel.config import default_config

AA = "ACDEFGHIKLMNPQRSTVWY"


def clinker_text(rng, region, genomes):
    """A clinker -o style table: one block per pair of genomes."""
    lines = []
    for i in range(len(genomes)):
        for j in range(i + 1, len(genomes)):
            (ga, la, na), (gb, lb, nb) = genomes[i], genomes[j]
            lines.append(f"{region}__{ga}__CTG1__1-90000__{la} vs {region}__{gb}__CTG2__5-80000__{lb}")
            lines.append("-" * 40)
            lines.append("Query           Target          Identity  Similarity")
            for _ in range(rng.randint(3, 8)):
                q = f"g{rng.randint(1, na)}.t1.cds"
                t = f"g{rng.randint(1, nb)}.t1.cds"
                ident = round(rng.uniform(0.05, 1.0), 2)
                lines.append(f"{q:<16}{t:<16}{ident:<10}{min(1.0, ident + 0.03):.2f}")
            lines.append("")
    return "\n".join(lines) + "\n"


@pytest.mark.parametrize("seed", range(3))
def test_clinker_table_matches_legacy(tmp_path, legacy, seed):
    old = legacy("load_clinker_csv")
    rng = random.Random(seed)
    genomes = [("GCF_1.1", "ref_AUGUSTUS", 12)] + [
        (f"GCA_{i}.1", rng.choice(["ref_allele", "diver_allele"]), 12) for i in range(6)
    ]
    txt = tmp_path / "g5.t1-g7.t1_data.txt"
    txt.write_text(clinker_text(rng, "g5.t1-g7.t1", genomes))
    a = old.load_clinker_csv(str(txt), str(tmp_path / "old.csv"))
    b = interpro.load_clinker_table(str(txt), str(tmp_path / "new.csv"))
    assert (tmp_path / "old.csv").read_text() == (tmp_path / "new.csv").read_text()
    assert len(a) == len(b) > 0


def region_case(tmp_path, rng):
    """Transformed clinker table and AUGUSTUS gff3 files for one region g5.t1-g6.t1 with conserved
    flank genes and a divergent middle in the divergent group.
    """
    region = "g5.t1-g6.t1"
    ref_genes = [f"g{i}.t1.cds" for i in range(1, 11)]
    rows = []
    folder = tmp_path / region
    folder.mkdir()
    for k in range(8):
        acc = f"GCA_{k}.1"
        label = "ref_allele" if k < 4 else "diver_allele"
        shift = rng.randint(0, 2)
        n = 10 + shift
        genes = [f"g{i}.t1.cds" for i in range(1, n + 1)]
        for qi, q in enumerate(ref_genes, 1):
            for t in genes:
                ti = int(t[1:].split(".")[0])
                same = ti - shift == qi
                if label == "diver_allele" and qi in (5, 6):
                    same = False
                ident = round(rng.uniform(0.9, 1.0), 2) if same else round(rng.uniform(0.0, 0.5), 2)
                if ident < 0.05:
                    continue
                rows.append(
                    {
                        "Comparison": "x",
                        "Genomic_region": region,
                        "Upstream_gene": "g5.t1",
                        "Downstream_gene": "g6.t1",
                        "Query_genome": "GCF_1.1",
                        "Query_label": "ref_AUGUSTUS",
                        "Target_genome": acc,
                        "Target_label": label,
                        "Query_gene": q,
                        "Target_gene": t,
                        "Identity": ident,
                        "Similarity": ident,
                    }
                )
        with open(folder / f"{region}__{acc}__CTG1__1-90000__{label}.gff3", "w") as fh:
            fh.write("##gff-version 3\n")
            for i in range(1, n + 1):
                fh.write(
                    f"# start gene g{i}\nCTG1\tAUGUSTUS\tgene\t{i * 100}\t{i * 100 + 90}\t1\t+\t.\tg{i}\n"
                )
                length = rng.choice([20, 70, 150])
                prot = "M" + "".join(rng.choice(AA) for _ in range(length))
                if length < 60:
                    fh.write(f"# protein sequence = [{prot}]\n")
                else:
                    chunks = [prot[j : j + 60] for j in range(0, len(prot), 60)]
                    fh.write(f"# protein sequence = [{chunks[0]}\n")
                    for c in chunks[1:-1]:
                        fh.write(f"# {c}\n")
                    fh.write(f"# {chunks[-1]}]\n")
                fh.write(
                    "# Evidence for and against this transcript:\n# % of transcript supported by hints "
                    "(any source): 0\n"
                )
                fh.write(f"# end gene g{i}\n")
    csv_path = tmp_path / f"{region}_data_transformed.csv"
    pd.DataFrame(rows).to_csv(csv_path, index=False)
    return region, csv_path, folder


@pytest.mark.parametrize("seed", range(5))
def test_region_proteins_match_legacy(tmp_path, legacy, seed):
    old = legacy("load_clinker_csv")
    rng = random.Random(seed)
    region, csv_path, folder = region_case(tmp_path, rng)
    cfg = default_config()["interpro"]
    info_old = old.analyze_clinker_results(
        str(csv_path), str(folder), str(tmp_path / "old.fasta"), 0.85, 0.4, 0.6
    )
    info_new = interpro.region_proteins(str(csv_path), str(folder), str(tmp_path / "new.fasta"), cfg)
    assert info_new == info_old
    assert info_new, "the synthetic case must find anchor genes"
    # P2-07/P2-08 are fixed in both (legacy carries the phase 2 fixes)
    assert (tmp_path / "old.fasta").read_text() == (tmp_path / "new.fasta").read_text()
    for rec in SeqIO.parse(str(tmp_path / "new.fasta"), "fasta"):
        assert rec.seq and set(str(rec.seq)) <= set(AA)


def test_single_line_protein_and_no_gene(tmp_path):
    gff3 = tmp_path / "r__GCA_1.1__c__1-9__diver_allele.gff3"
    gff3.write_text(
        "# start gene g1\n# protein sequence = [MSTKLVA]\n# Evidence for and against this "
        "transcript:\n# CDS exons: 0/2\n# end gene g1\n"
    )
    out = tmp_path / "p.fasta"
    info = {
        "genomic_region": "r",
        "assembly_ID": "GCA_1.1",
        "assembly_label": "diver_allele",
        "included_genes": ["no_gene", "g1.t1.cds"],
    }
    interpro.write_proteins(str(tmp_path), info, str(out))
    recs = {r.id: str(r.seq) for r in SeqIO.parse(str(out), "fasta")}
    assert recs == {"r__GCA_1.1__diver_allele__g1": "MSTKLVA"}


def test_genes_between():
    df = pd.DataFrame({"Target_genome": ["A"] * 5, "Target_gene": ["g1", "g2", "g3", "g4", "g2"]})
    assert interpro.genes_between(df, "A", "g1", "g4") == ["g2", "g3"]
    assert interpro.genes_between(df, "A", "g3", "g4") == ["no_gene"]
    assert interpro.genes_between(df, "A", "gX", "g4") == ["no_gene"]


def test_annotation_table_matches_legacy(tmp_path, legacy):
    old = legacy("load_clinker_csv")
    ann = tmp_path / "ann"
    ann.mkdir()
    (ann / "r1_protein.tsv").write_text(
        "r1__GCA_1.1__ref_allele__g2\tm\t100\tPfam\tPF1\tDomA\t1\t50\t1e-9\tT\td\tIPR1\tIprA\tGO:1(InterPro)|GO:2(InterPro)\t-\n"
        "r1__GCA_2.1__diver_allele__g3\tm\t100\tPfam\tPF2\tDomB\t1\t50\t1e-9\tT\td\t-\t-\t-\t-\n"
        "r1__GCA_2.1__diver_allele__g3\tm\t100\tSMART\tS1\tX\t1\t50\t1e-9\tT\td\t-\t-\t-\t-\n"
    )
    (ann / "r2_protein.tsv").write_text("")
    cand = {
        "r1": {
            "GCA_1.1": {
                "assembly_label": "ref_allele",
                "included_genes": ["g2.t1.cds", "g9.t1.cds"],
                "ref_included": "up 0, down 1",
            },
            "GCA_2.1": {
                "assembly_label": "diver_allele",
                "included_genes": ["g3.t1.cds"],
                "ref_included": "up 0, down 1",
            },
            "GCA_3.1": {
                "assembly_label": "diver_allele",
                "included_genes": ["no_gene"],
                "ref_included": "up 0, down 1",
            },
        },
        "r2": {},
    }
    xlsx = tmp_path / "fc.xlsx"
    pd.DataFrame(
        {"genomic_region": ["r1", "r1", "r2"], "RefSeq_genes": ["['AFUA_1']", "['AFUA_2', 'AFUA_3']", "[]"]}
    ).to_excel(xlsx, index=False)
    old.output_annotation_results(
        cand, str(ann), old.build_region_to_genes(str(xlsx)), str(tmp_path / "old.xlsx")
    )
    interpro.annotation_table(
        cand, str(ann), interpro.refseq_genes_by_region(str(xlsx)), str(tmp_path / "new.xlsx")
    )
    pd.testing.assert_frame_equal(pd.read_excel(tmp_path / "old.xlsx"), pd.read_excel(tmp_path / "new.xlsx"))


def _write_table(tmp_path, tag, tsv_lines, cand, xlsx):
    ann = tmp_path / f"ann_{tag}"
    ann.mkdir()
    (ann / "r1_protein.tsv").write_text("".join(tsv_lines))
    out = tmp_path / f"{tag}.xlsx"
    interpro.annotation_table(cand, str(ann), interpro.refseq_genes_by_region(str(xlsx)), str(out))
    return pd.read_excel(out)


def test_annotation_table_independent_of_interproscan_row_order(tmp_path):
    """Same domains listed in another order by InterProScan give the same table, and assemblies with the
    same domains are grouped into one row (domains ordered by position on the protein).
    """

    def line(asm, label, gene, pf, name, start, end):
        return (
            f"r1__{asm}__{label}__{gene}\tm\t500\tPfam\t{pf}\t{name}\t{start}\t{end}\t1e-9\tT\td\t"
            f"IPR{pf}\tIpr{name}\t-\t-\n"
        )

    domains = [
        ("PF1", "DomA", 10, 60),
        ("PF2", "DomB", 100, 180),
        ("PF3", "DomC", 250, 300),
        ("PF1", "DomA", 320, 370),
    ]
    asms = ["GCA_9.1", "GCA_2.1", "GCA_5.1"]
    rows = [line(a, "diver_allele", "g4", *d) for a in asms for d in domains]
    cand = {
        "r1": {
            a: {
                "assembly_label": "diver_allele",
                "included_genes": ["g4.t1.cds"],
                "ref_included": "up 0, down 0",
            }
            for a in asms
        }
    }
    xlsx = tmp_path / "fc.xlsx"
    pd.DataFrame({"genomic_region": ["r1"], "RefSeq_genes": ["['AFUA_1']"]}).to_excel(xlsx, index=False)

    tables = []
    for seed in range(4):
        shuffled = rows[:]
        random.Random(seed).shuffle(shuffled)
        tables.append(_write_table(tmp_path, f"s{seed}", shuffled, cand, xlsx))
    for t in tables[1:]:
        pd.testing.assert_frame_equal(tables[0], t)
    table = tables[0]
    assert len(table) == 1
    assert table.loc[0, "domain_name"] == "['DomA', 'DomB', 'DomC', 'DomA']"
    assert table.loc[0, "assembly_id"] == "['GCA_2.1', 'GCA_5.1', 'GCA_9.1']"
    assert table.loc[0, "assembly_number"] == 3


def insertion_tables():
    """Reference genes g1..g6; the insertion lies between g3 and g4. Reference-group assemblies carry
    g1..g6; divergent assemblies carry two extra genes (i1, i2) between g3 and g4.
    """
    rows = []
    groups = {"ref_allele": ["R1", "R2"], "diver_allele": ["D1", "D2", "D3"]}
    for label, accs in groups.items():
        for acc in accs:
            order = ["g1", "g2", "g3", "g4", "g5", "g6"]
            if label == "diver_allele":
                order = ["g1", "g2", "g3", "i1", "i2", "g4", "g5", "g6"]
            for target in order:
                query = target if target.startswith("g") else "g3"
                ident = 0.99 if target.startswith("g") else 0.1
                rows.append(
                    {
                        "Query_gene": f"{query}.t1",
                        "Target_genome": acc,
                        "Target_label": label,
                        "Target_gene": f"{acc}_{target}",
                        "Identity": ident,
                    }
                )
    df = pd.DataFrame(rows)
    return df[df["Target_label"] == "ref_allele"], df[df["Target_label"] == "diver_allele"]


def test_insertion_between_genes_is_anchored_at_its_neighbours():
    df_ref, df_diver = insertion_tables()
    cfg = dict(default_config()["interpro"])
    # depth rule: the named genes are candidates, anchors are one gene further out
    info = interpro.idiomorph_genes("g3.t1-g4.t1", "g3", "g4", df_ref, df_diver, cfg)
    genes = {i["assembly_ID"]: i["included_genes"] for i in info}
    assert genes["R1"] == ["R1_g3", "R1_g4"]
    assert genes["D1"] == ["D1_g3", "D1_i1", "D1_i2", "D1_g4"]
    # insertion between genes: the named neighbours are the anchors, only the inserted genes are left
    info = interpro.idiomorph_genes(
        "g3.t1-g4.t1", "g3", "g4", df_ref, df_diver, cfg, anchor_at_region_genes=True
    )
    genes = {i["assembly_ID"]: i["included_genes"] for i in info}
    assert genes["R1"] == ["no_gene"] and genes["R2"] == ["no_gene"]
    assert genes["D1"] == ["D1_i1", "D1_i2"]
    assert {i["ref_included"] for i in info} == {"up 0, down 0"}


def test_anchor_search_stops_after_max_tries():
    df_ref, df_diver = insertion_tables()
    # g4 and g5 are made non-conserved: the downstream anchor is g6, the third gene tried from g4
    for df in (df_ref, df_diver):
        df.loc[df["Query_gene"].isin(["g4.t1", "g5.t1"]), "Identity"] = 0.5
    cfg = dict(default_config()["interpro"])
    cfg["max_reference_gene_tries"] = 2
    with pytest.raises(interpro.AnchorNotFound):
        interpro.idiomorph_genes(
            "g3.t1-g4.t1", "g3", "g4", df_ref, df_diver, cfg, anchor_at_region_genes=True
        )
    cfg["max_reference_gene_tries"] = 3
    info = interpro.idiomorph_genes(
        "g3.t1-g4.t1", "g3", "g4", df_ref, df_diver, cfg, anchor_at_region_genes=True
    )
    assert {i["ref_included"] for i in info} == {"up 0, down 2"}


def test_anchor_failures_are_recorded():
    df_ref, df_diver = insertion_tables()
    for df in (df_ref, df_diver):
        df.loc[df["Query_gene"].isin(["g4.t1", "g5.t1", "g6.t1"]), "Identity"] = 0.5
    cfg = dict(default_config()["interpro"], max_reference_gene_tries=5)
    with pytest.raises(interpro.AnchorNotFound) as err:
        interpro.idiomorph_genes(
            "g3.t1-g4.t1", "g3", "g4", df_ref, df_diver, cfg, anchor_at_region_genes=True
        )
    assert [err.value.record] == [
        {"genomic_region": "g3.t1-g4.t1", "failed_side": "downstream", "genes_tried_per_side": 5}
    ]


def test_gene_order_follows_augustus_numbers():
    genes = ["g1000.t1.cds", "g998.t1.cds", "g1001.t1.cds", "g999.t1.cds"]
    assert sorted(genes, key=interpro.gene_order_key) == [
        "g998.t1.cds",
        "g999.t1.cds",
        "g1000.t1.cds",
        "g1001.t1.cds",
    ]


def _anchor_table(query_genes, conserved):
    """Clinker rows: each reference gene hits one gene per assembly; ``conserved`` genes with identity 1."""
    rows = []
    for acc, label in (("GCA_1.1", "ref_allele"), ("GCA_2.1", "diver_allele")):
        for q in query_genes:
            rows.append(
                {
                    "Query_gene": q,
                    "Target_genome": acc,
                    "Target_label": label,
                    "Target_gene": f"{acc}_{q}",
                    "Identity": 1.0 if q in conserved else 0.1,
                }
            )
    df = pd.DataFrame(rows)
    return df[df["Target_label"] == "ref_allele"], df[df["Target_label"] == "diver_allele"]


def test_anchor_search_crosses_a_digit_boundary():
    """Region g1000; upstream the next gene is g999 (text order would try g1001 first, a downstream gene)."""
    genes = ["g997.t1.cds", "g998.t1.cds", "g999.t1.cds", "g1000.t1.cds", "g1001.t1.cds", "g1002.t1.cds"]
    df_ref, df_div = _anchor_table(genes, {"g999.t1.cds", "g1001.t1.cds"})
    up_ref, _, tries = interpro.search_anchor_gene("g1000", df_ref, df_div, "upstream", 0.6, 0.85, 0.4)
    assert up_ref == {"GCA_1.1": "GCA_1.1_g999.t1.cds"} and tries == 1
    down_ref, _, tries = interpro.search_anchor_gene("g1000", df_ref, df_div, "downstream", 0.6, 0.85, 0.4)
    assert down_ref == {"GCA_1.1": "GCA_1.1_g1001.t1.cds"} and tries == 1


def test_anchor_search_matches_the_whole_gene_name():
    """Region gene g12 must not be found as g120 (substring); a missing gene gives no anchor."""
    genes = ["g11.t1.cds", "g12.t1.cds", "g13.t1.cds", "g120.t1.cds", "g121.t1.cds"]
    df_ref, df_div = _anchor_table(genes, {"g13.t1.cds", "g121.t1.cds"})
    down_ref, _, _ = interpro.search_anchor_gene("g12", df_ref, df_div, "downstream", 0.6, 0.85, 0.4)
    assert down_ref == {"GCA_1.1": "GCA_1.1_g13.t1.cds"}
    assert interpro.search_anchor_gene("g5", df_ref, df_div, "downstream", 0.6, 0.85, 0.4) is None
    assert interpro.count_similar_genes(df_ref, "g12.t1.cds", 0.0) == {"GCA_1.1": "GCA_1.1_g12.t1.cds"}
