"""End-to-end run of balsel on a small synthetic data set with the real external tools (minimap2,
samtools, bedtools, AUGUSTUS, clinker), compared file by file with the thesis code run on the same inputs.

The download and reference annotation steps are replaced by prepared files (no network; AUGUSTUS
finds few genes on random sequence, so the "AUGUSTUS" reference annotation is written by the test).
InterProScan is not run. Skipped when a tool is missing.
"""

import json
import os
import random
import shutil
from pathlib import Path

import pytest

from balsel import pipeline
from balsel.config import load_config

TOOLS = ["minimap2", "samtools", "bedtools", "augustus", "clinker"]
pytestmark = pytest.mark.skipif(
    any(shutil.which(t) is None for t in TOOLS),
    reason="needs minimap2, samtools, bedtools, augustus and clinker on PATH",
)

REF = "GCF_000000001.1"
SPECIES = "testus"
N_ASM = 10


def rand_seq(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def mutate(rng, seq, rate=0.002):
    out = []
    for base in seq:
        r = rng.random()
        if r < rate:
            out.append(rng.choice("ACGT"))
        elif r < rate * 1.2:
            continue
        else:
            out.append(base)
    return "".join(out)


def build_inputs(base, rng):
    """Reference with 2 chromosomes of 60 genes each; 3 "balanced" regions where 4-6 assemblies carry a
    different (random) idiomorph; assemblies are mutated copies split into a few contigs.
    """
    main = base / SPECIES
    ref_dir = main / "reference_genome"
    asm_dir = main / "genome_assemblies"
    for d in (ref_dir, asm_dir, base / "genome_accessions"):
        d.mkdir(parents=True, exist_ok=True)
    chroms, genes = {}, {}
    for c in ("NC_000001.1", "NC_000002.1"):
        pos, gl = 1000, []
        for _ in range(60):
            length = rng.randint(800, 1800)
            gl.append((pos, pos + length))
            pos += length + rng.randint(400, 1200)
        chroms[c] = rand_seq(rng, pos + 2000)
        genes[c] = gl
    # balanced regions: (chrom, first gene index, last gene index)
    regions = [("NC_000001.1", 15, 16), ("NC_000001.1", 40, 40), ("NC_000002.1", 25, 27)]
    accs = [f"GCA_{900000000 + i}.1" for i in range(N_ASM)]
    carriers = {r: set(rng.sample(accs, rng.randint(4, 6))) for r in regions}

    with open(ref_dir / f"{REF}_genomic.fna", "w") as fh:
        for c, s in chroms.items():
            fh.write(f">{c} test chromosome\n{s}\n")
    with open(ref_dir / f"{REF}_genomic.gff", "w") as fh:
        fh.write("##gff-version 3\n")
        n = 0
        for c, gl in genes.items():
            for s, e in gl:
                n += 1
                tag = f"TST_{n:05d}"
                fh.write(f"{c}\tRefSeq\tgene\t{s}\t{e}\t.\t+\t.\tID=gene-{tag};locus_tag={tag}\n")
                fh.write(
                    f"{c}\tRefSeq\tmRNA\t{s}\t{e}\t.\t+\t.\tID=rna-XM_{n}.1;Parent=gene-{tag};"
                    f"locus_tag={tag};product=protein {n}\n"
                )
                fh.write(
                    f"{c}\tRefSeq\tCDS\t{s}\t{e}\t.\t+\t0\tID=cds-XP_{n}.1;Parent=rna-XM_{n}.1;"
                    f"locus_tag={tag};protein_id=XP_{n}.1\n"
                )
    g = 0
    with (
        open(ref_dir / f"{REF}_genomic_AUGUSTUS.gff", "w") as gff,
        open(ref_dir / f"{REF}_genomic_AUGUSTUS.gff3", "w") as gff3,
    ):
        gff3.write("##gff-version 3\n")
        for c, gl in genes.items():
            for s, e in gl:
                g += 1
                gff.write(f"{c}\tAUGUSTUS\tgene\t{s}\t{e}\t0.9\t+\t.\tg{g}\n")
                gff.write(f"{c}\tAUGUSTUS\ttranscript\t{s}\t{e}\t0.9\t+\t.\tg{g}.t1\n")
                gff3.write(f"{c}\tAUGUSTUS\tgene\t{s}\t{e}\t0.9\t+\t.\tID=g{g};\n")
                gff3.write(f"{c}\tAUGUSTUS\tmRNA\t{s}\t{e}\t0.9\t+\t.\tID=g{g}.t1;Parent=g{g}\n")

    for acc in accs:
        prefix = f"{acc}_{acc}_ASM{acc[4:13]}v1_"
        path = asm_dir / f"{prefix}genomic.fna"
        with open(path, "w") as fh:
            for c, s in chroms.items():
                seq = s
                for rc, gi, gj in regions:
                    if rc == c and acc in carriers[(rc, gi, gj)]:
                        a, b = genes[c][gi][0] - 200, genes[c][gj][1] + 200
                        seq = seq[:a] + rand_seq(random.Random(f"{rc}-{gi}"), b - a + 300) + seq[b:]
                seq = mutate(rng, seq)
                cut = rng.randint(len(seq) // 3, 2 * len(seq) // 3) if rng.random() < 0.3 else None
                parts = [seq] if cut is None else [seq[:cut], seq[cut:]]
                for k, part in enumerate(parts):
                    fh.write(f">{prefix}CM{acc[4:13]}{c[-3]}{k}.1 contig\n{part}\n")
    (base / "genome_accessions" / f"{SPECIES}.txt").write_text("\n".join(accs) + "\n")
    return accs


def mark_done(cfg, names):
    p = pipeline.Paths.from_config(cfg)
    os.makedirs(p.state_dir, exist_ok=True)
    for step in pipeline.STEPS:
        if step.name in names:
            with open(os.path.join(p.state_dir, f"{step.name}.json"), "w") as fh:
                json.dump({"fingerprint": pipeline.step_fingerprint(step, cfg)}, fh)


def run_legacy(cfg, main):
    """The thesis code, steps 2-4 of run_analysis.run_whole_analysis, on the same files."""
    import random as _r
    import subprocess

    from analyze_position import analyze_all_candidate_position, load_json, save_json
    from depth_calculation import calculate_depth_all
    from load_reference import (
        create_ID_dictionary,
        csv_to_dict,
        load_annotation_augustus,
        load_annotation_refseq,
    )
    from make_outputs import extract_candidates, extract_sequences, find_region_gene
    from merge_region import process_data_augustus, process_merging
    from prepare_alignment import align_assemblies_to_reference, extract_annotations
    from sta_summary import prepare_statistic_data
    from visualization_clinker import run_clinker_visualization

    ref_path = f"{main}/reference_genome"
    ref_assembly = f"{ref_path}/{REF}_genomic.fna"
    gff_refseq = f"{ref_path}/{REF}_genomic.gff"
    gff_refseq_f = extract_annotations(gff_refseq, f"{gff_refseq[:-4]}_mRNA.gff", "mRNA", None)
    gff_aug = f"{ref_path}/{REF}_genomic_AUGUSTUS.gff"
    gff_aug_f = extract_annotations(gff_aug, f"{gff_aug[:-4]}_transcript.gff", "transcript", None)
    subprocess.run(["samtools", "faidx", ref_assembly], check=True)
    assembly_list = cfg["assembly_list"]
    bam = f"{main}/alignment/alignment_{SPECIES}.sorted.bam"
    align_assemblies_to_reference(
        assembly_list, ref_assembly, f"{main}/genome_assemblies", f"{main}/alignment", bam
    )
    n = N_ASM
    lower, upper = n * 0.2, n * 0.8
    calculate_depth_all(
        f"{main}/depth_calculation/mean_depth_gene.txt",
        f"{main}/depth_calculation/mean_depth_region.txt",
        bam,
        main,
        gff_aug_f,
        lower,
        upper,
        "2",
        200,
    )
    ann_ref, _ = load_annotation_refseq(gff_refseq_f, "locus_tag", "mRNA")
    ann_aug, ann_aug_dict = load_annotation_augustus(gff_aug_f, "gene_id", "transcript")
    create_ID_dictionary(gff_refseq, f"{ref_path}/{REF}_id_dict.csv", "locus_tag", "CDS")
    cds = csv_to_dict(f"{ref_path}/{REF}_id_dict.csv", "gene_id", "protein_id")
    gene_depth = process_data_augustus(f"{main}/depth_calculation/mean_depth_gene.txt", "gene_id")
    cand_data, cand_merge = process_merging(
        f"{main}/depth_calculation/mean_depth_region.txt", "gene_id", lower, upper, ann_aug_dict, 300, 100
    )
    summary = analyze_all_candidate_position(
        cand_merge, ann_aug, gene_depth, bam, assembly_list, 5, 5, lower, n * 0.3, "mRNA"
    )
    save_json(summary, f"{main}/temp/candidate_data_summary.json")
    summary = load_json(f"{main}/temp/candidate_data_summary.json")
    os.makedirs(f"{main}/results", exist_ok=True)
    os.makedirs(f"{main}/go_analysis", exist_ok=True)
    find_region_gene(
        summary,
        ann_ref,
        ann_aug,
        f"{main}/results/genomic_region_genes.csv",
        f"{main}/go_analysis/all_candidate_genes.txt",
    )
    extract_candidates(
        summary,
        f"{main}/results/{SPECIES}_final_candidates.xlsx",
        cand_data,
        n,
        ann_ref,
        cds,
        f"{ref_assembly}.fai",
    )
    os.makedirs(f"{main}/statistics_data", exist_ok=True)
    prepare_statistic_data(
        f"{main}/depth_calculation/tmp/single_nucleotides_depth.txt",
        f"{main}/statistics_data",
        f"{main}/depth_calculation/mean_depth_region.txt",
        f"{main}/depth_calculation/mean_depth_gene.txt",
        f"{main}/results/{SPECIES}_final_candidates.xlsx",
        f"{main}/results/genomic_region_genes.csv",
        assembly_list,
        f"{main}/go_analysis/all_candidate_genes.txt",
    )
    _r.seed(42)
    extract_sequences(
        summary,
        REF,
        gff_refseq,
        f"{ref_path}/{REF}_genomic_AUGUSTUS.gff3",
        f"{main}/extract_sequences/clinker_visualization",
        5000,
        ref_assembly,
        f"{main}/genome_assemblies",
        7,
        cfg["augustus_species"],
    )
    run_clinker_visualization(
        f"{main}/extract_sequences/clinker_visualization", f"{main}/results/clinker_results", "0.3"
    )
    return summary


def tree(root, skip=()):
    out = {}
    for d, _, files in os.walk(root):
        for f in files:
            rel = os.path.relpath(os.path.join(d, f), root)
            if not rel.startswith(skip):
                out[rel] = os.path.join(d, f)
    return out


@pytest.mark.parametrize("augustus_workers", [1, 4])
def test_small_pipeline_matches_legacy(tmp_path, augustus_workers):
    """augustus.workers = 4 runs AUGUSTUS on several extracted sequences at the same time; the output
    must still match the thesis code file by file.
    """
    if os.sys.flags.hash_randomization:
        pytest.skip("run pytest with PYTHONHASHSEED=0 (set() order feeds the random draws)")
    rng = random.Random(11)
    new_base, old_base = tmp_path / "new", tmp_path / "old"
    build_inputs(new_base, rng)
    shutil.copytree(new_base, old_base)

    cfg_file = tmp_path / "cfg.yml"
    cfg_file.write_text(
        f"species: {SPECIES}\nreference_genome: {REF}\naugustus_species: aspergillus_fumigatus\n"
        f"base_path: {new_base}\ninterpro: {{enabled: false}}\n"
        f"augustus: {{workers: {augustus_workers}}}\n"
    )
    cfg = load_config(str(cfg_file))
    mark_done(cfg, {"download"})
    # annotate_reference: AUGUSTUS output files exist already, so only faidx and filtering run
    report = dict(pipeline.run_pipeline(cfg))
    assert report["download"] == "skipped" and report["clinker_plots"] == "ran"
    # resume: a second run finds every step done
    assert {status for _, status in pipeline.run_pipeline(cfg)} == {"skipped", "disabled"}

    old_cfg = dict(
        cfg, base_path=str(old_base), assembly_list=str(old_base / "genome_accessions" / f"{SPECIES}.txt")
    )
    summary = run_legacy(old_cfg, str(old_base / SPECIES))
    assert len(summary) >= 2, "synthetic data should give candidate regions"

    new_files = tree(new_base / SPECIES, skip=(".balsel", "logs", "results/clinker_results"))
    old_files = tree(old_base / SPECIES, skip=("results/clinker_results",))
    # files added by the refactor (not written by the thesis code)
    assert set(new_files) - set(old_files) == {"results/dropped_candidate_regions.tsv"}
    assert set(old_files) <= set(new_files)
    new_files = {rel: path for rel, path in new_files.items() if rel in old_files}

    import pandas as pd
    import pysam

    def content(path, base):
        """File content with the run folder replaced (AUGUSTUS and the BAM header record paths)."""
        if path.endswith(".bam"):
            return "\n".join(pysam.view(path).splitlines())
        if path.endswith(".bai"):
            return ""
        with open(path, "rb") as fh:
            return fh.read().replace(str(base).encode(), b"<BASE>")

    different = [
        rel
        for rel in sorted(new_files)
        if not rel.endswith(".xlsx")
        and content(new_files[rel], new_base) != content(old_files[rel], old_base)
    ]
    # P2-R4 (approved): gene lists use interval overlap and are written sorted, so they may only gain genes
    gene_lists = {"go_analysis/all_candidate_genes.txt", "statistics_data/all_candidate_genes.txt"}
    for rel in gene_lists & set(different):
        old_genes = set(Path(old_files[rel]).read_text().split())
        new_genes = set(Path(new_files[rel]).read_text().split())
        assert old_genes <= new_genes, rel
    region_tables = {"results/genomic_region_genes.csv", "statistics_data/genomic_region_genes.csv"}
    for rel in region_tables & set(different):
        old_df, new_df = pd.read_csv(old_files[rel]), pd.read_csv(new_files[rel])
        assert list(old_df["genomic_region"]) == list(new_df["genomic_region"]), rel
        for col in ("RefSeq_genes", "Augustus_genes"):
            for o, n_ in zip(old_df[col].fillna(""), new_df[col].fillna(""), strict=True):
                assert set(o.split("|")) - {""} <= set(n_.split("|")) - {""}, rel
    assert [rel for rel in different if rel not in gene_lists | region_tables] == []
    for rel in (
        f"results/{SPECIES}_final_candidates.xlsx",
        f"statistics_data/{SPECIES}_final_candidates.xlsx",
    ):
        pd.testing.assert_frame_equal(pd.read_excel(new_files[rel]), pd.read_excel(old_files[rel]))
    assert sorted(os.listdir(new_base / SPECIES / "results" / "clinker_results")) == sorted(
        os.listdir(old_base / SPECIES / "results" / "clinker_results")
    )
