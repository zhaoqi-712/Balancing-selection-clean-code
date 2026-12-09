"""All file locations of a run. The layout is the same as in the thesis code, so outputs can be
compared file by file with the phase 2 baseline."""
from __future__ import annotations

import os
from dataclasses import dataclass


@dataclass(frozen=True)
class Paths:
    main: str
    assembly_dir: str
    ref_dir: str
    ref_assembly: str
    ref_fai: str
    gff_refseq: str
    gff_refseq_filtered: str
    gff_augustus: str
    gff3_augustus: str
    gff_augustus_filtered: str
    id_dict: str
    bam_dir: str
    bam: str
    depth_dir: str
    depth_tmp: str
    base_depth: str
    gene_depth: str
    region_depth: str
    temp_dir: str
    summary_json: str
    results: str
    region_genes_csv: str
    dropped_regions_tsv: str
    final_candidates_xlsx: str
    go_dir: str
    refseq_candidates_txt: str
    statistics: str
    seq_visualization: str
    clinker_results: str
    seq_interpro: str
    interpro_dir: str
    clinker_data: str
    clinker_transformed: str
    protein_dir: str
    interpro_annotation_dir: str
    interpro_xlsx: str
    assembly_annotation_cache: str
    state_dir: str
    log_dir: str

    @classmethod
    def from_config(cls, cfg: dict) -> "Paths":
        species = cfg["species"]
        ref = cfg["reference_genome"]
        ann = cfg["annotation"]
        main = os.path.join(cfg["base_path"], species)
        ref_dir = f"{main}/reference_genome"
        ref_assembly = f"{ref_dir}/{ref}_genomic.fna"
        gff_refseq = f"{ref_dir}/{ref}_genomic.gff"
        gff_augustus = f"{ref_dir}/{ref}_genomic_AUGUSTUS.gff"
        results = f"{main}/results"
        seq_visualization = f"{main}/extract_sequences/clinker_visualization"
        interpro_dir = f"{main}/interpro_analysis"
        protein_dir = f"{seq_visualization}/protein_extraction"
        return cls(
            main=main,
            assembly_dir=f"{main}/genome_assemblies",
            ref_dir=ref_dir,
            ref_assembly=ref_assembly,
            ref_fai=f"{ref_assembly}.fai",
            gff_refseq=gff_refseq,
            gff_refseq_filtered=f"{gff_refseq[:-4]}_{ann['type_ref']}.gff",
            gff_augustus=gff_augustus,
            gff3_augustus=f"{ref_dir}/{ref}_genomic_AUGUSTUS.gff3",
            gff_augustus_filtered=f"{gff_augustus[:-4]}_{ann['type_augustus']}.gff",
            id_dict=f"{ref_dir}/{ref}_id_dict.csv",
            bam_dir=f"{main}/alignment",
            bam=f"{main}/alignment/alignment_{species}.sorted.bam",
            depth_dir=f"{main}/depth_calculation",
            depth_tmp=f"{main}/depth_calculation/tmp",
            base_depth=f"{main}/depth_calculation/tmp/single_nucleotides_depth.txt",
            gene_depth=f"{main}/depth_calculation/mean_depth_gene.txt",
            region_depth=f"{main}/depth_calculation/mean_depth_region.txt",
            temp_dir=f"{main}/temp",
            summary_json=f"{main}/temp/candidate_data_summary.json",
            results=results,
            region_genes_csv=f"{results}/genomic_region_genes.csv",
            dropped_regions_tsv=f"{results}/dropped_candidate_regions.tsv",
            final_candidates_xlsx=f"{results}/{species}_final_candidates.xlsx",
            go_dir=f"{main}/go_analysis",
            refseq_candidates_txt=f"{main}/go_analysis/all_candidate_genes.txt",
            statistics=f"{main}/statistics_data",
            seq_visualization=seq_visualization,
            clinker_results=f"{results}/clinker_results",
            seq_interpro=f"{main}/extract_sequences/clinker_interpro",
            interpro_dir=interpro_dir,
            clinker_data=f"{interpro_dir}/clinker_comparison",
            clinker_transformed=f"{interpro_dir}/transformed_clinker_data",
            protein_dir=protein_dir,
            interpro_annotation_dir=f"{protein_dir}/interpro_annotation",
            interpro_xlsx=f"{results}/interpro_annotation.xlsx",
            assembly_annotation_cache=f"{main}/assembly_annotations",
            state_dir=f"{main}/.balsel",
            log_dir=f"{main}/logs",
        )
