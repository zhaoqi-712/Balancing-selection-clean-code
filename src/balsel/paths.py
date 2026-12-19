"""All file locations of a run. The layout is the same as in the thesis code, so outputs can be
compared file by file with the phase 2 baseline.
"""

from __future__ import annotations

import os
from dataclasses import dataclass, replace


@dataclass(frozen=True)
class Paths:
    """All file and folder locations of one run, below ``<base_path>/<species>/``.

    The layout is the same as in the thesis code, so outputs can be compared file by file with the phase 2
    baseline. Build it with ``Paths.from_config``.
    """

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
    state_dir: str
    log_dir: str
    insertion_dir: str
    insertion_breakpoints: str
    insertion_sites: str

    def insertion(self) -> Paths:
        """The same run with the outputs of the insertion analysis (``insertions.enabled``) under ``<main>/insertions/``.

        Shared inputs (assemblies, reference, BAM, depth) stay where they are; everything from the candidate regions
        on (summary, results, sequences, clinker, InterPro, the random state) gets its own folder, so the depth
        results are never overwritten.

        Returns:
            A new ``Paths``.
        """
        sub = os.path.join(self.main, "insertions")
        shared = {
            "main",
            "assembly_dir",
            "ref_dir",
            "ref_assembly",
            "ref_fai",
            "gff_refseq",
            "gff_refseq_filtered",
            "gff_augustus",
            "gff3_augustus",
            "gff_augustus_filtered",
            "id_dict",
            "bam_dir",
            "bam",
            "depth_dir",
            "depth_tmp",
            "base_depth",
            "gene_depth",
            "region_depth",
            "log_dir",
            "insertion_dir",
            "insertion_breakpoints",
            "insertion_sites",
        }
        moved = {}
        for name, value in self.__dict__.items():
            if name in shared:
                continue
            rel = os.path.relpath(value, self.main)
            moved[name] = os.path.join(sub, rel.replace("final_candidates", "final_insertions"))
        return replace(self, **moved)

    @classmethod
    def from_config(cls, cfg: dict) -> Paths:
        """Paths of a run from its settings.

        Args:
            cfg: the run settings from ``config.load_config`` (uses species, base_path, reference_genome and the
                annotation types).

        Returns:
            The ``Paths`` of the run.
        """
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
            state_dir=f"{main}/.balsel",
            log_dir=f"{main}/logs",
            insertion_dir=f"{main}/insertions/insertion_calculation",
            insertion_breakpoints=f"{main}/insertions/insertion_calculation/insertion_breakpoints.txt",
            insertion_sites=f"{main}/insertions/insertion_calculation/insertion_sites.tsv",
        )
