rule test_isoform_clone_enrichment:
    input:
        annotated=f"{annotation_dir}/{{sample}}.CellCloneAnnotation.tsv",
        clones=f"{annotation_dir}/{{sample}}.VariantDefinedClones.annotated.tsv",
        positive=f"{isoform_dir}/{{sample}}.IsoformPositiveCells.tsv"
    output:
        traceable=f"{enrichment_dir}/{{sample}}.TraceableNovelIsoforms.tsv",
        variants=f"{enrichment_dir}/{{sample}}.IsoformTracingVariants.tsv"
    params:
        min_positive_cells=config["Isoform"]["min_positive_cells"],
        fdr_cutoff=config["Isoform"]["fdr_cutoff"]
    conda:
        "../envs/python.yaml"
    shell:
        r"""
        python workflow/scripts/test_isoform_clone_enrichment.py \
          --sample-id {wildcards.sample} \
          --cell-annotation {input.annotated} \
          --clone-summary {input.clones} \
          --isoform-positive-cells {input.positive} \
          --traceable-output {output.traceable} \
          --variant-output {output.variants} \
          --min-positive-cells {params.min_positive_cells} \
          --fdr-cutoff {params.fdr_cutoff}
        """

rule merge_cohort_traceable_isoforms:
    input:
        traceable_isoforms
    output:
        cohort_traceable_isoforms
    conda:
        "../envs/python.yaml"
    shell:
        r"""
        python workflow/scripts/merge_tsv.py \
          --output {output} \
          {input}
        """
