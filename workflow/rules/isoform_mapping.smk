rule map_isoform_positive_cells:
    input:
        annotated=f"{annotation_dir}/{{sample}}.CellCloneAnnotation.tsv"
    output:
        positive=f"{isoform_dir}/{{sample}}.IsoformPositiveCells.tsv"
    params:
        isoforms=lambda wc: sample_isoform_expression(wc.sample),
        min_signal=config["Isoform"].get("min_isoform_signal", config["Isoform"].get("min_isoform_reads", 1)),
        novel_only=config["Isoform"]["novel_only"]
    conda:
        "../envs/python.yaml"
    shell:
        r"""
        python workflow/scripts/map_isoform_positive_cells.py \
          --sample-id {wildcards.sample} \
          --cell-annotation {input.annotated} \
          --isoform-expression "{params.isoforms}" \
          --output {output.positive} \
          --min-isoform-signal {params.min_signal} \
          --novel-only {params.novel_only}
        """
