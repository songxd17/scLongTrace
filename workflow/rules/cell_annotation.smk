rule annotate_cell_clones:
    input:
        cells=lambda wc: active_cell_clone_assignment(wc.sample),
        clones=lambda wc: active_variant_clone_summary(wc.sample)
    output:
        annotated=f"{annotation_dir}/{{sample}}.CellCloneAnnotation.tsv",
        clones=f"{annotation_dir}/{{sample}}.VariantDefinedClones.annotated.tsv"
    params:
        annotation=cell_type_annotation,
        cancer_cell_types=config["CellType"].get("cancer_cell_types", "PAAD"),
        cancer_fraction=config["CellType"]["cancer_enriched_fraction"],
        min_clone_cells=config["CellType"]["min_clone_cells"]
    conda:
        "../envs/python.yaml"
    shell:
        r"""
        python workflow/scripts/annotate_clones_with_celltype.py \
          --sample-id {wildcards.sample} \
          --cell-clones {input.cells} \
          --clone-summary {input.clones} \
          --cell-type-annotation "{params.annotation}" \
          --annotated-cells {output.annotated} \
          --annotated-clones {output.clones} \
          --cancer-enriched-fraction {params.cancer_fraction} \
          --min-clone-cells {params.min_clone_cells} \
          --cancer-cell-types "{params.cancer_cell_types}"
        """
