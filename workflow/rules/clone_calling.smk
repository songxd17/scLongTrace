rule call_variant_defined_clones:
    input:
        long=f"{variant2cell_dir}/{{sample}}.VariantCellLong.tsv.gz",
        highconf=f"{highconf_dir}/{{sample}}.high_confidence_somatic.tsv"
    output:
        cells=f"{clone_dir}/{{sample}}.CellCloneAssignment.tsv",
        clones=f"{clone_dir}/{{sample}}.VariantDefinedClones.tsv"
    params:
        all_cells=lambda wc: sample_field(wc.sample, "cell_barcode_file"),
        top_markers=config["CloneCalling"]["top_variant_markers"],
        min_clone_cells=config["CloneCalling"]["min_clone_cells"],
        collapse_small=config["CloneCalling"].get("collapse_small_clones", False)
    conda:
        "../envs/python.yaml"
    shell:
        r"""
        python workflow/scripts/call_simple_variant_clones.py \
          --variant-cell-long {input.long} \
          --high-confidence-variants {input.highconf} \
          --cell-output {output.cells} \
          --clone-output {output.clones} \
          --all-cells "{params.all_cells}" \
          --top-variant-markers {params.top_markers} \
          --min-clone-cells {params.min_clone_cells} \
          --collapse-small-clones {params.collapse_small}
        """
