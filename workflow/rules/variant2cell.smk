rule build_variant2cell_long_table:
    input:
        summary=sample_summary,
        candidates=f"{candidate_dir}/{{sample}}.candidate_somatic_variants.vcf"
    output:
        long=f"{variant2cell_dir}/{{sample}}.VariantCellLong.tsv.gz"
    params:
        min_depth=config["Tracing"]["min_cell_depth_for_wildtype"],
        min_alt=config["Tracing"]["min_cell_alt_count_for_mutated"],
        min_vaf=config["Tracing"]["min_cell_vaf_for_mutated"],
        missing=config["Tracing"]["missing_value"]
    conda:
        "../envs/python.yaml"
    shell:
        r"""
        python workflow/scripts/build_variant_cell_table.py \
          --sample-summary {input.summary} \
          --sample-id {wildcards.sample} \
          --variant-vcf {input.candidates} \
          --alt-only True \
          --output {output.long} \
          --min-cell-depth {params.min_depth} \
          --min-cell-alt-count {params.min_alt} \
          --min-cell-vaf {params.min_vaf} \
          --missing-value {params.missing}
        """
