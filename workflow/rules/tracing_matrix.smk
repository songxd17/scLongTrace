rule build_tracing_matrices:
    input:
        somatic=high_confidence_tsv,
        per_cell=config["Input"]["per_cell_counts_tsv"]
    output:
        alt=alt_matrix,
        dp=dp_matrix,
        vaf=vaf_matrix,
        binary=binary_matrix
    params:
        outdir=matrix_dir,
        sample=sample_id,
        min_depth=config["Tracing"]["min_cell_depth_for_wildtype"],
        min_alt=config["Tracing"]["min_cell_alt_count_for_mutated"],
        min_vaf=config["Tracing"]["min_cell_vaf_for_mutated"],
        missing=config["Tracing"]["missing_value"]
    conda:
        "../envs/python.yaml"
    shell:
        r"""
        python workflow/scripts/build_tracing_matrices.py \
          --somatic {input.somatic} \
          --per-cell-counts {input.per_cell} \
          --outdir {params.outdir} \
          --sample-id {params.sample} \
          --min-cell-depth {params.min_depth} \
          --min-cell-alt-count {params.min_alt} \
          --min-cell-vaf {params.min_vaf} \
          --missing-value {params.missing}
        """
