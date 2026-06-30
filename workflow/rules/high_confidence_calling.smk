rule high_confidence_somatic_calling:
    input:
        candidates=f"{candidate_dir}/{{sample}}.candidate_somatic_variants.tsv",
        per_cell=f"{variant2cell_dir}/{{sample}}.VariantCellLong.tsv.gz"
    output:
        tsv=f"{highconf_dir}/{{sample}}.high_confidence_somatic.tsv"
    params:
        min_total_depth=config["Filtering"]["min_total_depth"],
        min_total_alt=config["Filtering"]["min_total_alt_count"],
        min_support_cells=config["Filtering"]["min_support_cells"],
        min_support_cell_alt=config["Filtering"]["min_support_cell_alt_count"],
        min_support_cell_vaf=config["Filtering"]["min_support_cell_vaf"],
        max_blood_vaf=config["Filtering"]["max_final_blood_vaf"],
        exclude_rna_editing_like=config["Filtering"].get("exclude_rna_editing_like", True),
        cluster_window_bp=config["Filtering"].get("cluster_window_bp", 20),
        max_cluster_variants=config["Filtering"].get("max_variants_per_cluster_window", 3)
    conda:
        "../envs/python.yaml"
    shell:
        r"""
        python workflow/scripts/high_confidence_somatic.py \
          --candidates {input.candidates} \
          --per-cell-counts {input.per_cell} \
          --output {output.tsv} \
          --min-total-depth {params.min_total_depth} \
          --min-total-alt-count {params.min_total_alt} \
          --min-support-cells {params.min_support_cells} \
          --min-support-cell-alt-count {params.min_support_cell_alt} \
          --min-support-cell-vaf {params.min_support_cell_vaf} \
          --max-blood-vaf {params.max_blood_vaf} \
          --exclude-rna-editing-like {params.exclude_rna_editing_like} \
          --cluster-window-bp {params.cluster_window_bp} \
          --max-variants-per-cluster-window {params.max_cluster_variants}
        """
