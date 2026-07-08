def bnpc_pair(value, default):
    if value is None:
        value = default
    if isinstance(value, (list, tuple)):
        return " ".join(str(item) for item in value)
    return str(value).strip().strip("[]").replace(",", " ")


rule rank_bnpc_informative_variants:
    input:
        long=f"{variant2cell_dir}/{{sample}}.VariantCellLong.tsv.gz",
        highconf=f"{highconf_dir}/{{sample}}.high_confidence_somatic.tsv",
        summary=sample_summary,
        all_cells=lambda wc: sample_field(wc.sample, "cell_barcode_file")
    output:
        ranked=f"{bnpc_dir}/input/{{sample}}.InformativeVariants.tsv"
    params:
        annotation=cell_type_annotation,
        cancer_cell_types=config["CellType"].get("cancer_cell_types", "PAAD"),
        max_variants=config.get("InformativeVariants", {}).get(
            "max_variants",
            config.get("BnpC", {}).get("max_variants", 200),
        ),
        paad_fraction=config.get("BnpC", {}).get("paad_marker_fraction", 0.6),
        min_cells=config.get("BnpC", {}).get("min_cells_per_mut", 5),
        max_fraction=config.get("BnpC", {}).get("max_mutated_fraction", 0.25),
        min_total_alt=config.get("BnpC", {}).get("min_total_alt_count", 5),
        min_alt2=config.get("BnpC", {}).get("min_cells_alt_ge2", 1),
        min_paad_cells=config.get("BnpC", {}).get("min_paad_mutated_cells", 2),
        min_paad_enrichment=config.get("BnpC", {}).get("min_paad_enrichment", 1.5),
        min_cell_depth=config["Tracing"]["min_cell_depth_for_wildtype"],
        min_paad_covered=config.get("BnpC", {}).get("min_paad_covered_cells", 20),
        min_non_paad_covered=config.get("BnpC", {}).get("min_non_paad_covered_cells", 20),
        min_covered=config.get("BnpC", {}).get("min_covered_cells", 20),
        min_covered_mutated=config.get("BnpC", {}).get("min_covered_mutated_cells", 2),
        max_covered_mut_rate=config.get("BnpC", {}).get("max_covered_mutation_rate", 0.7),
        max_non_paad_mut_rate=config.get("BnpC", {}).get("max_non_paad_mutation_rate", 0.5),
        min_paad_rate_diff=config.get("BnpC", {}).get("min_paad_rate_difference", 0.05),
        paad_hard_filter=config.get("BnpC", {}).get("paad_hard_filter", False),
        paad_weight=config.get("BnpC", {}).get("paad_weight", 1.5)
    conda:
        "../envs/python.yaml"
    shell:
        r"""
        python workflow/scripts/rank_informative_variants.py \
          --variant-cell-long {input.long} \
          --high-confidence-variants {input.highconf} \
          --sample-summary {input.summary} \
          --all-cells {input.all_cells} \
          --cell-type-annotation "{params.annotation}" \
          --sample-id {wildcards.sample} \
          --output {output.ranked} \
          --cancer-cell-types "{params.cancer_cell_types}" \
          --max-variants {params.max_variants} \
          --paad-marker-fraction {params.paad_fraction} \
          --min-mutated-cells {params.min_cells} \
          --max-mutated-fraction {params.max_fraction} \
          --min-total-alt-count {params.min_total_alt} \
          --min-cells-alt-ge2 {params.min_alt2} \
          --min-paad-mutated-cells {params.min_paad_cells} \
          --min-paad-enrichment {params.min_paad_enrichment} \
          --min-cell-depth {params.min_cell_depth} \
          --min-paad-covered-cells {params.min_paad_covered} \
          --min-non-paad-covered-cells {params.min_non_paad_covered} \
          --min-covered-cells {params.min_covered} \
          --min-covered-mutated-cells {params.min_covered_mutated} \
          --max-covered-mutation-rate {params.max_covered_mut_rate} \
          --max-non-paad-mutation-rate {params.max_non_paad_mut_rate} \
          --min-paad-rate-difference {params.min_paad_rate_diff} \
          --paad-hard-filter {params.paad_hard_filter} \
          --paad-weight {params.paad_weight}
        """


rule prepare_bnpc_input:
    input:
        summary=sample_summary,
        ranked=f"{bnpc_dir}/input/{{sample}}.InformativeVariants.tsv"
    output:
        binary=f"{bnpc_dir}/input/{{sample}}.BinaryMatrix.tsv",
        vaf=f"{bnpc_dir}/input/{{sample}}.VAFMatrix.tsv",
        barcodes=f"{bnpc_dir}/input/{{sample}}.Barcodes.tsv",
        variants=f"{bnpc_dir}/input/{{sample}}.VariantSummary.tsv"
    params:
        cell_type_annotation=cell_type_annotation,
        cell_scope=config.get("BnpC", {}).get("cell_scope", "annotated"),
        cancer_cell_types=config["CellType"].get("cancer_cell_types", "PAAD"),
        min_cell_depth=config["Tracing"]["min_cell_depth_for_wildtype"],
        min_cell_alt=config["Tracing"]["min_cell_alt_count_for_mutated"],
        min_cell_vaf=config["Tracing"]["min_cell_vaf_for_mutated"],
        min_pos_cov=config.get("BnpC", {}).get("min_pos_cov", 3),
        missing=config.get("BnpC", {}).get("missing_value", 3)
    conda:
        "../envs/python.yaml"
    shell:
        r"""
        python workflow/scripts/prepare_bnpc_input.py \
          --sample-summary {input.summary} \
          --sample-id {wildcards.sample} \
          --ranked-variants {input.ranked} \
          --cell-type-annotation "{params.cell_type_annotation}" \
          --binary-output {output.binary} \
          --vaf-output {output.vaf} \
          --barcodes-output {output.barcodes} \
          --variant-summary-output {output.variants} \
          --cell-scope {params.cell_scope} \
          --cancer-cell-types "{params.cancer_cell_types}" \
          --min-cell-depth {params.min_cell_depth} \
          --min-cell-alt-count {params.min_cell_alt} \
          --min-cell-vaf {params.min_cell_vaf} \
          --min-pos-cov {params.min_pos_cov} \
          --missing-value {params.missing}
        """


rule run_bnpc_clustering:
    input:
        binary=f"{bnpc_dir}/input/{{sample}}.BinaryMatrix.tsv",
        barcodes=f"{bnpc_dir}/input/{{sample}}.Barcodes.tsv"
    output:
        assignment=f"{bnpc_dir}/output/{{sample}}/assignment.txt",
        pdf=f"{bnpc_dir}/output/{{sample}}/genoCluster_posterior_mean_raw.pdf"
    params:
        command=config.get("BnpC", {}).get("command", "python /path/to/LongSom/workflow/scripts/CellClustering/run_BnpC.py"),
        mcmc_steps=config.get("BnpC", {}).get("mcmc_steps", 1000),
        estimator=config.get("BnpC", {}).get("estimator", "posterior"),
        cup=config.get("BnpC", {}).get("cup", 0),
        eup=config.get("BnpC", {}).get("eup", 0),
        fp=config.get("BnpC", {}).get("FP", -1),
        fn=config.get("BnpC", {}).get("FN", -1),
        pp=bnpc_pair(config.get("BnpC", {}).get("pp"), [1, 1]),
        dpa=bnpc_pair(config.get("BnpC", {}).get("dpa"), [0.001, 5.0]),
        outdir=f"{bnpc_dir}/output/{{sample}}"
    threads:
        config.get("BnpC", {}).get("threads", 16)
    shell:
        r"""
        {params.command} \
          {input.binary} \
          -n {threads} \
          -o {params.outdir} \
          -s {params.mcmc_steps} \
          -e {params.estimator} \
          -cup {params.cup} \
          -eup {params.eup} \
          -FP {params.fp} \
          -FN {params.fn} \
          -pp {params.pp} \
          -ap {params.dpa} \
          --barcodes {input.barcodes}
        """


rule convert_bnpc_assignment:
    input:
        assignment=f"{bnpc_dir}/output/{{sample}}/assignment.txt",
        binary=f"{bnpc_dir}/input/{{sample}}.BinaryMatrix.tsv",
        variants=f"{bnpc_dir}/input/{{sample}}.VariantSummary.tsv"
    output:
        cells=f"{bnpc_dir}/assignments/{{sample}}.BnpCCellCloneAssignment.tsv",
        clones=f"{bnpc_dir}/assignments/{{sample}}.BnpCVariantDefinedClones.tsv"
    params:
        sample="{sample}",
        estimator=config.get("BnpC", {}).get("estimator", "posterior"),
        min_clone_cells=config.get("BnpC", {}).get("min_clone_cells", config["CloneCalling"]["min_clone_cells"]),
        collapse_small=config.get("BnpC", {}).get("collapse_small_clones", False)
    conda:
        "../envs/python.yaml"
    shell:
        r"""
        python workflow/scripts/convert_bnpc_assignment.py \
          --assignment {input.assignment} \
          --binary-matrix {input.binary} \
          --variant-summary {input.variants} \
          --sample-id {wildcards.sample} \
          --cell-output {output.cells} \
          --clone-output {output.clones} \
          --estimator {params.estimator} \
          --min-clone-cells {params.min_clone_cells} \
          --collapse-small-clones {params.collapse_small}
        """
