rule prepare_sciterna_input:
    input:
        long=f"{variant2cell_dir}/{{sample}}.VariantCellLong.tsv.gz",
        ranked=f"{bnpc_dir}/input/{{sample}}.InformativeVariants.tsv",
        all_cells=lambda wc: sample_field(wc.sample, "cell_barcode_file")
    output:
        ref=f"{sciterna_dir}/input/{{sample}}/ref.csv",
        alt=f"{sciterna_dir}/input/{{sample}}/alt.csv",
        cells=f"{sciterna_dir}/input/{{sample}}/Cells.tsv",
        variants=f"{sciterna_dir}/input/{{sample}}/Variants.tsv"
    params:
        min_observed=config.get("SCITERNA", {}).get(
            "min_observed_variants_per_cell",
            3,
        ),
        max_cells=config.get("SCITERNA", {}).get("max_cells", 500)
    conda:
        "../envs/python.yaml"
    shell:
        r"""
        python workflow/scripts/prepare_sciterna_input.py \
          --variant-cell-long {input.long} \
          --ranked-variants {input.ranked} \
          --all-cells {input.all_cells} \
          --ref-output {output.ref} \
          --alt-output {output.alt} \
          --cell-map-output {output.cells} \
          --variant-map-output {output.variants} \
          --min-observed-variants {params.min_observed} \
          --max-cells {params.max_cells}
        """


rule run_sciterna_inference:
    input:
        ref=f"{sciterna_dir}/input/{{sample}}/ref.csv",
        alt=f"{sciterna_dir}/input/{{sample}}/alt.csv"
    output:
        complete=f"{sciterna_dir}/raw/{{sample}}/.complete"
    params:
        command=config.get("SCITERNA", {}).get(
            "command",
            "python workflow/scripts/run_sciterna.py",
        ),
        repository=config.get("SCITERNA", {}).get("repository", ""),
        input_dir=f"{sciterna_dir}/input/{{sample}}",
        output_dir=f"{sciterna_dir}/raw/{{sample}}",
        n_rounds=config.get("SCITERNA", {}).get("n_rounds", 2),
        n_keep=config.get("SCITERNA", {}).get("n_keep", 300),
        posterior_cutoff=config.get("SCITERNA", {}).get(
            "posterior_cutoff",
            0.05,
        ),
        filter_method=config.get("SCITERNA", {}).get(
            "filter_method",
            "threshold",
        ),
        tree_space=config.get("SCITERNA", {}).get("tree_space", "c,m"),
        flipped=config.get("SCITERNA", {}).get(
            "flipped_mutation_direction",
            True,
        ),
        reshuffle=config.get("SCITERNA", {}).get("reshuffle_nodes", False),
        ref_to_alt=config.get("SCITERNA", {}).get("ref_to_alt", False)
    threads:
        config.get("SCITERNA", {}).get("threads", 1)
    resources:
        mem_mb=config.get("SCITERNA", {}).get("mem_mb", 16000)
    shell:
        r"""
        {params.command} \
          --repository "{params.repository}" \
          --input-dir {params.input_dir} \
          --output-dir {params.output_dir} \
          --n-rounds {params.n_rounds} \
          --n-keep {params.n_keep} \
          --posterior-cutoff {params.posterior_cutoff} \
          --filter-method {params.filter_method} \
          --tree-space {params.tree_space} \
          --flipped-mutation-direction {params.flipped} \
          --reshuffle-nodes {params.reshuffle} \
          --ref-to-alt {params.ref_to_alt} \
          --complete-marker {output.complete}
        """


rule convert_sciterna_output:
    input:
        complete=f"{sciterna_dir}/raw/{{sample}}/.complete",
        cells=f"{sciterna_dir}/input/{{sample}}/Cells.tsv",
        variants=f"{sciterna_dir}/input/{{sample}}/Variants.tsv"
    output:
        edges=f"{sciterna_dir}/standardized/{{sample}}.CellLineageEdges.tsv",
        newick=f"{sciterna_dir}/standardized/{{sample}}.CellLineageTree.nwk",
        mutations=f"{sciterna_dir}/standardized/{{sample}}.MutationPlacements.tsv",
        summary=f"{sciterna_dir}/standardized/{{sample}}.SCITERNASummary.tsv"
    params:
        raw_dir=f"{sciterna_dir}/raw/{{sample}}"
    conda:
        "../envs/python.yaml"
    shell:
        r"""
        python workflow/scripts/convert_sciterna_output.py \
          --raw-dir {params.raw_dir} \
          --cell-map {input.cells} \
          --variant-map {input.variants} \
          --sample-id {wildcards.sample} \
          --edges-output {output.edges} \
          --newick-output {output.newick} \
          --mutation-output {output.mutations} \
          --summary-output {output.summary}
        """
