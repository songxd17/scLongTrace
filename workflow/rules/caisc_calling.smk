rule prepare_caisc_cell_inputs:
    input:
        binary=f"{bnpc_dir}/input/{{sample}}.BinaryMatrix.tsv",
        cnv=lambda wc: required_sample_field(wc.sample, "CNV_profile_tsv", "CAISC")
    output:
        cells=f"{caisc_dir}/input/{{sample}}.Cells.tsv",
        snv=f"{caisc_dir}/input/{{sample}}.SNVs.tsv",
        cnv=f"{caisc_dir}/input/{{sample}}.CNA_cosine.tsv",
        labels=f"{caisc_dir}/input/{{sample}}.DummyLabels.tsv"
    conda:
        "../envs/python.yaml"
    shell:
        r"""
        python workflow/scripts/prepare_snv_cnv_inputs.py \
          --binary-matrix {input.binary} \
          --cnv-profile {input.cnv} \
          --cells-output {output.cells} \
          --snv-output {output.snv} \
          --cnv-output {output.cnv} \
          --labels-output {output.labels}
        """


rule prepare_caisc_allele_counts:
    input:
        long=f"{variant2cell_dir}/{{sample}}.VariantCellLong.tsv.gz",
        ranked=f"{bnpc_dir}/input/{{sample}}.InformativeVariants.tsv",
        cells=f"{caisc_dir}/input/{{sample}}.Cells.tsv"
    output:
        alt=f"{caisc_dir}/input/{{sample}}.AltMatrix.tsv",
        dp=f"{caisc_dir}/input/{{sample}}.DpMatrix.tsv",
        binary=f"{caisc_dir}/input/{{sample}}.BinaryMatrix.tsv"
    params:
        min_depth=config["Tracing"]["min_cell_depth_for_wildtype"],
        min_alt=config["Tracing"]["min_cell_alt_count_for_mutated"],
        min_vaf=config["Tracing"]["min_cell_vaf_for_mutated"]
    conda:
        "../envs/python.yaml"
    shell:
        r"""
        python workflow/scripts/prepare_allele_count_matrices.py \
          --variant-cell-long {input.long} \
          --informative-variants {input.ranked} \
          --cells {input.cells} \
          --alt-output {output.alt} \
          --dp-output {output.dp} \
          --binary-output {output.binary} \
          --min-depth {params.min_depth} \
          --min-alt {params.min_alt} \
          --min-vaf {params.min_vaf}
        """


rule run_caisc_clustering:
    input:
        alt=f"{caisc_dir}/input/{{sample}}.AltMatrix.tsv",
        dp=f"{caisc_dir}/input/{{sample}}.DpMatrix.tsv",
        binary=f"{caisc_dir}/input/{{sample}}.BinaryMatrix.tsv",
        cnv=lambda wc: required_sample_field(wc.sample, "CNV_profile_tsv", "CAISC")
    output:
        assignment=f"{caisc_dir}/output/{{sample}}/assignment.txt",
        integrated=f"{caisc_dir}/output/{{sample}}/IntegratedDistance.tsv",
        merge=f"{caisc_dir}/output/{{sample}}/DendrogramMerge.tsv"
    params:
        command=config.get("CAISC", {}).get(
            "command", "Rscript workflow/scripts/run_caisc.R"
        ),
        n_clusters=config.get("CAISC", {}).get("n_clusters", 8)
    shell:
        r"""
        {params.command} \
          {input.alt} {input.dp} {input.binary} {input.cnv} \
          {params.n_clusters} {output.assignment} {output.integrated} {output.merge}
        """


rule convert_caisc_assignment:
    input:
        assignment=f"{caisc_dir}/output/{{sample}}/assignment.txt",
        cells=f"{caisc_dir}/input/{{sample}}.Cells.tsv",
        binary=f"{bnpc_dir}/input/{{sample}}.BinaryMatrix.tsv"
    output:
        cells=f"{caisc_dir}/assignments/{{sample}}.CAISCCellCloneAssignment.tsv",
        clones=f"{caisc_dir}/assignments/{{sample}}.CAISCVariantDefinedClones.tsv"
    params:
        min_clone_cells=config.get("CAISC", {}).get(
            "min_clone_cells", config["CloneCalling"]["min_clone_cells"]
        )
    conda:
        "../envs/python.yaml"
    shell:
        r"""
        python workflow/scripts/convert_external_clone_assignment.py \
          --assignment {input.assignment} \
          --cells {input.cells} \
          --binary-matrix {input.binary} \
          --sample-id {wildcards.sample} \
          --method CAISC \
          --clone-prefix caisc_clone \
          --cell-output {output.cells} \
          --clone-output {output.clones} \
          --min-clone-cells {params.min_clone_cells}
        """
