rule prepare_scgclust_input:
    input:
        binary=f"{bnpc_dir}/input/{{sample}}.BinaryMatrix.tsv",
        cnv=lambda wc: required_sample_field(wc.sample, "CNV_profile_tsv", "SCGclust")
    output:
        cells=f"{scgclust_dir}/input/{{sample}}.Cells.tsv",
        snv=f"{scgclust_dir}/input/{{sample}}.SNVs.tsv",
        cnv=f"{scgclust_dir}/input/{{sample}}.CNA_cosine.tsv",
        labels=f"{scgclust_dir}/input/{{sample}}.DummyLabels.tsv"
    params:
        missing=config.get("BnpC", {}).get("missing_value", 3)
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
          --labels-output {output.labels} \
          --missing-value {params.missing}
        """


rule run_scgclust_clustering:
    input:
        snv=f"{scgclust_dir}/input/{{sample}}.SNVs.tsv",
        cnv=f"{scgclust_dir}/input/{{sample}}.CNA_cosine.tsv",
        labels=f"{scgclust_dir}/input/{{sample}}.DummyLabels.tsv"
    output:
        assignment=f"{scgclust_dir}/output/{{sample}}/assignment.txt",
        log=f"{scgclust_dir}/output/{{sample}}/scgclust.log"
    params:
        repository=config.get("SCGclust", {}).get("repository", ""),
        n_clusters=config.get("SCGclust", {}).get("n_clusters", 8),
        n_epochs=config.get("SCGclust", {}).get("n_epochs", 1000),
        architecture=config.get("SCGclust", {}).get("architecture", "99,99,16"),
        learning_rates=config.get("SCGclust", {}).get("learning_rates", "0.001"),
        dropout=config.get("SCGclust", {}).get("dropout_rate", 0.5),
        collapse=config.get("SCGclust", {}).get("collapse_regularization", 1),
        model_type=config.get("SCGclust", {}).get("model_type", "gatcn"),
        feature_type=config.get("SCGclust", {}).get("feature_type", "euclidean"),
        command=config.get("SCGclust", {}).get(
            "command", "python workflow/scripts/run_scgclust.py"
        )
    threads:
        config.get("SCGclust", {}).get("threads", 4)
    shell:
        r"""
        {params.command} \
          --repository {params.repository} \
          --snv {input.snv} \
          --cnv {input.cnv} \
          --labels {input.labels} \
          --assignment-output {output.assignment} \
          --log-output {output.log} \
          --n-clusters {params.n_clusters} \
          --n-epochs {params.n_epochs} \
          --architecture {params.architecture} \
          --learning-rates {params.learning_rates} \
          --dropout-rate {params.dropout} \
          --collapse-regularization {params.collapse} \
          --model-type {params.model_type} \
          --feature-type {params.feature_type}
        """


rule convert_scgclust_assignment:
    input:
        assignment=f"{scgclust_dir}/output/{{sample}}/assignment.txt",
        cells=f"{scgclust_dir}/input/{{sample}}.Cells.tsv",
        binary=f"{bnpc_dir}/input/{{sample}}.BinaryMatrix.tsv"
    output:
        cells=f"{scgclust_dir}/assignments/{{sample}}.SCGCellCloneAssignment.tsv",
        clones=f"{scgclust_dir}/assignments/{{sample}}.SCGVariantDefinedClones.tsv"
    params:
        min_clone_cells=config.get("SCGclust", {}).get(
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
          --method SCGclust \
          --clone-prefix scg_clone \
          --cell-output {output.cells} \
          --clone-output {output.clones} \
          --min-clone-cells {params.min_clone_cells}
        """
