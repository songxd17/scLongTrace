rule prepare_phylex_cells:
    input:
        binary=f"{bnpc_dir}/input/{{sample}}.BinaryMatrix.tsv"
    output:
        cells=f"{phylex_dir}/input/{{sample}}.Cells.tsv"
    conda:
        "../envs/python.yaml"
    shell:
        r"""
        python workflow/scripts/extract_binary_cells.py \
          --binary-matrix {input.binary} \
          --output {output.cells}
        """


rule prepare_phylex_allele_counts:
    input:
        long=f"{variant2cell_dir}/{{sample}}.VariantCellLong.tsv.gz",
        ranked=f"{bnpc_dir}/input/{{sample}}.InformativeVariants.tsv",
        cells=f"{phylex_dir}/input/{{sample}}.Cells.tsv"
    output:
        alt=f"{phylex_dir}/input/{{sample}}.AltMatrix.tsv",
        dp=f"{phylex_dir}/input/{{sample}}.DpMatrix.tsv",
        binary=f"{phylex_dir}/input/{{sample}}.BinaryMatrix.tsv"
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
          --binary-output {output.binary}
        """


rule prepare_phylex_inputs:
    input:
        alt=f"{phylex_dir}/input/{{sample}}.AltMatrix.tsv",
        dp=f"{phylex_dir}/input/{{sample}}.DpMatrix.tsv",
        bulk=lambda wc: required_sample_field(
            wc.sample, "PhylEx_bulk_tsv", "PhylEx"
        )
    output:
        bulk=f"{phylex_dir}/input/{{sample}}.bulk.tsv",
        sc=f"{phylex_dir}/input/{{sample}}.single_cell.tsv"
    conda:
        "../envs/python.yaml"
    shell:
        r"""
        python workflow/scripts/prepare_phylex_inputs.py \
          --alt-matrix {input.alt} \
          --dp-matrix {input.dp} \
          --bulk-input {input.bulk} \
          --bulk-output {output.bulk} \
          --sc-output {output.sc}
        """


rule run_phylex_inference:
    input:
        bulk=f"{phylex_dir}/input/{{sample}}.bulk.tsv",
        sc=f"{phylex_dir}/input/{{sample}}.single_cell.tsv",
        hp=lambda wc: required_sample_field(
            wc.sample, "PhylEx_hyperparameters_tsv", "PhylEx"
        )
    output:
        done=f"{phylex_dir}/output/{{sample}}/complete.txt",
        datum=f"{phylex_dir}/output/{{sample}}/joint/tree0/datum2node.tsv",
        tree=f"{phylex_dir}/output/{{sample}}/joint/tree0/tree.newick"
    params:
        command=config.get("PhylEx", {}).get(
            "command", "python workflow/scripts/run_phylex.py"
        ),
        executable=config.get("PhylEx", {}).get("executable", "run"),
        outdir=f"{phylex_dir}/output/{{sample}}",
        seed=config.get("PhylEx", {}).get("seed", 1),
        mcmc=config.get("PhylEx", {}).get("mcmc_iterations", 2000),
        mh=config.get("PhylEx", {}).get("mh_iterations", 2000),
        thinning=config.get("PhylEx", {}).get("thinning", 20),
        burn_in=config.get("PhylEx", {}).get("burn_in", 500)
    threads:
        config.get("PhylEx", {}).get("threads", 1)
    shell:
        r"""
        {params.command} \
          --executable {params.executable} \
          --bulk {input.bulk} \
          --single-cell {input.sc} \
          --hyperparameters {input.hp} \
          --output-dir {params.outdir} \
          --done-output {output.done} \
          --seed {params.seed} \
          --mcmc {params.mcmc} \
          --mh {params.mh} \
          --thinning {params.thinning} \
          --burn-in {params.burn_in}
        """


rule assign_phylex_cells:
    input:
        sc=f"{phylex_dir}/input/{{sample}}.single_cell.tsv",
        hp=lambda wc: required_sample_field(
            wc.sample, "PhylEx_hyperparameters_tsv", "PhylEx"
        ),
        datum=f"{phylex_dir}/output/{{sample}}/joint/tree0/datum2node.tsv"
    output:
        cells=f"{phylex_dir}/output/{{sample}}/AssignedCells.tsv",
        assignment=f"{phylex_dir}/output/{{sample}}/assignment.txt"
    params:
        command=config.get("PhylEx", {}).get(
            "assign_command", "Rscript workflow/scripts/assign_phylex_cells.R"
        )
    shell:
        r"""
        {params.command} \
          {input.sc} {input.hp} {input.datum} {output.cells} {output.assignment}
        """


rule convert_phylex_assignment:
    input:
        assignment=f"{phylex_dir}/output/{{sample}}/assignment.txt",
        cells=f"{phylex_dir}/output/{{sample}}/AssignedCells.tsv",
        binary=f"{bnpc_dir}/input/{{sample}}.BinaryMatrix.tsv"
    output:
        cells=f"{phylex_dir}/assignments/{{sample}}.PhylExCellCloneAssignment.tsv",
        clones=f"{phylex_dir}/assignments/{{sample}}.PhylExVariantDefinedClones.tsv"
    params:
        min_clone_cells=config.get("PhylEx", {}).get(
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
          --method PhylEx \
          --clone-prefix phylex_clone \
          --cell-output {output.cells} \
          --clone-output {output.clones} \
          --min-clone-cells {params.min_clone_cells}
        """
