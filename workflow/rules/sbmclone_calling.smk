rule prepare_sbmclone_input:
    input:
        binary=f"{bnpc_dir}/input/{{sample}}.BinaryMatrix.tsv"
    output:
        edges=f"{sbmclone_dir}/input/{{sample}}.SBMEdges.csv",
        cells=f"{sbmclone_dir}/input/{{sample}}.Cells.tsv",
        variants=f"{sbmclone_dir}/input/{{sample}}.Variants.tsv"
    params:
        min_mutations=config.get("SBMClone", {}).get("min_mutations_per_cell", 1),
        min_cells=config.get("SBMClone", {}).get("min_cells_per_variant", 2)
    conda:
        "../envs/python.yaml"
    shell:
        r"""
        python workflow/scripts/prepare_sbmclone_input.py \
          --binary-matrix {input.binary} \
          --edge-output {output.edges} \
          --cell-map-output {output.cells} \
          --variant-map-output {output.variants} \
          --min-mutations-per-cell {params.min_mutations} \
          --min-cells-per-variant {params.min_cells}
        """


rule run_sbmclone_clustering:
    input:
        edges=f"{sbmclone_dir}/input/{{sample}}.SBMEdges.csv"
    output:
        assignment=f"{sbmclone_dir}/output/{{sample}}/cluster-assignments.txt",
        blockmatrix=f"{sbmclone_dir}/output/{{sample}}/blockmatrix.png"
    params:
        command=config.get("SBMClone", {}).get(
            "command",
            "python /path/to/SBMClone/sbmclone.py",
        ),
        outdir=f"{sbmclone_dir}/output/{{sample}}",
        minblocks=config.get("SBMClone", {}).get("minblocks", 4),
        maxblocks=config.get("SBMClone", {}).get("maxblocks", 1000),
        hierarchical=(
            "--hierarchical"
            if config.get("SBMClone", {}).get("hierarchical", False)
            else ""
        ),
        seed=config.get("SBMClone", {}).get("seed", 0)
    threads:
        config.get("SBMClone", {}).get("threads", 4)
    shell:
        r"""
        mkdir -p {params.outdir}
        OMP_NUM_THREADS={threads} {params.command} \
          -o {params.outdir} \
          -l {params.minblocks} \
          -u {params.maxblocks} \
          --seed {params.seed} \
          {params.hierarchical} \
          {input.edges}
        """


rule convert_sbmclone_assignment:
    input:
        assignment=f"{sbmclone_dir}/output/{{sample}}/cluster-assignments.txt",
        edges=f"{sbmclone_dir}/input/{{sample}}.SBMEdges.csv",
        cells=f"{sbmclone_dir}/input/{{sample}}.Cells.tsv",
        variants=f"{sbmclone_dir}/input/{{sample}}.Variants.tsv"
    output:
        cells=f"{sbmclone_dir}/assignments/{{sample}}.SBMCellCloneAssignment.tsv",
        clones=f"{sbmclone_dir}/assignments/{{sample}}.SBMVariantDefinedClones.tsv",
        mutation_blocks=f"{sbmclone_dir}/assignments/{{sample}}.SBMMutationBlocks.tsv"
    params:
        min_clone_cells=config.get("SBMClone", {}).get(
            "min_clone_cells",
            config["CloneCalling"]["min_clone_cells"],
        )
    conda:
        "../envs/python.yaml"
    shell:
        r"""
        python workflow/scripts/convert_sbmclone_assignment.py \
          --assignment {input.assignment} \
          --edges {input.edges} \
          --cell-map {input.cells} \
          --variant-map {input.variants} \
          --sample-id {wildcards.sample} \
          --cell-output {output.cells} \
          --clone-output {output.clones} \
          --mutation-block-output {output.mutation_blocks} \
          --min-clone-cells {params.min_clone_cells}
        """
