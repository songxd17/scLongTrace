# Minimal usage example

1. Create the Conda environment: `conda env create -f environment.yml`.
2. Copy `config/config.example.yaml` to `config/config.yaml`.
3. Replace the placeholder input paths and prepare the tabular inputs according
   to `schemas/`.
4. Validate the workflow:

   ```bash
   conda activate sclongtrace
   snakemake -s workflow/Snakefile \
     --configfile config/config.yaml \
     --cores 1 --dry-run
   ```

5. Run the workflow by removing `--dry-run` and increasing `--cores`.

To enable SCITE-RNA lineage inference, clone SCITE-RNA separately and set:

```yaml
LineageTracing:
  enabled: true
  method: sciterna

SCITERNA:
  repository: /path/to/SCITE-RNA
  command: /path/to/sciterna-env/bin/python workflow/scripts/run_sciterna.py
```

For cluster execution, use a Snakemake executor profile or adapt the wrappers
under `workflow/hpc/`. Executable paths can be overridden with
`SC_LONGTRACE_PYTHON`, `SC_LONGTRACE_SNAKEMAKE`, and `SC_LONGTRACE_RSCRIPT`.
