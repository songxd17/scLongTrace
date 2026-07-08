# scLongTrace

scLongTrace is a research workflow for tracing somatic variants in single-cell
long-read RNA sequencing. It uses matched blood WGS as the germline reference,
constructs variant-by-cell genotype matrices, infers mutation-defined clones,
and links those clones to cell types and novel isoform expression.

The project is under active development. It is intended for method development
and exploratory research, not clinical diagnosis.

## Analysis overview

```text
single-cell long-read cellSNP counts
                |
                v
variant-to-cell ALT/DP/VAF table
                |
                v
blood-informed germline/background filtering
  + optional tissue WGS, population and blacklist evidence
                |
                v
high-confidence somatic variants
                |
                v
informative-variant ranking
  (cancer relevance is a ranking signal, not a hard filter)
                |
                v
ALT / DP / VAF / binary genotype matrices
                |
                v
clone calling: exact, BnpC, SBMClone, SCGclust, CAISC, or PhylEx
                |
                +--> optional SCITE-RNA cell/mutation lineage
                |
                +--------------------+
                v                    v
cell-type composition       novel-isoform enrichment
                \                    /
                 variant-clone-cell-isoform tracing
```

## Inputs

Required inputs are supplied through a local YAML configuration and sample
summary:

- single-cell long-read cellSNP-lite output or normalized per-cell allele counts
- matched blood WGS VCF/gVCF for germline filtering
- reference genome FASTA
- sample summary linking protected sample IDs to input files

Optional inputs:

- tissue WGS VCF/gVCF
- population variant resources such as gnomAD
- panel of normals
- blacklist, low-complexity, homopolymer, segmental-duplication, and RNA-editing
  intervals
- cell-type annotation with `sample_id`, `cell_id`, `cell_type`, and
  `is_cancer_cell`
- isoform expression with `sample_id`, `cell_id`, `transcript_id`, `gene_id`,
  `expr_value`, and `is_novel`
- gene annotation GTF for variant-to-gene annotation
- cell-level CNV profiles for the optional SCGclust and CAISC branches
- prepared bulk somatic allele counts, allele-specific copy number, and
  beta-binomial hyperparameters for the optional PhylEx branch

Column-level output contracts are documented in [`schemas/`](schemas/).
Protected data and real sample manifests are not included.

## Installation

Conda is recommended because the workflow also uses command-line bioinformatics
tools:

```bash
git clone https://github.com/songxd17/scLongTrace.git
cd scLongTrace
conda env create -f environment.yml
conda activate sclongtrace
```

For Python-only development:

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

BnpC, SBMClone, SCGclust, CAISC, and PhylEx are optional external clone callers
and must be installed separately. SCITE-RNA is an optional external lineage
inference dependency. Put their launchers on `PATH` or set their locations in
the local config. Advanced method inputs and behavior are documented in
[`docs/advanced_clone_methods.md`](docs/advanced_clone_methods.md).

## Configuration

Create a private runtime configuration:

```bash
cp config/config.example.yaml config/config.yaml
```

Replace placeholder paths in `config/config.yaml`. Real configuration files,
sample identifiers, human sequencing data, and result files are ignored by Git.

Useful runtime overrides for HPC wrappers:

```bash
export SC_LONGTRACE_PYTHON=/path/to/python
export SC_LONGTRACE_SNAKEMAKE=/path/to/snakemake
export SC_LONGTRACE_RSCRIPT=/path/to/Rscript
```

## Running

Validate file dependencies and planned jobs:

```bash
snakemake -s workflow/Snakefile \
  --configfile config/config.yaml \
  --cores 1 --dry-run
```

Run locally:

```bash
snakemake -s workflow/Snakefile \
  --configfile config/config.yaml \
  --cores 8 --rerun-incomplete
```

For Slurm or another scheduler, use a Snakemake executor profile. The scripts in
`workflow/hpc/` are reference wrappers for array-based cohort execution and take
project/config paths as arguments rather than embedding site paths.

## Main outputs

The configured output directory contains:

- candidate and high-confidence somatic variant tables
- `AltMatrix.tsv`, `DpMatrix.tsv`, `VAFMatrix.tsv`, and `BinaryMatrix.tsv`
- informative variant rankings
- cell-to-clone assignments and clone marker variants
- optional SCITE-RNA cell-lineage edges, Newick tree, and mutation placements
- clone cell-type and cancer-cell composition
- isoform-positive cells and clone-isoform enrichment tests
- cohort reports and result figures

`0`, `1`, and missing genotype states are distinguished: wild type requires
adequate coverage, mutation requires ALT/VAF support, and insufficient coverage
remains missing.

## Repository structure

```text
config/             public template; real configs are ignored
data/               input placement notes only
docs/               framework documentation
examples/           minimal execution example
figures/            generated figures are ignored
patches/            compatibility patches for optional tools
results/            generated results are ignored
schemas/            TSV input/output contracts
tests/fixtures/     small de-identified test fixtures
workflow/
  Snakefile
  envs/             workflow environments
  hpc/              scheduler helper scripts
  rules/            modular Snakemake rules
  scripts/          Python and R analysis programs
```

## Reproducibility and data governance

- Keep the resolved config and environment export with each analysis run.
- Record reference assembly, annotation release, population database release,
  and upstream cellSNP/caller versions.
- Normalize and index VCF/gVCF inputs consistently.
- Treat human sample identifiers, cell barcodes, genomic data, and result tables
  as controlled research data.
- Do not commit real configs or manifests. The repository ignore rules are a
  guardrail, not a substitute for institutional data review.

## Frequently asked questions

**Does absence from blood prove a somatic mutation?**

No. scLongTrace also evaluates blood depth, single-cell ALT support, coverage,
VAF, technical error patterns, and optional population/region evidence.

**Why are many genotype entries missing?**

Long-read single-cell RNA data are sparse and expression-dependent. A locus with
insufficient coverage must remain missing rather than being called wild type.

**Should samples be pooled for clone calling?**

Usually no. Somatic clones are inferred per biological sample. Cohort-level
comparisons are performed after clone calling using harmonized annotations.

**Why can transcript IDs differ between batches?**

De novo transcript IDs are annotation-run specific. Cross-batch matching should
use genomic structure such as strand-aware exon chains, not ID equality alone.

**Does SCITE-RNA replace clone calling?**

No. SCITE-RNA infers a cell lineage and mutation placements. scLongTrace keeps
discrete clone inference and lineage inference as complementary branches. See
[`docs/sciterna_integration.md`](docs/sciterna_integration.md).

## License

scLongTrace is released under the [Apache License 2.0](LICENSE).
