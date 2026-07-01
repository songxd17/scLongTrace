# SCITE-RNA integration

scLongTrace can run [SCITE-RNA](https://github.com/cbg-ethz/SCITE-RNA)
after somatic filtering and informative-variant ranking. SCITE-RNA is a
phylogenetic method: it alternates between cell-lineage and mutation-tree
optimization using reference and alternative read counts.

## Position in scLongTrace

SCITE-RNA is an optional lineage branch, not a replacement for discrete clone
calling:

```text
high-confidence somatic variants
  -> informative-variant ranking
     -> BnpC/SBMClone/exact: discrete clone assignments
     -> SCITE-RNA: cell lineage and mutation placements
```

This distinction matters for downstream isoform analysis. Clone enrichment
continues to use BnpC, SBMClone, or exact-signature assignments. SCITE-RNA adds
within-sample ancestry information that can be used to test whether
isoform-positive cells occupy the same lineage branch.

## Input conversion

`prepare_sciterna_input.py` converts the long allele-count table to the two CSV
matrices expected by SCITE-RNA:

- rows are cells
- columns are informative variants
- `alt.csv` contains ALT read counts
- `ref.csv` contains `DP - ALT - OTH`, clipped at zero

Other-allele reads are excluded because SCITE-RNA models biallelic REF/ALT
counts. Cells are ranked deterministically by informative-locus coverage, ALT
support, and total biallelic depth. `max_cells` prevents accidental inference
on many thousands of sparse cells.

## Installation

SCITE-RNA is an external GPL-3.0 dependency and its source is not vendored:

```bash
git clone https://github.com/cbg-ethz/SCITE-RNA.git /path/to/SCITE-RNA
conda env create -f /path/to/SCITE-RNA/environment.yml
```

Set `SCITERNA.repository` to that checkout and start `SCITERNA.command` with
the Python executable from the SCITE-RNA environment. The official Python
implementation is used because the upstream C++ example currently hardcodes
sample and path parameters. Large datasets may require a site-specific C++
launcher.

## Outputs

Native SCITE-RNA files are retained under `02d_sciterna_lineage/raw/`.
scLongTrace also writes:

- `CellLineageEdges.tsv`: parent-child table with leaf cell IDs
- `CellLineageTree.nwk`: Newick representation of the inferred cell tree
- `MutationPlacements.tsv`: selected variants and inferred mutation nodes
- `SCITERNASummary.tsv`: dimensions and source parent-vector file

SCITE-RNA is stochastic. Record its repository commit, `config/config.yaml`,
random seed, selected cells, selected variants, and scLongTrace configuration
with every run.
