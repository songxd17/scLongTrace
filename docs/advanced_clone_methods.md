# Advanced clone methods

scLongTrace supports three optional external methods in addition to exact
signatures, BnpC, and SBMClone. Their source code is not vendored. Install each
method in a dedicated environment and configure its repository, executable, or
Rscript command.

## Shared output contract

Each adapter writes:

- `*CellCloneAssignment.tsv`: one standardized clone assignment per analyzed
  cell.
- `*VariantDefinedClones.tsv`: clone size, ranked marker variants, supporting
  variants, and method name.

Set `CloneMethod.method` to `scgclust`, `caisc`, or `phylex` to use that method
for cell-type and isoform enrichment. Alternatively, leave another method
active and set an advanced method's `enabled: true` to produce comparison
outputs without changing the downstream primary assignment.

## SCGclust

SCGclust uses a graph neural network to combine an SNV genotype matrix with a
CNA cosine-similarity matrix. scLongTrace:

1. selects informative variants;
2. transposes the genotype matrix to cell by variant;
3. intersects cells with `CNV_profile_tsv`;
4. computes CNA cosine similarity;
5. invokes the external `train.py`;
6. parses its reported best cluster labels and standardizes clone outputs.

SCGclust requires a user-specified cluster count. Its upstream script currently
prints assignments rather than writing a stable result file, so the raw log is
retained beside the parsed assignment.

## CAISC

CAISC integrates SNV and CNV cell-cell distances with entropy-derived weights.
scLongTrace supplies ALT, DP, and binary genotype matrices to CAISC's DENDRO
SNV-distance implementation, computes a standardized Euclidean distance from
the external CNV profile, calls `createIntegratedMatrix`, and cuts a Ward
hierarchical tree at `CAISC.n_clusters`.

The adapter writes the integrated distance matrix and dendrogram merge table in
addition to standardized clone assignments.

## PhylEx

PhylEx jointly models bulk DNA and single-cell RNA evidence and returns a
mutation tree. It needs more than a tissue gVCF:

- `PhylEx_bulk_tsv` with `ID`, variant reads `b`, depth `d`, `major_cn`, and
  `minor_cn`;
- `PhylEx_hyperparameters_tsv` with compatible beta-binomial parameters;
- variant IDs shared with scLongTrace informative variants.

scLongTrace constructs the PhylEx single-cell table (`ID`, `Cell`, reference
reads `a`, total depth `d`), runs the external executable, and uses PhylExR's
`AssignCellsBursty` to assign covered cells to inferred nodes. It does not
silently assume diploid copy number.

## Current PAAD data readiness

The current MAS Seurat metadata contains cell identity and annotation fields
but not a cell-level CNV profile. Therefore:

- SBMClone, BnpC, exact signatures, and SCITE-RNA can use existing inputs;
- SCGclust and CAISC require a new CNV inference/import step;
- PhylEx requires a prepared tumor bulk somatic-count/CN table and estimated
  single-cell hyperparameters.

This separation prevents a method from appearing successful after receiving a
placeholder CNV matrix.
