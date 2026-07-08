import csv
import os

output_dir = config["User"]["output_dir"]
sample_summary = config["Project"]["sample_summary"]
summary_counts = config["Project"].get("summary_counts", sample_summary)
cell_type_annotation = config["Project"].get("cell_type_annotation", "")
isoform_expression = config["Project"].get("isoform_expression", "")
isoform_expression_by_sample_dir = config["Project"].get("isoform_expression_by_sample_dir", "")

with open(sample_summary, newline="") as handle:
    sample_rows = list(csv.DictReader(handle, delimiter="\t"))

SAMPLE_ROW_BY_ID = {row["ID_MAS"]: row for row in sample_rows if row.get("ID_MAS")}


def sample_field(sample_id, field, default=""):
    row = SAMPLE_ROW_BY_ID.get(sample_id, {})
    value = row.get(field, default)
    return default if value is None else value


def required_sample_field(sample_id, field, method):
    value = str(sample_field(sample_id, field, "")).strip()
    if not value:
        raise ValueError(
            f"{method} is enabled for {sample_id}, but sample-summary field "
            f"{field} is empty"
        )
    return value


def sample_isoform_expression(sample_id):
    if isoform_expression_by_sample_dir:
        return os.path.join(
            isoform_expression_by_sample_dir,
            f"{sample_id}.isoform_expression.tsv.gz",
        )
    return isoform_expression


SAMPLES = [row["ID_MAS"] for row in sample_rows if row.get("ID_MAS")]

variant2cell_dir = f"{output_dir}/01_variant2cell"
candidate_dir = f"{output_dir}/01b_candidate_variants"
highconf_dir = f"{output_dir}/01c_high_confidence_variants"
clone_dir = f"{output_dir}/02_variant_clones"
bnpc_dir = f"{output_dir}/02b_bnpc_clones"
sbmclone_dir = f"{output_dir}/02c_sbmclone_clones"
sciterna_dir = f"{output_dir}/02d_sciterna_lineage"
scgclust_dir = f"{output_dir}/02e_scgclust_clones"
caisc_dir = f"{output_dir}/02f_caisc_clones"
phylex_dir = f"{output_dir}/02g_phylex_clones"
annotation_dir = f"{output_dir}/03_cell_annotation"
isoform_dir = f"{output_dir}/04_isoform_mapping"
enrichment_dir = f"{output_dir}/05_isoform_clone_enrichment"
report_dir = f"{output_dir}/06_reports"

clone_method = config.get("CloneMethod", {}).get("method", "")
if not clone_method:
    clone_method = "bnpc" if config.get("BnpC", {}).get("enabled", False) else "exact"
clone_method = str(clone_method).lower()
if clone_method not in {
    "exact", "bnpc", "sbmclone", "scgclust", "caisc", "phylex"
}:
    raise ValueError(f"Unsupported CloneMethod.method: {clone_method}")
run_bnpc = clone_method == "bnpc"
run_sbmclone = clone_method == "sbmclone"
run_scgclust = (
    clone_method == "scgclust"
    or bool(config.get("SCGclust", {}).get("enabled", False))
)
run_caisc = (
    clone_method == "caisc"
    or bool(config.get("CAISC", {}).get("enabled", False))
)
run_phylex = (
    clone_method == "phylex"
    or bool(config.get("PhylEx", {}).get("enabled", False))
)

lineage_config = config.get("LineageTracing", {})
lineage_enabled = bool(lineage_config.get("enabled", False))
lineage_method = str(lineage_config.get("method", "sciterna")).lower()
if lineage_enabled and lineage_method != "sciterna":
    raise ValueError(f"Unsupported LineageTracing.method: {lineage_method}")
run_sciterna_lineage = lineage_enabled and lineage_method == "sciterna"


def active_cell_clone_assignment(sample_id):
    if run_bnpc:
        return f"{bnpc_dir}/assignments/{sample_id}.BnpCCellCloneAssignment.tsv"
    if run_sbmclone:
        return f"{sbmclone_dir}/assignments/{sample_id}.SBMCellCloneAssignment.tsv"
    if clone_method == "scgclust":
        return f"{scgclust_dir}/assignments/{sample_id}.SCGCellCloneAssignment.tsv"
    if clone_method == "caisc":
        return f"{caisc_dir}/assignments/{sample_id}.CAISCCellCloneAssignment.tsv"
    if clone_method == "phylex":
        return f"{phylex_dir}/assignments/{sample_id}.PhylExCellCloneAssignment.tsv"
    return f"{clone_dir}/{sample_id}.CellCloneAssignment.tsv"


def active_variant_clone_summary(sample_id):
    if run_bnpc:
        return f"{bnpc_dir}/assignments/{sample_id}.BnpCVariantDefinedClones.tsv"
    if run_sbmclone:
        return f"{sbmclone_dir}/assignments/{sample_id}.SBMVariantDefinedClones.tsv"
    if clone_method == "scgclust":
        return f"{scgclust_dir}/assignments/{sample_id}.SCGVariantDefinedClones.tsv"
    if clone_method == "caisc":
        return f"{caisc_dir}/assignments/{sample_id}.CAISCVariantDefinedClones.tsv"
    if clone_method == "phylex":
        return f"{phylex_dir}/assignments/{sample_id}.PhylExVariantDefinedClones.tsv"
    return f"{clone_dir}/{sample_id}.VariantDefinedClones.tsv"

variant_cell_long = expand(f"{variant2cell_dir}/{{sample}}.VariantCellLong.tsv.gz", sample=SAMPLES)
candidate_variants = expand(f"{candidate_dir}/{{sample}}.candidate_somatic_variants.tsv", sample=SAMPLES)
high_confidence_variants = expand(f"{highconf_dir}/{{sample}}.high_confidence_somatic.tsv", sample=SAMPLES)
cell_clone_assignments = expand(f"{clone_dir}/{{sample}}.CellCloneAssignment.tsv", sample=SAMPLES)
variant_defined_clones = expand(f"{clone_dir}/{{sample}}.VariantDefinedClones.tsv", sample=SAMPLES)
bnpc_cell_clone_assignments = expand(f"{bnpc_dir}/assignments/{{sample}}.BnpCCellCloneAssignment.tsv", sample=SAMPLES) if run_bnpc else []
bnpc_variant_defined_clones = expand(f"{bnpc_dir}/assignments/{{sample}}.BnpCVariantDefinedClones.tsv", sample=SAMPLES) if run_bnpc else []
sbmclone_cell_clone_assignments = expand(f"{sbmclone_dir}/assignments/{{sample}}.SBMCellCloneAssignment.tsv", sample=SAMPLES) if run_sbmclone else []
sbmclone_variant_defined_clones = expand(f"{sbmclone_dir}/assignments/{{sample}}.SBMVariantDefinedClones.tsv", sample=SAMPLES) if run_sbmclone else []
scgclust_cell_clone_assignments = expand(f"{scgclust_dir}/assignments/{{sample}}.SCGCellCloneAssignment.tsv", sample=SAMPLES) if run_scgclust else []
scgclust_variant_defined_clones = expand(f"{scgclust_dir}/assignments/{{sample}}.SCGVariantDefinedClones.tsv", sample=SAMPLES) if run_scgclust else []
caisc_cell_clone_assignments = expand(f"{caisc_dir}/assignments/{{sample}}.CAISCCellCloneAssignment.tsv", sample=SAMPLES) if run_caisc else []
caisc_variant_defined_clones = expand(f"{caisc_dir}/assignments/{{sample}}.CAISCVariantDefinedClones.tsv", sample=SAMPLES) if run_caisc else []
phylex_cell_clone_assignments = expand(f"{phylex_dir}/assignments/{{sample}}.PhylExCellCloneAssignment.tsv", sample=SAMPLES) if run_phylex else []
phylex_variant_defined_clones = expand(f"{phylex_dir}/assignments/{{sample}}.PhylExVariantDefinedClones.tsv", sample=SAMPLES) if run_phylex else []
sciterna_lineage_edges = expand(
    f"{sciterna_dir}/standardized/{{sample}}.CellLineageEdges.tsv",
    sample=SAMPLES,
) if run_sciterna_lineage else []
sciterna_lineage_trees = expand(
    f"{sciterna_dir}/standardized/{{sample}}.CellLineageTree.nwk",
    sample=SAMPLES,
) if run_sciterna_lineage else []
sciterna_mutation_placements = expand(
    f"{sciterna_dir}/standardized/{{sample}}.MutationPlacements.tsv",
    sample=SAMPLES,
) if run_sciterna_lineage else []
sciterna_summaries = expand(
    f"{sciterna_dir}/standardized/{{sample}}.SCITERNASummary.tsv",
    sample=SAMPLES,
) if run_sciterna_lineage else []
cell_clone_annotations = expand(f"{annotation_dir}/{{sample}}.CellCloneAnnotation.tsv", sample=SAMPLES)
isoform_positive_cells = expand(f"{isoform_dir}/{{sample}}.IsoformPositiveCells.tsv", sample=SAMPLES)
traceable_isoforms = expand(f"{enrichment_dir}/{{sample}}.TraceableNovelIsoforms.tsv", sample=SAMPLES)
isoform_tracing_variants = expand(f"{enrichment_dir}/{{sample}}.IsoformTracingVariants.tsv", sample=SAMPLES)

cohort_traceable_isoforms = f"{enrichment_dir}/cohort.TraceableNovelIsoforms.tsv"
cohort_report = f"{report_dir}/scLongTrace_cohort_report.md"
