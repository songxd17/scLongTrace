#!/usr/bin/env python3

import argparse
import csv
import gzip
import os
import sys
from collections import Counter


def open_text(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r", encoding="utf-8")


def to_int(value, default=0):
    try:
        return int(float(value))
    except (TypeError, ValueError):
        return default


def truthy(value):
    return str(value).strip().lower() in {
        "1", "true", "t", "yes", "y", "cancer", "malignant", "tumor"
    }


def parse_set(value):
    return {item.strip() for item in str(value or "").split(",") if item.strip()}


def read_summary(path, sample_id):
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row.get("ID_MAS") == sample_id:
                return row
    raise SystemExit(f"sample not found in summary: {sample_id}")


def read_cells(path):
    with open_text(path) as handle:
        return [line.strip() for line in handle if line.strip()]


def read_selected_variants(path):
    selected = []
    rows = {}
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            rows[row["variant_id"]] = row
            if row.get("selected") == "1":
                selected.append((
                    to_int(row.get("selection_rank"), 10**9),
                    row["variant_id"],
                ))
    selected.sort()
    return [variant_id for _rank, variant_id in selected], rows


def selected_vcf_rows(path, selected_variants):
    selected_set = set(selected_variants)
    row_to_variant = {}
    with open_text(path) as handle:
        row_index = 0
        for line in handle:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5:
                continue
            chrom, pos, _record_id, ref, alts = parts[:5]
            alt = alts.split(",")[0]
            variant_id = f"{chrom}:{pos}:{ref}>{alt}"
            if variant_id in selected_set:
                row_to_variant[row_index] = variant_id
            row_index += 1
    missing = selected_set - set(row_to_variant.values())
    if missing:
        raise SystemExit(
            f"{len(missing)} selected variants are absent from the MAS base VCF"
        )
    return row_to_variant


def read_mtx(path, row_to_variant):
    values = {}
    with open_text(path) as handle:
        dimensions_seen = False
        for line in handle:
            if line.startswith("%"):
                continue
            if not dimensions_seen:
                dimensions_seen = True
                continue
            parts = line.strip().split()
            if len(parts) < 3:
                continue
            row_index = int(parts[0]) - 1
            if row_index not in row_to_variant:
                continue
            cell_index = int(parts[1]) - 1
            values[(row_to_variant[row_index], cell_index)] = int(float(parts[2]))
    return values


def load_cell_types(path, sample_id, cancer_cell_types):
    annotations = {}
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row.get("sample_id") != sample_id:
                continue
            cell_id = row.get("cell_id")
            if not cell_id:
                continue
            cell_type = row.get("cell_type", "unknown")
            annotations[cell_id] = {
                "cell_type": cell_type,
                "is_cancer": (
                    cell_type in cancer_cell_types
                    or truthy(row.get("is_cancer_cell", ""))
                ),
                "raw_cancer": row.get("is_cancer_cell", "NA"),
            }
    return annotations


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample-summary", required=True)
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--ranked-variants", required=True)
    parser.add_argument("--cell-type-annotation", required=True)
    parser.add_argument("--binary-output", required=True)
    parser.add_argument("--vaf-output", required=True)
    parser.add_argument("--barcodes-output", required=True)
    parser.add_argument("--variant-summary-output", required=True)
    parser.add_argument("--cell-scope", choices=["all", "annotated", "cancer"], default="annotated")
    parser.add_argument("--cancer-cell-types", default="PAAD")
    parser.add_argument("--min-cell-depth", type=int, default=3)
    parser.add_argument("--min-cell-alt-count", type=int, default=1)
    parser.add_argument("--min-cell-vaf", type=float, default=0.2)
    parser.add_argument("--min-pos-cov", type=int, default=3)
    parser.add_argument("--missing-value", default="3")
    args = parser.parse_args()

    cancer_cell_types = parse_set(args.cancer_cell_types)
    summary = read_summary(args.sample_summary, args.sample_id)
    selected_variants, ranking_rows = read_selected_variants(args.ranked_variants)
    if not selected_variants:
        raise SystemExit("no informative variants were selected")

    cells = read_cells(summary["cell_barcode_file"])
    annotations = load_cell_types(
        args.cell_type_annotation,
        args.sample_id,
        cancer_cell_types,
    )
    effective_cell_scope = args.cell_scope
    if args.cell_scope == "annotated" and not annotations:
        effective_cell_scope = "all"
        print(
            f"[scLongTrace] no cell-type annotations for {args.sample_id}; "
            "falling back from cell_scope=annotated to cell_scope=all",
            file=sys.stderr,
        )
    row_to_variant = selected_vcf_rows(summary["MAS_base_vcf"], selected_variants)
    ad_values = read_mtx(summary["MAS_AD_mtx"], row_to_variant)
    dp_values = read_mtx(summary["MAS_DP_mtx"], row_to_variant)

    covered_positions = Counter()
    for (_variant_id, cell_index), depth in dp_values.items():
        if depth >= args.min_cell_depth:
            covered_positions[cell_index] += 1

    retained_indices = []
    for cell_index, cell_id in enumerate(cells):
        if covered_positions[cell_index] < args.min_pos_cov:
            continue
        if effective_cell_scope == "annotated" and cell_id not in annotations:
            continue
        if effective_cell_scope == "cancer" and not annotations.get(cell_id, {}).get("is_cancer", False):
            continue
        retained_indices.append(cell_index)
    if not retained_indices:
        raise SystemExit("no cells passed BnpC coverage and cell-scope filters")

    retained_cells = [cells[index] for index in retained_indices]
    os.makedirs(os.path.dirname(args.binary_output), exist_ok=True)
    variant_observed = Counter()
    variant_mutated = Counter()

    with open(args.binary_output, "w", newline="", encoding="utf-8") as binary_handle, open(
        args.vaf_output, "w", newline="", encoding="utf-8"
    ) as vaf_handle:
        binary_writer = csv.writer(binary_handle, delimiter="\t")
        vaf_writer = csv.writer(vaf_handle, delimiter="\t")
        binary_writer.writerow(["variant_id"] + retained_cells)
        vaf_writer.writerow(["variant_id"] + retained_cells)
        for variant_id in selected_variants:
            binary_row = [variant_id]
            vaf_row = [variant_id]
            for cell_index in retained_indices:
                depth = dp_values.get((variant_id, cell_index), 0)
                alt = ad_values.get((variant_id, cell_index), 0)
                if depth < args.min_cell_depth:
                    binary_row.append(args.missing_value)
                    vaf_row.append("NA")
                    continue
                variant_observed[variant_id] += 1
                vaf = alt / depth if depth else 0.0
                is_mutated = (
                    alt >= args.min_cell_alt_count
                    and vaf >= args.min_cell_vaf
                )
                binary_row.append("1" if is_mutated else "0")
                vaf_row.append(f"{vaf:.6g}")
                if is_mutated:
                    variant_mutated[variant_id] += 1
            binary_writer.writerow(binary_row)
            vaf_writer.writerow(vaf_row)

    os.makedirs(os.path.dirname(args.barcodes_output), exist_ok=True)
    with open(args.barcodes_output, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow([
            "Index", "Barcode", "sample_id", "cell_type",
            "is_cancer_cell", "Reannotated_cell_type", "Cell_Reanno_Colors",
        ])
        for cell_id in retained_cells:
            annotation = annotations.get(cell_id, {})
            is_cancer = annotation.get("is_cancer", False)
            writer.writerow([
                cell_id,
                cell_id,
                args.sample_id,
                annotation.get("cell_type", "unknown"),
                annotation.get("raw_cancer", "NA"),
                "Cancer" if is_cancer else "Non-Cancer",
                "#D4513F" if is_cancer else "#2A9D8F",
            ])

    ranking_fields = []
    if ranking_rows:
        ranking_fields = list(next(iter(ranking_rows.values())).keys())
    extra_fields = ["bnpc_observed_cell_count", "bnpc_mutated_cell_count"]
    with open(args.variant_summary_output, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=ranking_fields + extra_fields,
            delimiter="\t",
        )
        writer.writeheader()
        for variant_id in selected_variants:
            row = dict(ranking_rows[variant_id])
            row["bnpc_observed_cell_count"] = variant_observed[variant_id]
            row["bnpc_mutated_cell_count"] = variant_mutated[variant_id]
            writer.writerow(row)


if __name__ == "__main__":
    main()
