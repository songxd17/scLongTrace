#!/usr/bin/env python3

import argparse
import csv
import os
import sys
from collections import Counter, defaultdict


def expand_csv_field_limit():
    limit = sys.maxsize
    while True:
        try:
            csv.field_size_limit(limit)
            return
        except OverflowError:
            limit //= 10


def load_annotation(path, sample_id):
    ann = {}
    if not path or not os.path.exists(path):
        return ann
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row.get("sample_id", sample_id) != sample_id:
                continue
            cell = row.get("cell_id") or row.get("Index") or row.get("barcode")
            if not cell:
                continue
            ann[cell] = {
                "cell_type": row.get("cell_type", row.get("Cell_type", "unknown")),
                "is_cancer_cell": row.get("is_cancer_cell", row.get("malignant_status", "unknown")),
            }
    return ann


def parse_set(value):
    return {item.strip() for item in str(value or "").split(",") if item.strip()}


def is_cancer(info, cancer_cell_types):
    if info.get("cell_type", "") in cancer_cell_types:
        return True
    return str(info.get("is_cancer_cell", "")).lower() in {"yes", "true", "1", "cancer", "malignant", "tumor"}


def main():
    expand_csv_field_limit()
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--cell-clones", required=True)
    parser.add_argument("--clone-summary", required=True)
    parser.add_argument("--cell-type-annotation", default="")
    parser.add_argument("--annotated-cells", required=True)
    parser.add_argument("--annotated-clones", required=True)
    parser.add_argument("--cancer-enriched-fraction", type=float, default=0.7)
    parser.add_argument("--min-clone-cells", type=int, default=20)
    parser.add_argument("--cancer-cell-types", default="PAAD")
    args = parser.parse_args()

    ann = load_annotation(args.cell_type_annotation, args.sample_id)
    cancer_cell_types = parse_set(args.cancer_cell_types)
    os.makedirs(os.path.dirname(args.annotated_cells), exist_ok=True)
    clone_cells = defaultdict(list)
    clone_cancer = Counter()
    clone_type_counts = defaultdict(Counter)

    with open(args.cell_clones, newline="", encoding="utf-8") as inp, open(args.annotated_cells, "w", newline="", encoding="utf-8") as out:
        reader = csv.DictReader(inp, delimiter="\t")
        fields = reader.fieldnames + ["cell_type", "is_cancer_cell"]
        writer = csv.DictWriter(out, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for row in reader:
            cell = row["cell_id"]
            info = ann.get(cell, {"cell_type": "unknown", "is_cancer_cell": "unknown"})
            row.update(info)
            writer.writerow(row)
            clone = row["clone_id"]
            clone_cells[clone].append(cell)
            clone_type_counts[clone][info["cell_type"]] += 1
            if is_cancer(info, cancer_cell_types):
                clone_cancer[clone] += 1

    clone_markers = {}
    clone_variant_status = {}
    with open(args.clone_summary, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            clone_markers[row["clone_id"]] = row.get("top_marker_variants", "")
            clone_variant_status[row["clone_id"]] = row.get("clone_status", "")

    with open(args.annotated_clones, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["sample_id", "clone_id", "n_cells", "n_cancer_cells", "cancer_fraction", "cancer_cell_types", "top_cell_type", "top_marker_variants", "clone_status", "variant_clone_status"])
        for clone, cells in sorted(clone_cells.items(), key=lambda x: (-len(x[1]), x[0])):
            n_cells = len(cells)
            n_cancer = clone_cancer[clone]
            frac = n_cancer / n_cells if n_cells else 0
            top_cell_type = clone_type_counts[clone].most_common(1)[0][0] if clone_type_counts[clone] else "unknown"
            if n_cells >= args.min_clone_cells and frac >= args.cancer_enriched_fraction:
                status = "cancer_enriched"
            elif n_cells < args.min_clone_cells:
                status = "small"
            else:
                status = "non_cancer_or_mixed"
            writer.writerow([args.sample_id, clone, n_cells, n_cancer, f"{frac:.6g}", ",".join(sorted(cancer_cell_types)), top_cell_type, clone_markers.get(clone, ""), status, clone_variant_status.get(clone, "")])


if __name__ == "__main__":
    main()
