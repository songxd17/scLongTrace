#!/usr/bin/env python3

import argparse
import csv
import gzip
import os


def truthy(value):
    return str(value).lower() in {"true", "yes", "1", "novel"}


def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "r", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--cell-annotation", required=True)
    parser.add_argument("--isoform-expression", default="")
    parser.add_argument("--output", required=True)
    parser.add_argument("--min-isoform-signal", type=float, default=1.0)
    parser.add_argument("--novel-only", default="true")
    args = parser.parse_args()
    novel_only = truthy(args.novel_only)

    cell_info = {}
    with open(args.cell_annotation, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            cell_info[row["cell_id"]] = row

    os.makedirs(os.path.dirname(args.output), exist_ok=True)
    with open(args.output, "w", newline="", encoding="utf-8") as out:
        fields = ["sample_id", "cell_id", "transcript_id", "gene_id", "expr_value", "clone_id", "cell_type", "is_cancer_cell", "is_novel"]
        writer = csv.DictWriter(out, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        if not args.isoform_expression or not os.path.exists(args.isoform_expression):
            return
        with open_text(args.isoform_expression) as inp:
            for row in csv.DictReader(inp, delimiter="\t"):
                if row.get("sample_id", args.sample_id) != args.sample_id:
                    continue
                try:
                    expr_value = float(row.get("expr_value", row.get("read_count", 0)))
                except ValueError:
                    expr_value = 0.0
                if expr_value <= args.min_isoform_signal:
                    continue
                is_novel = row.get("is_novel", "true")
                if novel_only and not truthy(is_novel):
                    continue
                cell = row["cell_id"]
                info = cell_info.get(cell, {})
                writer.writerow({
                    "sample_id": args.sample_id,
                    "cell_id": cell,
                    "transcript_id": row["transcript_id"],
                    "gene_id": row.get("gene_id", ""),
                    "expr_value": f"{expr_value:.6g}",
                    "clone_id": info.get("clone_id", "unassigned"),
                    "cell_type": info.get("cell_type", "unknown"),
                    "is_cancer_cell": info.get("is_cancer_cell", "unknown"),
                    "is_novel": is_novel,
                })


if __name__ == "__main__":
    main()
