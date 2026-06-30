#!/usr/bin/env python3

import argparse
import csv
import gzip
import os
from collections import defaultdict


def to_float(value, default=0.0):
    try:
        if value in ("", ".", None):
            return default
        return float(value)
    except ValueError:
        return default


def to_int(value, default=0):
    try:
        if value in ("", ".", None):
            return default
        return int(float(value))
    except ValueError:
        return default


def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "r", encoding="utf-8")


def truthy(value):
    return str(value).lower() in {"true", "yes", "1", "on"}


def read_candidate_rows(path):
    rows = []
    candidate_ids = set()
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            rows.append(row)
            if row.get("candidate_status") == "PASS":
                candidate_ids.add(row["variant_id"])
    return rows, candidate_ids


def dense_cluster_variant_ids(rows, window_bp, max_variants):
    if window_bp <= 0 or max_variants <= 0:
        return set()
    by_chrom = defaultdict(list)
    for row in rows:
        if row.get("candidate_status") != "PASS":
            continue
        by_chrom[row["CHROM"]].append((to_int(row["POS"]), row["variant_id"]))

    dense = set()
    for variants in by_chrom.values():
        variants.sort()
        left = 0
        for right, (pos, _vid) in enumerate(variants):
            while pos - variants[left][0] > window_bp:
                left += 1
            if right - left + 1 > max_variants:
                for _p, vid in variants[left:right + 1]:
                    dense.add(vid)
    return dense


def is_rna_editing_like(row):
    return f"{row.get('REF', '')}>{row.get('ALT', '')}" in {"A>G", "T>C"}


def read_pass_candidate_ids(path):
    candidate_ids = set()
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row.get("candidate_status") == "PASS":
                candidate_ids.add(row["variant_id"])
    return candidate_ids


def summarize_per_cell(path, candidate_ids, args):
    summaries = {}
    if not candidate_ids:
        return summaries

    with open_text(path) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            vid = row["variant_id"]
            if vid not in candidate_ids:
                continue
            summary = summaries.setdefault(vid, {"total_depth": 0, "total_alt_count": 0, "support_cell_count": 0, "has_cell_depth": False})
            dp = to_int(row.get("dp"))
            alt = to_int(row.get("alt"))
            vaf = alt / dp if dp > 0 else 0
            if dp > 0:
                summary["total_depth"] += dp
                summary["has_cell_depth"] = True
            summary["total_alt_count"] += alt
            if alt >= args.min_support_cell_alt_count and (dp == 0 or vaf >= args.min_support_cell_vaf):
                summary["support_cell_count"] += 1

    for summary in summaries.values():
        total_depth = summary["total_depth"]
        total_alt = summary["total_alt_count"]
        summary["VAF"] = total_alt / total_depth if total_depth > 0 else 0
    return summaries


def call_somatic(row, summaries, args, dense_variant_ids):
    vid = row["variant_id"]
    summary = summaries.get(vid, {})
    if summary.get("has_cell_depth"):
        total_depth = summary.get("total_depth", 0)
        total_alt = summary.get("total_alt_count", to_int(row.get("sc_alt_count")))
        vaf = summary.get("VAF", to_float(row.get("sc_vaf")))
    else:
        total_depth = to_int(row.get("sc_depth"))
        total_alt = max(summary.get("total_alt_count", 0), to_int(row.get("sc_alt_count")))
        vaf = total_alt / total_depth if total_depth > 0 else to_float(row.get("sc_vaf"))
    support_cells = summary.get("support_cell_count", 0)

    filters = []
    if row.get("candidate_status") != "PASS":
        filters.append("background_filtered")
    if total_depth < args.min_total_depth:
        filters.append("low_total_depth")
    if total_alt < args.min_total_alt_count:
        filters.append("low_total_alt_count")
    if support_cells < args.min_support_cells:
        filters.append("low_support_cells")
    if to_float(row.get("blood_vaf")) > args.max_blood_vaf:
        filters.append("residual_blood_vaf")
    if args.exclude_rna_editing_like and is_rna_editing_like(row):
        filters.append("rna_editing_like")
    if vid in dense_variant_ids:
        filters.append("clustered_nearby_variants")

    status = "PASS" if not filters else "filtered"
    return {
        "variant_id": vid,
        "CHROM": row["CHROM"],
        "POS": row["POS"],
        "REF": row["REF"],
        "ALT": row["ALT"],
        "total_depth": total_depth,
        "total_alt_count": total_alt,
        "VAF": f"{vaf:.6g}",
        "support_cell_count": support_cells,
        "blood_depth": row.get("blood_depth", ""),
        "blood_alt_count": row.get("blood_alt_count", ""),
        "blood_vaf": row.get("blood_vaf", ""),
        "tissue_depth": row.get("tissue_depth", ""),
        "tissue_alt_count": row.get("tissue_alt_count", ""),
        "tissue_vaf": row.get("tissue_vaf", ""),
        "background_filter": row.get("background_filter", ""),
        "final_filter": ";".join(filters) if filters else "PASS",
        "somatic_status": status,
    }


def write_output(candidate_rows, summaries, dense_variant_ids, args):
    os.makedirs(os.path.dirname(args.output), exist_ok=True)
    fieldnames = [
        "variant_id", "CHROM", "POS", "REF", "ALT",
        "total_depth", "total_alt_count", "VAF", "support_cell_count",
        "blood_depth", "blood_alt_count", "blood_vaf",
        "tissue_depth", "tissue_alt_count", "tissue_vaf",
        "background_filter", "final_filter", "somatic_status",
    ]
    with open(args.output, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in candidate_rows:
            writer.writerow(call_somatic(row, summaries, args, dense_variant_ids))


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--candidates", required=True)
    parser.add_argument("--per-cell-counts", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--min-total-depth", type=int, default=10)
    parser.add_argument("--min-total-alt-count", type=int, default=3)
    parser.add_argument("--min-support-cells", type=int, default=2)
    parser.add_argument("--min-support-cell-alt-count", type=int, default=1)
    parser.add_argument("--min-support-cell-vaf", type=float, default=0.2)
    parser.add_argument("--max-blood-vaf", type=float, default=0.005)
    parser.add_argument("--exclude-rna-editing-like", default="False")
    parser.add_argument("--cluster-window-bp", type=int, default=0)
    parser.add_argument("--max-variants-per-cluster-window", type=int, default=0)
    return parser.parse_args()


def main():
    args = parse_args()
    args.exclude_rna_editing_like = truthy(args.exclude_rna_editing_like)
    candidate_rows, candidate_ids = read_candidate_rows(args.candidates)
    dense_variant_ids = dense_cluster_variant_ids(
        candidate_rows,
        args.cluster_window_bp,
        args.max_variants_per_cluster_window,
    )
    summaries = summarize_per_cell(args.per_cell_counts, candidate_ids, args)
    write_output(candidate_rows, summaries, dense_variant_ids, args)


if __name__ == "__main__":
    main()
