#!/usr/bin/env python3

import argparse
import csv
import math
import os
from collections import defaultdict

try:
    from scipy.stats import fisher_exact as scipy_fisher_exact
except Exception:
    scipy_fisher_exact = None


def fisher_greater(a, b, c, d):
    if scipy_fisher_exact is not None:
        _, pvalue = scipy_fisher_exact([[a, b], [c, d]], alternative="greater")
        return float(pvalue)
    # One-sided Fisher exact P(X >= a) with fixed margins.
    n = a + b + c + d
    row1 = a + b
    col1 = a + c
    lo = max(0, row1 - (n - col1))
    hi = min(row1, col1)
    denom = math.comb(n, row1)
    return sum(math.comb(col1, x) * math.comb(n - col1, row1 - x) / denom for x in range(a, hi + 1))


def bh_fdr(pvals):
    indexed = sorted(enumerate(pvals), key=lambda x: x[1])
    out = [1.0] * len(pvals)
    prev = 1.0
    m = len(pvals)
    for rank, (idx, p) in reversed(list(enumerate(indexed, start=1))):
        val = min(prev, p * m / rank)
        out[idx] = val
        prev = val
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--cell-annotation", required=True)
    parser.add_argument("--clone-summary", required=True)
    parser.add_argument("--isoform-positive-cells", required=True)
    parser.add_argument("--traceable-output", required=True)
    parser.add_argument("--variant-output", required=True)
    parser.add_argument("--min-positive-cells", type=int, default=5)
    parser.add_argument("--fdr-cutoff", type=float, default=0.05)
    parser.add_argument("--require-variant-defined-clone", default="true")
    args = parser.parse_args()

    cell_clone = {}
    clone_cells = defaultdict(set)
    with open(args.cell_annotation, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            cell = row["cell_id"]
            clone = row["clone_id"]
            cell_clone[cell] = clone
            clone_cells[clone].add(cell)
    all_cells = set(cell_clone)

    clone_summary = {}
    with open(args.clone_summary, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            clone_summary[row["clone_id"]] = row
    require_variant_defined = str(args.require_variant_defined_clone).lower() in {"true", "1", "yes"}

    iso_cells = defaultdict(set)
    iso_gene = {}
    with open(args.isoform_positive_cells, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            tid = row["transcript_id"]
            iso_cells[tid].add(row["cell_id"])
            iso_gene[tid] = row.get("gene_id", "")

    tests = []
    for tid, cells in iso_cells.items():
        cells = cells & all_cells
        if len(cells) < args.min_positive_cells:
            continue
        for clone, members in clone_cells.items():
            if require_variant_defined and clone_summary.get(clone, {}).get("variant_clone_status") != "variant_defined":
                continue
            a = len(cells & members)
            if a == 0:
                continue
            b = len(cells - members)
            c = len(members - cells)
            d = len(all_cells - cells - members)
            p = fisher_greater(a, b, c, d)
            odds = ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5))
            tests.append({
                "sample_id": args.sample_id,
                "transcript_id": tid,
                "gene_id": iso_gene.get(tid, ""),
                "top_clone": clone,
                "n_isoform_pos_cells": len(cells),
                "n_clone_cells": len(members),
                "n_isoform_pos_in_clone": a,
                "clone_cancer_fraction": clone_summary.get(clone, {}).get("cancer_fraction", ""),
                "clone_status": clone_summary.get(clone, {}).get("clone_status", ""),
                "variant_clone_status": clone_summary.get(clone, {}).get("variant_clone_status", ""),
                "enrichment_OR": f"{odds:.6g}",
                "p_value": f"{p:.6g}",
                "top_marker_variants": clone_summary.get(clone, {}).get("top_marker_variants", ""),
            })

    fdrs = bh_fdr([float(x["p_value"]) for x in tests]) if tests else []
    for row, fdr in zip(tests, fdrs):
        row["FDR"] = f"{fdr:.6g}"
        row["evidence_level"] = "clone+cell" if fdr <= args.fdr_cutoff and row["clone_status"] == "cancer_enriched" else "clone"

    os.makedirs(os.path.dirname(args.traceable_output), exist_ok=True)
    fields = ["sample_id", "transcript_id", "gene_id", "top_clone", "n_isoform_pos_cells", "n_clone_cells", "n_isoform_pos_in_clone", "clone_cancer_fraction", "clone_status", "variant_clone_status", "enrichment_OR", "p_value", "FDR", "evidence_level", "top_marker_variants"]
    with open(args.traceable_output, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(sorted(tests, key=lambda x: (float(x["FDR"]), -int(x["n_isoform_pos_in_clone"]))))

    with open(args.variant_output, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["sample_id", "transcript_id", "variant_id", "marker_type", "clone_id", "same_read_support"])
        for row in tests:
            for variant in row["top_marker_variants"].split(";"):
                if variant:
                    writer.writerow([args.sample_id, row["transcript_id"], variant, "clone_marker", row["top_clone"], "not_tested"])


if __name__ == "__main__":
    main()
