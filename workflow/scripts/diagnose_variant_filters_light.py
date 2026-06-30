#!/usr/bin/env python3

import csv
import os
import sys
from collections import Counter


def to_int(value, default=0):
    try:
        if value in ("", ".", None):
            return default
        return int(float(value))
    except ValueError:
        return default


def summarize(path, status_col, alt_col, support_col=None):
    total = 0
    status = Counter()
    alt_pos = 0
    support_pos = 0
    filters = Counter()
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            total += 1
            status[row.get(status_col, "")] += 1
            if to_int(row.get(alt_col, 0)) > 0:
                alt_pos += 1
            if support_col and to_int(row.get(support_col, 0)) > 0:
                support_pos += 1
            for item in row.get("background_filter", row.get("final_filter", "")).split(";"):
                if item:
                    filters[item] += 1
    return total, status, alt_pos, support_pos, filters


def clone_ids(path):
    ids = []
    markers = 0
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            ids.append(row.get("clone_id", ""))
            if row.get("top_marker_variants", ""):
                markers += 1
    return ids, markers


def main():
    if len(sys.argv) != 2:
        raise SystemExit("usage: diagnose_variant_filters_light.py <result_dir>")
    result_dir = sys.argv[1]
    cand_dir = os.path.join(result_dir, "01b_candidate_variants")
    high_dir = os.path.join(result_dir, "01c_high_confidence_variants")
    clone_dir = os.path.join(result_dir, "02_variant_clones")
    fields = [
        "sample_id",
        "candidate_rows", "candidate_PASS", "candidate_alt_pos", "candidate_top_filters",
        "high_rows", "somatic_PASS", "high_alt_pos", "high_support_pos", "high_top_filters",
        "n_clones", "clone_ids", "clone_rows_with_markers",
    ]
    writer = csv.DictWriter(sys.stdout, fieldnames=fields, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    for fn in sorted(os.listdir(high_dir)):
        if not fn.endswith(".high_confidence_somatic.tsv"):
            continue
        sample = fn.replace(".high_confidence_somatic.tsv", "")
        cand = os.path.join(cand_dir, f"{sample}.candidate_somatic_variants.tsv")
        high = os.path.join(high_dir, fn)
        clone = os.path.join(clone_dir, f"{sample}.VariantDefinedClones.tsv")
        ct, cs, ca, _, cf = summarize(cand, "candidate_status", "sc_alt_count")
        ht, hs, ha, hsup, hf = summarize(high, "somatic_status", "total_alt_count", "support_cell_count")
        ids, marker_rows = clone_ids(clone)
        writer.writerow({
            "sample_id": sample,
            "candidate_rows": ct,
            "candidate_PASS": cs["PASS"],
            "candidate_alt_pos": ca,
            "candidate_top_filters": ";".join(f"{k}:{v}" for k, v in cf.most_common(5)),
            "high_rows": ht,
            "somatic_PASS": hs["PASS"],
            "high_alt_pos": ha,
            "high_support_pos": hsup,
            "high_top_filters": ";".join(f"{k}:{v}" for k, v in hf.most_common(5)),
            "n_clones": len(ids),
            "clone_ids": ";".join(ids),
            "clone_rows_with_markers": marker_rows,
        })


if __name__ == "__main__":
    main()
