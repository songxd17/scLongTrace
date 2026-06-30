#!/usr/bin/env python3

import csv
import gzip
import os
import sys
from collections import Counter, defaultdict


def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "r", encoding="utf-8")


def to_int(value, default=0):
    try:
        if value in ("", ".", None):
            return default
        return int(float(value))
    except ValueError:
        return default


def summarize_tsv(path, status_col):
    total = 0
    status = Counter()
    alt_positive = 0
    support_positive = 0
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            total += 1
            status[row.get(status_col, "")] += 1
            if to_int(row.get("sc_alt_count", row.get("total_alt_count", 0))) > 0:
                alt_positive += 1
            if to_int(row.get("support_cell_count", 0)) > 0:
                support_positive += 1
    return total, status, alt_positive, support_positive


def summarize_variant_cell(path):
    rows = 0
    binary = Counter()
    alt_rows = 0
    alt_sum = 0
    positive_variants = set()
    positive_cells = set()
    with open_text(path) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            rows += 1
            binary[row.get("binary", "")] += 1
            alt = to_int(row.get("alt", 0))
            if alt > 0:
                alt_rows += 1
                alt_sum += alt
                positive_variants.add(row["variant_id"])
                positive_cells.add(row["cell_id"])
    return {
        "variant_cell_rows": rows,
        "binary_1_rows": binary["1"],
        "binary_0_rows": binary["0"],
        "binary_na_rows": binary["NA"],
        "alt_positive_rows": alt_rows,
        "alt_sum": alt_sum,
        "alt_positive_variants": len(positive_variants),
        "alt_positive_cells": len(positive_cells),
    }


def summarize_clones(path):
    clones = []
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            clones.append(row.get("clone_id", ""))
    return clones


def main():
    if len(sys.argv) != 2:
        raise SystemExit("usage: diagnose_variant_clone_inputs.py <result_dir>")
    result_dir = sys.argv[1]
    candidate_dir = os.path.join(result_dir, "01b_candidate_variants")
    high_dir = os.path.join(result_dir, "01c_high_confidence_variants")
    vc_dir = os.path.join(result_dir, "01_variant2cell")
    clone_dir = os.path.join(result_dir, "02_variant_clones")

    fields = [
        "sample_id",
        "candidate_rows", "candidate_PASS", "candidate_alt_positive_rows",
        "highconf_rows", "somatic_PASS", "highconf_total_alt_positive_rows", "highconf_support_positive_rows",
        "variant_cell_rows", "binary_1_rows", "binary_0_rows", "binary_na_rows",
        "alt_positive_rows", "alt_sum", "alt_positive_variants", "alt_positive_cells",
        "n_clones", "clone_ids",
    ]
    writer = csv.DictWriter(sys.stdout, fieldnames=fields, delimiter="\t", lineterminator="\n")
    writer.writeheader()

    for filename in sorted(os.listdir(high_dir)):
        if not filename.endswith(".high_confidence_somatic.tsv"):
            continue
        sample = filename.replace(".high_confidence_somatic.tsv", "")
        candidate = os.path.join(candidate_dir, f"{sample}.candidate_somatic_variants.tsv")
        high = os.path.join(high_dir, filename)
        vc = os.path.join(vc_dir, f"{sample}.VariantCellLong.tsv.gz")
        clone = os.path.join(clone_dir, f"{sample}.VariantDefinedClones.tsv")

        cand_total, cand_status, cand_alt, _ = summarize_tsv(candidate, "candidate_status")
        high_total, high_status, high_alt, high_support = summarize_tsv(high, "somatic_status")
        vc_stats = summarize_variant_cell(vc)
        clones = summarize_clones(clone)

        row = {
            "sample_id": sample,
            "candidate_rows": cand_total,
            "candidate_PASS": cand_status["PASS"],
            "candidate_alt_positive_rows": cand_alt,
            "highconf_rows": high_total,
            "somatic_PASS": high_status["PASS"],
            "highconf_total_alt_positive_rows": high_alt,
            "highconf_support_positive_rows": high_support,
            "n_clones": len(clones),
            "clone_ids": ";".join(clones),
        }
        row.update(vc_stats)
        writer.writerow(row)


if __name__ == "__main__":
    main()
