#!/usr/bin/env python3

import csv
import sys
from collections import Counter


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


def bucket(value, breaks):
    for upper in breaks:
        if value <= upper:
            return f"<={upper}"
    return f">{breaks[-1]}"


def main():
    if len(sys.argv) != 2:
        raise SystemExit("usage: summarize_highconf_variants.py <high_confidence_somatic.tsv>")
    path = sys.argv[1]
    total = 0
    passed = 0
    filters = Counter()
    changes = Counter()
    support = Counter()
    alt_count = Counter()
    vaf = Counter()
    chrom = Counter()
    top_variants = []

    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            total += 1
            if row.get("somatic_status") != "PASS":
                for item in row.get("final_filter", "").split(";"):
                    if item:
                        filters[item] += 1
                continue
            passed += 1
            ref = row.get("REF", "")
            alt = row.get("ALT", "")
            changes[f"{ref}>{alt}"] += 1
            support[bucket(to_int(row.get("support_cell_count")), [1, 2, 3, 5, 10, 20, 50, 100])] += 1
            alt_count[bucket(to_int(row.get("total_alt_count")), [3, 5, 10, 20, 50, 100, 500, 1000])] += 1
            vaf[bucket(to_float(row.get("VAF")), [0.01, 0.02, 0.05, 0.1, 0.2, 0.4, 0.8])] += 1
            chrom[row.get("CHROM", "")] += 1
            top_variants.append((
                to_int(row.get("support_cell_count")),
                to_int(row.get("total_alt_count")),
                to_float(row.get("VAF")),
                row.get("variant_id", ""),
            ))

    print(f"total_rows\t{total}")
    print(f"pass_rows\t{passed}")
    print("\nmutation_type_top20")
    for key, count in changes.most_common(20):
        print(f"{key}\t{count}")
    print("\nsupport_cell_count")
    for key, count in sorted(support.items()):
        print(f"{key}\t{count}")
    print("\ntotal_alt_count")
    for key, count in sorted(alt_count.items()):
        print(f"{key}\t{count}")
    print("\nVAF")
    for key, count in sorted(vaf.items()):
        print(f"{key}\t{count}")
    print("\nchrom_top25")
    for key, count in chrom.most_common(25):
        print(f"{key}\t{count}")
    print("\nfiltered_reason_top20")
    for key, count in filters.most_common(20):
        print(f"{key}\t{count}")
    print("\ntop_pass_by_support")
    for sc, ac, vf, vid in sorted(top_variants, reverse=True)[:20]:
        print(f"{vid}\tsupport={sc}\talt={ac}\tvaf={vf:.6g}")


if __name__ == "__main__":
    main()
