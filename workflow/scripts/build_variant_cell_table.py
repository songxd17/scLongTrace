#!/usr/bin/env python3

import argparse
import csv
import gzip
import os


def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "r", encoding="utf-8")


def read_summary(path, sample_id):
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["ID_MAS"] == sample_id:
                return row
    raise SystemExit(f"sample not found in summary: {sample_id}")


def read_cells(path):
    with open_text(path) as handle:
        return [line.strip() for line in handle if line.strip()]


def read_variants_from_vcf(path):
    variants = []
    with open_text(path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5:
                continue
            chrom, pos, _id, ref, alts = parts[:5]
            alt = alts.split(",")[0]
            variants.append(f"{chrom}:{pos}:{ref}>{alt}")
    return variants


def read_variant_set_from_vcf(path):
    if not path:
        return None
    return set(read_variants_from_vcf(path))


def read_mtx(path, allowed_rows=None):
    values = {}
    with open_text(path) as handle:
        header_seen = False
        dims_seen = False
        for line in handle:
            if line.startswith("%"):
                continue
            if not header_seen:
                header_seen = True
            if not dims_seen:
                dims_seen = True
                continue
            parts = line.strip().split()
            if len(parts) < 3:
                continue
            row = int(parts[0]) - 1
            if allowed_rows is not None and row not in allowed_rows:
                continue
            col = int(parts[1]) - 1
            val = int(float(parts[2]))
            values[(row, col)] = val
    return values


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample-summary", required=True)
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--variant-vcf", default="")
    parser.add_argument("--alt-only", default="False")
    parser.add_argument("--output", required=True)
    parser.add_argument("--min-cell-depth", type=int, default=3)
    parser.add_argument("--min-cell-alt-count", type=int, default=1)
    parser.add_argument("--min-cell-vaf", type=float, default=0.2)
    parser.add_argument("--missing-value", default="NA")
    args = parser.parse_args()
    alt_only = str(args.alt_only).lower() == "true"

    row = read_summary(args.sample_summary, args.sample_id)
    cells = read_cells(row["cell_barcode_file"])
    variants = read_variants_from_vcf(row["MAS_base_vcf"])
    allowed_variants = read_variant_set_from_vcf(args.variant_vcf)
    allowed_rows = None
    if allowed_variants is not None:
        allowed_rows = {idx for idx, vid in enumerate(variants) if vid in allowed_variants}

    ad = read_mtx(row["MAS_AD_mtx"], allowed_rows)
    dp = {} if alt_only else read_mtx(row["MAS_DP_mtx"], allowed_rows)
    oth = {} if alt_only else read_mtx(row["MAS_OTH_mtx"], allowed_rows)

    keys = set(ad) if alt_only else (set(dp) | set(ad) | set(oth))
    os.makedirs(os.path.dirname(args.output), exist_ok=True)
    with gzip.open(args.output, "wt", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["sample_id", "cell_id", "variant_id", "dp", "alt", "oth", "vaf", "binary"])
        for key in sorted(keys):
            variant_idx, cell_idx = key
            if variant_idx >= len(variants) or cell_idx >= len(cells):
                continue
            if allowed_rows is not None and variant_idx not in allowed_rows:
                continue
            depth = dp.get(key, 0)
            alt = ad.get(key, 0)
            other = oth.get(key, 0)
            vaf = alt / depth if depth > 0 else 0.0
            if alt_only:
                binary = "1" if alt >= args.min_cell_alt_count else "0"
            elif depth < args.min_cell_depth:
                binary = args.missing_value
            elif alt >= args.min_cell_alt_count and vaf >= args.min_cell_vaf:
                binary = "1"
            else:
                binary = "0"
            writer.writerow([
                args.sample_id,
                cells[cell_idx],
                variants[variant_idx],
                depth,
                alt,
                other,
                f"{vaf:.6g}",
                binary,
            ])


if __name__ == "__main__":
    main()
