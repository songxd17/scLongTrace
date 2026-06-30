#!/usr/bin/env python3

import argparse
import csv
import math
import os
from collections import Counter, defaultdict

try:
    from scipy.stats import fisher_exact as scipy_fisher_exact
except Exception:
    scipy_fisher_exact = None


def fisher_greater(a, b, c, d):
    if scipy_fisher_exact is not None:
        _, pvalue = scipy_fisher_exact([[a, b], [c, d]], alternative="greater")
        return float(pvalue)
    n = a + b + c + d
    row1 = a + b
    col1 = a + c
    denominator = math.comb(n, row1)
    return sum(
        math.comb(col1, x) * math.comb(n - col1, row1 - x) / denominator
        for x in range(a, min(row1, col1) + 1)
    )


def bh_fdr(pvalues):
    indexed = sorted(enumerate(pvalues), key=lambda item: item[1])
    adjusted = [1.0] * len(pvalues)
    previous = 1.0
    total = len(pvalues)
    for rank, (index, pvalue) in reversed(list(enumerate(indexed, start=1))):
        value = min(previous, pvalue * total / rank)
        adjusted[index] = value
        previous = value
    return adjusted


def write_tsv(path, fieldnames, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--readmap", required=True)
    parser.add_argument("--source-transcript", required=True)
    parser.add_argument("--output-transcript", required=True)
    parser.add_argument("--gene-id", default="GOLM1")
    parser.add_argument("--cell-assignment", required=True)
    parser.add_argument("--clone-summary", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--barcode-length", type=int, default=16)
    args = parser.parse_args()

    cell_rows = []
    cell_clone = {}
    suffix_to_cells = defaultdict(list)
    clone_cells = defaultdict(set)
    with open(args.cell_assignment, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            cell_id = row["cell_id"]
            clone_id = row["clone_id"]
            cell_rows.append(row)
            cell_clone[cell_id] = clone_id
            clone_cells[clone_id].add(cell_id)
            suffix_to_cells[cell_id[-args.barcode_length:]].append(cell_id)

    clone_summary = {}
    with open(args.clone_summary, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            clone_summary[row["clone_id"]] = row

    barcode_reads = Counter()
    with open(args.readmap, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row.get("transcript") == args.source_transcript:
                barcode_reads[row["barcode"]] += 1

    matched_cells = {}
    ambiguous_barcodes = {}
    unmatched_barcodes = []
    for barcode, read_count in barcode_reads.items():
        candidates = suffix_to_cells.get(barcode, [])
        if len(candidates) == 1:
            matched_cells[candidates[0]] = read_count
        elif len(candidates) > 1:
            ambiguous_barcodes[barcode] = candidates
        else:
            unmatched_barcodes.append(barcode)

    positive_rows = []
    for cell_id, read_count in sorted(matched_cells.items()):
        positive_rows.append({
            "sample_id": args.sample_id,
            "cell_id": cell_id,
            "transcript_id": args.output_transcript,
            "gene_id": args.gene_id,
            "expr_value": read_count,
            "clone_id": cell_clone[cell_id],
            "cell_type": "unknown",
            "is_cancer_cell": "unknown",
            "is_novel": "true",
            "source_transcript_id": args.source_transcript,
            "crossbatch_match": "exact_exon_chain",
        })

    all_cells = set(cell_clone)
    positive_cells = set(matched_cells)
    tests = []
    for clone_id, members in clone_cells.items():
        summary = clone_summary.get(clone_id, {})
        if summary.get("clone_status") != "variant_defined":
            continue
        a = len(positive_cells & members)
        if a == 0:
            continue
        b = len(positive_cells - members)
        c = len(members - positive_cells)
        d = len(all_cells - positive_cells - members)
        pvalue = fisher_greater(a, b, c, d)
        odds_ratio = ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5))
        tests.append({
            "sample_id": args.sample_id,
            "transcript_id": args.output_transcript,
            "gene_id": args.gene_id,
            "top_clone": clone_id,
            "n_isoform_pos_cells": len(positive_cells),
            "n_clone_cells": len(members),
            "n_isoform_pos_in_clone": a,
            "clone_cancer_fraction": "",
            "clone_status": "cell_type_unavailable",
            "variant_clone_status": "variant_defined",
            "enrichment_OR": f"{odds_ratio:.6g}",
            "p_value": f"{pvalue:.6g}",
            "top_marker_variants": summary.get("top_marker_variants", ""),
        })

    adjusted = bh_fdr([float(row["p_value"]) for row in tests]) if tests else []
    for row, fdr in zip(tests, adjusted):
        row["FDR"] = f"{fdr:.6g}"
        row["evidence_level"] = "clone" if fdr <= 0.05 else "descriptive"
    tests.sort(key=lambda row: (float(row["FDR"]), -int(row["n_isoform_pos_in_clone"])))

    adjusted_clone_rows = []
    for clone_id, members in sorted(
        clone_cells.items(),
        key=lambda item: (-len(item[1]), item[0]),
    ):
        summary = clone_summary.get(clone_id, {})
        adjusted_clone_rows.append({
            "sample_id": args.sample_id,
            "clone_id": clone_id,
            "n_cells": len(members),
            "n_cancer_cells": "",
            "cancer_fraction": "",
            "cancer_cell_types": "unavailable",
            "top_cell_type": "unknown",
            "top_marker_variants": summary.get("top_marker_variants", ""),
            "clone_status": "cell_type_unavailable",
            "variant_clone_status": summary.get("clone_status", ""),
        })

    prefix = os.path.join(args.output_dir, args.sample_id)
    positive_path = f"{prefix}.{args.output_transcript}.PositiveCells.tsv"
    traceable_path = f"{prefix}.{args.output_transcript}.TraceableNovelIsoforms.tsv"
    clone_path = f"{prefix}.{args.output_transcript}.VariantDefinedClones.annotated.tsv"
    mapping_path = f"{prefix}.{args.output_transcript}.BarcodeMappingSummary.tsv"

    write_tsv(
        positive_path,
        [
            "sample_id", "cell_id", "transcript_id", "gene_id", "expr_value",
            "clone_id", "cell_type", "is_cancer_cell", "is_novel",
            "source_transcript_id", "crossbatch_match",
        ],
        positive_rows,
    )
    write_tsv(
        traceable_path,
        [
            "sample_id", "transcript_id", "gene_id", "top_clone",
            "n_isoform_pos_cells", "n_clone_cells", "n_isoform_pos_in_clone",
            "clone_cancer_fraction", "clone_status", "variant_clone_status",
            "enrichment_OR", "p_value", "FDR", "evidence_level",
            "top_marker_variants",
        ],
        tests,
    )
    write_tsv(
        clone_path,
        [
            "sample_id", "clone_id", "n_cells", "n_cancer_cells",
            "cancer_fraction", "cancer_cell_types", "top_cell_type",
            "top_marker_variants", "clone_status", "variant_clone_status",
        ],
        adjusted_clone_rows,
    )
    write_tsv(
        mapping_path,
        [
            "sample_id", "source_transcript_id", "output_transcript_id",
            "crossbatch_match", "read_records", "source_barcodes",
            "matched_cells", "unmatched_barcodes", "ambiguous_barcodes",
            "tested_clones",
        ],
        [{
            "sample_id": args.sample_id,
            "source_transcript_id": args.source_transcript,
            "output_transcript_id": args.output_transcript,
            "crossbatch_match": "exact_exon_chain",
            "read_records": sum(barcode_reads.values()),
            "source_barcodes": len(barcode_reads),
            "matched_cells": len(matched_cells),
            "unmatched_barcodes": len(unmatched_barcodes),
            "ambiguous_barcodes": len(ambiguous_barcodes),
            "tested_clones": len(tests),
        }],
    )

    print(f"sample={args.sample_id}")
    print(f"source_barcodes={len(barcode_reads)}")
    print(f"matched_cells={len(matched_cells)}")
    print(f"unmatched_barcodes={len(unmatched_barcodes)}")
    print(f"tested_clones={len(tests)}")
    print(traceable_path)


if __name__ == "__main__":
    main()
