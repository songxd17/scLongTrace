#!/usr/bin/env python3

import argparse
import csv
import gzip
import os
from contextlib import ExitStack
from collections import Counter


def open_text(path, mode):
    if path.endswith(".gz"):
        return gzip.open(path, mode + "t", newline="", encoding="utf-8")
    return open(path, mode, newline="", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--manifest", required=True)
    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)
    counts = Counter()

    with open_text(args.input, "r") as inp, ExitStack() as stack:
        reader = csv.DictReader(inp, delimiter="\t")
        if not reader.fieldnames or "sample_id" not in reader.fieldnames:
            raise SystemExit("isoform expression input must contain sample_id")

        writers = {}
        for row in reader:
            sample_id = (row.get("sample_id") or "").strip()
            if not sample_id:
                continue
            if sample_id not in writers:
                path = os.path.join(
                    args.output_dir,
                    f"{sample_id}.isoform_expression.tsv.gz",
                )
                handle = stack.enter_context(open_text(path, "w"))
                writer = csv.DictWriter(handle, fieldnames=reader.fieldnames, delimiter="\t")
                writer.writeheader()
                writers[sample_id] = writer
            writers[sample_id].writerow(row)
            counts[sample_id] += 1

    with open(args.manifest, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["sample_id", "n_isoform_expression_rows"])
        for sample_id, count in sorted(counts.items()):
            writer.writerow([sample_id, count])


if __name__ == "__main__":
    main()
