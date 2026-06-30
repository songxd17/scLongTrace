#!/usr/bin/env python3

import argparse
import csv
import os


def count_rows(path):
    with open(path, newline="", encoding="utf-8") as handle:
        return sum(1 for _ in csv.DictReader(handle, delimiter="\t"))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample-summary", required=True)
    parser.add_argument("--summary-counts", required=True)
    parser.add_argument("--traceable-isoforms", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    os.makedirs(os.path.dirname(args.output), exist_ok=True)
    with open(args.output, "w", encoding="utf-8") as out:
        out.write("# scLongTrace Cohort Report\n\n")
        out.write("## Inputs\n\n")
        out.write(f"- Sample summary: `{args.sample_summary}`\n")
        out.write(f"- Summary counts: `{args.summary_counts}`\n")
        out.write(f"- Traceable isoforms: `{args.traceable_isoforms}`\n\n")
        out.write("## Summary Counts\n\n")
        out.write("| metric | value |\n|---|---:|\n")
        with open(args.summary_counts, newline="", encoding="utf-8") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                out.write(f"| {row['metric']} | {row['value']} |\n")
        out.write("\n")
        out.write("## Traceable Novel Isoforms\n\n")
        out.write(f"Total tested/enriched rows: {count_rows(args.traceable_isoforms)}\n")


if __name__ == "__main__":
    main()
