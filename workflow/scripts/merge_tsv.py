#!/usr/bin/env python3

import argparse
import csv
import os


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", required=True)
    parser.add_argument("inputs", nargs="*")
    args = parser.parse_args()

    os.makedirs(os.path.dirname(args.output), exist_ok=True)
    wrote_header = False
    with open(args.output, "w", newline="", encoding="utf-8") as out:
        writer = None
        for path in args.inputs:
            with open(path, newline="", encoding="utf-8") as inp:
                reader = csv.DictReader(inp, delimiter="\t")
                if reader.fieldnames is None:
                    continue
                if not wrote_header:
                    writer = csv.DictWriter(out, fieldnames=reader.fieldnames, delimiter="\t")
                    writer.writeheader()
                    wrote_header = True
                for row in reader:
                    writer.writerow(row)


if __name__ == "__main__":
    main()
