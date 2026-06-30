#!/usr/bin/env python3

import argparse
import csv
import re


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--gene-bed", required=True)
    parser.add_argument("--variants", nargs="+", required=True)
    args = parser.parse_args()

    sites = []
    for variant in args.variants:
        chrom, pos, change = variant.split(":", 2)
        sites.append((chrom.removeprefix("chr"), int(pos), change, variant))

    hits = {variant: [] for _chrom, _pos, _change, variant in sites}
    with open(args.gene_bed, encoding="utf-8") as handle:
        for row in csv.reader(handle, delimiter="\t"):
            if len(row) < 9:
                continue
            chrom = row[0].removeprefix("chr")
            start = int(row[1])
            end = int(row[2])
            for site_chrom, pos, _change, variant in sites:
                if chrom != site_chrom or not (start < pos <= end):
                    continue
                match = re.search(r'gene_name "([^"]+)"', row[8])
                gene_name = match.group(1) if match else row[3]
                hits[variant].append((gene_name, row[3]))

    print("variant_id\tgene_name\tgene_id")
    for _chrom, _pos, _change, variant in sites:
        if not hits[variant]:
            print(f"{variant}\tintergenic\t")
            continue
        for gene_name, gene_id in hits[variant]:
            print(f"{variant}\t{gene_name}\t{gene_id}")


if __name__ == "__main__":
    main()
