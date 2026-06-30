#!/usr/bin/env python3

import argparse
import csv
import re
from collections import defaultdict


def parse_attributes(text):
    attributes = {
        key: value
        for key, value in re.findall(r'([A-Za-z0-9_.-]+) "([^"]*)"', text)
    }
    for item in text.strip().strip(";").split(";"):
        if "=" not in item:
            continue
        key, value = item.split("=", 1)
        attributes.setdefault(key.strip(), value.strip())
    return attributes


def load_transcripts(path):
    transcripts = {}
    exons = defaultdict(list)
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            chrom, source, feature, start, end, _score, strand, _frame, attrs = fields
            attributes = parse_attributes(attrs)
            transcript_id = attributes.get("transcript_id")
            if not transcript_id and feature == "transcript":
                transcript_id = attributes.get("ID")
            if not transcript_id and feature == "exon":
                transcript_id = attributes.get("Parent")
            if not transcript_id:
                continue
            start = int(start)
            end = int(end)
            record = transcripts.setdefault(
                transcript_id,
                {
                    "transcript_id": transcript_id,
                    "gene_id": attributes.get(
                        "gene_id",
                        attributes.get("geneID", ""),
                    ),
                    "gene_name": attributes.get("gene_name", ""),
                    "chrom": chrom,
                    "strand": strand,
                    "source": source,
                },
            )
            if feature == "exon":
                exons[transcript_id].append((start, end))

    for transcript_id, record in transcripts.items():
        current_exons = sorted(set(exons.get(transcript_id, [])))
        if not current_exons:
            continue
        record["exons"] = current_exons
        record["start"] = current_exons[0][0]
        record["end"] = current_exons[-1][1]
    return {
        transcript_id: record
        for transcript_id, record in transcripts.items()
        if record.get("exons")
    }


def junctions(exons):
    return [(left[1], right[0]) for left, right in zip(exons, exons[1:])]


def interval_overlap(left, right):
    return max(0, min(left[1], right[1]) - max(left[0], right[0]) + 1)


def exon_jaccard(query_exons, target_exons):
    overlap = sum(
        interval_overlap(query, target)
        for query in query_exons
        for target in target_exons
    )
    query_length = sum(end - start + 1 for start, end in query_exons)
    target_length = sum(end - start + 1 for start, end in target_exons)
    union = query_length + target_length - overlap
    return overlap / union if union else 0.0


def match_junctions(query_junctions, target_junctions, tolerance):
    matched_query = set()
    matched_target = set()
    for query_index, query in enumerate(query_junctions):
        best = None
        for target_index, target in enumerate(target_junctions):
            if target_index in matched_target:
                continue
            distance = abs(query[0] - target[0]) + abs(query[1] - target[1])
            if abs(query[0] - target[0]) <= tolerance and abs(query[1] - target[1]) <= tolerance:
                if best is None or distance < best[0]:
                    best = (distance, target_index)
        if best is not None:
            matched_query.add(query_index)
            matched_target.add(best[1])
    return len(matched_query)


def classify(query, target, matched_junctions, tolerance):
    query_junctions = junctions(query["exons"])
    target_junctions = junctions(target["exons"])
    same_junction_count = (
        len(query_junctions) == len(target_junctions) == matched_junctions
    )
    exact_exons = query["exons"] == target["exons"]
    if exact_exons:
        return "exact_exon_chain"
    if same_junction_count:
        return "exact_splice_chain_terminal_shift"
    if matched_junctions == min(len(query_junctions), len(target_junctions)) and matched_junctions:
        return "contained_splice_chain"
    if matched_junctions:
        return "partial_splice_chain"
    return "exon_overlap_only"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--query-gtf", required=True)
    parser.add_argument("--query-transcript", required=True)
    parser.add_argument("--target-gtf", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--junction-tolerance", type=int, default=3)
    parser.add_argument("--top", type=int, default=100)
    args = parser.parse_args()

    query_transcripts = load_transcripts(args.query_gtf)
    if args.query_transcript not in query_transcripts:
        raise SystemExit(f"query transcript not found: {args.query_transcript}")
    query = query_transcripts[args.query_transcript]
    targets = load_transcripts(args.target_gtf)
    query_junctions = junctions(query["exons"])
    rows = []

    for target in targets.values():
        if target["chrom"].removeprefix("chr") != query["chrom"].removeprefix("chr"):
            continue
        if target["strand"] != query["strand"]:
            continue
        if interval_overlap((query["start"], query["end"]), (target["start"], target["end"])) == 0:
            continue
        target_junctions = junctions(target["exons"])
        matched = match_junctions(
            query_junctions,
            target_junctions,
            args.junction_tolerance,
        )
        jaccard = exon_jaccard(query["exons"], target["exons"])
        if not matched and jaccard < 0.05:
            continue
        precision = matched / len(target_junctions) if target_junctions else 0.0
        recall = matched / len(query_junctions) if query_junctions else 0.0
        f1 = (
            2 * precision * recall / (precision + recall)
            if precision + recall
            else 0.0
        )
        rows.append({
            "query_transcript": args.query_transcript,
            "target_transcript": target["transcript_id"],
            "target_gene_id": target["gene_id"],
            "target_gene_name": target["gene_name"],
            "chrom": target["chrom"],
            "strand": target["strand"],
            "query_exon_count": len(query["exons"]),
            "target_exon_count": len(target["exons"]),
            "query_junction_count": len(query_junctions),
            "target_junction_count": len(target_junctions),
            "matched_junction_count": matched,
            "junction_precision": precision,
            "junction_recall": recall,
            "junction_f1": f1,
            "exon_bp_jaccard": jaccard,
            "genomic_start_difference": target["start"] - query["start"],
            "genomic_end_difference": target["end"] - query["end"],
            "match_class": classify(
                query,
                target,
                matched,
                args.junction_tolerance,
            ),
            "query_exons": ";".join(f"{start}-{end}" for start, end in query["exons"]),
            "target_exons": ";".join(f"{start}-{end}" for start, end in target["exons"]),
        })

    class_rank = {
        "exact_exon_chain": 0,
        "exact_splice_chain_terminal_shift": 1,
        "contained_splice_chain": 2,
        "partial_splice_chain": 3,
        "exon_overlap_only": 4,
    }
    rows.sort(
        key=lambda row: (
            class_rank[row["match_class"]],
            -row["junction_f1"],
            -row["exon_bp_jaccard"],
            abs(row["genomic_start_difference"]) + abs(row["genomic_end_difference"]),
            row["target_transcript"],
        )
    )
    rows = rows[:args.top]

    fields = [
        "query_transcript", "target_transcript", "target_gene_id",
        "target_gene_name", "chrom", "strand", "query_exon_count",
        "target_exon_count", "query_junction_count", "target_junction_count",
        "matched_junction_count", "junction_precision", "junction_recall",
        "junction_f1", "exon_bp_jaccard", "genomic_start_difference",
        "genomic_end_difference", "match_class", "query_exons", "target_exons",
    ]
    with open(args.output, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    print(f"query={args.query_transcript}")
    print(f"query_exons={len(query['exons'])}")
    print(f"target_transcripts={len(targets)}")
    print(f"reported_matches={len(rows)}")
    for row in rows[:10]:
        print(
            row["target_transcript"],
            row["match_class"],
            f"junctions={row['matched_junction_count']}/{row['query_junction_count']}",
            f"f1={row['junction_f1']:.3f}",
            f"jaccard={row['exon_bp_jaccard']:.3f}",
        )


if __name__ == "__main__":
    main()
