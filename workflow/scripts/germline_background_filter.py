#!/usr/bin/env python3

import argparse
import csv
import gzip
import os
import shutil
import subprocess
import sys
import tempfile
from bisect import bisect_left, bisect_right
from collections import defaultdict


def open_text(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r", encoding="utf-8")


def is_present(path):
    return path not in (None, "", "None", "null")


def executable_path(name):
    path = shutil.which(name)
    if path:
        return path
    candidate = os.path.join(os.path.dirname(sys.executable), name)
    return candidate if os.path.exists(candidate) else ""


def parse_info(info):
    values = {}
    if info in ("", "."):
        return values
    for item in info.split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            values[key] = value
        else:
            values[item] = True
    return values


def parse_sample_counts(fmt, sample, alt_index):
    result = {"depth": "", "alt_count": "", "vaf": ""}
    if not fmt or not sample or fmt == "." or sample == ".":
        return result
    keys = fmt.split(":")
    vals = sample.split(":")
    fields = dict(zip(keys, vals))

    depth = fields.get("DP", "")
    alt_count = ""
    if "AD" in fields:
        ad = fields["AD"].split(",")
        if len(ad) > alt_index + 1:
            alt_count = ad[alt_index + 1]
        if not depth and ad:
            try:
                depth = str(sum(int(x) for x in ad if x not in ("", ".")))
            except ValueError:
                depth = ""
    elif "AO" in fields:
        ao = fields["AO"].split(",")
        if len(ao) > alt_index:
            alt_count = ao[alt_index]

    try:
        dp = float(depth)
        ac = float(alt_count)
        result["vaf"] = str(ac / dp) if dp > 0 else ""
    except (TypeError, ValueError, ZeroDivisionError):
        pass

    result["depth"] = depth
    result["alt_count"] = alt_count
    return result


def info_depth_alt(info, alt_index):
    depth = info.get("DP", "")
    alt_count = info.get("AO", info.get("AD", ""))
    if isinstance(alt_count, str) and "," in alt_count:
        values = alt_count.split(",")
        if "AO" in info:
            alt_count = values[alt_index] if len(values) > alt_index else ""
        else:
            alt_count = values[alt_index + 1] if len(values) > alt_index + 1 else values[alt_index]
    vaf = ""
    af = info.get("AF", "")
    if isinstance(af, str) and af:
        values = af.split(",")
        vaf = values[alt_index] if len(values) > alt_index else values[0]
    elif depth and alt_count:
        try:
            vaf = str(float(alt_count) / float(depth))
        except (ValueError, ZeroDivisionError):
            vaf = ""
    return {"depth": depth, "alt_count": alt_count, "vaf": vaf}


def normalize_chrom(chrom):
    chrom = str(chrom)
    return chrom[3:] if chrom.startswith("chr") else chrom


def vcf_contigs(path):
    contigs = set()
    if not is_present(path):
        return contigs
    bcftools = executable_path("bcftools")
    if bcftools and os.path.exists(path + ".tbi"):
        try:
            proc = subprocess.run([bcftools, "index", "-s", path], check=True, text=True, capture_output=True)
            for line in proc.stdout.splitlines():
                if line.strip():
                    contigs.add(line.split("\t", 1)[0])
            if contigs:
                return contigs
        except subprocess.CalledProcessError:
            pass

    with open_text(path) as handle:
        for line in handle:
            if line.startswith("##contig=<ID="):
                value = line.split("##contig=<ID=", 1)[1].split(",", 1)[0].split(">", 1)[0]
                if value:
                    contigs.add(value)
            elif line.startswith("#CHROM"):
                break
    return contigs


def vcf_chrom_name(chrom, contigs):
    chrom = str(chrom)
    if not contigs or chrom in contigs:
        return chrom
    no_chr = normalize_chrom(chrom)
    with_chr = f"chr{no_chr}"
    if with_chr in contigs:
        return with_chr
    if no_chr in contigs:
        return no_chr
    return chrom


def candidate_regions(restrict_keys, contigs):
    by_chrom = defaultdict(list)
    for chrom, pos, _ref, _alt in restrict_keys:
        by_chrom[vcf_chrom_name(chrom, contigs)].append(int(pos))

    regions = []
    for chrom, positions in by_chrom.items():
        prev_start = None
        prev_end = None
        for pos in sorted(set(positions)):
            start = max(0, pos - 1)
            end = pos
            if prev_start is None:
                prev_start, prev_end = start, end
            elif start <= prev_end:
                prev_end = max(prev_end, end)
            else:
                regions.append((chrom, prev_start, prev_end))
                prev_start, prev_end = start, end
        if prev_start is not None:
            regions.append((chrom, prev_start, prev_end))
    return regions


def iter_vcf_lines(path, restrict_keys=None):
    if not is_present(path):
        return

    bcftools = executable_path("bcftools")
    if restrict_keys and bcftools and os.path.exists(path + ".tbi"):
        regions = candidate_regions(restrict_keys, vcf_contigs(path))
        if not regions:
            return
        with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as bed:
            bed_path = bed.name
            for chrom, start, end in regions:
                bed.write(f"{chrom}\t{start}\t{end}\n")
        try:
            proc = subprocess.Popen(
                [bcftools, "view", "-H", "-R", bed_path, path],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
            )
            assert proc.stdout is not None
            for line in proc.stdout:
                yield line
            stderr = proc.stderr.read() if proc.stderr else ""
            code = proc.wait()
            if code != 0:
                raise RuntimeError(f"bcftools view failed for {path}: {stderr.strip()}")
        finally:
            try:
                os.unlink(bed_path)
            except OSError:
                pass
        return

    with open_text(path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            yield line


def variant_id(chrom, pos, ref, alt):
    return f"{chrom}:{pos}:{ref}>{alt}"


def load_vcf_variants(path, restrict_keys=None):
    variants = {}
    if not is_present(path):
        return variants
    restrict_by_chrom = defaultdict(list)
    if restrict_keys:
        for key in restrict_keys:
            chrom, pos, _ref, _alt = key
            restrict_by_chrom[normalize_chrom(chrom)].append((int(pos), key))
        for chrom in restrict_by_chrom:
            restrict_by_chrom[chrom].sort()

    for line in iter_vcf_lines(path, restrict_keys=restrict_keys):
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 8:
            continue
        chrom, pos, _id, ref, alts, qual, filt, info_text = parts[:8]
        info = parse_info(info_text)
        fmt = parts[8] if len(parts) > 8 else ""
        sample = parts[9] if len(parts) > 9 else ""
        normalized_chrom = normalize_chrom(chrom)

        if restrict_keys and any(alt.startswith("<") for alt in alts.split(",")):
            start = int(pos)
            end = int(info.get("END", pos))
            chrom_keys = restrict_by_chrom.get(normalized_chrom, [])
            lo = bisect_left(chrom_keys, (start, ("", "", "", "")))
            hi = bisect_right(chrom_keys, (end, ("~~~~", "~~~~", "~~~~", "~~~~")))
            counts = parse_sample_counts(fmt, sample, 0)
            depth = counts["depth"] or info.get("DP", "") or ""
            for _candidate_pos, key in chrom_keys[lo:hi]:
                variants.setdefault(key, {
                    "depth": depth,
                    "alt_count": "0",
                    "vaf": "0",
                    "af": "",
                })
            continue

        for alt_index, alt in enumerate(alts.split(",")):
            if alt.startswith("<") or alt == ".":
                continue
            counts = parse_sample_counts(fmt, sample, alt_index)
            fallback = info_depth_alt(info, alt_index)
            depth = counts["depth"] or fallback["depth"]
            alt_count = counts["alt_count"] or fallback["alt_count"]
            vaf = counts["vaf"] or fallback["vaf"]
            af = info.get("AF", "")
            if isinstance(af, str) and "," in af:
                af_values = af.split(",")
                af = af_values[alt_index] if len(af_values) > alt_index else ""
            key = (normalized_chrom, pos, ref, alt)
            if restrict_keys and key not in restrict_keys:
                continue
            variants[key] = {
                "depth": depth,
                "alt_count": alt_count,
                "vaf": vaf,
                "af": af,
            }
    return variants


def load_bed(path):
    intervals = defaultdict(list)
    if not is_present(path):
        return intervals
    with open_text(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            chrom, start, end = line.rstrip("\n").split("\t")[:3]
            intervals[chrom].append((int(start), int(end)))
    return intervals


def overlaps_bed(intervals, chrom, pos):
    if not intervals:
        return False
    pos0 = int(pos) - 1
    return any(start <= pos0 < end for start, end in intervals.get(chrom, []))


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


def parse_bed_args(values):
    beds = {}
    for value in values:
        if "=" not in value:
            continue
        name, path = value.split("=", 1)
        beds[name] = path
    return beds


def collect_candidate_rows(args):
    bed_paths = parse_bed_args(args.bed)
    beds = {name: load_bed(path) for name, path in bed_paths.items() if is_present(path)}

    rows = []
    prelim_keys = set()
    pass_vcf_records = []

    with open_text(args.sc_vcf) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 8:
                continue
            chrom, pos, _id, ref, alts, qual, filt, info_text = parts[:8]
            info = parse_info(info_text)
            fmt = parts[8] if len(parts) > 8 else ""
            sample = parts[9] if len(parts) > 9 else ""
            alt_values = alts.split(",")

            if len(alt_values) > 1 and not args.allow_multiallelic:
                shared_filter = ["multiallelic"]
            else:
                shared_filter = []

            for alt_index, alt in enumerate(alt_values):
                if alt.startswith("<") or alt == ".":
                    continue
                key = (normalize_chrom(chrom), pos, ref, alt)
                vid = variant_id(chrom, pos, ref, alt)
                counts = parse_sample_counts(fmt, sample, alt_index)
                fallback = info_depth_alt(info, alt_index)
                sc_depth = counts["depth"] or fallback["depth"]
                sc_alt = counts["alt_count"] or fallback["alt_count"]
                sc_vaf = counts["vaf"] or fallback["vaf"]

                region_flags = [
                    name for name, intervals in beds.items()
                    if overlaps_bed(intervals, chrom, pos)
                ]

                filters = list(shared_filter)
                if to_int(sc_depth) < args.min_sc_depth:
                    filters.append("low_sc_depth")
                if to_int(sc_alt) < args.min_sc_alt_count:
                    filters.append("low_sc_alt_count")
                if to_float(sc_vaf) < args.min_sc_vaf:
                    filters.append("low_sc_vaf")
                if region_flags:
                    filters.append("high_risk_region")

                row = {
                    "variant_id": vid,
                    "CHROM": chrom,
                    "POS": pos,
                    "REF": ref,
                    "ALT": alt,
                    "sc_depth": sc_depth,
                    "sc_alt_count": sc_alt,
                    "sc_vaf": sc_vaf,
                    "blood_depth": "",
                    "blood_alt_count": "",
                    "blood_vaf": "",
                    "tissue_depth": "",
                    "tissue_alt_count": "",
                    "tissue_vaf": "",
                    "population_af": "",
                    "region_flags": ";".join(region_flags),
                    "_filters": filters,
                }
                rows.append(row)
                if not filters:
                    prelim_keys.add(key)

    blood = load_vcf_variants(args.blood_vcf, prelim_keys)
    tissue = load_vcf_variants(args.tissue_vcf, prelim_keys)
    population = load_vcf_variants(args.population_variants, prelim_keys)
    pon = load_vcf_variants(args.panel_of_normals, prelim_keys)

    for row in rows:
        chrom = row["CHROM"]
        pos = row["POS"]
        ref = row["REF"]
        alt = row["ALT"]
        key = (normalize_chrom(chrom), pos, ref, alt)
        filters = list(row.pop("_filters"))

        blood_data = blood.get(key, {})
        tissue_data = tissue.get(key, {})
        pop_data = population.get(key, {})
        pon_data = pon.get(key, {})

        if blood_data:
            if to_int(blood_data.get("depth")) < args.min_blood_depth:
                filters.append("low_blood_depth")
            if to_int(blood_data.get("alt_count")) > args.max_blood_alt_count:
                filters.append("blood_alt_support")
            if to_float(blood_data.get("vaf")) > args.max_blood_vaf:
                filters.append("blood_vaf")
            if not blood_data.get("alt_count") and not blood_data.get("vaf"):
                filters.append("blood_germline_record")
        elif args.min_blood_depth > 0 and is_present(args.blood_vcf):
            filters.append("missing_blood_coverage")
        if pop_data and to_float(pop_data.get("af") or pop_data.get("vaf")) > args.max_population_af:
            filters.append("population_af")
        if pon_data:
            filters.append("panel_of_normals")

        status = "PASS" if not filters else "filtered"
        row["blood_depth"] = blood_data.get("depth", "")
        row["blood_alt_count"] = blood_data.get("alt_count", "")
        row["blood_vaf"] = blood_data.get("vaf", "")
        row["tissue_depth"] = tissue_data.get("depth", "")
        row["tissue_alt_count"] = tissue_data.get("alt_count", "")
        row["tissue_vaf"] = tissue_data.get("vaf", "")
        row["population_af"] = pop_data.get("af", pop_data.get("vaf", ""))
        row["background_filter"] = ";".join(filters) if filters else "PASS"
        row["candidate_status"] = status
        if status == "PASS":
            pass_vcf_records.append((chrom, pos, ref, alt, row))

    return rows, pass_vcf_records


def write_outputs(rows, records, output_tsv, output_vcf, emit_filtered=False):
    os.makedirs(os.path.dirname(output_tsv), exist_ok=True)
    os.makedirs(os.path.dirname(output_vcf), exist_ok=True)
    fieldnames = [
        "variant_id", "CHROM", "POS", "REF", "ALT",
        "sc_depth", "sc_alt_count", "sc_vaf",
        "blood_depth", "blood_alt_count", "blood_vaf",
        "tissue_depth", "tissue_alt_count", "tissue_vaf",
        "population_af", "region_flags", "background_filter",
        "candidate_status",
    ]
    with open(output_tsv, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            if emit_filtered or row["candidate_status"] == "PASS":
                writer.writerow(row)

    with open(output_vcf, "w", encoding="utf-8") as handle:
        handle.write("##fileformat=VCFv4.2\n")
        handle.write("##source=scLongTrace.germline_background_filter\n")
        handle.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for chrom, pos, ref, alt, row in records:
            info = (
                f"SC_DP={row['sc_depth']};SC_AC={row['sc_alt_count']};"
                f"SC_VAF={row['sc_vaf']}"
            )
            handle.write(f"{chrom}\t{pos}\t{row['variant_id']}\t{ref}\t{alt}\t.\tPASS\t{info}\n")


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--sc-vcf", required=True)
    parser.add_argument("--blood-vcf", required=True)
    parser.add_argument("--tissue-vcf", default="")
    parser.add_argument("--output-tsv", required=True)
    parser.add_argument("--output-vcf", required=True)
    parser.add_argument("--population-variants", default="")
    parser.add_argument("--panel-of-normals", default="")
    parser.add_argument("--bed", action="append", default=[])
    parser.add_argument("--max-blood-alt-count", type=int, default=0)
    parser.add_argument("--max-blood-vaf", type=float, default=0.01)
    parser.add_argument("--min-blood-depth", type=int, default=0)
    parser.add_argument("--max-population-af", type=float, default=0.001)
    parser.add_argument("--min-sc-depth", type=int, default=5)
    parser.add_argument("--min-sc-alt-count", type=int, default=2)
    parser.add_argument("--min-sc-vaf", type=float, default=0.05)
    parser.add_argument("--allow-multiallelic", default="False")
    parser.add_argument("--emit-filtered", default="False")
    return parser.parse_args()


def main():
    args = parse_args()
    args.allow_multiallelic = str(args.allow_multiallelic).lower() == "true"
    args.emit_filtered = str(args.emit_filtered).lower() == "true"
    rows, records = collect_candidate_rows(args)
    write_outputs(rows, records, args.output_tsv, args.output_vcf, args.emit_filtered)


if __name__ == "__main__":
    main()
