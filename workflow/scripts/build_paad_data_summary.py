#!/usr/bin/env python3

import argparse
from pathlib import Path

import pandas as pd


def clean(value):
    if pd.isna(value):
        return ""
    text = str(value).strip()
    if text.endswith(".0"):
        text = text[:-2]
    return text


def read_lines(path):
    if not path:
        return []
    p = Path(path)
    if not p.exists():
        return []
    return [line.strip() for line in p.read_text(encoding="utf-8").splitlines() if line.strip()]


def wgs_file_map(paths):
    files = {}
    for path in paths:
        parts = path.split("/")
        if "WGS_processed" not in parts:
            continue
        idx = parts.index("WGS_processed")
        if idx + 1 >= len(parts):
            continue
        sample = parts[idx + 1]
        if path.endswith(".sorted.markdup.bam"):
            files.setdefault(sample, {})["bam"] = path
        elif path.endswith(".g.vcf.gz"):
            files.setdefault(sample, {})["gvcf"] = path
    return files


def parse_wc_counts(path):
    counts = {}
    if not path:
        return counts
    p = Path(path)
    if not p.exists():
        return counts
    for line in p.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.endswith(" total"):
            continue
        parts = line.split(maxsplit=1)
        if len(parts) != 2:
            continue
        try:
            count = int(parts[0])
        except ValueError:
            continue
        counts[parts[1]] = count
    return counts


def barcode_file_maps(counts):
    samples = {}
    raw_bc = {}
    for path, count in counts.items():
        parent = Path(path).parent.name
        name = Path(path).name
        if name == "cellSNP.samples.tsv":
            samples[parent] = {"path": path, "count": count}
        elif name.endswith(".BC.txt"):
            raw_bc[parent] = {"path": path, "count": count}
    return samples, raw_bc


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--metadata-xlsx", required=True)
    parser.add_argument("--snp5-dirs", required=True)
    parser.add_argument("--snp6-dirs", required=True)
    parser.add_argument("--wgs-dirs", required=True)
    parser.add_argument("--wgs-key-files", required=True)
    parser.add_argument("--bam-manifest", required=True)
    parser.add_argument("--snp5-root", required=True)
    parser.add_argument("--snp6-root", required=True)
    parser.add_argument("--wgs-root", required=True)
    parser.add_argument("--barcode-counts", default="")
    parser.add_argument("--output-summary", required=True)
    parser.add_argument("--output-counts", required=True)
    parser.add_argument("--output-unmatched", required=True)
    args = parser.parse_args()

    df = pd.read_excel(args.metadata_xlsx)
    df = df[df["ID_MAS"].notna() & (df["ID_MAS"].astype(str).str.strip() != "")].copy()

    snp5_dirs = set(x for x in read_lines(args.snp5_dirs) if x != "logs")
    snp6_dirs = set(x for x in read_lines(args.snp6_dirs) if x != "logs")
    wgs_dirs = set(read_lines(args.wgs_dirs))
    wgs_files = wgs_file_map(read_lines(args.wgs_key_files))
    barcode_counts = parse_wc_counts(args.barcode_counts)
    samples_barcode, raw_bc_barcode = barcode_file_maps(barcode_counts)

    bam_manifest = pd.read_csv(args.bam_manifest, sep="\t")
    run_to_sample = {}
    sample_to_run = {}
    for _, row in bam_manifest.iterrows():
        sample_id = clean(row["sample_id"])
        bam_name = Path(clean(row["bam_path"])).name
        run_dir = bam_name.removesuffix(".bam")
        run_to_sample[run_dir] = sample_id
        sample_to_run[sample_id] = run_dir

    donor_to_blood = {}
    for _, row in df.iterrows():
        donor_id = clean(row.get("donor_ID"))
        blood_id = clean(row.get("血样WGS编号"))
        if donor_id and blood_id:
            donor_to_blood.setdefault(donor_id, blood_id)

    rows = []
    for _, row in df.iterrows():
        donor_id = clean(row.get("donor_ID"))
        tissue_id = clean(row.get("Tissue_ID"))
        sample_id = clean(row.get("sample_ID"))
        id_mas = clean(row.get("ID_MAS"))

        if id_mas in snp5_dirs:
            mas_batch = "SNP5"
            mas_result_dir_name = id_mas
            mas_logical_id = id_mas
            mas_result_dir = str(Path(args.snp5_root) / id_mas)
            mas_raw_run_dir = ""
            mas_result_exists = "yes"
        elif id_mas in sample_to_run and sample_to_run[id_mas] in snp6_dirs:
            mas_batch = "SNP6"
            mas_raw_run_dir = sample_to_run[id_mas]
            mas_result_dir_name = id_mas
            mas_logical_id = id_mas
            mas_result_dir = str(Path(args.snp6_root) / mas_raw_run_dir)
            mas_result_exists = "yes"
        else:
            mas_batch = "unmatched"
            mas_raw_run_dir = ""
            mas_result_dir_name = id_mas
            mas_logical_id = id_mas
            mas_result_dir = ""
            mas_result_exists = "no"

        barcode_key = mas_raw_run_dir if mas_batch == "SNP6" else id_mas
        samples_barcode_info = samples_barcode.get(barcode_key, {})
        raw_bc_info = raw_bc_barcode.get(barcode_key, {})

        blood_id = clean(row.get("血样WGS编号"))
        effective_blood_id = blood_id or donor_to_blood.get(donor_id, "")
        tissue_wgs_id = clean(row.get("组织WGS编号"))
        blood_status = clean(row.get("血样WGS是否送测"))
        tissue_status = clean(row.get("组织WGS是否送测"))

        blood_exists = "yes" if blood_id and blood_id in wgs_dirs else ("no" if blood_id else "")
        effective_blood_exists = "yes" if effective_blood_id and effective_blood_id in wgs_dirs else ("no" if effective_blood_id else "")
        tissue_exists = "yes" if tissue_wgs_id and tissue_wgs_id in wgs_dirs else ("no" if tissue_wgs_id else "")

        if blood_id and tissue_wgs_id:
            pairing_class = "blood+tissue"
        elif blood_id:
            pairing_class = "blood_only"
        elif tissue_wgs_id:
            pairing_class = "tissue_only"
        else:
            pairing_class = "no_WGS"

        if effective_blood_id and tissue_wgs_id:
            effective_pairing_class = "effective_blood+tissue"
        elif effective_blood_id:
            effective_pairing_class = "effective_blood_only"
        elif tissue_wgs_id:
            effective_pairing_class = "tissue_only"
        else:
            effective_pairing_class = "no_WGS"

        rows.append({
            "donor_ID": donor_id,
            "Tissue_ID": tissue_id,
            "sample_ID": sample_id,
            "ID_MAS": id_mas,
            "sample_type": clean(row.get("sample_type")),
            "sample_extra_info": clean(row.get("sample_extra_info")),
            "MAS_batch": mas_batch,
            "MAS_logical_id": mas_logical_id,
            "MAS_result_dir_name": mas_result_dir_name,
            "MAS_raw_run_dir": mas_raw_run_dir,
            "MAS_result_dir": mas_result_dir,
            "MAS_base_vcf": f"{mas_result_dir}/cellSNP.base.vcf.gz" if mas_result_dir else "",
            "MAS_samples_tsv": f"{mas_result_dir}/cellSNP.samples.tsv" if mas_result_dir else "",
            "cell_barcode_file": samples_barcode_info.get("path", f"{mas_result_dir}/cellSNP.samples.tsv" if mas_result_dir else ""),
            "cell_barcode_count": samples_barcode_info.get("count", ""),
            "MAS_AD_mtx": f"{mas_result_dir}/cellSNP.tag.AD.mtx" if mas_result_dir else "",
            "MAS_DP_mtx": f"{mas_result_dir}/cellSNP.tag.DP.mtx" if mas_result_dir else "",
            "MAS_OTH_mtx": f"{mas_result_dir}/cellSNP.tag.OTH.mtx" if mas_result_dir else "",
            "MAS_result_exists": mas_result_exists,
            "blood_WGS_status_metadata": blood_status,
            "blood_WGS_id": blood_id,
            "blood_WGS_dir": str(Path(args.wgs_root) / blood_id) if blood_id else "",
            "blood_WGS_bam": wgs_files.get(blood_id, {}).get("bam", "") if blood_id else "",
            "blood_WGS_gvcf": wgs_files.get(blood_id, {}).get("gvcf", "") if blood_id else "",
            "blood_WGS_exists": blood_exists,
            "effective_blood_WGS_id": effective_blood_id,
            "effective_blood_WGS_source": "metadata" if blood_id else ("same_donor_inferred" if effective_blood_id else ""),
            "effective_blood_WGS_dir": str(Path(args.wgs_root) / effective_blood_id) if effective_blood_id else "",
            "effective_blood_WGS_bam": wgs_files.get(effective_blood_id, {}).get("bam", "") if effective_blood_id else "",
            "effective_blood_WGS_gvcf": wgs_files.get(effective_blood_id, {}).get("gvcf", "") if effective_blood_id else "",
            "effective_blood_WGS_exists": effective_blood_exists,
            "tissue_WGS_status_metadata": tissue_status,
            "tissue_WGS_id": tissue_wgs_id,
            "tissue_WGS_dir": str(Path(args.wgs_root) / tissue_wgs_id) if tissue_wgs_id else "",
            "tissue_WGS_bam": wgs_files.get(tissue_wgs_id, {}).get("bam", "") if tissue_wgs_id else "",
            "tissue_WGS_gvcf": wgs_files.get(tissue_wgs_id, {}).get("gvcf", "") if tissue_wgs_id else "",
            "tissue_WGS_exists": tissue_exists,
            "pairing_class": pairing_class,
            "effective_pairing_class": effective_pairing_class,
        })

    out = pd.DataFrame(rows)
    Path(args.output_summary).parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.output_summary, sep="\t", index=False)

    counts = pd.DataFrame([
        {"metric": "MAS_expected_from_metadata", "value": len(out)},
        {"metric": "MAS_SNP5_matched", "value": int((out["MAS_batch"] == "SNP5").sum())},
        {"metric": "MAS_SNP6_matched", "value": int((out["MAS_batch"] == "SNP6").sum())},
        {"metric": "MAS_unmatched", "value": int((out["MAS_batch"] == "unmatched").sum())},
        {"metric": "cellSNP_samples_tsv_rows_with_count", "value": int((out["cell_barcode_count"] != "").sum())},
        {"metric": "total_cell_barcodes_from_cellSNP_samples", "value": int(pd.to_numeric(out["cell_barcode_count"], errors="coerce").sum())},
        {"metric": "blood_WGS_unique_nonblank_metadata", "value": out.loc[out["blood_WGS_id"] != "", "blood_WGS_id"].nunique()},
        {"metric": "blood_WGS_rows_nonblank_metadata", "value": int((out["blood_WGS_id"] != "").sum())},
        {"metric": "blood_WGS_status_yes_rows", "value": int((out["blood_WGS_status_metadata"] == "是").sum())},
        {"metric": "effective_blood_WGS_unique_after_same_donor_inference", "value": out.loc[out["effective_blood_WGS_id"] != "", "effective_blood_WGS_id"].nunique()},
        {"metric": "effective_blood_WGS_rows_after_same_donor_inference", "value": int((out["effective_blood_WGS_id"] != "").sum())},
        {"metric": "tissue_WGS_unique_nonblank_metadata", "value": out.loc[out["tissue_WGS_id"] != "", "tissue_WGS_id"].nunique()},
        {"metric": "tissue_WGS_rows_nonblank_metadata", "value": int((out["tissue_WGS_id"] != "").sum())},
        {"metric": "both_blood_and_tissue_rows", "value": int((out["pairing_class"] == "blood+tissue").sum())},
        {"metric": "effective_blood_and_tissue_rows", "value": int((out["effective_pairing_class"] == "effective_blood+tissue").sum())},
        {"metric": "WGS_processed_top_level_dirs", "value": len(wgs_dirs)},
    ])
    counts.to_csv(args.output_counts, sep="\t", index=False)

    expected_mas_dirs = set(out["ID_MAS"]) | set(out["MAS_raw_run_dir"])
    unmatched = []
    for name in sorted(snp5_dirs - set(out["ID_MAS"])):
        unmatched.append({"source": "SNP5_dir_not_in_metadata_ID_MAS", "id": name})
    for name in sorted(snp6_dirs - set(run_to_sample)):
        unmatched.append({"source": "SNP6_run_dir_not_in_bam_manifest", "id": name})
    expected_wgs = set(out["blood_WGS_id"]) | set(out["tissue_WGS_id"])
    expected_wgs.discard("")
    for name in sorted(wgs_dirs - expected_wgs):
        unmatched.append({"source": "WGS_dir_not_used_by_MAS_metadata", "id": name})
    pd.DataFrame(unmatched).to_csv(args.output_unmatched, sep="\t", index=False)


if __name__ == "__main__":
    main()
