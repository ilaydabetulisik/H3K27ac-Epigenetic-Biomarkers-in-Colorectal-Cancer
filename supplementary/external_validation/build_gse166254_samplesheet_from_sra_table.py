#!/usr/bin/env python3
import argparse
import csv
import os
import re
import sys


FIELDNAMES = [
    "sample_id",
    "patient_id",
    "condition",
    "mark",
    "sample_type",
    "control_id",
    "replicate",
    "batch",
    "fastq_1",
    "fastq_2",
]


def read_gsm_labels(path):
    labels = {}
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"gsm", "label"}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError(f"{path} must contain columns: {', '.join(sorted(required))}")
        for row in reader:
            gsm = row["gsm"].strip()
            label = row["label"].strip()
            if gsm:
                labels[gsm] = label
    return labels


def read_sra_table(path):
    by_gsm = {}
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle)
        if "Run" not in (reader.fieldnames or []) or "GEO_Accession (exp)" not in (reader.fieldnames or []):
            raise ValueError(f"{path} must contain 'Run' and 'GEO_Accession (exp)' columns")
        for row in reader:
            gsm = row["GEO_Accession (exp)"].strip()
            run = row["Run"].strip()
            if not gsm or not run:
                continue
            if gsm in by_gsm:
                raise ValueError(f"Duplicate GSM in SRA table: {gsm}")
            by_gsm[gsm] = row
    return by_gsm


def parse_manual_label(gsm, label):
    m = re.match(r"^(\d{4,6})([TN])\s+(.+)$", label, flags=re.IGNORECASE)
    if not m:
        raise ValueError(f"Could not parse label for {gsm}: {label}")
    patient = m.group(1)
    condition = "TUMOR" if m.group(2).upper() == "T" else "NORMAL"
    assay_text = m.group(3).lower()
    if "input" in assay_text:
        mark = "INPUT"
        sample_type = "input"
    elif "h3k27" in assay_text:
        mark = "H3K27AC"
        sample_type = "chip"
    else:
        raise ValueError(f"Could not determine assay type for {gsm}: {label}")
    suffix = "T" if condition == "TUMOR" else "N"
    sample_id = f"{patient}_{suffix}_{mark}"
    return patient, condition, mark, sample_type, sample_id


def build_records(labels, sra_by_gsm, fastq_dir, donor=None):
    records = []
    missing_gsm = []
    for gsm, label in labels.items():
        if gsm not in sra_by_gsm:
            missing_gsm.append(gsm)
            continue
        patient, condition, mark, sample_type, sample_id = parse_manual_label(gsm, label)
        if donor and patient != donor:
            continue
        run = sra_by_gsm[gsm]["Run"].strip()
        records.append({
            "gsm": gsm,
            "label": label,
            "run": run,
            "sample_id": sample_id,
            "patient_id": patient,
            "condition": condition,
            "mark": mark,
            "sample_type": sample_type,
            "control_id": "",
            "replicate": "1",
            "batch": "GSE166254",
            "fastq_1": os.path.join(fastq_dir, f"{run}.fastq.gz"),
            "fastq_2": "",
        })
    if missing_gsm:
        raise ValueError("GSMs from manual label table missing in SRA table: " + ", ".join(missing_gsm))
    return records


def select_usable_rows(records, include_unused_inputs=False):
    by_key = {
        (r["patient_id"], r["condition"], r["sample_type"]): r
        for r in records
    }
    usable = []
    used_input_ids = set()
    missing_controls = []
    for r in records:
        if r["sample_type"] != "chip":
            continue
        ctrl = by_key.get((r["patient_id"], r["condition"], "input"))
        if not ctrl:
            missing_controls.append(r)
            continue
        out = dict(r)
        out["control_id"] = ctrl["sample_id"]
        usable.append(out)
        used_input_ids.add(ctrl["sample_id"])

    for r in records:
        if r["sample_type"] != "input":
            continue
        if include_unused_inputs or r["sample_id"] in used_input_ids:
            usable.append(dict(r))

    usable.sort(key=lambda r: (
        int(r["patient_id"]),
        0 if r["condition"] == "NORMAL" else 1,
        0 if r["sample_type"] == "input" else 1,
    ))
    return usable, missing_controls


def write_samplesheet(rows, out):
    os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
    with open(out, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDNAMES)
        writer.writeheader()
        for row in rows:
            writer.writerow({k: row.get(k, "") for k in FIELDNAMES})


def write_audit(records, rows, missing_controls, out):
    os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
    used_by_id = {r["sample_id"]: r for r in rows}
    used_ids = set(used_by_id)
    with open(out, "w", newline="") as handle:
        fieldnames = [
            "status", "gsm", "run", "label", "sample_id", "patient_id",
            "condition", "mark", "sample_type", "control_id", "fastq_1",
        ]
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        missing_ids = {r["sample_id"] for r in missing_controls}
        for row in sorted(records, key=lambda r: (int(r["patient_id"]), r["sample_id"])):
            if row["sample_id"] in used_ids:
                status = "included"
            elif row["sample_id"] in missing_ids:
                status = "excluded_missing_input_control"
            elif row["sample_type"] == "input":
                status = "excluded_unused_input"
            else:
                status = "excluded"
            writer.writerow({
                "status": status,
                "gsm": row["gsm"],
                "run": row["run"],
                "label": row["label"],
                "sample_id": row["sample_id"],
                "patient_id": row["patient_id"],
                "condition": row["condition"],
                "mark": row["mark"],
                "sample_type": row["sample_type"],
                "control_id": used_by_id.get(row["sample_id"], row).get("control_id", ""),
                "fastq_1": row["fastq_1"],
            })


def main():
    parser = argparse.ArgumentParser(
        description="Build a GSE166254 Nextflow samplesheet using a manual GSM label map and SRA RunTable."
    )
    parser.add_argument("--sra-run-table", required=True)
    parser.add_argument("--gsm-labels", required=True)
    parser.add_argument("--fastq-dir", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--audit", default=None)
    parser.add_argument("--donor", default=None, help="Optional single patient id, e.g. 17627")
    parser.add_argument("--include-unused-inputs", action="store_true")
    args = parser.parse_args()

    labels = read_gsm_labels(args.gsm_labels)
    sra_by_gsm = read_sra_table(args.sra_run_table)
    records = build_records(labels, sra_by_gsm, args.fastq_dir, donor=args.donor)
    rows, missing_controls = select_usable_rows(records, include_unused_inputs=args.include_unused_inputs)

    write_samplesheet(rows, args.out)
    audit = args.audit or os.path.splitext(args.out)[0] + ".audit.tsv"
    write_audit(records, rows, missing_controls, audit)

    n_chip = sum(r["sample_type"] == "chip" for r in rows)
    n_input = sum(r["sample_type"] == "input" for r in rows)
    patients = sorted({r["patient_id"] for r in rows}, key=int)
    print(f"Wrote samplesheet: {args.out}")
    print(f"Wrote audit table: {audit}")
    print(f"Included rows: {len(rows)} ({n_chip} chip, {n_input} input)")
    print(f"Included patients: {', '.join(patients)}")
    if missing_controls:
        print("Excluded ChIP samples without matching input:", file=sys.stderr)
        for r in missing_controls:
            print(f"  {r['sample_id']} ({r['gsm']}, {r['label']})", file=sys.stderr)


if __name__ == "__main__":
    main()
