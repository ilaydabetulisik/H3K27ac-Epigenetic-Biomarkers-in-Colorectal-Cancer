from pathlib import Path
import re
import os

import pandas as pd


ROOT = Path(os.environ["BASE"])
XLSX = Path(os.environ["CLINICAL_WORKBOOK"])
OUTDIR = ROOT / "metadata"

excluded_file = Path(os.environ["CRC_INPUTS"]) / "excluded_donors.txt"
EXCLUDED_DONORS_MAIN = {int(value) for value in excluded_file.read_text().split()}


def clean_text(value):
    if pd.isna(value):
        return "unknown"
    text = str(value).strip()
    if text == "" or text.lower() in {"nan", "no data", "0"}:
        return "unknown"
    return text


def t_group(value):
    text = clean_text(value).upper()
    if text == "UNKNOWN":
        return "unknown"
    if "T4" in text:
        return "T4"
    if "T2" in text or "T3" in text:
        return "T2_T3"
    return "unknown"


def n_status(value):
    text = clean_text(value).upper()
    if text == "UNKNOWN":
        return "unknown"
    if "N0" in text:
        return "N0"
    if "N1" in text or "N2" in text:
        return "N_pos"
    return "unknown"


def m_status(value):
    text = clean_text(value).upper()
    if text == "UNKNOWN":
        return "unknown"
    if "M1" in text:
        return "M1"
    if "MX" in text:
        return "Mx"
    if "M0" in text:
        return "M0"
    return "unknown"


def location_simple(clinical, pathological):
    text = f"{clean_text(clinical)} {clean_text(pathological)}".lower()
    if text == "unknown unknown":
        return "unknown"

    sigmoid_terms = ("rectal sigmoid", "rectosigmoid", "sigmoid", "straight junction")
    if any(term in text for term in sigmoid_terms):
        return "sigmoid_rectosigmoid"
    specific_colon_terms = (
        "ascending",
        "descending",
        "transverse",
        "hepatic flexure",
        "hepatic curvature",
        "splenic flexure",
    )
    if any(term in text for term in specific_colon_terms):
        return "colon"
    if re.search(r"\brectal\b|\brectum\b|\bdentate\b", text):
        return "rectal"
    if re.search(r"\bcolon\b|\bcolonic\b|\bcolorectal\b", text):
        return "colon"
    return "unknown"


def location_detail(clinical, pathological):
    text = f"{clean_text(clinical)} {clean_text(pathological)}".lower()
    if "rectal sigmoid" in text or "rectosigmoid" in text or "straight junction" in text:
        return "rectosigmoid"
    if "sigmoid" in text:
        return "sigmoid"
    if "ascending" in text:
        return "ascending_colon"
    if "descending" in text:
        return "descending_colon"
    if "transverse" in text:
        return "transverse_colon"
    if "hepatic flexure" in text or "hepatic curvature" in text:
        return "hepatic_flexure"
    if "splenic flexure" in text:
        return "splenic_flexure"
    if re.search(r"\brectal\b|\brectum\b|\bdentate\b", text):
        return "rectal"
    if re.search(r"\bcolon\b|\bcolonic\b|\bcolorectal\b", text):
        return "colon_unspecified"
    return "unknown"


def grade_three(pathological):
    text = clean_text(pathological).lower()
    if "poorly" in text:
        return "poor"
    if "moderately" in text:
        return "moderate"
    if "highly" in text:
        return "high"
    return "unknown"


def grade_binary(pathological):
    grade = grade_three(pathological)
    if grade == "poor":
        return "poor"
    if grade in {"moderate", "high"}:
        return "non_poor"
    return "unknown"


def is_numeric_sample(value):
    try:
        int(float(value))
        return True
    except (TypeError, ValueError):
        return False


def main():
    OUTDIR.mkdir(parents=True, exist_ok=True)

    raw = pd.read_excel(XLSX, sheet_name="Data1 Patient tissue info", header=2)
    raw = raw.rename(
        columns={
            "Sample": "patient_id",
            "T stage": "T_stage_raw",
            "N stage": "N_stage_raw",
            "M stage": "M_stage_raw",
            "TNM stage": "TNM_stage_raw",
            "Clinical diagnosis": "clinical_diagnosis",
            "Pathological diagnosis": "pathological_diagnosis",
        }
    )
    raw = raw[raw["patient_id"].apply(is_numeric_sample)].copy()
    raw["patient_id"] = raw["patient_id"].astype(float).astype(int)

    for col in [
        "T_stage_raw",
        "N_stage_raw",
        "M_stage_raw",
        "TNM_stage_raw",
        "clinical_diagnosis",
        "pathological_diagnosis",
    ]:
        raw[col] = raw[col].map(clean_text)

    out = raw[
        [
            "patient_id",
            "T_stage_raw",
            "N_stage_raw",
            "M_stage_raw",
            "TNM_stage_raw",
            "clinical_diagnosis",
            "pathological_diagnosis",
        ]
    ].copy()

    out["T_group"] = out["T_stage_raw"].map(t_group)
    out["N_status"] = out["N_stage_raw"].map(n_status)
    out["M_status"] = out["M_stage_raw"].map(m_status)
    out["location_simple"] = [
        location_simple(c, p)
        for c, p in zip(out["clinical_diagnosis"], out["pathological_diagnosis"])
    ]
    out["location_detail"] = [
        location_detail(c, p)
        for c, p in zip(out["clinical_diagnosis"], out["pathological_diagnosis"])
    ]
    out["grade_three"] = out["pathological_diagnosis"].map(grade_three)
    out["grade_binary"] = out["pathological_diagnosis"].map(grade_binary)
    out["has_TNM_stage_info"] = (
        (out["T_group"] != "unknown")
        | (out["N_status"] != "unknown")
        | (out["M_status"] != "unknown")
    )
    out["excluded_from_main_analysis"] = out["patient_id"].isin(EXCLUDED_DONORS_MAIN)

    out["normal_H3K27AC_sample_id"] = out["patient_id"].map(lambda x: f"N{x}_H3K27AC")
    out["tumor_H3K27AC_sample_id"] = out["patient_id"].map(lambda x: f"T{x}_H3K27AC")
    out["normal_H3K4ME3_sample_id"] = out["patient_id"].map(lambda x: f"N{x}_H3K4ME3")
    out["tumor_H3K4ME3_sample_id"] = out["patient_id"].map(lambda x: f"T{x}_H3K4ME3")

    out = out.sort_values("patient_id")
    out_path = OUTDIR / "crc_clinical_metadata_clean.tsv"
    out.to_csv(out_path, sep="\t", index=False)
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
