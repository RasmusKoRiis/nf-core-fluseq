#!/usr/bin/env python3
"""
Process influenza NGS QC CSV files.

Adds two columns:

1. NGS_QC_Sum – segment-wise QC issues, e.g. HA:MS|PB1:LC,FS|NP:LC
2. GISAID_Comment – "Review" when any QC issues are present, else "NA".
"""
import argparse
import math
import re
from pathlib import Path
import pandas as pd

# -----------------------------------------
# Column mappings
# -----------------------------------------
COVERAGE_COL = {
    "HA": "Coverage-HA",
    "NA": "Coverage-NA",
    "MP": "Coverage-M",
    "NP": "Coverage-NP",
    "NS": "Coverage-NS",
    "PA": "Coverage-PA",
    "PB1": "Coverage-PB1",
    "PB2": "Coverage-PB2",
}

COVERAGE_ALIASES = {
    "MP": ["Coverage-MP", "Coverage-M"],
}

FRAMESHIFT_COLS = {
    "HA": ["frameShifts HA1", "frameShifts HA2"],
    "NA": ["frameShifts NA"],
    "MP": ["frameShifts M1", "frameShifts M2", "frameShifts MP1", "frameShifts MP2"],
    "NP": ["frameShifts NP"],
    "NS": ["frameShifts NS"],
    "PA": ["frameShifts PA"],
    "PB1": ["frameShifts PB1"],
    "PB2": ["frameShifts PB2"],
}

MIXED_COLS = {
    "HA": ["Nextclade Mixed Sites HA1", "Nextclade Mixed Sites HA2"],
    "NA": ["Nextclade Mixed Sites NA"],
    "MP": [
        "Nextclade Mixed Sites M1",
        "Nextclade Mixed Sites M2",
        "Nextclade Mixed Sites MP1",
        "Nextclade Mixed Sites MP2",
    ],
    "NP": ["Nextclade Mixed Sites NP"],
    "NS": ["Nextclade Mixed Sites NS"],
    "PA": ["Nextclade Mixed Sites PA"],
    "PB1": ["Nextclade Mixed Sites PB1"],
    "PB2": ["Nextclade Mixed Sites PB2"],
}

SEGMENT_ORDER = ["HA", "NA", "MP", "NP", "NS", "PA", "PB1", "PB2"]


# -----------------------------------------
# Core summarisation logic
# -----------------------------------------
MISSING_TOKENS = {"", "NA", "NAN", "NONE", "NULL", "N/A", "-"}

SUBTYPE_RESULT_MAP = {
    "H3N2": "A/H3N2",
    "H1N1": "A/H1N1",
    "VICVIC": "B/Victoria",
    "VIC": "B/Victoria",
    "YAMYAM": "B/Yamagata",
    "YAM": "B/Yamagata",
}


def is_missing_value(value) -> bool:
    if value is None or pd.isna(value):
        return True
    return str(value).strip().upper() in MISSING_TOKENS


def get_coverage_value(row: pd.Series, seg: str):
    for col in COVERAGE_ALIASES.get(seg, [COVERAGE_COL[seg]]):
        value = row.get(col)
        if not is_missing_value(value):
            return value
    return row.get(COVERAGE_COL[seg])


def has_low_or_missing_coverage(row: pd.Series, seg: str) -> bool:
    cov_raw = get_coverage_value(row, seg)
    if is_missing_value(cov_raw):
        return True

    cov_val = pd.to_numeric(cov_raw, errors="coerce")
    if pd.isna(cov_val):
        return True

    return float(cov_val) < 80


def segment_issues(row, seg):
    issues = []

    # Frameshift: any present value not equal to "No frameShifts".
    for col in FRAMESHIFT_COLS[seg]:
        val = row.get(col)
        if is_missing_value(val):
            continue
        if str(val).strip().lower() != "no frameshifts":
            issues.append("FS")
            break

    # Low coverage includes absent, non-numeric, zero, and <80% coverage.
    if has_low_or_missing_coverage(row, seg):
        issues.append("LC")
    return issues


def qc_summary(row: pd.Series) -> str:
    """Return QC summary string for one row."""
    segments_out = []
    for seg in SEGMENT_ORDER:
        issues = segment_issues(row, seg)

        # Mixed sites: coerce each to numeric and sum.
        ms_sum = 0.0
        for col in MIXED_COLS[seg]:
            v = pd.to_numeric(row.get(col), errors="coerce")
            if pd.notna(v):
                ms_sum += float(v)
        if ms_sum > 3:
            issues.append("MS")

        if issues:
            segments_out.append(f"{seg}:{','.join(sorted(issues))}")

    return "|".join(segments_out)


def has_minimum_result_coverage(row: pd.Series) -> bool:
    for seg in ("HA", "NA"):
        cov_raw = get_coverage_value(row, seg)
        if is_missing_value(cov_raw):
            return False
        cov_val = pd.to_numeric(cov_raw, errors="coerce")
        if pd.isna(cov_val) or float(cov_val) < 30:
            return False
    return True


def strict_sekvens_resultat(row: pd.Series) -> str:
    subtype = str(row.get("Subtype", "")).strip()
    if not subtype or subtype.upper() in MISSING_TOKENS:
        return "NA"

    if not has_minimum_result_coverage(row):
        return "NA"

    return SUBTYPE_RESULT_MAP.get(subtype, subtype)


def count_or_none(value):
    value = pd.to_numeric(value, errors="coerce")
    if pd.isna(value) or not math.isfinite(value) or value < 0 or int(value) != value:
        return None
    return int(value)


def consensus_mixed_counts(path):
    from Bio.SeqIO.FastaIO import SimpleFastaParser

    counts = {}
    with path.open() as handle:
        for header, seq in SimpleFastaParser(handle):
            sample, _, suffix = header.partition("|")
            match = re.match(r"\d+-(HA|NA|MP|M|NP|NS|PA|PB1|PB2)(?:-|$)", suffix)
            if not match:
                raise ValueError(f"Unrecognized segment in exported FASTA header: {header}")
            segment = match[1] if match[1] != "M" else "MP"
            key = (sample.replace("!", "-"), segment)
            if key in counts:
                raise ValueError(f"Duplicate exported consensus for {sample}, {segment}")
            counts[key] = sum(base in "RYSWKMBDHV" for base in seq.upper()) if seq else None
    return counts


def human_segment_qc(df, fasta, output):
    counts = consensus_mixed_counts(fasta)
    summaries = {}
    evidence = []
    if df["Sample"].isna().any() or not df["Sample"].is_unique:
        raise ValueError("Segment QC requires one report row per sample")
    # A routine invocation is one pool. Explicit Pool labels separate multiplex pools.
    pools = df["Pool"] if "Pool" in df else pd.Series("run", index=df.index)
    runs = df["RunID"].fillna("Unknown") if "RunID" in df else pd.Series("Unknown", index=df.index)
    complete_pools = pools.notna().groupby(runs).all()
    for (run_id, pool), members in df.groupby([runs, pools], sort=False, dropna=False):
        # Unknown membership or a reused barcode cannot give a reliable pool denominator.
        usable_pool = complete_pools[run_id] and ("Barcode" not in members or members["Barcode"].dropna().is_unique)
        records = members.to_dict("records")
        reads = {}
        totals = {}
        for seg in SEGMENT_ORDER:
            values = {}
            for row in records:
                count = count_or_none(row.get(f"DEPTH_{seg}"))
                if count is None and str(row.get("Internal_Barcode_Mode")) == "filter":
                    total_reads = count_or_none(row.get("Internal_Barcode_Total_Reads"))
                    if total_reads is not None and total_reads == count_or_none(
                        row.get("Internal_Barcode_Removed_Reads")
                    ):
                        count = 0
                values[row["Sample"]] = count
            reads[seg] = values
            totals[seg] = sum(values.values()) if usable_pool and None not in values.values() else None
        for row in records:
            sample = row["Sample"]
            flagged = []
            for seg in SEGMENT_ORDER:
                exported = (sample, seg) in counts
                count = reads[seg][sample]
                total = totals[seg]
                others = total - count if total is not None else None
                pct = 100 * count / others if others else None
                mixed = max(
                    (n for col in MIXED_COLS[seg] if (n := count_or_none(row.get(col))) is not None), default=None
                )
                source = "Nextclade"
                if mixed is None:
                    mixed = counts.get((sample, seg))
                    source = "FASTA" if mixed is not None else "Not assessed"
                trigger = 3 if seg in ("HA", "NA") else 4
                mixed_status = "Not assessed"
                if mixed is not None:
                    mixed_status = "Review" if mixed >= trigger else "Within limit"
                read_status = "Not assessed"
                if exported and pct is not None:
                    read_status = "Review" if count * 5000 <= others else "Within limit"
                issues = segment_issues(row, seg)
                if mixed_status == "Review":
                    issues.append("MS")
                if read_status == "Review":
                    issues.append("LR")
                flags = ",".join(sorted(issues))
                if flags:
                    flagged.append(f"{seg}:{flags}")
                evidence.append(
                    dict(
                        RunID=run_id,
                        Pool=pool,
                        Sample=sample,
                        Barcode=row.get("Barcode"),
                        Segment=seg,
                        Exported=exported,
                        Segment_Reads=count,
                        Other_Segment_Reads=others,
                        Relative_Reads_Pct=round(pct, 6) if pct is not None else None,
                        Relative_Reads_Status=read_status,
                        Mixed_Sites=mixed,
                        Mixed_Sites_Source=source,
                        Mixed_Sites_Review_At=trigger,
                        Mixed_Sites_Status=mixed_status,
                        Flags=flags,
                    )
                )
            summaries[sample] = "|".join(flagged)
    pd.DataFrame(evidence).to_csv(output, sep="\t", index=False, na_rep="NA")
    return df["Sample"].map(summaries)


def process_file(in_csv: Path, out_csv: Path, segment_fasta=None, segment_qc=None) -> None:
    # Read and normalize blanks to <NA>
    df = pd.read_csv(in_csv, low_memory=False, dtype={"Sample": str, "Pool": str, "Barcode": str, "RunID": str})
    obj_cols = df.select_dtypes(include="object").columns
    if len(obj_cols):
        # strip spaces and normalize common empty-like tokens to NA
        df[obj_cols] = df[obj_cols].apply(lambda s: s.str.replace(r"[\u00A0\u200B\uFEFF]", " ", regex=True).str.strip())
        df[obj_cols] = df[obj_cols].replace(to_replace=r"(?i)^(?:na|nan|none|null|n/?a|-)?$", value=pd.NA, regex=True)
        df = df.replace(r"^\s*$", pd.NA, regex=True)

    # Build QC summary
    if segment_fasta is not None:
        df["NGS_QC_Sum"] = human_segment_qc(df, segment_fasta, segment_qc)
    else:
        df["NGS_QC_Sum"] = df.apply(qc_summary, axis=1)

    # If no issues, make it an empty string instead of "NA"
    df["NGS_QC_Sum"] = df["NGS_QC_Sum"].replace(r"^\s*$", "", regex=True)

    # GISAID comment: "Review" if any issues, else empty string
    df["GISAID_Comment"] = df["NGS_QC_Sum"].apply(lambda x: "Review" if str(x).strip() else "")

    # Only call a sequence result when HA and NA coverage are both at least 30%.
    if "Subtype" in df.columns:
        df["Sekvens_Resultat"] = df.apply(strict_sekvens_resultat, axis=1)

    # Write with NA shown explicitly
    df.to_csv(out_csv, index=False, na_rep="NA")
    print(f"Wrote processed file to {out_csv}")  # noqa: T201


# -----------------------------------------
# CLI
# -----------------------------------------
def main() -> None:
    parser = argparse.ArgumentParser(description="Add NGS_QC_Sum and GISAID_Comment columns to influenza QC CSV files")
    parser.add_argument("input", type=Path, help="Input CSV file")
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        help="Output CSV file (default: <input>_processed.csv)",
    )
    parser.add_argument("--segment-fasta", type=Path, help="Exported human FASTQ consensus FASTA")
    parser.add_argument("--segment-qc", type=Path, help="Output human FASTQ segment evidence TSV")
    args = parser.parse_args()
    if bool(args.segment_fasta) != bool(args.segment_qc):
        parser.error("--segment-fasta and --segment-qc must be provided together")

    out_path = args.output or args.input.with_name(f"{args.input.stem}_processed.csv")
    process_file(args.input, out_path, args.segment_fasta, args.segment_qc)


if __name__ == "__main__":
    main()
