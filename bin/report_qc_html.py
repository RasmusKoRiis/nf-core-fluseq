#!/usr/bin/env python3
"""Render a human FASTQ report as an offline QC overview; Python standard library only."""

import argparse
import csv
import hashlib
import html
import io
import json
import math
import re
from collections import Counter
from pathlib import Path
from statistics import median

VERSION = "1.1.0"
SEGMENTS = ("HA", "NA", "MP", "NP", "NS", "PA", "PB1", "PB2")
PROTEINS = ("HA1", "HA2", "NA", "M1", "M2", "NP", "NS", "PA", "PB1", "PB2")
MISSING = {"", "NA", "NAN", "NONE", "NULL", "N/A", "-"}
COVERAGE_THRESHOLD = 80
SUBTYPES = {
    "H3N2": "A/H3N2",
    "H1N1": "A/H1N1",
    "VIC": "B/Victoria",
    "VICVIC": "B/Victoria",
    "YAM": "B/Yamagata",
    "YAMYAM": "B/Yamagata",
}


def clean(value):
    value = (value or "").strip()
    return "" if value.upper() in MISSING else value


def number(value, maximum=None):
    try:
        result = float(clean(value))
    except ValueError:
        return None
    if not math.isfinite(result) or result < 0 or (maximum is not None and result > maximum):
        return None
    return result


def coverage(row, segment):
    aliases = ("Coverage-MP", "Coverage-M") if segment == "MP" else (f"Coverage-{segment}",)
    for column in aliases:
        if clean(row.get(column)):
            return number(row[column], 100)
    return None


def counts(values):
    return dict(sorted(Counter(values).items(), key=lambda item: (-item[1], item[0])))


def read_csv(path):
    raw = path.read_bytes()
    reader = csv.DictReader(io.StringIO(raw.decode("utf-8-sig"), newline=""))
    fields = reader.fieldnames
    if not fields or not {"Sample", "sample_id"}.intersection(fields):
        raise ValueError("The input CSV must contain a Sample column.")
    if len(set(fields)) != len(fields):
        raise ValueError("The input CSV contains duplicate column names.")
    rows = []
    identity = "sample_id" if "sample_id" in fields else "Sample"
    identifiers = set()
    for row in reader:
        if None in row or any(value is None for value in row.values()):
            raise ValueError(
                f"Malformed CSV record ending at line {reader.line_num}: column count differs from header."
            )
        sample = clean(row[identity])
        if not sample:
            raise ValueError(f"Missing Sample at CSV line {reader.line_num}.")
        if sample in identifiers:
            raise ValueError(f"Duplicate Sample at CSV line {reader.line_num}; one row per sample is required.")
        identifiers.add(sample)
        rows.append(row)
    if identity == "sample_id":
        # The standalone legacy renderer can still run without the adapter.
        from report_schema import legacy_table

        fields, rows = legacy_table((fields, rows), "fastq")
    return fields, rows, hashlib.sha256(raw).hexdigest()


def reference_hit(row, segment):
    aliases = ("MP", "M") if segment == "MP" else (segment,)
    columns = [f"Reassortment_{alias}" for alias in aliases]
    if not any(col in row for col in columns) and ("Conclusion" in row or "Reassortment" in row):
        columns = aliases
    raw = next((clean(row.get(col)) for col in columns if clean(row.get(col))), "")
    hit = {"raw": raw, "state": "Unavailable", "origin": "", "subtype": ""}
    if not raw:
        return hit
    if raw.casefold() == "missing":
        hit["state"] = "No hit"
    elif raw.startswith("TooLow"):
        hit["state"] = "Low identity"
    else:
        reference = re.sub(r"\(M:[^()]*\)$", "", raw)
        parts = [part.strip() for part in reference.split("|")]
        if len(parts) == 3:
            hit["origin"], hit["subtype"] = parts[:2]
            hit["state"] = (
                "Partial annotation"
                if any(not clean(part) or part.upper() == "UNKNOWN" for part in parts)
                else "Reference hit"
            )
        else:
            hit["state"] = "Reported text"
    return hit


def reported_lr_segments(summary):
    flagged = set()
    for entry in summary.split("|"):
        segment, _, flags = entry.partition(":")
        segment = segment.strip().upper()
        if "LR" in {flag.strip().upper() for flag in flags.split(",")}:
            flagged.add("MP" if segment == "M" else segment)
    return [segment for segment in SEGMENTS if segment in flagged]


def read_relative_reads(path, rows):
    runs = {clean(row["Sample"]): clean(row.get("RunID")) for row in rows}
    evidence = {}
    raw = path.read_bytes()
    source = {"filename": path.name, "sha256": hashlib.sha256(raw).hexdigest()}
    if not rows and not raw.strip():
        return evidence, source
    reader = csv.DictReader(io.StringIO(raw.decode("utf-8-sig"), newline=""), delimiter="\t")
    required = {
        "Sample",
        "Segment",
        "Relative_Reads_Status",
        "Relative_Reads_Pct",
        "Segment_Reads",
        "Other_Segment_Reads",
    }
    if not required.issubset(reader.fieldnames or []):
        raise ValueError(f"{path.name} lacks required segment QC columns.")
    for row in reader:
        if None in row or any(value is None for value in row.values()):
            raise ValueError(f"Malformed segment QC record in {path.name} at line {reader.line_num}.")
        sample = clean(row["Sample"])
        segment = (row["Segment"] or "").strip()
        segment = "MP" if segment == "M" else segment
        run = clean(row.get("RunID"))
        if sample not in runs or segment not in SEGMENTS or (run and runs[sample] and run != runs[sample]):
            raise ValueError(f"{path.name} line {reader.line_num} does not match the run, sample or segment.")
        by_segment = evidence.setdefault(sample, {})
        if segment in by_segment:
            raise ValueError(f"Duplicate segment QC evidence for {sample}, {segment}.")
        by_segment[segment] = {
            "status": clean(row["Relative_Reads_Status"]) or "Unavailable",
            "percent": number(row["Relative_Reads_Pct"]),
            "reads": number(row["Segment_Reads"]),
            "other_reads": number(row["Other_Segment_Reads"]),
            "pool": clean(row.get("Pool")),
        }
    return evidence, source


def summarise_sample(row, fields):
    cov = {seg: coverage(row, seg) for seg in SEGMENTS}
    raw_qc = clean(row.get("NGS_QC_Sum"))
    # Only an explicitly empty summary is a known no-flag result. NA is unavailable.
    qc_available = "NGS_QC_Sum" in fields and (not row["NGS_QC_Sum"].strip() or bool(raw_qc))
    reported_qc = "Review" if raw_qc else ("No flags" if qc_available else "Unavailable")
    reasons = []
    if raw_qc:
        reasons.append(f"Reported QC: {raw_qc}")
    if not qc_available:
        reasons.append("NGS QC summary unavailable")
    low = [seg for seg, value in cov.items() if value is not None and value < COVERAGE_THRESHOLD]
    missing = [seg for seg, value in cov.items() if value is None]
    if low:
        reasons.append("Coverage below 80%: " + ", ".join(low))
    if missing:
        reasons.append("Coverage missing or invalid: " + ", ".join(missing))
    nextclade = {protein: clean(row.get(f"Nextclade QC {protein}")) for protein in PROTEINS}
    concerning = [f"{protein}: {value}" for protein, value in nextclade.items() if value and value.lower() != "good"]
    absent = [protein for protein, value in nextclade.items() if not value]
    if concerning:
        reasons.append("Nextclade QC: " + "; ".join(concerning))
    if absent:
        reasons.append("Nextclade QC unavailable: " + ", ".join(absent))
    gisaid = clean(row.get("GISAID_Comment"))
    if gisaid and gisaid.lower() != "no flags":
        reasons.append("Reported GISAID comment: " + gisaid)
    status = "Review" if reasons else "No flags"
    if not qc_available and not raw_qc and all(value is None for value in cov.values()):
        status = "Unavailable"

    subtype_raw = clean(row.get("Subtype"))
    subtype = SUBTYPES.get(subtype_raw, subtype_raw) or "Unavailable"
    subclade = clean(row.get("Subclade_Nomenclature_Subclade")) or clean(row.get("subclade"))
    fraction = number(row.get("Subclade_Nomenclature_Subclade_Match_Fraction"), 1)
    char_fraction = number(row.get("Characterisation_Subclade_Match_Fraction"), 1)
    char_status = clean(row.get("Characterisation_Status"))
    provisional = bool(
        (fraction is not None and fraction < 1)
        or (char_fraction is not None and char_fraction < 1)
        or clean(
            row.get(
                "Subclade_Nomenclature_Subclade_Missing_Mutations",
                row.get("Subclade_Nomenclature_Closest_Subclade_Missing_Mutations"),
            )
        )
        or clean(row.get("Characterisation_Missing_Subclade_Mutations"))
        or "review" in char_status.lower()
        or clean(row.get("Characterisation_Result")).lower().startswith("provisional:")
    )
    if subclade and subclade.lower() != "unassigned":
        call_status = "Provisional" if provisional else ("Exact rule match" if fraction == 1 else "Match not assessed")
    else:
        call_status = "Unavailable"
    resistance = {
        key.removeprefix("DR_Res_"): clean(value) or "Unavailable"
        for key, value in row.items()
        if key.startswith("DR_Res_")
    }
    return {
        "sample": clean(row["Sample"]),
        "barcode": clean(row.get("Barcode")),
        "sequence_id": clean(row.get("SequenceID")),
        "plate_position": clean(row.get("PCR-PlatePosition")),
        "qc_status": status,
        "reported_qc_status": reported_qc,
        "reported_qc": raw_qc,
        "lr_segments": reported_lr_segments(raw_qc),
        "review_reasons": reasons,
        "coverage": cov,
        "internal_barcode": {
            key.removeprefix("Internal_Barcode_"): clean(value) or "Unavailable"
            for key, value in row.items()
            if key.startswith("Internal_Barcode_")
        },
        "segment_reads": {seg: number(row.get(f"DEPTH_{seg}")) for seg in SEGMENTS},
        "nextclade_qc": nextclade,
        "missing_nextclade_qc": absent,
        "subtype": subtype,
        "raw_subtype": subtype_raw,
        "sequence_result": clean(row.get("Sekvens_Resultat")),
        "subclade": subclade,
        "subclade_status": call_status,
        "subclade_match_fraction": fraction,
        "closest_subclade": clean(row.get("Subclade_Nomenclature_Closest_Subclade")),
        "closest_subclade_match_fraction": number(row.get("Subclade_Nomenclature_Closest_Subclade_Match_Fraction"), 1),
        "closest_subclade_missing_mutations": clean(
            row.get("Subclade_Nomenclature_Closest_Subclade_Missing_Mutations")
        ),
        "characterisation_status": char_status,
        "reference_virus": clean(row.get("Characterisation_Reference_Virus")),
        "characterisation_provisional": provisional,
        "reassortment_status": clean(row.get("Reassortment_Status")),
        "reassortment_reasons": clean(row.get("Reassortment_Reasons")),
        "reassortment_segments": {seg: reference_hit(row, seg) for seg in SEGMENTS},
        **({"reassortment_conclusion": clean(row["Conclusion"])} if "Conclusion" in row else {}),
        "resistance_codes": resistance,
        "irma": {key.removeprefix("IRMA_"): number(value) for key, value in row.items() if key.startswith("IRMA_")},
    }


def build_report(path, segment_qc=None):
    fields, rows, digest = read_csv(path)
    if segment_qc is None:
        companion = path.with_name(f"{path.stem}_segment_qc.tsv")
        segment_qc = companion if companion.is_file() else None
    evidence, evidence_source = read_relative_reads(segment_qc, rows) if segment_qc else ({}, None)
    samples = [summarise_sample(row, fields) for row in rows]
    for sample in samples:
        sample["relative_reads"] = evidence.get(sample["sample"], {})
    metadata = {
        column: sorted({clean(row.get(column)) for row in rows if clean(row.get(column))})
        for column in ("RunID", "Instrument ID", "Date", "Release Version")
    }
    warnings = []
    for column, values in metadata.items():
        if len(values) > 1:
            warnings.append(f"Multiple values in {column}: " + "; ".join(values))
        missing = sum(not clean(row.get(column)) for row in rows)
        if missing:
            warnings.append(f"{column} unavailable for {missing}/{len(rows)} samples.")
    if "NGS_QC_Sum" not in fields:
        warnings.append("NGS_QC_Sum column is absent; reported QC is unavailable.")
    if not samples:
        warnings.append("The CSV contains no sample records.")

    segment_summary = {}
    for seg in SEGMENTS:
        values = [s["coverage"][seg] for s in samples if s["coverage"][seg] is not None]
        reads = [s["segment_reads"][seg] for s in samples if s["segment_reads"][seg] is not None]
        segment_summary[seg] = {
            "at_least_80": sum(value >= COVERAGE_THRESHOLD for value in values),
            "below_80": sum(value < COVERAGE_THRESHOLD for value in values),
            "missing_or_invalid": len(samples) - len(values),
            "median_coverage": median(values) if values else None,
            "median_segment_reads": median(reads) if reads else None,
            "segment_reads_available": len(reads),
        }
    reported = counts(s["reported_qc_status"] for s in samples)
    assessed = counts(s["qc_status"] for s in samples)
    status = (
        "Review required" if warnings or any(s["qc_status"] != "No flags" for s in samples) else "No QC flags detected"
    )
    if not samples:
        status = "Not assessable"
    subtype_counts = counts(s["subtype"] for s in samples)
    provisional = sum(s["characterisation_provisional"] for s in samples)
    text = [
        f"{len(samples)} samples are represented in the CSV: {reported.get('No flags', 0)} have no reported NGS QC flags, "
        f"{reported.get('Review', 0)} have reported flags, and {reported.get('Unavailable', 0)} have unavailable NGS QC summaries.",
        "Reported subtypes: "
        + (", ".join(f"{key} ({value})" for key, value in subtype_counts.items()) or "none")
        + ".",
        f"{provisional} samples have provisional or incomplete characterisation evidence. "
        f"{sum(bool(s['missing_nextclade_qc']) for s in samples)} samples lack at least one expected Nextclade QC value.",
    ]
    return {
        "schema_version": "1.1",
        "generator_version": VERSION,
        "source": {"filename": path.name, "sha256": digest},
        "segment_qc_source": evidence_source,
        "metadata": metadata,
        "assessment": status,
        "warnings": warnings,
        "summary_text": text,
        "rules": {
            "coverage_threshold_percent": COVERAGE_THRESHOLD,
            "reported_qc": "NGS_QC_Sum from the source CSV; no mutation calls are recalculated",
            "review": "Reported flags, unavailable NGS summary, low/missing/invalid coverage, "
            "non-good/missing Nextclade QC, or a reported GISAID comment",
            "run_acceptance": "Control outcomes, expected sample count and laboratory acceptance rules are not supplied",
        },
        "counts": {
            "samples": len(samples),
            "reassortment_status": counts(s["reassortment_status"] or "Unavailable" for s in samples),
            "lr_samples": sum(bool(s["lr_segments"]) for s in samples),
            "lr_segments": sum(len(s["lr_segments"]) for s in samples),
            "reported_qc": reported,
            "assessment": assessed,
            "subtypes": subtype_counts,
            "provisional_characterisation": provisional,
            "characterisation_status": counts(s["characterisation_status"] or "Unavailable" for s in samples),
            "subclades": counts(
                f"{s['subtype']} · {s['subclade'] or 'Unavailable'} · {s['subclade_status']}" for s in samples
            ),
        },
        "segments": segment_summary,
        "samples": samples,
    }


def esc(value):
    return html.escape(str(value), quote=True)


def fmt(value, suffix="", precision=2):
    return "—" if value is None else f"{value:,.{precision}f}".rstrip("0").rstrip(".") + suffix


def badge(value):
    color = {"No flags": "good", "Review": "review", "Unavailable": "missing"}.get(value, "missing")
    return f'<span class="badge {color}">{esc(value)}</span>'


def distribution(items):
    total = sum(items.values()) or 1
    return (
        "".join(
            f'<div class="distribution"><span>{esc(key)}</span><b>{value}</b>'
            f'<progress value="{value}" max="{total}">{value}/{total}</progress></div>'
            for key, value in items.items()
        )
        or "<p>No records.</p>"
    )


def screen_row(sample, groups):
    screen = sample["reassortment_status"] or "Unavailable"
    tone = {"ALERT": "alert", "INCOMPLETE": "review", "CONSISTENT": "good"}.get(screen, "missing")
    reason = sample["reassortment_reasons"] or sample.get("reassortment_conclusion")
    status = f'<span class="badge {tone}">{esc(screen)}</span>'
    if reason:
        status = f"<details><summary>{status}</summary><p>{esc(reason)}</p></details>"
    cells = []
    for seg, hit in sample["reassortment_segments"].items():
        state = hit["state"]
        label = esc(state)
        color = "missing"
        if state in ("Reference hit", "Partial annotation"):
            label = f'<b>{esc(hit["subtype"] or "Unknown subtype")}</b><small>{esc(hit["origin"] or "Unknown origin")}</small>'
            if state == "Reference hit":
                color = groups.get((hit["origin"], hit["subtype"]), "other-group")
            else:
                color = "review"
                label += "<small>Partial annotation</small>"
        elif state == "Low identity":
            color = "review"
        if seg in sample["lr_segments"]:
            label += ' <span class="lr">LR</span>'
        read = sample["relative_reads"].get(seg)
        details = []
        if hit["raw"]:
            details.append(f'<dt>Reported hit</dt><dd>{esc(hit["raw"])}</dd>')
        if read:
            details.append(
                f'<dt>Relative-read check</dt><dd>{esc(read["status"])}</dd>'
                f'<dt>Segment reads / other pool reads</dt><dd>{fmt(read["reads"])} / {fmt(read["other_reads"])}</dd>'
                f'<dt>Pool-relative reads</dt><dd>{fmt(read["percent"], "%", 6)}</dd>'
            )
            if read["pool"]:
                details.append(f'<dt>Pool</dt><dd>{esc(read["pool"])}</dd>')
        elif seg in sample["lr_segments"]:
            details.append("<dt>Low relative reads</dt><dd>Flag reported in CSV. Pool counts unavailable.</dd>")
        if details:
            label = f'<details><summary>{label}</summary><dl>{"".join(details)}</dl></details>'
        cells.append(f'<td class="hit {color}">{label}</td>')
    return (
        f'<tr data-screen="{esc(screen)}" data-lr="{int(bool(sample["lr_segments"]))}">'
        f'<th scope="row">{esc(sample["sample"])}</th><td>{status}</td>{"".join(cells)}</tr>'
    )


def render(report, template):
    samples = report["samples"]
    run = ", ".join(report["metadata"]["RunID"]) or Path(report["source"]["filename"]).stem
    rows = []
    for sample in samples:
        cells = []
        for seg in SEGMENTS:
            value = sample["coverage"][seg]
            level = "missing" if value is None else ("good" if value >= COVERAGE_THRESHOLD else "review")
            title = (
                f"{seg}: reported coverage {fmt(value, '%')}; IRMA segment reads {fmt(sample['segment_reads'][seg])}"
            )
            lr = ' <span class="lr" title="Low pool-relative reads">LR</span>' if seg in sample["lr_segments"] else ""
            cells.append(
                f'<td class="metric {level}" title="{esc(title)}" data-coverage="{esc(fmt(value, "%"))}" '
                f'data-reads="{esc(fmt(sample["segment_reads"][seg]))}"><span>{esc(fmt(value, "%"))}</span>{lr}</td>'
            )
        reasons = "".join(f"<li>{esc(reason)}</li>" for reason in sample["review_reasons"])
        info = {
            "Reported NGS QC": sample["reported_qc"] or sample["reported_qc_status"],
            "Sequence result": sample["sequence_result"] or "Unavailable",
            "Barcode / plate": " / ".join(filter(None, [sample["barcode"], sample["plate_position"]])) or "Unavailable",
            "Sequence ID": sample["sequence_id"] or "Unavailable",
            "Characterisation": sample["characterisation_status"] or "Unavailable",
            "Reference-virus category": sample["reference_virus"] or "Unavailable",
            "Subclade evidence": sample["subclade_status"],
            "Reassortment screen (reported)": sample["reassortment_status"]
            or sample.get("reassortment_conclusion")
            or "Unavailable",
            "Drug lookup codes (reported)": "; ".join(
                f"{key}: {value}" for key, value in sample["resistance_codes"].items()
            )
            or "Unavailable",
            "IRMA read flow": "; ".join(f"{key}: {fmt(value, precision=5)}" for key, value in sample["irma"].items())
            or "Unavailable",
        }
        if sample["internal_barcode"]:
            info["Native V14 internal barcode screen"] = ", ".join(
                f"{key.replace('_', ' ')}: {value}" for key, value in sample["internal_barcode"].items()
            )
        if sample["reassortment_reasons"]:
            info["Reassortment reasons"] = sample["reassortment_reasons"]
        if sample["closest_subclade"] and sample["closest_subclade"] != sample["subclade"]:
            info["Closest candidate"] = sample["closest_subclade"]
            info["Closest candidate match fraction"] = fmt(sample["closest_subclade_match_fraction"], precision=3)
            info["Closest candidate missing mutations"] = (
                sample["closest_subclade_missing_mutations"] or "None reported"
            )
        detail = "".join(f"<dt>{esc(key)}</dt><dd>{esc(value)}</dd>" for key, value in info.items())
        subclade = esc(sample["subclade"] or "Unavailable")
        if sample["subclade"]:
            subclade += f'<small>{esc(sample["subclade_status"])}</small>'
        rows.append(
            f'<tr data-qc="{esc(sample["qc_status"])}" data-subtype="{esc(sample["subtype"])}">'
            f'<th scope="row">{esc(sample["sample"])}</th><td>{badge(sample["qc_status"])}</td>'
            f'<td>{esc(sample["subtype"])}</td><td>{subclade}</td>{"".join(cells)}'
            f'<td><details><summary>Details</summary><div class="sample-details">'
            f'<strong>{esc(sample["sample"])}</strong><ul>{reasons}</ul><dl>{detail}</dl></div></details></td></tr>'
        )
    segment_rows = "".join(
        f'<tr><th scope="row">{seg}</th><td>{values["at_least_80"]}</td><td>{values["below_80"]}</td>'
        f'<td>{values["missing_or_invalid"]}</td><td>{fmt(values["median_coverage"], "%")}</td>'
        f'<td>{fmt(values["median_segment_reads"])}</td><td>{values["segment_reads_available"]}/{len(samples)}</td></tr>'
        for seg, values in report["segments"].items()
    )
    reported = report["counts"]["reported_qc"]
    screen_counts = report["counts"]["reassortment_status"]
    group_counts = Counter(
        (hit["origin"], hit["subtype"])
        for sample in samples
        for hit in sample["reassortment_segments"].values()
        if hit["state"] == "Reference hit"
    )
    group_keys = sorted(group_counts, key=lambda key: (-group_counts[key], key))
    groups = {key: f"group-{index}" for index, key in enumerate(group_keys[:6])}
    replacements = {
        "TITLE": esc(run),
        "ASSESSMENT": esc(report["assessment"]),
        "RUN_META": esc(
            " · ".join(
                " / ".join(report["metadata"][key]) or f"{key} unavailable"
                for key in ("Instrument ID", "Date", "Release Version")
            )
        ),
        "TOTAL": str(len(samples)),
        "NO_FLAGS": str(reported.get("No flags", 0)),
        "FLAGGED": str(reported.get("Review", 0)),
        "UNAVAILABLE": str(reported.get("Unavailable", 0)),
        "SUMMARY": "".join(f"<li>{esc(line)}</li>" for line in report["summary_text"]),
        "WARNINGS": "".join(f'<p class="notice">{esc(value)}</p>' for value in report["warnings"]),
        "SUBTYPES": distribution(report["counts"]["subtypes"]),
        "CHARACTERISATION": distribution(report["counts"]["characterisation_status"]),
        "SUBCLADES": distribution(report["counts"]["subclades"]),
        "SEGMENT_ROWS": segment_rows,
        "SAMPLE_ROWS": "".join(rows),
        "SCREEN_ROWS": "".join(screen_row(sample, groups) for sample in samples),
        "SCREEN_OPTIONS": "".join(
            f'<option value="{esc(key)}">{esc(key)} ({count})</option>' for key, count in screen_counts.items()
        ),
        "SCREEN_COUNTS": esc(
            " · ".join(f"{count} {key.lower()}" for key, count in screen_counts.items()) or "No samples"
        ),
        "LR_SAMPLES": str(report["counts"]["lr_samples"]),
        "LR_SEGMENTS": str(report["counts"]["lr_segments"]),
        "SEGMENT_HEADERS": "".join(f'<th scope="col">{seg}</th>' for seg in SEGMENTS),
        "SUBTYPE_OPTIONS": "".join(
            f'<option value="{esc(key)}">{esc(key)}</option>' for key in report["counts"]["subtypes"]
        ),
        "ASSESSED_COUNTS": esc(
            ", ".join(f"{value} {key.lower()}" for key, value in report["counts"]["assessment"].items())
        ),
        "SOURCE": esc(report["source"]["filename"]),
        "SHA256": report["source"]["sha256"],
        "VERSION": VERSION,
    }
    # Substitute once, so user-supplied text resembling a placeholder stays literal.
    return re.sub(r"@@([A-Z_0-9]+)@@", lambda match: replacements[match[1]], template)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="Final human FASTQ report CSV")
    parser.add_argument("--outdir", type=Path, default=Path("."))
    parser.add_argument("--segment-qc", type=Path, help="Segment QC TSV (default: <run>_segment_qc.tsv beside the CSV)")
    parser.add_argument("--template", type=Path, default=Path(__file__).parent / "templates" / "report_qc.html")
    parser.add_argument("--version", action="version", version=VERSION)
    args = parser.parse_args()
    try:
        report = build_report(args.input, args.segment_qc)
        page = render(report, args.template.read_text(encoding="utf-8"))
        args.outdir.mkdir(parents=True, exist_ok=True)
        prefix = args.outdir / f"{args.input.stem}_qc"
        Path(f"{prefix}.html").write_text(page, encoding="utf-8")
        Path(f"{prefix}.json").write_text(
            json.dumps(report, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8"
        )
    except (OSError, UnicodeError, ValueError, csv.Error) as error:
        parser.exit(2, f"QC report error: {error}\n")
    print(f"Created {prefix}.html and {prefix}.json ({report['counts']['samples']} samples)")


if __name__ == "__main__":
    main()
