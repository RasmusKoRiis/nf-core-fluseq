"""Use synthetic text only to check the CSV publication and import boundary."""

import csv
import re
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))
import merge_master_csv as merge
import report_qc_html as qc
import report_schema as schema


def save(path, row):
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=row)
        writer.writeheader()
        writer.writerow(row)
    return path


def convert(tmp_path, mode, row):
    legacy = save(tmp_path / "legacy.csv", row)
    v2 = tmp_path / "v2.csv"
    subprocess.run([sys.executable, ROOT / "bin/report_schema.py", legacy, v2, "--mode", mode], check=True)
    return legacy, v2


@pytest.mark.parametrize("workflow", ["fastq", "fasta"])
def test_all_xml_fields_and_repeat_import(tmp_path, workflow):
    """Exercise both XML files and every non-ignored master destination."""
    xml = "FLUSEQ.xml" if workflow == "fastq" else "FLUSEQFASTA.xml"
    bindings = merge.read_mapping(merge.ASSETS / xml, merge.schema()[1])
    row = {name: str(i) for i, name in enumerate(bindings)}
    for first, second in schema.PAIRED.values():
        for prefix, _, _ in schema.SEGMENT_FIELDS:
            if prefix:
                row[f"{prefix} {second}"] = row[f"{prefix} {first}"]
    labels = [f"text{i}" for i in range(48)]
    row.update(
        {
            "glycosylation": ";".join(labels),
            "HA_glycosylation_1": ";".join(labels[:22]),
            "HA_glycosylation_2": ";".join(labels[22:44]),
            "HA_glycosylation_3": ";".join(labels[44:]),
            "RunID": "00008",
            "Site field_1": 'æ,ø;"å"\ntext',
            "Date": "2026-01-02",
            "Release Version": "NA",
            "GISAID_Comment": "",
            "Sample": "000123" if workflow == "fastq" else "upstream-key",
        }
    )
    if workflow == "fasta":
        row.update(OriginalName="000123", SampleID="uid-not-a-key")
    legacy, v2 = convert(tmp_path, f"human-{workflow}", row)
    fields, (new,) = merge.read_table(v2)
    assert not set(fields).intersection(bindings)
    assert new["run_id"] == "00008"
    assert new["method_release_label"] == "NA"
    assert new["Site field_1"] == row["Site field_1"]
    assert new["nextclade_ha_glycosylation_motifs"] == row["glycosylation"]
    assert not any("_part_" in field or field.endswith("_copy") for field in fields)
    if workflow == "fasta":
        assert new["fasta_sample_uid"] == "uid-not-a-key"
        assert new["fasta_sample_name"] == "000123"
        assert new["source_sample_key"] == "upstream-key"
    else:
        assert new["sample_id"] == "000123"
        assert qc.build_report(legacy)["samples"] == qc.build_report(v2)["samples"]

    metadata = save(tmp_path / "metadata.csv", {"RekvNr": "00001", "NGS_LW_ID": "000123"})
    master = save(tmp_path / "master.csv", {"Key": "00001", "NGS_LW_ID": "000123", "Keep": "yes"})
    results = []
    for report in (legacy, v2):
        preview = tmp_path / (report.stem + ".preview")
        stats = merge.merge_files(master, metadata, report, workflow, output=preview)
        assert stats["added"] == 0 and stats["updated"] == 1
        headers, (record,) = merge.read_table(preview)
        assert headers[: len(merge.schema()[0])] == merge.schema()[0]
        assert record["Key"] == "00001" and record["Keep"] == "yes"
        assert record["NC_HA_Gly_2"] == row["HA_glycosylation_2"]
        results.append(record)
    assert results[0] == results[1]
    merge.merge_files(master, metadata, legacy, workflow)
    before = master.read_bytes()
    assert not merge.merge_files(master, metadata, v2, workflow)["written"]
    assert master.read_bytes() == before


def test_avian_fasta_removes_only_display_parts(tmp_path):
    parts = ["x;" * 70, "y;" * 70, "z;" * 80]
    name = "M Differences mamailian"
    row = {
        "OriginalName": "original",
        "SampleID": "0003",
        name: "".join(parts),
        **{f"{name}_{i}": part for i, part in enumerate(parts, 1)},
        "M mamailian full amino acid list": "all",
        "M1 Differences human": "one",
        "M2 Differences human": "two",
        "NA9 Differences mamailian": "NA",
        "NA9 Differences mamailian_1": "NA;",
        "NA9 Differences mamailian_2": "",
        "NA9 Differences mamailian_3": "",
        "Lab_2": "001",
    }
    _, v2 = convert(tmp_path, "avian-fasta", row)
    headers, (new,) = merge.read_table(v2)
    assert new["mammalian_ref_m_aa_substitutions"] == "".join(parts)
    assert new["mammalian_ref_m_aa_by_position"] == "all"
    assert new["human_ref_m1_aa_substitutions"] == "one"
    assert new["human_ref_m2_aa_substitutions"] == "two"
    assert new["Lab_2"] == "001"
    assert not any(re.search(r"substitutions_\d", key) for key in headers)
    assert schema.legacy_table((headers, [new]), "fasta")[1] == [row]


def test_avian_fastq_and_unknown_site_metadata(tmp_path):
    row = {"Sample": "001", " Genotype": "one", "Site value_3": "02"}
    for segment in schema.SEGMENTS:
        name = f"NC_{segment}_aaSubstitutions"
        row[name] = "one;two"
        row.update({f"{name}_{i}": "one;two" if i == 1 else "No mutations" for i in range(1, 5)})
    row["NC_MP_qc.overallStatus"] = "status"
    _, v2 = convert(tmp_path, "avian-fastq", row)
    fields, (new,) = merge.read_table(v2)
    assert len(fields) == len(row) - 32
    assert new["sample_id"] == "001" and new["blast_genotype"] == "one"
    assert new["nextclade_mp_qc_status"] == "status"
    assert new["nextclade_pb1_aa_substitutions"] == "one;two"
    assert new["Site value_3"] == "02"


def test_coverage_aliases_and_rejected_collisions():
    headers = ["Sample", "Coverage-M", "Coverage-MP"]
    rows = [dict(zip(headers, ("A", a, b))) for a, b in [("", "0"), ("99", "99"), ("1", "")]]
    fields, converted = schema.export_table((headers, rows), "human-fastq")
    assert fields == ["sample_id", "consensus_mp_non_n_pct"]
    assert [row[fields[1]] for row in converted] == ["0", "99", "1"]
    with pytest.raises(ValueError, match="Conflicting"):
        schema.export_table((headers, [dict(zip(headers, ("A", "98", "97")))]), "human-fastq")
    for fields in (["Sample", "sample_id"], ["RunID", "run_id"], ["A", "a"], ["NC_HA_aaSubstitutions_1"]):
        with pytest.raises(ValueError):
            schema.export_table((fields, []), "human-fastq")


def test_inconsistent_display_part_stops_export(tmp_path):
    row = {"SampleID": "001", "M Differences mamailian": "a;b", "M Differences mamailian_1": "a;c;"}
    path = save(tmp_path / "input.csv", row)
    output = tmp_path / "out.csv"
    result = subprocess.run(
        [sys.executable, ROOT / "bin/report_schema.py", path, output, "--mode", "avian-fasta"],
        capture_output=True,
        text=True,
    )
    assert result.returncode != 0 and "disagrees" in result.stderr
    assert not output.exists()


@pytest.mark.parametrize("workflow", ["fastq", "fasta"])
def test_partial_update_and_late_labware_record(tmp_path, workflow):
    master = tmp_path / "master.csv"
    metadata = tmp_path / "metadata.csv"
    master.write_text("Key\n")
    metadata.write_text("RekvNr;NGS_LW_ID\n")
    ids = {"Sample": "003"} if workflow == "fastq" else {"OriginalName": "003", "SampleID": "00012"}
    legacy, v2 = convert(tmp_path, f"human-{workflow}", dict(ids, RunID="001", subclade="old"))
    merge.merge_files(master, metadata, legacy, workflow)
    save(metadata, {"RekvNr": "009", "NGS_LW_ID": "003"})
    assert merge.merge_files(master, metadata, v2, workflow)["updated"] == 1
    row = merge.read_table(v2)[1][0]
    del row["run_id"]
    row["nextclade_ha_subclade"] = ""
    partial = save(tmp_path / "partial.csv", row)
    assert not merge.merge_files(master, metadata, partial, workflow, nonempty_report=True)["written"]
    merge.merge_files(master, metadata, partial, workflow)
    (record,) = merge.read_table(master)[1]
    assert record["Key"] == "009" and record["NGS_Run_ID"] == "001"
    assert record["NC_HA_Subclade"] == ""


@pytest.mark.parametrize(
    "workflow,old,new",
    [
        ("fastq", "Sample", "sample_id"),
        ("fasta", "OriginalName", "fasta_sample_name"),
    ],
)
def test_mixed_identifiers_never_overwrite_master(tmp_path, workflow, old, new):
    master = save(tmp_path / "master.csv", {"Key": "0001"})
    metadata = save(tmp_path / "metadata.csv", {"RekvNr": "0001", "NGS_LW_ID": "001"})
    report = save(tmp_path / "report.csv", {old: "001", new: "002"})
    before = master.read_bytes()
    with pytest.raises(merge.MergeError, match="duplicate"):
        merge.merge_files(master, metadata, report, workflow)
    assert master.read_bytes() == before
    assert not list(tmp_path.glob("*.bak.*"))


def test_published_dictionary_matches_the_adapter():
    from openpyxl import load_workbook

    sys.path.insert(0, str(ROOT / "scripts"))
    import report_schema_dictionary as dictionary

    workbook = load_workbook(ROOT / "docs/report_schema_v2.xlsx", read_only=True)
    try:
        headings, *records = workbook.active.values
    finally:
        workbook.close()
    assert headings == dictionary.HEADINGS
    assert [tuple(value or "" for value in row) for row in records] == list(dictionary.rows())
    markdown = (ROOT / "docs/report_schema_v2.md").read_text()
    pairs = re.findall(r"^\| `([^`]+)` +\| `([^`]+)`", markdown, re.MULTILINE)
    assert pairs == [row[:2] for row in records]
    assert all(re.fullmatch("[a-z][a-z0-9_]*", new) for _, new in pairs)
    assert all("_part_" not in new and not new.endswith("_copy") for _, new in pairs)
