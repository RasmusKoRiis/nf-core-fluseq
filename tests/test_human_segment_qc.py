"""Check pool isolation, threshold boundaries and source handling through the report CLI."""

import csv
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]


def test_pool_relative_review(tmp_path):
    report = tmp_path / "report.csv"
    fasta = tmp_path / "segment.fa"
    evidence = tmp_path / "qc.tsv"
    report.write_text(
        "Sample,Pool,DEPTH_HA,DEPTH_MP,Nextclade Mixed Sites HA1,Nextclade Mixed Sites HA2,Coverage-HA,Coverage-MP\n"
        "a,x,1,5,2,2,99,99\nb,x,5000,NA,3,3,99,0\nc,y,100000,2,,,99,99\n"
    )
    fasta.write_text(
        ">a|01-HA-test\nRR\n>a|03-MP-test\nRYSWNN\n>b|01-HA-test\nR\n" ">c|01-HA-test\nACGT\n>c|03-MP-test\nRNN\n"
    )
    subprocess.run(
        [
            sys.executable,
            ROOT / "bin/report_QC_calculation.py",
            report,
            "-o",
            tmp_path / "final.csv",
            "--segment-fasta",
            fasta,
            "--segment-qc",
            evidence,
        ],
        check=True,
    )
    with evidence.open() as f:
        rows = {(r["Sample"], r["Segment"]): r for r in csv.DictReader(f, delimiter="\t")}
    ha = rows["a", "HA"]
    assert float(ha["Relative_Reads_Pct"]) == 0.02
    assert ha["Flags"] == "LR" and ha["Mixed_Sites_Source"] == "Nextclade"
    assert rows["b", "HA"]["Flags"] == "MS"
    mp = rows["a", "MP"]
    assert mp["Flags"] == "MS" and float(mp["Mixed_Sites"]) == 4 and mp["Mixed_Sites_Source"] == "FASTA"
    assert mp["Relative_Reads_Status"] == "Not assessed"
    assert rows["c", "HA"]["Relative_Reads_Status"] == "Not assessed"
    assert rows["a", "PB2"]["Mixed_Sites_Status"] == "Not assessed"
    assert rows["c", "MP"]["Mixed_Sites_Status"] == "Within limit"


def test_pool_denominators_exclude_other_runs_and_handle_unreliable_inputs(tmp_path):
    report = tmp_path / "report.csv"
    fasta = tmp_path / "segments.fasta"
    evidence = tmp_path / "segments.tsv"
    report.write_text(
        "RunID,Sample,Pool,Barcode,DEPTH_HA,Internal_Barcode_Mode,Internal_Barcode_Total_Reads,Internal_Barcode_Removed_Reads\n"
        "run1,a,x,barcode01,1,audit,100,0\n"
        "run1,b,x,barcode02,4999,audit,5000,0\n"
        "run1,c,x,barcode03,,filter,5,5\n"
        "run2,d,x,barcode01,90000,audit,90000,0\n"
        "run3,e,x,barcode01,40,audit,50,0\n"
        "run3,f,x,barcode01,100,audit,200,0\n"
        "run4,g,x,barcode01,4,audit,10,0\n"
        "run4,h,,barcode02,80,audit,100,0\n"
    )
    fasta.write_text("".join(f">{sample}|04-HA-H3\nACGT\n" for sample in "abdefgh"))
    subprocess.run(
        [
            sys.executable,
            ROOT / "bin/report_QC_calculation.py",
            report,
            "--segment-fasta",
            fasta,
            "--segment-qc",
            evidence,
        ],
        check=True,
    )
    with evidence.open() as handle:
        rows = {row["Sample"]: row for row in csv.DictReader(handle, delimiter="\t") if row["Segment"] == "HA"}
    assert int(float(rows["a"]["Other_Segment_Reads"])) == 4999
    assert rows["a"]["Relative_Reads_Status"] == "Within limit"
    assert float(rows["c"]["Segment_Reads"]) == 0
    assert all(rows[s]["Relative_Reads_Status"] == "Not assessed" for s in "cdefgh")
