"""Exercise Native V14 read handling, including the published Nextflow output."""

import csv
import gzip
import os
from pathlib import Path
import shutil
import subprocess

import pytest

ROOT = Path(__file__).resolve().parents[1]
KIT = ROOT / "assets/native_v14_96.tsv"
SCANNER = ROOT / "bin/native_barcode_qc.pl"


def barcode_inputs():
    with KIT.open() as f:
        codes = {r["barcode"]: r["sequence"] for r in csv.DictReader(f, delimiter="\t")}
    assert len(codes) == 96
    middle = "AGGTTAA" + codes["NB96"] + "CAGCACC"
    rev = middle.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    return {
        "forward": "N" * 200 + middle + "N" * 200,
        "reverse": "N" * 200 + rev + "N" * 200,
        "core_only": "N" * 200 + codes["NB96"] + "N" * 200,
        "assigned": "N" * 200 + codes["NB01"] + "N" * 200,
        "terminal": middle + "N" * 400,
        "short": "AAAA",
    }


def fastq(name, sequence):
    return f"@{name} test\n{sequence}\n+\n{'I' * len(sequence)}\n".encode()


def test_screen_and_filter(tmp_path):
    seqs = barcode_inputs()
    reads = {name: fastq(name, s) for name, s in seqs.items()}
    filtered = tmp_path / "kept.fastq.gz"
    report = tmp_path / "counts.csv"
    cmd = ["perl", SCANNER, "--kit", KIT, "--sample", "id,1", "--barcode", "barcode01", "--report", report]
    for mode in ("audit", "filter"):
        subprocess.run(
            cmd + (["--filtered-fastq", filtered] if mode == "filter" else []),
            input=b"".join(reads.values()),
            check=True,
        )
        with report.open() as f:
            (row,) = csv.DictReader(f)
        assert row["Sample"] == "id,1"
        assert row["Internal_Barcode_Mode"] == mode
        assert [
            row["Internal_Barcode_" + k]
            for k in (
                "Total_Reads",
                "Eligible_Reads",
                "Exact_Core_Reads",
                "Different_Core_Reads",
                "Flank_Supported_Reads",
            )
        ] == ["6", "5", "4", "3", "2"]
        assert row["Internal_Barcode_Removed_Reads"] == ("2" if mode == "filter" else "0")
    with gzip.open(filtered, "rb") as f:
        assert f.read() == b"".join(reads[k] for k in ("core_only", "assigned", "terminal", "short"))
    subprocess.run(cmd + ["--filtered-fastq", filtered], input=reads["forward"], check=True)
    assert not filtered.exists()
    assert subprocess.run(cmd, input=b"@bad\nA\n+\n", capture_output=True).returncode != 0


@pytest.mark.skipif(not shutil.which("nextflow"), reason="Nextflow is not installed")
def test_filter_process_reads_all_gzip_members(tmp_path):
    reads = barcode_inputs()
    raw = gzip.compress(fastq("joined", reads["forward"])) + gzip.compress(fastq("real", reads["short"]))
    (tmp_path / "input.gz").write_bytes(raw)
    (tmp_path / "main.nf").write_text(
        f"""
include {{ NATIVE_BARCODE_QC }} from '{ROOT}/modules/local/native_barcode_qc/main'
workflow {{
    NATIVE_BARCODE_QC(Channel.of(tuple([id: 'sample_1', barcode: 'barcode01'], file('input.gz'))),
                     'filter', file('{KIT}'), file('{SCANNER}'))
    NATIVE_BARCODE_QC.out.reads.view {{ meta, reads -> assert meta.barcode == 'barcode01'; reads }}
}}
"""
    )
    (tmp_path / "nextflow.config").write_text(
        "process.executor = 'local'\n" f"process.publishDir = [path: '{tmp_path}/out', mode: 'copy']\n"
    )
    subprocess.run(
        ["nextflow", "-C", "nextflow.config", "run", "main.nf", "-ansi-log", "false"],
        cwd=tmp_path,
        env={**os.environ, "NXF_OFFLINE": "true", "NXF_SYNTAX_PARSER": "v1"},
        check=True,
        timeout=90,
    )
    with gzip.open(tmp_path / "out/retained.fastq.gz", "rb") as f:
        assert f.read() == fastq("real", reads["short"])
    with (tmp_path / "out/sample_1_internal_barcode.csv").open() as f:
        assert next(csv.DictReader(f))["Internal_Barcode_Removed_Reads"] == "1"


@pytest.mark.parametrize("source", ["pod5", "untrimmed-bam"])
def test_dorado_comparison_stages_demultiplexed_reads(tmp_path, source):
    # Exercise file layout and arguments without requiring a GPU or an ONT model.
    dorado = tmp_path / "dorado"
    dorado.write_text(
        """#!/usr/bin/env python3
import pathlib, sys
from pathlib import Path
if sys.argv[1] == '--version':
    print('dorado-test')
elif sys.argv[1] == 'basecaller':
    assert '--no-trim' in sys.argv and '--disable-read-splitting' not in sys.argv
    print('test basecalls')
else:
    assert sys.argv[1] == 'demux' and '--barcode-both-ends' in sys.argv
    assert sys.argv[sys.argv.index('--kit-name')+1] == 'SQK-NBD114-96'
    assert '--emit-fastq' in sys.argv and '--emit-summary' in sys.argv
    d = Path(sys.argv[sys.argv.index('--output-dir')+1])
    d.mkdir()
    (d/'SQK-NBD114-96_barcode01.fastq').write_text('@r\\nA\\n+\\nI\\n')
    (d/'unclassified.fastq').write_text('@u\\nC\\n+\\nI\\n')
    (d/'barcoding_summary.txt').write_text('summary')
"""
    )
    dorado.chmod(0o755)
    out = tmp_path / "new"
    cmd = [
        shutil.which("python3"),
        ROOT / "scripts/demux_native_v14.py",
        "--" + source,
        tmp_path / "input",
        "--output",
        out,
    ]
    if source == "pod5":
        cmd += ["--model", "example_model"]
    env = {**os.environ, "PATH": f"{tmp_path}:{os.environ['PATH']}"}
    subprocess.run(cmd, env=env, check=True)
    with gzip.open(next((out / "fastq_pass/barcode01").glob("*.gz")), "rt") as f:
        assert f.readline() == "@r\n"
    assert (out / "demux/barcoding_summary.txt").exists()
    assert next((out / "fastq_pass/unclassified").glob("*.gz")).exists()
    assert subprocess.run(cmd, env=env, capture_output=True).returncode != 0
