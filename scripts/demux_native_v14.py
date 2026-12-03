#!/usr/bin/env python3
"""Prepare a separate Native V14 both-ends FASTQ input directory for a FLUSEQ comparison run."""

import argparse
import gzip
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

KIT = "SQK-NBD114-96"


def prepare(args):
    out = args.output.resolve()
    if out.exists():
        raise ValueError(f"Choose a new output directory: {out}")
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent, prefix=".native-v14-") as tmp:
        work = Path(tmp)
        output = work / "result"
        output.mkdir()
        log_path = output / "dorado.log"
        try:
            with log_path.open("w") as log:
                subprocess.run(["dorado", "--version"], stdout=log, stderr=log, check=True)
                calls = args.untrimmed_bam
                if args.pod5:
                    calls = work / "untrimmed.bam"
                    with calls.open("wb") as bam:
                        subprocess.run(["dorado", "basecaller", args.model, args.pod5, "--recursive", "--no-trim"],
                                       stdout=bam, stderr=log, check=True)
                demux = output / "demux"
                subprocess.run(["dorado", "demux", "--kit-name", KIT, "--barcode-both-ends",
                                "--emit-fastq", "--emit-summary", "--output-dir", demux, calls],
                               stdout=log, stderr=log, check=True)
        except subprocess.CalledProcessError as error:
            with log_path.open("rb") as log:
                log.seek(max(0, log_path.stat().st_size - 4096))
                detail = log.read().decode(errors="replace")
            raise ValueError(f"{error}\n{detail}") from error
        classified = 0
        for path in sorted(demux.rglob("*")):
            if not path.is_file() or not path.name.endswith((".fastq", ".fastq.gz", ".fq", ".fq.gz")):
                continue
            # Some Dorado versions use a flat kit_barcodeNN filename, others nest files.
            names = re.split(r"[/_.-]+", path.relative_to(demux).as_posix().lower())
            bins = {name for name in names if re.fullmatch(r"barcode\d{2}|unclassified", name)}
            if len(bins) != 1:
                raise ValueError(f"Cannot determine the assigned barcode for {path.relative_to(demux)}")
            barcode, = bins
            dest = output / "fastq_pass" / barcode / (path.name if path.suffix == ".gz" else path.name + ".gz")
            dest.parent.mkdir(parents=True, exist_ok=True)
            if dest.exists():
                raise ValueError(f"Duplicate output filename for {barcode}: {dest.name}")
            if path.suffix == ".gz":
                path.rename(dest)
            else:
                with path.open("rb") as source, gzip.open(dest, "wb", compresslevel=1) as target:
                    shutil.copyfileobj(source, target)
                path.unlink()
            classified += barcode != "unclassified"
        if not classified:
            raise ValueError("Dorado produced no classified FASTQs")
        output.rename(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--untrimmed-bam", type=Path, help="Original basecalls retaining both terminal barcodes")
    inputs.add_argument("--pod5", type=Path, help="Original signal directory for basecalling with default read splitting")
    parser.add_argument("--model", help="Dorado basecalling model or installed model path for POD5")
    parser.add_argument("--output", type=Path, required=True)
    opts = parser.parse_args()
    if bool(opts.pod5) != bool(opts.model):
        parser.error("--model is required with --pod5 only")
    try:
        prepare(opts)
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        parser.exit(1, f"Dorado comparison failed: {error}\n")
    print(f"FLUSEQ --samples_dir {opts.output.resolve() / 'fastq_pass'}")
