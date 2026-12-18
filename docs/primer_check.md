# Primer checking

Primer checking is enabled by default for the human FASTQ and FASTA workflows
and runs PCR checks for influenza. Routine wrappers supply the database path;
direct pipeline runs must supply `--primer_check_pcr /path/to/database`.
Use `--primer_check false` to disable it.

Checks run on the report process's final `${runid}.fasta`, using sample/subtype
metadata to select primers. Normal FASTQ and FASTA runs therefore check only
segments retained by coverage filtering. The FASTA drug-resistance mode exports
its configured consensuses without that filter. PCR checks ignore NGS panels
in a unified database, so they do not require those panels' external assets.

The human FASTQ and FASTA wrappers default to
`/mnt/tempdata/influensa_db/flu_seq_db/pcr-primers` and pass it explicitly to
Nextflow. Override it with `-P /path/to/database` or the `PRIMER_CHECK_PCR`
environment variable (`-P` takes precedence).

The shared primer-checker integration also supports PCR plus NGS checks for
SARS-CoV-2/RSV.

See the [shared integration guide](https://github.com/RasmusKoRiis/primer-checker/blob/main/docs/PIPELINE_INTEGRATION.md)
for database layouts, wrapper overrides, latest-image deployment, ignored errors,
output interpretation and synthetic tests. The default container must be
published before first production use. Primer tasks use `errorStrategy 'ignore'`
and publish CSV and HTML under `primer_check/`. Look for
`<assay>_primer_report.status.csv` and `<assay>_primer_report.provenance.json`.
If the files are absent, check the execution trace.

The local standalone harness is `tests/primer_check/main.nf`, with its own
`nextflow.config`. It can exercise the module using synthetic manifests without
running the sequencing pipeline or installing nf-core plugins. The canonical
harness and automated tests are maintained in primer-checker.
