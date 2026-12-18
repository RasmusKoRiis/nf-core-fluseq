# nf-core-fluseq

[![Infrastructure CI](https://github.com/RasmusKoRiis/nf-core-fluseq/actions/workflows/ci.yml/badge.svg)](https://github.com/RasmusKoRiis/nf-core-fluseq/actions/workflows/ci.yml)
[![nf-test](https://github.com/RasmusKoRiis/nf-core-fluseq/actions/workflows/nf-test.yml/badge.svg)](https://github.com/RasmusKoRiis/nf-core-fluseq/actions/workflows/nf-test.yml)
[![Nextflow](https://img.shields.io/badge/version-%E2%89%A524.10.2-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![nf-core tools audit](https://img.shields.io/badge/nf--core_tools-4.1.0-24B064)](https://github.com/nf-core/tools/releases/tag/4.1.0)

A Nextflow DSL2 pipeline for analysing human and avian influenza A/B data from Nanopore FASTQ files or assembled FASTA sequences.

This is a personally maintained pipeline that follows relevant nf-core practices. It is not an official community-owned nf-core pipeline and is not hosted in the `nf-core` GitHub organization. The scope and intentional lint exceptions are documented in [use of nf-core practices](docs/nfcore_practices.md).

[Documentation index](docs/README.md) · [Setup](docs/setup.md) · [Troubleshooting](docs/troubleshooting.md) · [Release compatibility](docs/releases.md)

## Analysis modes

| `--file` value | Input                            | Main purpose                                               |
| -------------- | -------------------------------- | ---------------------------------------------------------- |
| `human-fastq`  | Sample sheet and FASTQ directory | Consensus generation and human-influenza reporting         |
| `human-fasta`  | Multi-FASTA                      | Human-influenza analysis from existing consensus sequences |
| `avian-fastq`  | Sample sheet and FASTQ directory | Consensus generation, avian genotyping and reporting       |
| `avian-fasta`  | Multi-FASTA                      | Avian analysis from existing consensus sequences           |

The pipeline requires Nextflow 24.10.2 or newer and is normally run with Docker. The FHI routine environment uses `-profile docker,server`. Nextflow 26.04 and newer must currently use `NXF_SYNTAX_PARSER=v1`; the routine wrappers set this compatibility mode automatically.

## Quick start

From a local checkout, inspect the help for that exact revision.

```bash
NXF_SYNTAX_PARSER=v1 nextflow run . --helpFull
```

See [usage](docs/usage.md) for parameters and [setup](docs/setup.md) for requirements.
For an existing CSV, the [offline preview](docs/usage.md#sample-csv-versions) needs only Python.

For the current v2 comparison, the pipeline and [ngs_scripts wrappers](https://github.com/folkehelseinstituttet/ngs_scripts/tree/747eac46e353f9576485fcb8c4d7b89673645952/fluseq)
both have a `feature/report-schema-v2` branch. The wrapper defaults to `master` for the pipeline.
Select a [compatible revision](docs/releases.md#version-compatibility) explicitly and record both revisions.
For routine use, choose a reviewed release that supports your selected schema.

## Sample CSV versions

Use `-S both` on any of the four updated `ngs_scripts/fluseq` wrappers to
compare the CSV versions. Lowercase `-s` still selects the season. For a direct
Nextflow run, use `--report_schema both`.

| Wrapper     | Nextflow                 | Result                                                       |
| ----------- | ------------------------ | ------------------------------------------------------------ |
| `-S legacy` | `--report_schema legacy` | Original CSV headers (default)                               |
| `-S both`   | `--report_schema both`   | Original CSV plus a comparison copy in `report_v2/`          |
| `-S v2`     | `--report_schema v2`     | New headers and one complete list per field in the usual CSV |

`-S` overrides `FLUSEQ_REPORT_SCHEMA` for human reports or
`AVIANSEQ_REPORT_SCHEMA` for avian reports. The run log shows the selected
schema. With `both`, only the legacy CSV enters the automatic master merge.
Use a compatible pipeline revision and wrapper bundle before selecting `v2`.

See the [column mapping](docs/report_schema_v2.md), [Excel overview](docs/report_schema_v2.xlsx)
and [wrapper instructions](docs/routine_wrappers.md).

## Routine-wrapper compatibility

The archived `flu-wrappers` launchers and the maintained `ngs_scripts/fluseq` launchers are separate copies. The historical parameter aliases below remain available with a deprecation warning. All four full reports retain the `<outdir>/reporthuman/` location.

| Historical parameter      | Canonical parameter        |
| ------------------------- | -------------------------- |
| `--samplesDir`            | `--samples_dir`            |
| `--seq_quality_thershold` | `--seq_quality_threshold`  |
| `--mamalian_mutation_db`  | `--mammalian_mutation_db`  |
| `--inhibtion_mutation_db` | `--inhibition_mutation_db` |

See [usage](docs/usage.md), [reference-data requirements](docs/reference_data.md), [routine-wrapper contract](docs/routine_wrappers.md), [outputs](docs/output.md), and [testing and private acceptance](docs/testing.md).

Human FASTQ runs automatically produce a [searchable HTML QC report](docs/run_qc_report.md)
and JSON summary beside the final CSV in `reporthuman/`, with run assessment,
segment QC and a short overview of reported findings.

The [reassortment screen documentation](docs/report_data_dictionary.md#reassortment-screen)
defines the 80% BLAST identity threshold, full-segment N percentage, and the
`ALERT` conclusion for every result that is not a complete seasonal-human
profile of one subtype.

## Reproducibility and tests

- Record the pipeline revision, resolved container versions and reference provenance. Some runtime dependencies can change independently of the checkout. See [reference data](docs/reference_data.md#runtime-records).
- Every run publishes `pipeline_info/reference_manifest.tsv` with SHA-256 hashes of staged reference files.
- CI parses the complete workflow and validates routine and canonical FASTQ sheets on Nextflow 24.10.2 and current stable.
- Run `make check` for the [local CI checks](docs/testing.md#local-checks), including mandatory CSV publication and import tests. See [architecture](docs/architecture.md) for ownership of the shared adapter.
- A guarded local acceptance script can use private operational data without placing it or its results in the repository.

The full biological workflow still requires controlled influenza databases and representative run data; those are intentionally not embedded in this source repository.

## Credits

nf-core-fluseq was written by Rasmus Kopperud Riis.
