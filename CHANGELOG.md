# nf-core-fluseq changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## Unreleased

### Added

- Optional `--report_schema` and wrapper `-S` selections for `legacy`, `both` and `v2`. Legacy remains the default. Comparison files go to `report_v2/`.
- [Header mapping and workbook](docs/usage.md#sample-csv-versions) with one complete list per field in v2. The master importer and QC reader accept both formats.
- [Compatibility and rollback guide](docs/releases.md), [shared naming conventions](docs/report_naming.md), [troubleshooting](docs/troubleshooting.md) and [component ownership](docs/architecture.md).
- `make check` shares the CI checks, including the pinned wrapper adapter comparison, with local development.

### Changed

- CI runs on pushes to `master` as well as `dev` and `infrastructure`. The Python job includes the report integration tests and fails on skips.
- Pre-commit uses the same formatter versions as CI. Each tracked shell script receives its own syntax check.
- The documentation index separates user guides, reports, administration, development and archived material.
- The development manifest now uses `1.1.0-dev`. The operational method label is unchanged.
- The development container starts without privileged mode. Gitpod leaves the installed Nextflow version in place.

### Removed

- Removed the unused standalone `bin/report_TESSY_calculation.py` script. The pipeline's QC reports and existing TESSY columns in the master CSV are unchanged.
- Three unused template screenshots and references to the upstream community project in the issue and pull request templates.

## Infrastructure - 2026-09-11

### `Added`

- Schema-driven parameter validation for all four analysis modes.
- Routine and canonical FASTQ input parsing tests.
- Reference SHA-256 manifests and controlled-reference documentation.
- CI coverage for Nextflow 24.10.2 and current stable, Python tests, nf-test, and formatting.
- Metadata for all 35 local modules, with offline schema and channel-contract validation.

### `Changed`

- Reorganized reusable FASTA and reporting components into local modules and shared utilities.
- Replaced implicit large reference defaults with explicit run inputs.
- Restricted publishing to documented user-facing outputs while retaining `reporthuman/` wrapper compatibility.
- Pinned custom containers and runtime-downloaded subclade rules.

### `Fixed`

- Legacy routine parameter aliases, server work-directory configuration, executable pipeline utilities, and failing version probes.
- Duplicate lifecycle handlers, stale template tests/workflows, and runtime Nextclade latest-dataset downloads.
- Hidden input-check exceptions, Nextclade feature-to-reference mapping, HUMANMUTATION staging, and REPORTHUMAN CSV conversion.
- Global ignored process failures; required process errors now produce a failed workflow status after submitted tasks finish.
- An ignore rule that excluded `docs/testing.md`, and overly broad advisory lint exceptions that concealed technical migration gaps.

### `Deprecated`

- `--samplesDir`, `--seq_quality_thershold`, `--mamalian_mutation_db`, and `--inhibtion_mutation_db`; these remain supported for routine wrappers.
