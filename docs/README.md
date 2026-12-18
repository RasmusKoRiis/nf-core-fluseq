# Flu-seq documentation

Start with [the project overview](../README.md) or jump to a task below.

## Using flu-seq

- [Setup and requirements](setup.md) covers the pipeline, wrappers and standalone CSV tools.
- [Usage](usage.md) covers modes, parameters and input formats.
- [Routine wrappers](routine_wrappers.md) explains branch selection, logging and file handling.
- [Troubleshooting](troubleshooting.md) covers missing reports, unexpected headers and failed imports.

## Reading reports

- [Published outputs](output.md) lists directories, primary files and comparison copies.
- [Report data dictionary](report_data_dictionary.md) and [HTML QC report](run_qc_report.md) explain fields and summaries.
- [CSV versions](usage.md#sample-csv-versions) includes the [column mapping](report_schema_v2.md) and [Excel workbook](report_schema_v2.xlsx).
- [Master CSV integration](master_csv.md) covers identifiers, safe replacement and recovery.
- [Avian FASTA overview](avian_fasta_overview.md) and [column dictionary](avian_fasta_report_columns.md) cover the mode-specific report.
- [Primer check](primer_check.md) describes the separate optional reports.

## Administration

- [Configuration and profiles](usage.md#profiles-and-work-files) and [reference data](reference_data.md)
- [Release policy, compatibility and migration](releases.md)
- [Changelog](../CHANGELOG.md)

## Development

- [Architecture and component ownership](architecture.md)
- [Shared CSV naming conventions](report_naming.md)
- [Contributing](CONTRIBUTING.md), [local checks and CI](testing.md) and [nf-core practices](nfcore_practices.md)

## Historical reviews

- [Archived wrapper file-handling review](archive/avian_fasta_wrapper_review.md) covers a separate wrapper snapshot from September 2026.
