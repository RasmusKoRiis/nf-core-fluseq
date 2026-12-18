# Shared sample CSV naming conventions

Flu-seq v2 is the first implementation. Use this guide for future SARS-seq and RSV-seq mappings.
Those projects retain their current exports until their own compatibility tests and release decisions are complete.

## Names and meanings

Use lowercase English `snake_case` for fields defined by the pipeline. Keep the same name only when the unit, meaning and source agree. Keep extra site-defined columns intact.
Each project owns its specific fields. Record the old header, new header, unit and import rule for each change.

| Meaning                             | Shared name                | Rule                                                 |
| ----------------------------------- | -------------------------- | ---------------------------------------------------- |
| FASTQ sequencing identifier         | `sample_id`                | Preserve text and leading zeros.                     |
| Original FASTA identifier           | `fasta_sample_name`        | Preserve the supplied name for matching.             |
| Generated FASTA identifier          | `fasta_sample_uid`         | Keep separate from the original identifier.          |
| Additional source key on FASTA rows | `source_sample_key`        | Keep when supplied.                                  |
| Run identifier                      | `run_id`                   | Preserve it as text.                                 |
| Instrument identifier               | `sequencing_instrument_id` | Preserve the source label.                           |
| Report date                         | `report_generated_date`    | Document the source format.                          |
| Method label                        | `method_release_label`     | Record separately from code revision and CSV schema. |

## Values and units

- Where ambiguous, include the source and scope. Use `_count` for counts, `_pct` for percentages on a 0–100 scale and `_fraction` for proportions on a 0–1 scale.
- Preserve empty cells, literal `NA`, zero and free text as distinct values. A header migration does not convert units, round numbers or infer missing data.
- Use one complete field per logical list. Document its separator and preserve the order. Numbered display fragments can be omitted only when the complete field contains their entries.
- Merge only explicitly mapped aliases. Complementary blank cells may be filled. Reject conflicting nonblank values, duplicate headers and ambiguous identifiers.
- Preserve distinct fields that have different meanings, even if they happen to have identical values in a fixture.

## Compatibility test for each project

Use invented identifiers such as `00068`. Export both formats, import each into separate copies of the same synthetic master and compare the results.
Retry in reverse order and check that no duplicate rows or unnecessary rewrites occur.
Include an extra site field, quoted commas, empty cells, literal `NA`, a leading zero and a conflicting identifier.
Keep input formats, primary paths and master keys stable unless a separate migration explicitly changes them.

The [flu-seq mapping](report_schema_v2.md) and [round-trip tests](../tests/test_report_schema.py) illustrate these rules.
The [release guide](releases.md#retiring-legacy-output) describes the transition between versions.
