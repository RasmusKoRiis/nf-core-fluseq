# Troubleshooting

First record the pipeline and wrapper revisions, the run log's `Report schema` value
and the output directory. Use the [compatibility table](releases.md#version-compatibility)
if the pipeline and wrapper were updated separately.

## CSV versions and files

| Symptom                                             | What to check                                                                                                                                                              |
| --------------------------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| The wrapper rejects `-S`                            | Check which script was invoked. An older or archived launcher can have the same filename. Uppercase `-S` selects the schema. Lowercase `-s` selects the season.            |
| The pipeline rejects `--report_schema`              | Check the pipeline revision selected by the wrapper. For an older revision omit `-S` and unset the corresponding schema variable. Even explicit `legacy` sends the option. |
| The primary CSV still has old headers               | With `both` this is expected. Compare the same filename in `report_v2/`. With `v2` the usual path contains the new headers.                                                |
| An unexpected preview exists                        | Check timestamps and the selected output path. A previous comparison can leave files behind. Use separate directories.                                                     |
| Conversion reports duplicate or conflicting columns | Preserve the original. Inspect the column names and row reported by the converter. Resolve the source discrepancy before repeating the conversion.                         |
| An offline preview says the file exists             | The converter opens the destination exclusively. Choose a new filename.                                                                                                    |
| A report is missing despite a successful exit       | Check the [expected output list](output.md#final-reports) and the execution trace. Some processes ignore errors. A successful exit alone does not establish completeness.  |

## Master CSV updates

- Confirm the actual importer. The [standalone importer](master_csv.md#identifiers-and-mappings)
  and [operational wrappers](routine_wrappers.md) use different master keys.
- Check that the update was enabled for this wrapper and mode. Validation runs skip master updates.
- Use only the primary file. Never submit the comparison copy as another run.
- For conflicting identifiers, retain the original CSVs and review the identifier mappings.
  For an interrupted write or a lock, follow [writes and recovery](master_csv.md#writes-and-recovery)
  for the standalone importer or the operational bundle's procedure.

## Development checks

- If `make test` reports skipped tests, read the skip summary and check the [local prerequisites](testing.md#local-checks).
- If `make check-wrapper` fails, distinguish a download error from a byte mismatch.
  Compare against the matching local checkout with `make check-wrapper WRAPPER_ROOT=../ngs_scripts`.
- For formatting failures, use `make format` and inspect `git diff`.

When reporting a problem, include the versions and a short, redacted error.
Use invented identifiers in examples. Keep raw logs, credentials, private paths and real records out of issues.
