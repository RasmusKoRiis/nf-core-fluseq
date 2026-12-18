# Releases and CSV migration

## Version compatibility

This table records the tested development pair. The links identify the exact revisions even after branch names move.

| Pipeline                                                                                                                             | Launcher and importer                                                                                                                               | Supported selection                                                                                |
| ------------------------------------------------------------------------------------------------------------------------------------ | --------------------------------------------------------------------------------------------------------------------------------------------------- | -------------------------------------------------------------------------------------------------- |
| Before schema support, including [a1f8f54](https://github.com/RasmusKoRiis/nf-core-fluseq/commit/a1f8f54)                            | Original wrapper, or updated wrapper with schema variables unset                                                                                    | Omit `-S` and `--report_schema`. Only the original CSV is available.                               |
| [d7e854f](https://github.com/RasmusKoRiis/nf-core-fluseq/commit/d7e854fc99b84736cdb5dbffd46b55b3efa19b46) or a compatible descendant | Older wrapper or importer                                                                                                                           | Leave the default in place. Older consumers can read the primary file from a direct `both` export. |
| Same v2-capable pipeline                                                                                                             | [Complete ngs_scripts bundle at 747eac4](https://github.com/folkehelseinstituttet/ngs_scripts/tree/747eac46e353f9576485fcb8c4d7b89673645952/fluseq) | `legacy`, `both` or `v2`. Automatic updates use only the primary CSV where supported.              |

Both repositories have a `feature/report-schema-v2` branch for the comparison period.
Selecting the wrapper checkout does not select the pipeline revision. The wrappers default to `master`.
See [branch selection](routine_wrappers.md#selecting-pipeline-code) and verify the logged schema.
A CSV schema, a pipeline version, a wrapper revision and the method label `--release_version` are separate identifiers.

## Migration and rollback

1. Confirm both revisions and the matching importer. Retain a copy of the original master and use synthetic data for import checks.
2. Start with `both` in a fresh output directory. Compare the primary CSV with `report_v2/` using the [column mapping](report_schema_v2.md). Submit only the primary file to the normal importer.
3. Check identifiers, extra columns and repeat imports on isolated master copies. Confirm downstream readers support the new headers.
4. Select `v2` only after the comparison succeeds. Record both revisions and the schema with the results.
5. To roll back, choose `legacy` on a compatible pair or omit the option and unset schema variables with older software. Keep the original exports. Changing the option does not undo a master write. Follow the appropriate [recovery procedure](master_csv.md#writes-and-recovery).

## Branch and release policy

| Branch                                | Use                                                                  |
| ------------------------------------- | -------------------------------------------------------------------- |
| `master`                              | Stable release line and default checkout                             |
| `dev`                                 | Integration after it has been brought up to date with `master`       |
| `feature/*`, `fix/*`, `maintenance/*` | Focused changes, preferably one purpose per pull request             |
| `infrastructure`                      | Transitional compatibility branch while older checkouts depend on it |

Check the proposed base before opening a pull request. Until `dev` includes the current release line, use the current base that contains the work you depend on. For stacked changes, review the dependent branch against its parent first.
Retire `infrastructure` only after checking for unique commits and migrating consumers.

The development manifest uses `1.1.0-dev` after the `v1.0.x` series. This is a development label. A stable release still requires review.

Before tagging a release, review [CI and acceptance evidence](testing.md), verify the wrapper pin, update this table and the [changelog](../CHANGELOG.md), and set `manifest.version` to the agreed release version. Tag the reviewed `master` commit with `vMAJOR.MINOR.PATCH`. Use a development suffix on the next development line.
A tag should identify a fixed pipeline revision. Record the wrapper revision separately.

## Retiring legacy output

The default is still `legacy`. No removal date has been set.

- Keep `both` available through comparison and downstream migration.
- Announce any default change in advance. Confirm the wrapper, QC and master importers can read both versions, and provide rollback instructions.
- Treat a breaking default change or output removal as a major release. Keep historical imports readable even after legacy export ends.
- Review the parameter schema, validation, publication rules, wrapper flags, examples and regression tests together when retiring an option.
