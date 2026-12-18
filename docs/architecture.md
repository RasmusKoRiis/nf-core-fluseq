# Architecture and ownership

## Where to make a change

| Concern                     | Source of truth                                                                                                                 | Change together                                                                                             |
| --------------------------- | ------------------------------------------------------------------------------------------------------------------------------- | ----------------------------------------------------------------------------------------------------------- |
| Command-line parameters     | [Defaults](../nextflow.config) and [schema](../nextflow_schema.json)                                                            | [Validation and legacy aliases](../lib/WorkflowMain.groovy), [usage](usage.md)                              |
| Workflow selection          | [Entry point](../main.nf) and [workflows](../workflows/)                                                                        | The affected modules, their `meta.yml` and synthetic tests                                                  |
| Final file selection        | [Report export](../subworkflows/local/report_export/main.nf)                                                                    | [Publication rules](../conf/modules.config), [output guide](output.md) and publication tests                |
| Sample CSV headers          | [Shared adapter](../bin/report_schema.py)                                                                                       | [Column dictionary generator](../scripts/report_schema_dictionary.py), Markdown, Excel and the wrapper copy |
| Standalone master CSV       | [Merger](../bin/merge_master_csv.py), [updater](../bin/update_master_csv.py) and [XML mappings](../assets/master_csv/)          | [Merge tests](../tests/test_master_csv.py) and [identifier rules](master_csv.md#identifiers-and-mappings)   |
| Run QC                      | [Renderer](../bin/report_qc_html.py) and [HTML template](../bin/templates/report_qc.html)                                       | [QC tests](../tests/test_report_qc_html.py) and [QC guide](run_qc_report.md)                                |
| Operational archive updates | [Wrapper repository](https://github.com/folkehelseinstituttet/ngs_scripts/tree/747eac46e353f9576485fcb8c4d7b89673645952/fluseq) | Its launchers, importer, archive, QC and tests                                                              |

## How a CSV reaches the master

1. Each report writer produces its original table in the task directory.
2. `REPORT_EXPORT` selects the primary CSV. For `both` and `v2`, `REPORT_SCHEMA` converts the table once. Conflicts stop the conversion.
3. Publication rules select the destination. With `both` the original stays primary and the comparison goes to `report_v2/`. With `v2` only the converted CSV is published at the usual path.
4. Human FASTQ QC reads the primary CSV. Its JSON records the checksum of that file.
5. Where enabled, the wrapper imports only the primary CSV after publication. The adapter translates v2 fields at import. Existing master headers and XML bindings stay unchanged.

The standalone master uses `Key`. The operational archive uses `Prove_LW_ID`.
Their merge, update and QC implementations have different responsibilities.
Keep those implementations separate. Only the schema adapter is shared byte for byte.

## Changing the adapter

1. Follow the [shared naming conventions](report_naming.md). Update the mapping and add a synthetic export/import test.
2. Regenerate the [Markdown](report_schema_v2.md) and [Excel](report_schema_v2.xlsx) tables with `python3 scripts/report_schema_dictionary.py`.
3. Refresh the wrapper copy and run its compatibility tests as described in the [master guide](master_csv.md#synchronising-the-wrapper-adapter).
4. Review the wrapper commit and update `WRAPPER_REV` in the [Makefile](../Makefile) and the [compatibility record](releases.md#version-compatibility) together. `make check-wrapper` compares bytes at that immutable revision. It never executes downloaded code.
5. Run `make check`. For a coordinated change still under development, use `make check WRAPPER_ROOT=../ngs_scripts`. CI always checks the pinned commit.

## Failure handling

The [base configuration](../conf/base.config) allows ignored task failures. The schema export has a separate termination rule. Check the trace and expected files before accepting results. See [troubleshooting](troubleshooting.md).

## Standalone utilities

`bin/report_TESSY_calculation.py` has no tracked caller in this repository or
the reviewed `ngs_scripts/fluseq` checkout. Its path is preserved for possible
external callers pending a usage review. Keep it separate from the main report
publication and CSV migration work.
