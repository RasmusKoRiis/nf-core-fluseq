# Setup and requirements

Choose the interface you need. Each can use a different checkout.

| Task                                      | Requirements                                                                                                          | Where to check the version                                          |
| ----------------------------------------- | --------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------- |
| Inspect or convert a completed sample CSV | Python 3 and the [CSV adapter](../bin/report_schema.py). The adapter uses the standard library.                       | Pipeline checkout                                                   |
| Use the pipeline                          | Nextflow 24.10.2 or later, a compatible Java runtime and the selected execution profile. Docker is the usual profile. | Pipeline revision and [profiles](usage.md#profiles-and-work-files)  |
| Use a routine launcher                    | A matching [wrapper bundle](routine_wrappers.md) and its configured service environment                               | Wrapper revision and the pipeline revision selected by the launcher |
| Work on this repository                   | Git, Make and the [test dependencies](testing.md#local-checks)                                                        | Local working tree                                                  |

## Check a checkout

From the repository root, inspect the revision and parameter help before selecting options.

```bash
git rev-parse HEAD
NXF_SYNTAX_PARSER=v1 nextflow run . --helpFull
```

Use the v1 parser with Nextflow 26.04 and later. The wrappers set it by default.
A remote invocation can select a different revision from the current checkout.
Check [version compatibility](releases.md#version-compatibility) before using `-S`.

## What belongs outside the checkout

Keep local configuration, credentials, input and result files outside the repository.
Use a separate output directory for each comparison. Refer to the [usage guide](usage.md)
for the parameter groups and [published outputs](output.md) for expected paths.
