# Testing and acceptance

The repository uses three levels of verification:

1. Python unit tests exercise report transformations, mutation-reference mapping, input contracts, and helper programs.
2. Nextflow and nf-test smoke tests parse the workflows and run small components against committed synthetic fixtures.
3. A private end-to-end acceptance run exercises the human FASTQ workflow with controlled references and representative operational data.

The committed fixtures contain invented records only. Real sequence data, operational sample sheets, controlled reference sets, work directories, and acceptance results must remain outside the Git repository.

## Local checks

Use a clean checkout, an isolated Python 3.11 environment, GNU Make, Bash, Git,
Node.js 22 with `npx`, `curl`, Java, Nextflow, `nf-test` 0.9.5, Docker and `blastn`.
The Python job uses Nextflow 24.10.2 and the smoke and component jobs also check the latest stable release.
The Makefile sets the compatible syntax parser. Install the Python dependencies and run the same targets as CI.

```bash
python3 -m pip install --requirement requirements-test.txt
make install-black
make check
```

| Target               | What it checks                                                                                                                             |
| -------------------- | ------------------------------------------------------------------------------------------------------------------------------------------ |
| `make lint`          | Black on Python in `bin/` and `tests/`, Prettier on supported tracked files and Bash syntax for each tracked shell script                  |
| `make check-wrapper` | Exact match with the [pinned wrapper adapter](releases.md#version-compatibility). Use `WRAPPER_ROOT=../ngs_scripts` to check a local copy. |
| `make test`          | Python and Nextflow integration tests, metadata, documentation and CSV publication. A skipped test fails this target.                      |
| `make smoke`         | Configuration, help and small synthetic fixtures                                                                                           |
| `make nf-test`       | The two component suites selected in the [Makefile](../Makefile)                                                                           |

A local run uses your installed Nextflow version. GitHub runs the version matrix.
Use `make format` to apply the pinned formatters to tracked files and review the diff before committing.
To enable the optional local hook, install `pre-commit` and run `pre-commit install` in your checkout.
The hook calls `make lint` and uses the same tools and versions as CI.

For a focused check of the CSV adapter and standalone merger, run the following from the root.

```bash
python3 -m pytest -p no:cacheprovider tests/test_report_schema.py tests/test_master_csv.py
```

The Python suite also validates all local `meta.yml` files and their input/output declarations. These checks use committed synthetic fixtures and a vendored metadata schema; they do not require private data or local reference database paths. Passing them does not establish complete module coverage or biological acceptance. See [nfcore_practices.md](nfcore_practices.md) for the remaining gaps.

If you also maintain a separate `pipeline-validation` checkout, run `python3 ../pipeline-validation/validate.py quick fluseq --startup` from the checkout for a short human QC-report check, Nextflow startup and a saved evidence record. The sibling `pipeline-validation/README.md` describes the controlled panels for each full-report workflow mode. For human FASTQ panels, `--expected-fasta` compares the published segment sequences with a gold-standard FASTA. Supply `--expected` when you also want to check report fields.

## Optional development environments

[Gitpod](../.gitpod.yml) and the [VS Code development container](../.devcontainer/devcontainer.json) are optional editor setups.
The container starts without privileged mode. Docker-based tests require a working Docker environment.
Use [local checks](#local-checks) to verify dependencies before relying on either setup.

## Private human FASTQ acceptance run

This is an optional local acceptance procedure, not a prerequisite for contributing documentation or running the public component tests. FASTQ files contain sequencing reads; they do not supply the separate HA/NA references, protein reference sequences, mutation workbooks, and Nextclade datasets needed for a full analysis. Reference paths are needed only on the computer executing that analysis. They can stay in its private parameter file and do not need to be shared or committed.

Create a private YAML file outside the repository containing the controlled reference parameters. It must define at least `ha_database`, `na_database`, `inhibition_mutation_db`, `reassortment_database`, `sequence_references`, and `nextclade_dataset`. Do not put sequence data, sample identifiers, credentials, or local reference paths in a tracked file.

Then run:

```bash
export FLUSEQ_ACCEPTANCE_DATA=/private/path/to/run-data
export FLUSEQ_ACCEPTANCE_PARAMS=/private/path/to/references.yml
export FLUSEQ_ACCEPTANCE_OUTDIR=/private/path/to/acceptance-results
scripts/run_private_acceptance.sh
```

The script requires exactly one CSV file near the private data root and exactly one `fastq_pass` directory beneath it. It refuses to use repository paths for private data, parameters, work files, or results. A successful Nextflow exit and a final CSV in `reporthuman/` are both required.

Set `FLUSEQ_ACCEPTANCE_PROFILE` to override the default `docker` profile. Set `FLUSEQ_ACCEPTANCE_WORKDIR` to retain a known work directory for `-resume`; otherwise the script creates one below `/tmp` and prints its location through Nextflow.
