# nf-core-fluseq: Usage

## Select one analysis mode

Exactly one workflow is selected with `--file`: `human-fastq`, `human-fasta`, `avian-fastq`, or `avian-fasta`. The default is `human-fastq`.

FASTQ modes require `--input` and `--samples_dir`. FASTA modes require `--fasta`. Run `NXF_SYNTAX_PARSER=v1 nextflow run . --helpFull` from the checkout for the generated parameter reference.

## Sample CSV versions

Use `--report_schema both` for a first comparison, or `-S both` with the
[updated wrappers](routine_wrappers.md). All four workflows and the focused
human FASTA report support the same options.

| `--report_schema`  | CSV in the usual location     | Extra CSV in `report_v2/` |
| ------------------ | ----------------------------- | ------------------------- |
| `legacy` (default) | Original headers and values   | None                      |
| `both`             | Original headers and values   | V2 with the same filename |
| `v2`               | V2 headers and complete lists | None                      |

The [usual locations](output.md#final-reports) and filenames stay the same.
Each run has one primary CSV. The automated master merge and the human FASTQ
QC summary read that file. Use a fresh output directory for each comparison
to keep previews from earlier runs separate.

V2 uses lowercase English names separated by underscores. It includes the
source and units when needed. It preserves text values, leading zeros, empty
cells, literal `NA` and additional sample-sheet fields. The new format applies
to final sample CSVs only. Input headers and intermediate files stay unchanged.

- One complete list replaces numbered display fields for reference comparisons,
  Nextclade substitutions and glycosylation. For example, the full
  `M Differences mamailian` value becomes `mammalian_ref_m_aa_substitutions`.
- The paired Nextclade fields for HA1/HA2 and M1/M2 describe the same segment
  in these reports. V2 gives each shared field one name. Product-specific
  comparisons such as `human_ref_m1_aa_substitutions` and
  `human_ref_m2_aa_substitutions` stay separate.
- Matching aliases and complementary blank cells are combined. Conflicting
  values, duplicate headers and display entries missing from the full list
  stop conversion. Check the named columns in the legacy CSV before retrying.

See the [column table](report_schema_v2.md) or [filterable workbook](report_schema_v2.xlsx).
To preview an existing comma-separated report offline, use its original workflow
mode and a new output path. The focused report uses `human-fasta`.

```bash
python3 bin/report_schema.py reporthuman/RUN.csv RUN.v2.csv --mode human-fastq
```

The adapter uses only the Python standard library. After changing its mappings,
regenerate both tables with `python3 scripts/report_schema_dictionary.py`
using the test dependencies, then refresh the wrapper copy as described in
[adapter synchronisation](master_csv.md#synchronising-the-wrapper-adapter).

## FASTQ sample sheets

The routine barcode layout is supported directly:

```csv
PCR-PlatePosition,SequenceID,Barcode,KonsCt
A1,SAMPLE01,barcode01,24.56
```

`Barcode` is resolved below `--samples_dir`, and all `.fastq.gz` or `.fq.gz` files in that barcode directory are assigned to the sample.

A canonical explicit-path layout is also supported:

```csv
sample,fastq_1,fastq_2
SAMPLE01,/data/run/barcode01/chunk.fastq.gz,
```

Sample identifiers must be unique and non-empty. Whitespace is converted to underscores. Every resolved FASTQ must exist, and a sample with no reads stops the run before analysis begins.

## Controlled reference inputs

| Parameter                        | Human FASTQ | Human FASTA                              | Avian FASTQ/FASTA |
| -------------------------------- | ----------- | ---------------------------------------- | ----------------- |
| `--ha_database`, `--na_database` | Required    | Required                                 | Required          |
| `--sequence_references`          | Required    | Required                                 | Required          |
| `--nextclade_dataset`            | Required    | Required                                 | Required          |
| `--inhibition_mutation_db`       | Required    | Required                                 | Required          |
| `--reassortment_database`        | Required    | Required unless `--drug_resistance_only` | Required          |
| `--genotype_database`            | Not used    | Required unless `--drug_resistance_only` | Required          |
| `--mammalian_mutation_db`        | Not used    | Not used                                 | Required          |

The large and season-controlled reference sets have no hidden repository defaults. Supply them explicitly or through a version-controlled parameters file. See [reference_data.md](reference_data.md) for layout and update guidance.

## Example commands

These examples show selected arguments and placeholder paths. They are incomplete on their own.
Use the [requirements for your mode](#controlled-reference-inputs) and [component documentation](primer_check.md) to review your existing configuration.

Human FASTQ:

```bash
nextflow run RasmusKoRiis/nf-core-fluseq \
  -r <release-or-branch> \
  -profile docker,server \
  --file human-fastq \
  --input samplesheet.csv \
  --samples_dir fastq_pass \
  --outdir results \
  --sequence_references /references/sequence_references \
  --nextclade_dataset /references/nextclade_datasets \
  --reassortment_database /references/reassortment_database.fasta \
  --inhibition_mutation_db /references/Inhibtion_Mutations_of_Intrest_2324.xlsx
```

Human FASTA:

```bash
nextflow run RasmusKoRiis/nf-core-fluseq -r <release-or-branch> -profile docker \
  --file human-fasta --fasta consensus.fasta --outdir results \
  --ha_database /references/human_HA.fasta \
  --na_database /references/human_NA.fasta \
  --sequence_references /references/sequence_references \
  --nextclade_dataset /references/nextclade_datasets \
  --reassortment_database /references/reassortment_database.fasta \
  --genotype_database /references/H5_genotype_database.fasta \
  --inhibition_mutation_db /references/Inhibtion_Mutations_of_Intrest_2324.xlsx
```

Avian FASTQ uses the FASTQ inputs plus the avian annotation database:

```bash
nextflow run RasmusKoRiis/nf-core-fluseq -r <release-or-branch> -profile docker \
  --file avian-fastq --input samplesheet.csv --samples_dir fastq_pass --outdir results \
  --ha_database /references/human_HA.fasta --na_database /references/human_NA.fasta \
  --genotype_database /references/H5_genotype_database.fasta \
  --mammalian_mutation_db /references/Mammalian_Mutations_of_Intrest_2324.xlsx \
  --inhibition_mutation_db /references/Inhibtion_Mutations_of_Intrest_2324.xlsx \
  --reassortment_database /references/reassortment_database.fasta \
  --sequence_references /references/sequence_references \
  --nextclade_dataset /references/nextclade_datasets
```

Avian FASTA changes the input to `--file avian-fasta --fasta consensus.fasta` and uses the same controlled avian reference parameters.

For routine operation, prefer a YAML parameters file and keep it with the run record. Pipeline parameters belong in `-params-file`; executor, storage, and resource settings belong in a Nextflow config supplied with `-c`.

## Profiles and work files

The [base configuration](../conf/base.config) allows ignored task failures. A successful exit can coexist with missing outputs. Inspect the trace and [required reports](output.md#final-reports) before accepting a run. A CSV schema conversion error terminates the workflow.

- `docker` enables Docker and pulls missing images.
- `server` sets the routine work directory to `/mnt/tempdata/work_fluseq`, preserves the work directory for resume/debugging, and caps tasks at 16 CPUs, 256 GB RAM, and 20 hours.
- Override the server work location with `--server_work_dir` when necessary.
- Use `-resume` after an interrupted run. Do not delete the work directory until the result has been accepted and archived.

Nextflow 26.04 enables its new strict syntax parser by default. This pipeline still uses dynamic DSL2/Groovy constructs, so set `NXF_SYNTAX_PARSER=v1` with Nextflow 26.04 or newer. The routine wrappers and CI set it automatically. Migrating the scientific workflows to the strict parser should be handled as a separately validated change because it touches channel-construction logic throughout the pipeline.

Infrastructure smoke tests live under `tests/input_check`, and component tests under `tests/modules`. End-to-end biological acceptance uses controlled routine references and representative private influenza data. See [testing.md](testing.md).

## Troubleshooting failed tasks

For schema selection, missing files and import failures, see [troubleshooting](troubleshooting.md).

Start with the work-directory path printed in the Nextflow error. Inspect `.command.err` for the tool or Python exception and `.command.sh` for the exact generated command. Use the execution trace under `pipeline_info/` to identify every failed task. After correcting code, input, or reference data, rerun the same command with `-resume` so successful tasks are reused.

An input error before tasks start usually means the sample sheet does not match one of the documented layouts, a barcode directory contains no `.fastq.gz` or `.fq.gz` files, or a selected mode lacks a controlled reference parameter. The error message identifies the sample or parameter involved.

## Legacy wrapper names

The routine wrappers may continue to pass `--samplesDir`, `--seq_quality_thershold`, `--mamalian_mutation_db`, and `--inhibtion_mutation_db`. These aliases are translated before schema validation. New scripts and parameter files should use the correctly spelled canonical names.

## Reproducible execution

Pin a release or immutable commit with `-r`. `nextflow pull` only updates the local cache; the selected `-r` value controls the code that is executed. Preserve these files with each accepted run:

- the parameters file and exact launch command;
- `pipeline_info/reference_manifest.tsv`;
- execution report, timeline, trace, and DAG;
- software-version output;
- the pipeline Git revision or release tag.
