# Human FASTQ HTML QC report

The `REPORT_QC_HTML` module runs automatically after `REPORTHUMAN` in the
`human-fastq` workflow. It reads the final CSV and the segment QC TSV from the
same run and publishes these files beside them:

- `reporthuman/<runid>_qc.html`: a self-contained, searchable run assessment;
- `reporthuman/<runid>_qc.json`: the same assessment and sample review data in a
  versioned JSON structure.

Open the HTML file in a browser; no server or internet connection is needed.
Filter by QC assessment, subtype or free text, switch segment cells between
coverage and IRMA read counts, and expand sample details. Print/save PDF uses
the currently displayed samples and segment metric; reset filters to print
all samples. Run totals always refer to the full CSV. The report remains
readable with JavaScript disabled.

## Assessment

The top cards reproduce the source `NGS_QC_Sum` counts: an explicitly empty
cell has no reported flags, a populated summary prompts review, and a missing
column or NA-like cell is unavailable. The sample assessment also checks:

- coverage below the existing report threshold of 80%;
- absent, non-numeric, non-finite or out-of-range coverage;
- missing NGS summary;
- non-good or unavailable Nextclade QC for the ten expected protein columns;
- a populated source `GISAID_Comment`.

The eight segments are HA, NA, MP, NP, NS, PA, PB1 and PB2. `Coverage-MP` takes
precedence over `Coverage-M`; a missing MP value permits the M alias. Missing
values remain distinct from zero. Medians exclude unavailable measurements,
and tables show availability denominators. An entirely absent NGS summary
and entirely absent coverage give an unavailable sample assessment.

Any sample requiring review or unavailable assessment, or incomplete or mixed
run metadata, prompts run review. A header-only CSV is not assessable.
“No QC flags detected” is not formal run acceptance: control outcomes, the
expected sample count, and laboratory acceptance rules are not available from
this CSV. Samples omitted from the CSV cannot be detected by this module.

The 80% boundary follows `report_QC_calculation.py`, which currently uses a
fixed threshold independently of `seq_quality_threshold`. The renderer does
not recalculate or modify source mutation flags. It preserves the original CSV.

## Findings and metric definitions

The overview counts reported subtypes and characterisation statuses. VIC and
VICVIC are both displayed as B/Victoria; raw labels remain in JSON. Raw subtype
counts are distinct from coverage-gated `Sekvens_Resultat`, available in sample
details. Subclade distributions distinguish provisional calls, exact rule
matches and calls without assessed match evidence. Incomplete match fractions,
missing defining-state evidence or source review statuses retain a provisional
label. Genetic classification labels are not antigenic phenotype predictions.

`DEPTH_*` means IRMA segment read count, **not mean per-base depth**. Reported
coverage normally measures the non-N percentage of observed consensus sequence;
it does not establish recovery of the full expected segment. Missing mixed-site
and frame-shift inputs can leave the upstream QC summary empty. See the
[data dictionary](report_data_dictionary.md) for source metric limitations.

Sample details also retain the source drug lookup codes for laboratory review.

### Reassortment and low relative reads

The reassortment matrix shows one sample per row and one column per segment.
Each complete hit shows its reported reference subtype and origin. The six most
frequent groups receive distinct colours across the run. Scan across a row to
spot a different group, then open the sample's screen status for its reported
reasons. The screen compares reference similarity. Attribution of a reassortment
event to a particular segment requires additional evidence.

Open a segment cell for the original hit string. Low-identity hits, missing
hits and partial reference annotations have separate labels. “Unavailable”
means the report supplied no value. Archived reports with unprefixed segment
columns and a historical conclusion can still show their original evidence.

The **LR** badge marks each segment flagged in `NGS_QC_Sum`. It appears both in
the matrix and next to the coverage or read count in Sample review. Select
**Only samples with LR** to find affected samples, or combine it with a screen
status and sample search. The totals above the matrix always cover the full run.
Open a cell for the sample reads, other pool members' reads, percentage and
assessment recorded in the segment QC TSV. “Not assessed” is the upstream
check status. A CSV alone can identify a reported LR flag even when the pool
measurements are unavailable.

## Render an existing CSV

Both [CSV versions](usage.md#sample-csv-versions) are supported. Keep
`report_schema.py` beside the renderer for v2. The checksum always identifies
the input CSV, including its original headers. In `both` mode the automated
report uses the legacy CSV.

From the repository root, with Python 3.9 or newer:

```bash
python bin/report_qc_html.py /private/path/run.csv --outdir /private/path/qc
```

The renderer automatically reads `run_segment_qc.tsv` beside `run.csv` when
present. Use `--segment-qc /path/to/evidence.tsv` to supply it from another
location. The companion JSON includes the TSV filename and SHA-256 when used.

The standalone renderer uses only the Python standard library. The Nextflow
module uses the same digest-pinned Python container as `REPORTHUMAN`. Both the
script and template are staged as inputs, so edits invalidate the task cache.
The new module does not run in FASTA or avian workflows.

JSON includes the generator version, schema version, source filename and SHA-256,
run metadata, assessment rules, warnings, counts, segment summaries and sample
review data. Identical input and renderer produce identical output; the HTML
does not include a render timestamp. Retain the original CSV and pipeline and
reference provenance. Both output files contain the sample identifiers from
the source and should be stored with the run's other reports.

## Verification

```bash
python -m pytest tests/test_report_qc_html.py tests/test_module_metadata.py
```

Tests use invented records and cover QC boundaries, missing values, aliases,
provisional labels, CSV validation, HTML escaping, deterministic output and
actual Nextflow module execution/publication when Nextflow is installed.

## Human FASTQ segment review

The main CSV records review flags in `NGS_QC_Sum`. Open
`reporthuman/<runid>_segment_qc.tsv` for the read counts, denominator, percentage,
mixed-site count, source and status for each sample and segment.

- `MS` starts at **3 sites for HA/NA** and **4 for the other six segments**.
  The calculation uses one Nextclade count per genomic segment. If duplicated protein
  fields disagree it uses the largest valid count. If the count is unavailable,
  it counts R, Y, S, W, K, M, B, D, H and V in the exported consensus.
- `LR` flags an exported segment when its IRMA read count is **at or below 0.02%**
  of the sum for that segment in the other samples in the same physical pool.
  Counts from samples whose segment failed the export criterion still contribute to
  the denominator. Missing counts, a zero denominator or an unexported segment
  give a relative-read status of `Not assessed`.
- The default is one pool per run. For a combined run, add a `Pool` column to the
  sample sheet and supply a label for every sample. Missing pool labels disable
  relative-read checks for that run. A repeated barcode in one pool disables
  the check for that pool. The TSV preserves unavailable
  measurements separately from measured zeroes. The existing coverage and
  frameshift checks still contribute to the review summary.

## Native V14 internal barcodes

The human FASTQ workflow screens reads after CAT_FASTQ and before Chopper. The
default `filter` mode removes a whole read when an exact native barcode has the
expected seven kit bases on each side, in either orientation, and the 24-base
barcode core is at least 200 bases from **each** read end. Reads with only
core matches are counted and retained. This conservative screen can miss
junctions with sequencing errors. Use `audit` to count the same matches and
pass all reads to Chopper, or `off` to bypass the screen.

`barcode_qc/<sample>_internal_barcode.csv` and the main run CSV contain the
mode, assigned barcode, total and eligible reads, exact internal matches,
matches to a different barcode, flank-supported reads and removed reads. A read
counts once per category even with multiple matches. Unknown barcode assignments
give `NA` for the different-barcode count. These metrics describe reads entering
Chopper. A barcode with no retained reads has a count report and contributes no
reads to assembly.

For a comparison use the **same FASTQs and pool membership** and separate output
directories. For an audit comparison with Nextflow, add `--native_barcode_mode audit`.
To test the default filter on INF114 with the updated human FASTQ
wrapper and a local pipeline checkout, run this from the `nf-core-fluseq`
directory on the analysis server:

```bash
FLUSEQ_PIPELINE_DIR="$PWD" \
  bash ../ngs_scripts/fluseq/fluseq_wrapper.sh -r INF114 -a influensa -s Ses2627 -y 2026 -v VER -M -t
```

`-v VER` directs the summary to the validation share, `-M` skips master
updates and `-t` suppresses Teams notifications. To compare with an audit run,
add `FLUSEQ_NATIVE_BARCODE_MODE=audit` before `bash` in the wrapper command.
Save the first validation summary before repeating the
run because the remote filenames are the same. The wrapper archives the
previous local result in `$HOME/out_fluseq/`. For a published pipeline revision,
omit `FLUSEQ_PIPELINE_DIR` and select that revision with `-b`.

### Optional Dorado comparison before FLUSEQ

When original **untrimmed** basecalls are available:

```bash
python3 scripts/demux_native_v14.py --untrimmed-bam original_calls.bam --output INF114_both_ends
```

With original signal, use `--pod5 <directory> --model <model>` in place of
`--untrimmed-bam`. Run the helper once per physical sequencing pool. It uses the installed Dorado, keeps default read
splitting when basecalling, and requests `SQK-NBD114-96` and
`--barcode-both-ends` during demultiplexing. It writes a separate
`fastq_pass/barcodeNN/` tree, preserves unclassified reads and Dorado's log and
summary, and accepts a new output directory. Point the normal Nextflow run at
this tree with `--samples_dir INF114_both_ends/fastq_pass` or set
`FLUSEQ_SAMPLES_DIR=/path/to/INF114_both_ends/fastq_pass` on the wrapper command.
An IRMA alignment
BAM or already-trimmed FASTQ cannot restore the original terminal barcodes.
Changing demultiplexing and downstream filtering in separate comparisons makes
their effects distinguishable.

Barcode identities come from [ONT's Native V14 kit table](https://nanoporetech.com/document/ligation-sequencing-gdna-native-barcoding-v14-sqk-nbd114-96).
The flanks use the native kit definitions in [Dorado](https://github.com/nanoporetech/dorado/blob/release-v2.1/dorado/utils/barcode_kits.cpp).
For classifier behavior see [Dorado barcode classification](https://software-docs.nanoporetech.com/dorado/latest/barcoding/barcoding/)
and [read splitting](https://software-docs.nanoporetech.com/dorado/latest/basecaller/read_splitting/).
