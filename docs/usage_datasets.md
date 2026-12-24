# Reading and converting repertoire datasets

A clonoset table contains sequence records and their abundance or annotations. A dataset inventory maps those records to samples, files, and, when available, receptor chains. Repseq uses an inventory DataFrame with `sample_id` and `filename` for batch conversion. You can add `chain` and study variables such as `condition` or `donor_id` to the same DataFrame.

| Input | How to build the inventory | What one inventory row represents |
| --- | --- | --- |
| MiXCR 3 or 4 export | `clonosets.find_all_mixcr_clonosets()` | One file, with the sample and chain parsed from its name |
| VDJtools | Read `metadata.txt` with pandas or provide your own sample table | One file listed in the sample table |
| AIRR Rearrangement dataset | `clonosets.scan_airr_dataset()` | One sample, repertoire, chain, processing result, and rearrangement type within a file |
| Adaptive immunoSEQ v2 or v3 | `clonosets.find_all_immunoseq_clonosets()` or provide your own sample table | One file with a sample name and locus in its rows |

## How the single-file reader works

`io.read_clonoset()` samples the first lines to detect a tab or comma delimiter, then checks the header against known column signatures. It applies format-specific pandas types, including nullable integers for counts and strings for sequence and identifier fields. Unrecognized layouts use pandas type inference. The reader opens plain text, gzip, bzip2, and xz/lzma files, and reads the first file member of a ZIP archive.

The default return value is a DataFrame. MiXCR, VDJtools, and AIRR tables retain their source columns by default. Adaptive immunoSEQ tables are converted to VDJtools-like columns during import. If a recognized count column is present and every value is missing, the reader assigns one count per row.

```python
from repseq import io

source = io.read_clonoset("exports/S01.clones_TRB.tsv.gz")
canonical = io.read_clonoset("exports/S01.clones_TRB.tsv.gz", standardize=True)
sample = io.read_clonoset(
    "exports/S01.clones_TRB.tsv.gz", as_clonoset=True, sample_id="S01", chain="TRB"
)
```

`standardize=True` renames recognized columns to `count`, `freq`, `cdr3nt`, `cdr3aa`, and `v`, `d`, `j` where available. Existing canonical columns take precedence. This step keeps other columns and leaves the row granularity intact. It can use a detected UMI or molecule column with `by_umi=True` when choosing a source for `count`. A missing frequency column stays absent unless a later operation computes it. With `as_clonoset=True`, Repseq performs this standardization, attaches the supplied sample metadata, and by default checks for `cdr3aa`, `v`, and `j`.

## MiXCR 3 and 4 exports

```python
from repseq import clonosets as cl
from repseq import io

samples = cl.find_all_mixcr_clonosets(["batch1/exports", "batch2/exports"], chain="TRB")
table = io.read_clonoset(samples.iloc[0]["filename"])
```

Discovery lists the immediate contents of each folder. It extracts sample and chain identifiers from names such as `S01.clonotypes.TRB.txt` and `S01.clones_TRB.tsv`, including gzip variants. A prefix such as `run1.S01.clones_TRB.tsv` yields `mix_id="run1"` and `sample_id="S01"`. Set `chain` to select from the recognized chain variants. With `show_offtarget=False`, the finder reads the matched tables for samples with multiple matches and retains files whose share of the matched reads exceeds `offtarget_threshold` (default 0.01). Apply that option across the chains you want included in the denominator.

The single-file reader recognizes MiXCR 3 by `cloneCount` or `cloneFraction`, and MiXCR 4 by `readCount` or `readFraction`. Canonicalization maps `nSeqCDR3` and `aaSeqCDR3` to the CDR3 columns, and recognizes scored V/D/J hits such as `allVHitsWithScore`. Where exported, `uniqueUMICount` and `uniqueMoleculeCount` are separate abundance measures. Keep the source columns when you need alignment details, scored alternative hits, or multiple count measures.

For running MiXCR on FASTQ files and generating these exports, see [Working with MiXCR](usage_mixcr.md).

## VDJtools tables and metadata

A VDJtools clonoset typically has `count`, `freq`, nucleotide and amino-acid CDR3 sequences, and V/D/J calls. Repseq recognizes `count`, `freq`, and at least one of `cdr3nt` or `cdr3aa` in the header. A `metadata.txt` file is a separate tab-delimited sample table. Resolve `#file.name` relative to the dataset directory and use `sample.id` as the sample identifier.

```python
from pathlib import Path

import pandas as pd
from repseq import io

folder = Path("vdjtools")
samples = pd.read_csv(folder / "metadata.txt", sep="\t", dtype={"sample.id": str})
samples["sample_id"] = samples["sample.id"]
samples["filename"] = samples["#file.name"].map(lambda name: str(folder / name))
table = io.read_clonoset(samples.iloc[0]["filename"])
```

Use `count` and `freq` with the unit documented by the producer. A VDJtools abundance can represent reads, templates, or UMIs depending on the export. If metadata is unavailable, create a table with one `sample_id` and `filename` per clonoset and add the known chain and count unit as metadata.

## AIRR Rearrangement datasets

### Scan the dataset

```python
from repseq import clonosets as cl

inventory = cl.scan_airr_dataset("airr_download")
inventory[[
    "sample_id", "repertoire_id", "chain", "filename", "rearrangement_type",
    "sample_processing_id", "data_processing_id", "row_count", "warnings",
]]
```

The scanner walks the directory recursively and checks tabular candidates for `sequence_id`, `v_call`, and `j_call`. It reads selected columns in chunks across the whole file to find the observed identifier and locus combinations. One file can appear in several inventory rows. Each row stores the selection criteria used later to extract its subset.

Candidate tables are scanned in parallel, with a progress bar by file. Set `cpu=1` for a sequential scan or pass a worker count. Use `verbose=False` to hide progress and study descriptions.

The scanner also reads JSON or YAML documents with a top-level `Repertoire` array and prints study descriptions when present. It links by `repertoire_id` when supplied and uses sample and data processing identifiers to identify the corresponding metadata records. Metadata file references and names can help resolve missing identifiers. The inventory carries the original nested metadata and flattened fields such as `study_title`, `subject_sex`, and `sample_tissue_label` when available.

The TSV `locus` takes precedence for the chain. With a blank locus, the scanner looks at gene calls and then a unique PCR target locus. Unresolved chains are recorded as `unknown`. The scanner uses a declared `rearrangement_type`, filename labels, or populated UMI counts to distinguish `reads`, `umis`, and `clonotypes`. It defaults to `reads` when the available fields provide no stronger clue. Review `chain_source`, `rearrangement_type_source`, `count_fields`, and `warnings` before preparing the dataset. The presence of `consensus_count` alone establishes read support for an assembly or consensus, with no UMI count implied.

AIRR count fields describe different units. `duplicate_count` counts duplicate observations, often identical reads. `consensus_count` counts reads supporting a consensus or assembly. `umi_count` counts distinct molecular identifiers represented by the rearrangement. For example, a row can have `consensus_count=25` and `umi_count=3`.

### Prepare per-sample clonosets

```python
prepared = cl.prepare_airr_dataset(inventory, "airr_clonosets", gzip=True)
rescanned = cl.scan_airr_dataset("airr_clonosets")

vdjtools = cl.prepare_airr_dataset(inventory, "airr_as_vdjtools", vdjtools=True)
```

Preparation reads each source in chunks and stages the selected rows for each sample, repertoire, locus, and processing result. It groups read and UMI rows by nucleotide junction and exact V/D/J calls. It falls back to `cdr3` when `junction` is empty, then to the full `sequence` when both are missing. Rows with no nucleotide sequence stay separate. It sums `duplicate_count`, `consensus_count`, and `umi_count` independently and copies the remaining annotations from a representative row. A read row with neither read count field contributes one to `duplicate_count`, and a UMI row missing `umi_count` contributes one UMI. Rows already marked as clonotypes keep their existing granularity.

Choose one input when multiple tables describe the same observations, since summing overlapping counts inflates abundance. Choose either a pre-collapsed clonotype table or the corresponding reads and UMIs for a given output group. Keep processing results distinct by selecting the intended `data_processing_id` or `sample_processing_id` when multiple results would otherwise share an output filename.

- **AIRR output** uses `<sample_id>.<chain>.<repertoire_id>.airr.tsv` and writes `metadata.json` with the repertoire and file metadata. The scanner can read the folder again.
- **VDJtools output** uses `vdjtools.<sample_id>.<chain>.tsv` and writes `metadata.txt`. The clonoset has `count`, `freq`, `cdr3aa`, `cdr3nt`, `v`, `d`, and `j`. It uses UMI counts when every output row has one and `by_umi=True` (the default). Otherwise it uses `duplicate_count`, falling back to `consensus_count` and then one observation. It calculates frequencies from the chosen counts within each file.

Use an empty or absent destination for a new export. Preparation reports progress while splitting source files and writing clonosets. A rerun with the same inventory and options returns the same DataFrame from the completed export when the source and output files are unchanged. Repseq checks file attributes against a record in the destination, so this check does not reread the rearrangement tables. Use a fresh destination if the input, settings, or completed files have changed. Set `verbose=False` to hide preparation progress.

For an older export without a preparation record, Repseq compares the saved metadata with the current inventory and checks that all expected output files exist and are at least as recent as the source files. It saves a preparation record for subsequent reruns. Legacy VDJtools exports with available UMI counts require a fresh destination because their metadata does not identify the count unit used.

`gzip=True` adds `.gz` to the sequence tables. The returned DataFrame contains one record per output file with its absolute path, metadata, and output row count.

## Adaptive immunoSEQ v2 and v3 exports

```python
from repseq import clonosets as cl
from repseq import io

samples = cl.find_all_immunoseq_clonosets("adaptive_exports")
table = io.read_clonoset(samples.iloc[0]["filename"])
```

The finder scans one folder for `.tsv`, `.txt`, and their gzip variants. It examines up to 50 lines per file, including the header, and uses the first row containing a sample name and recognized locus. It normalizes locus aliases such as `TCR beta` to `TRB`. For an export without sample or locus fields near the top, supply the sample and filename mapping yourself. The single-file reader identifies the format independently of those metadata fields.

| Version | Sequence fields | Count source | Retained annotations |
| --- | --- | --- | --- |
| v2 | `nucleotide`, `aminoAcid` | First available of `count (templates/reads)`, `templates`, `count`, and `reads` | Resolved V/D/J calls and junction boundary indices when present |
| v3 | `cdr3_rearrangement`, `cdr3_amino_acid` | `templates` | Resolved V/D/J calls, `frame_type`, sample name, species, and locus when present |

The converter projects the recognized fields into VDJtools-like columns, calculates `freq` as `count` divided by the sum of counts in the table, and fills missing amino-acid CDR3s with empty strings. It takes the first Adaptive gene call, maps recognized Adaptive gene names to IMGT-style names, and preserves allele suffixes during import. Retain the original export for fields outside the imported subset.

## Batch conversion of one-file-per-clonoset inventories

Use these exporters when each input file already represents the clonoset you want to export. For a multi-sample or multi-locus AIRR file, use the AIRR preparation workflow so each output receives the correct subset.

```python
from repseq import clonosets as cl
from repseq import io
from repseq.clone_filter import Filter

samples = cl.find_all_mixcr_clonosets("exports")
vdjtools_metadata = io.save_to_vdjtools(
    samples, "converted_vdjtools", cl_filter=Filter(by_umi=True)
)
airr_metadata = io.save_to_airr(samples, "converted_airr")
```

**`io.save_to_vdjtools()`** reads each file and applies a `Filter`. The default filter converts to common clonoset columns, chooses read counts when available, and extracts the leading V/D/J call. It can retain extra supported fields such as constant calls or junction boundaries. Set `Filter(by_umi=True)` to request detected UMI or molecule counts and `retain_alleles=True` on the filter to keep allele suffixes. Output names are `vdjtools.<sample_id>.<chain>.txt` when a chain column is supplied and `vdjtools.<sample_id>.txt` otherwise. `metadata.txt` stores output basenames under `#file.name`, sample identifiers under `sample.id`, input paths under `original_filename`, and additional inventory columns.

**`io.save_to_airr()`** applies a source-preserving filter by default, then maps populated source fields such as CDR3s, gene calls, counts, and available framework regions to AIRR columns. It strips scores from MiXCR hit strings and can derive junction lengths, productivity from amino-acid junctions, and locus from gene calls. Output names append `.airr.tsv` to each source basename. The function writes an inventory as `metadata.csv` and replaces its `filename` values with the output basenames. Use `prepare_airr_dataset()` for the AIRR repertoire JSON workflow described above.

Both exporters check the target files and metadata destination before writing. Existing targets cause the call to return `None` unless `force_overwrite=True`. With that option, they update the output metadata and preserve metadata rows for other files that still exist in the destination.
