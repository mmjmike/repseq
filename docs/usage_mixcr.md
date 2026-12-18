# Usage: working with MiXCR

MiXCR is the leading software for generating clonoset tables from raw FastQ files. [MiXCR module](functions.md#mixcr) allows to run MiXCR 4 batch analyses locally on Linux or through the SLURM queue manager.

!!! note "Setting up the environment"
    Use the Python environment where you installed repseq and have the path to MiXCR 4 ready. See the [installation guide](installation.md).

## Working with metadata and creating a dataframe with samples 

Create `sample_df` from dataset metadata in `.yaml` format (if it's in a tabular format, use external libraries such as Pandas). Remove unnesessary columns if needed. Note If METADATA_FILENAME is absent, it is set to `metadata.yaml` by default. Note that this is relevant only for metadata created with NGSiK in CDR3.net group. 
<br>If your dataset does not have metadata, create the dataframe manually. <b>The neccessary columns are: `R1`, `R2`, `sample_id`</b>, where `R1` and `R2` contain paths (using full paths is strongly advised) to respective raw files, and sample_id are arbitrary unique identificators.

``` py
from repseq import mixcr as mx
from repseq import io as repseqio

sample_df = repseqio.read_ngsik_metadata(RAW_DATA_DIR, filename=METADATA_FILENAME)
metadata = sample_df.prop(columns=['R1', 'R2'])
output_dir = ...
path_to_mixcr_binary = ...
```

`sample_df` example:

|    | sample_id     | R1                                                         | R2                                                         |
|---:|:--------------|:-----------------------------------------------------------|:-----------------------------------------------------------|
|  0 | sample_1_nCD4 | /home/user/samples/sample1_nCD4_1_TRB_L001_R1_001.fastq.gz | /home/user/samples/sample1_nCD4_1_TRB_L001_R2_001.fastq.gz |
|  1 | sample_2_nCD4 | /home/user/samples/sample2_nCD4_1_TRB_L001_R1_001.fastq.gz | /home/user/samples/sample2_nCD4_1_TRB_L001_R2_001.fastq.gz |
|  2 | sample_3_nCD4 | /home/user/samples/sample3_nCD4_1_TRB_L001_R1_001.fastq.gz | /home/user/samples/sample3_nCD4_1_TRB_L001_R2_001.fastq.gz |

<br>

## Command template for `mixcr analyze`

Create a command template for mixcr analyze. The default template is `mixcr analyze milab-human-rna-tcr-umi-multiplex -f r1 r2 output_prefix` for Milab Hum TCR RNA multiplex kit. The default values are 32 GB for `memory` (required OOM in GB),  1.5 hours for `time_estimate` and 40 for `cpus` (in case of Aldan3 server, it is the size of a smallest node). Note that `mixcr analyze` and `r1 r2 output_prefix` are "magical" parts of the template that should be kept as-is in the template, so change only the part in-between these parts.
<br>For more detailed information on MiXCR presets, visit the [MiXCR website](https://mixcr.com/mixcr/reference/overview-built-in-presets/).


```py
mixcr_race_command_template = "mixcr analyze milab-mouse-rna-tcr-umi-race -f r1 r2 output_prefix"
```
<br>

If each sample needs its own tag pattern, store the exact MiXCR tag-pattern text in a column of `sample_df` and pass that column name with `custom_tag_pattern_column`. The value is passed to MiXCR as one shell-safe argument, so special characters such as `^`, `{}`, `()`, `*`, and backslashes are preserved.

```py
sample_df["tag_pattern"] = r"^N{0:2}tggtatcaacgcagagt(SMPL:N{5})(UMI:N{14})N{1}gctN{16}(R1:*)\^N{20}(R2:*)"
```

<br>

## Running `mixcr analyze` in batches locally

Run MiXCR locally on Linux from a notebook. Local execution is sequential: one sample is processed at a time.

```py
jobs = mx.mixcr4_analyze_batch(
    sample_df,
    output_dir,
    command_template=mixcr_race_command_template,
    mixcr_path=path_to_mixcr_binary,
    custom_tag_pattern_column="tag_pattern",
    backend="local",
)
```

<br>

The function returns a dataframe with commands, log filenames and local return codes. Logs and the saved job table are written to `logs/` inside the output folder. If the same batch is rerun for a subset of samples, `mixcr_analyze_batch.log` is recreated for only the rerun jobs, while `logs/mixcr_analyze_batch_jobs.csv` keeps previous rows and replaces only the rerun jobs.

To check the progress file:

```py
mx.check_batch_progress(output_dir)
```

## Running `mixcr analyze` in batches using SLURM

On servers using <b>SLURM</b>, set `backend="slurm"`. This creates one SLURM script for each sample and submits it to the queue. SLURM scripts are saved by the SLURM helper, and job logs are written to `logs/` inside the output folder.

```py
jobs = mx.mixcr4_analyze_batch(
    sample_df,
    output_dir,
    command_template=mixcr_race_command_template,
    mixcr_path=path_to_mixcr_binary,
    backend="slurm",
    cpus=40,
    memory=32,
)
```

To check submitted-job progress, pass the output folder. For SLURM runs, this polls SLURM once per second in loop mode and updates the job table.

```py
mx.check_batch_progress(output_dir, loop=True)
```

<br>

## Calling donor alleles and exporting clonotypes

Run one `findAlleles` job per donor. The metadata table must contain
`sample_id` and `donor_id`; matching `.clns` files are selected from
`input_dir`, and each allele-called clonoset is exported as `.clones.tsv`.

```py
jobs = mx.find_alleles(
    input_dir,
    alleles_output_dir,
    mixcr_path=path_to_mixcr_binary,
    sample_df=sample_df,
    backend="slurm",
    cpus=4,
    memory=32,
    time_estimate=0.5,
)
```

The function prints every donor's selected input files. Job logs and the
saved job table are written to `logs/` inside `alleles_output_dir`.

```py
mx.check_batch_progress(
    alleles_output_dir,
    default_filename="find_alleles_batch.log",
    loop=True,
)
```

<br>

## Building and exporting donor SHM trees

Use allele-called `.clns` files to build one SHM-tree dataset per donor. Each
job runs `findShmTrees`, exports a TSV table with nodes, and exports Newick
trees into a donor-specific directory.

```py
jobs = mx.find_shm_trees(
    alleles_output_dir,
    trees_output_dir,
    mixcr_path=path_to_mixcr_binary,
    sample_df=sample_df,
    backend="slurm",
    cpus=4,
    memory=32,
    time_estimate=0.5,
)
```

The function prints every donor's selected allele-called `.clns` files. Track
the jobs using the generated batch log:

```py
mx.check_batch_progress(
    trees_output_dir,
    default_filename="find_shm_trees_batch.log",
    loop=True,
)
```

<br>

## Making report images

Make reports (combines `mixcr exportQc align`, `chainUsage` and `tags`) and get report images (both .pdf and .svg for `align` and `chainUsage`, only .pdf for `tags`). To see report images examples, visit the [MiXCR website](https://mixcr.com/mixcr/reference/qc-overview/).

* align — exports various quality control metrics
* chainUsage — calculates chain usage across all clonotypes
* tags — for samples with barcodes, provides barcode coverage statistics for every sample

Report jobs use `mixcr_reports_slurm_batch.log` for status tracking and do not create an additional CSV job table. To see progress, use `check_batch_progress` as shown below.

```py
mx.mixcr4_reports(output_dir, mixcr_path=path_to_mixcr_binary, backend="local")
mx.check_batch_progress(output_dir, default_filename="mixcr_reports_slurm_batch.log", loop=True)
mx.show_report_images(output_dir)
mx.show_qc_plot(output_dir, chart_type="align")
mx.show_qc_plot(output_dir, chart_type="chains")
mx.show_qc_plot(output_dir, chart_type="coverage")
# For output from mixcr_7genes_run_batch (main alignments + seven IR subfolders):
mx.show_7genes_ir_qc(output_dir, count_type="percent")
mx.show_7genes_ir_qc(output_dir, count_type="abs", output_file="7genes_ir_qc.png")
```

![alignQc](images_docs/alignQc.svg)

![chainsQc](images_docs/chainsQc.svg)

<br>

## Creating a table containing clonosets stats

Get a tabular report using `get_processing_table` function. It searches for clonosets in the the folder, extracts their sample_id's and shows main
processing stats in a table format. By default does not show "off-target" clonosets - 
those having less than 1% (default, may be overriden) of reads for the sample_id.
For example, you have sequenced TRB sample, but there is found 0.5% (by read count) 
of TRA chains for the same sample_id, then the clonoset will not be shown in the table.
You can specify `show_offtarget=True` to display all found chains in the table or 
outherwise set a higher value for `offtarget_chain_threshold` (`0.01` by default).

```py
proc_table = mx.get_processing_table(output_dir)
```

A full processing table example:

|    | sample_id          | extracted_chain   |   reads_total |   reads_with_umi_pc |   reads_aligned_pc |   reads_overlapped_aln_pc |   total_umi |   umi_after_correction |   overseq_threshold |   reads_after_filter |   umi_after_filter |   reads_per_umi |   clones_total |   reads_in_clones_total |   clones |   reads_in_clones |   clones_func |   reads_in_func_clones |   umi_in_clones |   umi_in_func_clones |
|---:|:-------------------|:------------------|--------------:|--------------------:|-------------------:|--------------------------:|------------:|-----------------------:|--------------------:|---------------------:|-------------------:|----------------:|---------------:|------------------------:|---------:|------------------:|--------------:|-----------------------:|----------------:|---------------------:|
|  0 | sample1_nCD4_1_TRB | TRB               |       2120957 |               98.63 |              86.38 |                      4.97 |      597401 |                 564176 |                   2 |              1612478 |             344972 |            4.67 |         145019 |                 1566962 |   145012 |           1566949 |        135644 |                1509856 |          349587 |               337223 |
|  3 | sample2_nCD4_1_TRB | TRB               |       1484339 |               98.64 |              85.43 |                      3.49 |      242845 |                 223565 |                   3 |              1183345 |             155008 |            7.63 |          69771 |                 1167512 |    69770 |           1167509 |         66237 |                1133350 |          156334 |               151913 |
|  6 | sample3_nCD4_1_TRB | TRB               |        940861 |               96.49 |              86.42 |                      2.84 |      279362 |                 236455 |                   2 |               734134 |             157646 |            4.66 |          68466 |                  715176 |    68465 |            715174 |         64208 |                 690533 |          160301 |               154995 |

Some columns may be omitted for better readability:

```py
small_proc_table = proc_table[["sample_id", "extracted_chain","reads_total", "reads_with_umi_pc", "reads_aligned_pc", "reads_per_umi", "overseq_threshold","clones_func", "umi_in_func_clones"]]
```

Columns:

|Parameters               | Description   |
|:------------------------|:--------------|
| sample_id               |sample_id specified in the clonoset filename|
| extracted_chain         |clonoset сhain specified in the clonoset filename (e.g., TRA, IGH). One sample (particular `sample_id`) might include multiple chains depending on the protocol used and the values of the `show_offtarget` and the `offtarget_chain_threshold` parameters|
| reads_total             |a total number of raw reads for the whole sample|
| reads_with_umi_pc       |Percentage of reads with barcodes if tag-pattern was used|
| reads_aligned_pc        |Percentage of successfully aligned reads for the whole sample|
| reads_overlapped_aln_pc |Percentage of overlapping reads of all aligned reads|
| total_umi               |Total number of UMIs before any filtering|
| umi_after_correction    |Number of UMIs after PCR and sequencing error correction|
| overseq_threshold       |Reads per group threshold used for filtering and selected by MiXCR|
| reads_after_filter      |Number of reads after filtering|
| umi_after_filter        |Number of UMIs after filtering|
| reads_per_umi           |Average number of reads per UMI|
| clones_total            |Total number of clonotypes according to MiXCR assemble report|
| reads_in_clones_total   |Number of reads assigned to clonotypes for the whole sample|
| clones                  |Number of clonotypes in a clonoset for a given chain|
| reads_in_clones         |Number of reads in a clonoset for a given chain|
| clones_func             |Number of functional clonotypes (no frameshifts and stops)|
| reads_in_func_clones    |Number of reads in functional clonotypes|
| umi_in_clones           |Number of UMIs in a clonoset for a given chain|
| umi_in_func_clones      |Number of UMIs in functional clonotypes|

Plot the main processing metrics with `rsplot.processing`. By default it shows
`reads_aligned_pc`, `reads_per_umi`, `clones_func`, and
`umi_in_func_clones`:

```py
from repseq import plot as rsplot

rsplot.processing(proc_table)
rsplot.processing(
    proc_table,
    metadata=metadata,
    group="experimental_group",
    palette="Set2",
)
```

Grouping, splitting, ordered metadata categories, and palettes behave as in
the other `rsplot` statistics plots. The processing table's `extracted_chain`
column remains separate from a metadata `chain` column. Processing metadata is
matched by the unique `sample_id`, while `extracted_chain` distinguishes rows
and sample labels. Grouping and splitting columns may also be included directly
in `proc_table` when metadata has already been merged.


<br>

??? info "Visualization"
    Properties from proc_table can be visualized in Jupyter notebook using %%R cell magic. 
    ![proc_table](images_docs/proc_table.png)
    
    ```py
    %load_ext rpy2.ipython
    %%R -i proc_table -w 900 -h 500

    params_order <- c("reads_with_umi_pc", "reads_aligned_pc","reads_per_umi","umi_in_func_clones","clones_func")

    proc_table %>%
        select(sample_id, experimental_group, subset, reads_per_umi, reads_with_umi_pc, reads_aligned_pc, clones_func, umi_in_func_clones) %>%
        pivot_longer(-c(sample_id, experimental_group, subset), names_to="parameter", values_to="value") %>%
        mutate(experimental_group=factor(experimental_group, group_order)) %>%
        mutate(parameter=factor(parameter, params_order)) %>%
        ggplot(aes(x=experimental_group, y=value, color=experimental_group)) +
            geom_boxplot(outlier.shape=NA)+
            geom_jitter()+
            facet_wrap(vars(parameter), scales="free_y")+
            scale_color_manual(values=colors_6_groups) + 
            boxplot_theme+
            theme(legend.position="none")
    ```
