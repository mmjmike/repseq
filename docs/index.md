# Repseq

Repseq is a Python toolkit for analyzing bulk T-cell receptor (TCR) and B-cell receptor (BCR) sequencing data. It works with clonotype tables (clonosets) and sample metadata. For projects starting from FASTQ files, repseq can run MiXCR to generate clonosets.

![repseq inputs and modules, from FASTQ files and clonotype tables to filtering, statistics, repertoire comparison, clustering, enrichment, BCR lineage analysis, and plotting](images_docs/repseq_description.png)

## Installation

### PyPI

With Python 3.9 or newer, install repseq in your Python environment.

```bash
python -m pip install repseq
```

For optional features such as Leiden community detection, sequence logos, and OLGA-based generation probability calculations, install the relevant extras.

```bash
python -m pip install "repseq[clustering,pgen]"
```

### Conda

On Linux x86-64, create the environment from `repseq.yml` in the repository root. The file pins the dependencies and installs repseq 0.1.3 through pip.

```bash
git clone https://github.com/mmjmike/repseq.git
cd repseq
conda env create --name repseq --file repseq.yml
conda activate repseq
```

Verify either installation with `python -m pip show repseq`.

See the [installation guide](installation.md) for all extras, updating, and installing from a checkout.

## Main modules

| Modules | What they do |
| --- | --- |
| `io`, `clonosets`, `clonoset` | Read MiXCR 3/4, VDJtools, AIRR, IgBLAST, TRUST4, and Adaptive immunoSEQ tables. Find and pool clonosets, and export AIRR or VDJtools tables. |
| `clone_filter` | Select productive or nonproductive clones, keep the top clonotypes, downsample reads or unique molecular identifiers (UMIs), and pool clonotypes by shared CDR3 and gene segments. |
| `stats` | Summarize counts, CDR3 length and amino acid properties, alpha diversity, rarefaction, convergence, and gene segment or isotype usage. |
| `intersections`, `beta`, `count_table` | Compare repertoires using exact or mismatch-tolerant matches, calculate beta diversity, run TCRnet, and build feature-by-sample count tables for clonotypes or clusters. |
| `clustering` | Build clonotype similarity networks from CDR3 matches or TCRdist, detect communities, run ALICE, and export networks to Cytoscape. |
| `diff_enrichment`, `diffexp` | Test for differences in clonotype or cluster recurrence and abundance across sample groups, and pair enriched features across receptor chains. |
| `mixcr`, `bcr` | Run MiXCR 4 locally or through Slurm, summarize processing reports, and analyze BCR lineage trees and somatic hypermutation. |
| `plot` | Visualize repertoire statistics, overlap, beta diversity, and differential enrichment with plots such as heatmaps, multidimensional scaling (MDS) projections, and volcano plots. |

## Example outputs

![Illustrations of CDR3 properties and lengths, alpha and beta diversity, repertoire overlap, segment usage, differential enrichment, clonotype networks, BCR lineage trees, clonotype tracking, and somatic hypermutation](images_docs/repseq_basic_plots.png)

## Usage guides

### [Read and convert repertoire datasets](usage_datasets.md)

- Discover MiXCR, VDJtools, AIRR, and Adaptive immunoSEQ datasets and read individual clonosets.
- Track sample metadata and count units when converting to AIRR or VDJtools.

### [Process FASTQ files with MiXCR](usage_mixcr.md)

- Prepare sample metadata and a MiXCR command template for your sequencing protocol.
- Run batches locally or through Slurm, monitor jobs, and collect quality-control reports and clonoset summaries.
- Call donor alleles and build and export BCR somatic hypermutation (SHM) trees.

### [Filter clonosets and calculate repertoire statistics](usage_stats.md)

- Discover and read clonosets, select productive clones, and downsample UMIs or reads before comparing samples.
- Calculate alpha diversity, rarefaction curves, clonotype coverage, and CDR3 properties.
- Plot CDR3 length, gene segment and V–J usage, and BCR isotype counts or fractions.

### [Find clonotypes shared across repertoires](usage_intersections.md)

- Define exact or mismatch-tolerant matches using CDR3 sequence and optional V or J gene calls.
- Calculate directional similarity, pairwise intersections, and repertoire overlap distances.
- Build clonotype or cluster count tables and use TCRnet to compare similarity neighborhoods against a reference.

### [Compare samples with beta diversity](usage_beta.md)

- Calculate pairwise similarity and dissimilarity metrics from clonoset counts.
- Choose a matching definition and normalization, and interpret the metrics using their formulas.
- Visualize sample relationships with heatmaps and multidimensional scaling (MDS) projections.

### [Build and inspect clonotype clusters](usage_clustering.md)

- Build sequence similarity networks, filter clusters, and annotate them with sample metadata or custom properties.
- Find communities, run ALICE, and match existing clusters against new clonosets.
- Draw networks and sequence logos or export graphs to Cytoscape.

### [Test for differential enrichment](usage_rsde.md)

- Start from sample metadata and a count table, using either the stateful `Analyzer` or the procedural API.
- Filter features, test recurrence or abundance across groups, and correct for multiple testing.
- Pair enriched features across receptor chains and visualize results with volcano plots and heatmaps.

### [Compare clonotype or cluster abundance across groups](usage_diffexp.md)

- Build a count table for clonotype groups or clusters and align it with sample metadata.
- Run Mann–Whitney U comparisons, interpret fold changes and adjusted p-values, and join results with cluster properties.

### [Analyze BCR lineage trees](https://github.com/mmjmike/repseq/blob/main/notebooks/repseq_BCR_trees_demo.ipynb)

- Load MiXCR SHM tree exports and visualize individual BCR lineages.
- Explore mutation patterns, isotype composition, and changes in lineage abundance over time.
