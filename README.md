# Repseq

Repseq is a Python toolkit for analyzing bulk T-cell receptor (TCR) and B-cell receptor (BCR) sequencing data. It works with clonotype tables (clonosets) and sample metadata. For projects starting from FASTQ files, repseq can run MiXCR to generate clonosets.

![repseq inputs and modules, from FASTQ files and clonotype tables to filtering, statistics, repertoire comparison, clustering, enrichment, BCR lineage analysis, and plotting](https://raw.githubusercontent.com/mmjmike/repseq/main/docs/images_docs/repseq_description.png)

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

See the [installation guide](https://mmjmike.github.io/repseq/installation/) for all extras, updating, and installing from a checkout.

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

![Illustrations of CDR3 properties and lengths, alpha and beta diversity, repertoire overlap, segment usage, differential enrichment, clonotype networks, BCR lineage trees, clonotype tracking, and somatic hypermutation](https://raw.githubusercontent.com/mmjmike/repseq/main/docs/images_docs/repseq_basic_plots.png)

[Browse the usage guides and API reference](https://mmjmike.github.io/repseq/).

## Contributing

See the [contribution guide](https://github.com/mmjmike/repseq/blob/main/CONTRIBUTING.md) on GitHub or in the [Repseq documentation](https://mmjmike.github.io/repseq/contributing/).
