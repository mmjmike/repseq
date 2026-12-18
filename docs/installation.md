# Installation

Install the PyPI package in a Python environment, or use the repository's pinned Conda environment on Linux x86-64.

## PyPI

With Python 3.9 or newer, run the following in your Python environment.

```bash
python -m pip install repseq
```

Install optional extras as needed. You can combine them in one command, for example `python -m pip install "repseq[clustering,pgen]"`.

| Extra | Adds |
| --- | --- |
| `clustering` | igraph, Leiden community detection, and sequence logos |
| `pgen` | OLGA for generation probability calculations and ALICE workflows |
| `tcrdist` | The optional `tcrdist3` package |
| `r` | The `rpy2` bridge, which requires a compatible R installation |
| `docs` | MkDocs and the plugins needed to build the documentation |
| `dev` | Testing and packaging tools |

Update a PyPI installation with `python -m pip install --upgrade repseq`.

## Conda with `repseq.yml`

Install Conda or Miniconda, then run these commands from a terminal with Conda initialized. The repository-root `repseq.yml` pins Linux x86-64 builds, including Python and R, and installs repseq 0.1.3 through its pip section.

```bash
git clone https://github.com/mmjmike/repseq.git
cd repseq
conda env create --name repseq --file repseq.yml
conda activate repseq
```

If you already have a checkout, start in its root and run the two Conda commands. When the environment file changes, update the existing environment from the repository root.

```bash
conda env update --name repseq --file repseq.yml
```

To use the environment in Jupyter, register its kernel after activating it, then select **Python (repseq)** in the notebook.

```bash
python -m ipykernel install --user --name repseq --display-name "Python (repseq)"
```

## Check the installation

Run this in the environment where you installed repseq. It displays the installed version and location.

```bash
python -m pip show repseq
```

## Install from a checkout for development

Clone the repository and install it in editable mode in your Python environment.

```bash
git clone https://github.com/mmjmike/repseq.git
cd repseq
python -m pip install -e ".[dev,clustering]"
```

Use `git pull` from the checkout to update the source. Rerun the editable install when dependencies change.

## MiXCR workflows

Install MiXCR 4 separately to process FASTQ files or build BCR lineage trees. Set `mixcr_path` to the MiXCR executable in your calls. [MiXCR usage guide](usage_mixcr.md)
