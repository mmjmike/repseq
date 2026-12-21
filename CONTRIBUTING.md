# Contributing to Repseq

Contributions to repertoire analysis workflows, format support, tests, examples, and documentation are welcome.

## Report a bug or request a feature

Search the [GitHub issues](https://github.com/mmjmike/repseq/issues) for an existing report before opening a new one.

- Use the [bug report](https://github.com/mmjmike/repseq/issues/new?template=bug_report.yml) for unexpected behavior. Include a minimal script or command, the expected and actual results, and the Repseq and Python versions. For input-related bugs, name the clonoset format, receptor chain, and whether the counts represent reads or UMIs, where applicable. For MiXCR or Slurm issues, include the MiXCR version and whether the run used the local or Slurm backend.
- Use the [feature request](https://github.com/mmjmike/repseq/issues/new?template=feature_request.yml) to describe the analysis you want to perform, what is missing from the current workflow, and the expected inputs and outputs. For larger changes, open an issue first to discuss the API or method.

Use small synthetic clonosets and sample metadata in public reports and pull requests. Preserve the columns and values needed to reproduce the behavior, and remove private paths or identifiers from logs and tracebacks.

## Set up a development checkout

Fork [the repository](https://github.com/mmjmike/repseq) on GitHub and clone your fork. Repseq supports Python 3.9 and newer. CI runs on Python 3.11.

Run these commands from the root of your checkout.

```bash
git switch -c my-change
python -m venv .venv
source .venv/bin/activate
python -m pip install -e ".[dev,clustering]"
```

Install any additional extras needed for the affected workflow. MiXCR 4 is installed separately for workflows that run it. [Installation guide](https://mmjmike.github.io/repseq/installation/)

## Make and check your changes

- Keep changes focused and follow the conventions of the module you are editing.
- Add or update pytest coverage in `tests/` when behavior changes. Use small synthetic data and fixed seeds for tests that involve random sampling. Mock external tools or Slurm calls in unit tests.
- Update the relevant docstrings or usage guides when changing a public API or analysis result. Describe changes to defaults, accepted table columns, or count units where they affect existing analyses.

Run the test suite from the repository root.

```bash
python -m pytest
```

For packaging changes, also run the package checks used in CI.

```bash
python -m build
python -m twine check dist/*
```

## Edit and preview the documentation

Usage guides live in `docs/`, the site navigation lives in `mkdocs.yml`, and the API reference is generated from the package source. Edit `CONTRIBUTING.md` when updating this guide.

Install the documentation dependencies and start the local preview from the repository root.

```bash
python -m pip install -e ".[docs]"
mkdocs serve
```

Open `http://127.0.0.1:8000/` in your browser. Use `mkdocs build` to check that the site builds.

## Open a pull request

Push your branch to your fork and open a pull request against `main`. Link related issues, explain the effect on the affected workflow, and list the checks you ran. If a change affects an external workflow, include what you verified with the relevant tool or backend. Note any checks you could not run.
