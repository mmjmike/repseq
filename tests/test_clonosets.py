import gzip
import warnings

import pandas as pd
import pytest

from repseq import clonosets
from repseq.clone_filter import Filter


@pytest.mark.parametrize("cpu", [1, 2])
def test_pool_clonotypes_reads_samples_in_order_with_filter_options(tmp_path, cpu):
    samples = []
    for sample_id, count in [("first", 2), ("second", 3)]:
        filename = tmp_path / f"{sample_id}.tsv"
        pd.DataFrame({
            "count": [count], "freq": [1.0], "cdr3nt": ["TGT"],
            "cdr3aa": ["C"], "v": ["TRBV1"], "j": ["TRBJ1"],
            "extra": [sample_id],
        }).to_csv(filename, sep="\t", index=False)
        samples.append((sample_id, str(filename)))

    result = clonosets.pool_clonotypes_from_clonosets_df(
        pd.DataFrame(samples, columns=["sample_id", "filename"]),
        cl_filter=Filter(convert=False), cpu=cpu,
    )

    assert result["sample_id"].tolist() == ["first", "second"]
    assert result["extra"].tolist() == ["first", "second"]
    assert result["count"].tolist() == [2, 3]


def test_pool_clonotypes_passes_cpu_to_parallel_runner(monkeypatch):
    calls = []

    def fake_parallel(function, tasks, program_name, **kwargs):
        calls.append((program_name, kwargs, len(tasks)))
        return [function(task) for task in tasks]

    monkeypatch.setattr(clonosets, "run_parallel_calculation", fake_parallel)
    monkeypatch.setattr(
        clonosets, "read_clonoset", lambda filename: pd.DataFrame({"count": [1]})
    )
    clonosets.pool_clonotypes_from_clonosets_df(
        pd.DataFrame({"sample_id": ["sample"], "filename": ["sample.tsv"]}),
        cl_filter=Filter(convert=False), cpu=3,
    )

    assert calls == [("Pooling clonotypes", {
        "object_name": "samples", "verbose": False, "cpu": 3,
    }, 1)]


def test_find_all_immunoseq_clonosets_reads_sample_and_chain_from_file(tmp_path, monkeypatch):
    v2_header = "nucleotide\taminoAcid\tcount\tsampleName\tLocus\n"
    v3_header = "\ufeffv_resolved\tcdr3_rearrangement\ttemplates\tsample_name\tlocus\n"
    files = {
        "a.tsv": (v2_header, "TGT\tC\t1\t001\tTCR Alpha\n", "001", "TRA"),
        "b.tsv.gz": (v3_header, "TRBV7-9\tTGT\t1\t002\tTCRB\n", "002", "TRB"),
        "c.txt": (v3_header, "IGHV3-23\tTGT\t1\t003\tIGHeavy\n", "003", "IGH"),
        "d.txt.gz": (v3_header, "IGLV1-40\tTGT\t1\t004\tIg Lambda\n", "004", "IGL"),
    }
    folder = tmp_path / "exports"
    folder.mkdir()
    expected = []
    for name, (header, row, sample_id, chain) in files.items():
        path = folder / name
        if path.suffix == ".gz":
            with gzip.open(path, mode="wt", encoding="utf-8") as stream:
                stream.write(header + row)
        else:
            path.write_text(header + row, encoding="utf-8")
        expected.append({"sample_id": sample_id, "chain": chain, "filename": str(path)})
    monkeypatch.chdir(tmp_path)

    result = clonosets.find_all_immunoseq_clonosets("exports")

    assert result.to_dict("records") == expected


def test_find_all_immunoseq_clonosets_skips_files_without_metadata_in_first_50_lines(tmp_path):
    header = "cdr3_rearrangement\tcdr3_amino_acid\tsample_name\tlocus\n"
    blank_metadata = "TGT\tC\t\t\n"
    valid_metadata = "TGT\tC\tsample\tTCR-Gamma\n"
    (tmp_path / "line_50.tsv").write_text(header + blank_metadata * 48 + valid_metadata)
    (tmp_path / "line_51.tsv").write_text(header + blank_metadata * 49 + valid_metadata)
    (tmp_path / "missing_sample.tsv").write_text(
        "cdr3_rearrangement\tcdr3_amino_acid\tlocus\nTGT\tC\tTRG\n"
    )
    (tmp_path / "missing_locus.tsv").write_text(
        "cdr3_rearrangement\tcdr3_amino_acid\tsample_name\nTGT\tC\tsample\n"
    )
    (tmp_path / "not_adaptive.tsv").write_text("sample_name\tlocus\tfreq\nother\tTRG\t0.5\n")
    (tmp_path / "wrong_extension.csv").write_text(header + valid_metadata)
    (tmp_path / "empty.txt").touch()
    (tmp_path / "broken.tsv.gz").write_text("invalid gzip")

    result = clonosets.find_all_immunoseq_clonosets(tmp_path)

    assert result.to_dict("records") == [
        {"sample_id": "sample", "chain": "TRG", "filename": str(tmp_path / "line_50.tsv")},
    ]


def test_find_all_mixcr_clonosets_finds_mixcr_exported_files(tmp_path):
    filename = tmp_path / "sample1.clones_TRB.tsv"
    filename.write_text("cloneId\tcloneCount\n0\t1\n")

    result = clonosets.find_all_mixcr_clonosets(str(tmp_path))

    assert result.loc[0, "sample_id"] == "sample1"
    assert result.loc[0, "chain"] == "TRB"
    assert result.loc[0, "filename"] == str(filename)


def test_find_all_mixcr_clonosets_finds_gzipped_exported_files(tmp_path):
    filenames = {
        tmp_path / "sample1.clonotypes.TRB.txt.gz",
        tmp_path / "sample2.clones_TRA.tsv.gz",
    }
    for filename in filenames:
        filename.write_bytes(b"")

    result = clonosets.find_all_mixcr_clonosets(str(tmp_path))

    assert set(result["sample_id"]) == {"sample1", "sample2"}
    assert set(result["chain"]) == {"TRB", "TRA"}
    assert set(result["filename"]) == {str(filename) for filename in filenames}


def test_find_all_mixcr_clonosets_extracts_mix_id(tmp_path):
    mixed_filename = tmp_path / "mix1.sample1.clones_TRA.tsv"
    plain_filename = tmp_path / "sample2.clones_TRB.tsv"
    mixed_filename.write_text("cloneId\tcloneCount\n0\t1\n")
    plain_filename.write_text("cloneId\tcloneCount\n0\t1\n")

    result = clonosets.find_all_mixcr_clonosets(str(tmp_path)).set_index("sample_id")

    assert result.loc["sample1", "mix_id"] == "mix1"
    assert result.loc["sample1", "chain"] == "TRA"
    assert result.loc["sample1", "filename"] == str(mixed_filename)
    assert result.loc["sample2", "mix_id"] is None


def test_find_all_mixcr_clonosets_keeps_sample_id_first_across_folders(tmp_path):
    plain_folder = tmp_path / "plain"
    mixed_folder = tmp_path / "mixed"
    plain_folder.mkdir()
    mixed_folder.mkdir()
    (plain_folder / "sample1.clones_TRB.tsv").write_text("")
    (mixed_folder / "mix1.sample2.clones_TRA.tsv").write_text("")

    result = clonosets.find_all_mixcr_clonosets(
        [str(plain_folder), str(mixed_folder)]
    )

    assert list(result.columns) == ["sample_id", "mix_id", "chain", "filename"]


def test_find_all_exported_clonosets_warns_and_delegates(tmp_path):
    filename = tmp_path / "sample1.clones_TRB.tsv"
    filename.write_text("cloneId\tcloneCount\n0\t1\n")

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = clonosets.find_all_exported_clonosets(str(tmp_path))

    assert result.loc[0, "sample_id"] == "sample1"
    assert any(item.category is DeprecationWarning for item in caught)
    assert any("find_all_mixcr_clonosets" in str(item.message) for item in caught)
