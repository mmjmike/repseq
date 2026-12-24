import json
from pathlib import Path

import pandas as pd
import pytest

from repseq import clonosets as cl
from repseq import _airr_dataset


def _row(sequence_id, repertoire_id, locus, **fields):
    return {
        "sequence_id": sequence_id, "repertoire_id": repertoire_id, "locus": locus,
        "junction": "TGTGCA", "junction_aa": "CA", "v_call": "TRAV1", "j_call": "TRAJ1",
        **fields,
    }


def test_prepare_airr_round_trip_splits_samples_loci_and_sums_counts(tmp_path, capsys, monkeypatch):
    input_folder = tmp_path / "input"
    nested = input_folder / "tables"
    nested.mkdir(parents=True)
    monkeypatch.setattr(_airr_dataset, "_CHUNK_SIZE", 2)
    reads = [
        _row("001", "R1", "TRA", sample_processing_id="SP1", duplicate_count=4),
        _row("002", "R1", None, sample_processing_id="SP1", duplicate_count=3),
        _row("003", "R1", "TRA", sample_processing_id="SP2", duplicate_count=9),
        _row("004", "R2", "TRB", j_call="TRBJ1", duplicate_count=8),
    ]
    pd.DataFrame(reads).to_csv(nested / "export.reads.tsv.gz", sep="\t", index=False)
    umis = [
        _row("005", "R1", "TRA", sample_processing_id="SP1", umi_count=2, consensus_count=6),
        _row("006", "R1", "TRA", sample_processing_id="SP1", umi_count=3, consensus_count=9),
    ]
    pd.DataFrame(umis).to_csv(nested / "export.umis.tsv", sep="\t", index=False)
    study = {"study_title": "Example study", "study_description": "Example experiment"}
    metadata = {
        "Info": {"schema": "AIRR"},
        "Repertoire": [
            {
                "repertoire_id": "R1", "study": study, "subject": {"sex": "female"},
                "sample": [
                    {"sample_id": "S01", "sample_processing_id": "SP1", "tissue": {"label": "blood"}},
                    {"sample_id": "S02", "sample_processing_id": "SP2"},
                ],
                "data_processing": [{"data_processing_id": "DP1", "software_versions": "1.2"}],
            },
            {"repertoire_id": "R2", "study": study, "sample": [{"sample_id": "S03"}]},
        ],
    }
    (input_folder / "metadata.json").write_text(json.dumps(metadata), encoding="utf-8")
    (input_folder / "clones.tsv").write_text("clone_id\tjunction\n1\tTGTGCA\n", encoding="utf-8")

    inventory = cl.scan_airr_dataset(input_folder, cpu=1)
    assert capsys.readouterr().out.count("Example experiment") == 1
    assert len(inventory) == 4
    reads_s01 = inventory.query("sample_id == 'S01' and rearrangement_type == 'reads'").iloc[0]
    assert reads_s01["row_count"] == 2
    assert reads_s01["chain_source"] == "mixed"
    assert reads_s01["sample_tissue_label"] == "blood"
    assert reads_s01["subject_sex"] == "female"
    assert reads_s01["data_processing_software_versions"] == "1.2"
    inventory["cohort"] = "example"

    output_folder = tmp_path / "airr"
    prepared = cl.prepare_airr_dataset(inventory, output_folder, gzip=True)
    assert set(Path(path).name for path in prepared["filename"]) == {
        "S01.TRA.R1.airr.tsv.gz", "S02.TRA.R1.airr.tsv.gz", "S03.TRB.R2.airr.tsv.gz",
    }
    result = pd.read_csv(output_folder / "S01.TRA.R1.airr.tsv.gz", sep="\t", dtype={"sequence_id": str})
    assert result.loc[0, ["duplicate_count", "consensus_count", "umi_count"]].tolist() == [7, 15, 5]
    assert result.loc[0, "sequence_id"] == "001"

    rescanned = cl.scan_airr_dataset(output_folder).set_index("sample_id")
    assert set(rescanned["rearrangement_type"]) == {"clonotypes"}
    assert rescanned.loc["S01", "sample_processing_id"] == "SP1"
    assert rescanned.loc["S01", "sample_tissue_label"] == "blood"
    assert rescanned.loc["S01", "cohort"] == "example"
    assert rescanned.loc["S03", "chain"] == "TRB"

    vdjtools_folder = tmp_path / "vdjtools"
    cl.prepare_airr_dataset(inventory, vdjtools_folder, vdjtools=True)
    result = pd.read_csv(vdjtools_folder / "vdjtools.S01.TRA.tsv", sep="\t")
    assert result.columns.tolist() == ["count", "freq", "cdr3aa", "cdr3nt", "v", "d", "j"]
    assert result.loc[0, ["count", "freq"]].tolist() == [5, 1]
    metadata = pd.read_csv(vdjtools_folder / "metadata.txt", sep="\t")
    assert metadata.columns[:2].tolist() == ["#file.name", "sample.id"]
    assert metadata["sample.id"].tolist() == ["S01", "S02", "S03"]
    assert metadata["cohort"].tolist() == ["example"] * 3


def test_prepare_airr_rejects_processing_collisions_and_nonempty_output(tmp_path):
    source = tmp_path / "files"
    source.mkdir()
    pd.DataFrame([
        _row("1", "R", "TRA", data_processing_id="P1"),
        _row("2", "R", "TRA", data_processing_id="P2"),
    ]).to_csv(source / "sequencing.tsv", sep="\t", index=False)

    inventory = cl.scan_airr_dataset(source)
    output = tmp_path / "output"
    with pytest.raises(ValueError, match="filenames would collide"):
        cl.prepare_airr_dataset(inventory, output)
    assert not list(output.iterdir())

    existing = output / ".keep"
    existing.write_text("existing", encoding="utf-8")
    with pytest.raises(FileExistsError, match="must be empty"):
        cl.prepare_airr_dataset(inventory.iloc[:1], output)
    assert list(output.iterdir()) == [existing]


def test_scan_airr_links_processing_file_and_preserves_consensus_counts(tmp_path):
    source = tmp_path / "input"
    source.mkdir()
    (source / "metadata.yaml").write_text(
        "Repertoire:\n"
        "- repertoire_id: R1\n"
        "  sample:\n"
        "  - sample_id: S1\n"
        "    pcr_target:\n"
        "    - pcr_target_locus: IGH\n"
        "  data_processing:\n"
        "  - data_processing_id: P1\n"
        "  - data_processing_id: P2\n"
        "    data_processing_files: [assemblies.tsv]\n"
        "- repertoire_id: R2\n",
        encoding="utf-8",
    )
    rows = [_row("01", None, None, v_call=None, j_call=None, consensus_count=12)]
    pd.DataFrame(rows).to_csv(source / "assemblies.tsv", sep="\t", index=False)

    inventory = cl.scan_airr_dataset(source)
    assert inventory.loc[0, ["sample_id", "repertoire_id", "chain", "data_processing_id"]].tolist() == [
        "S1", "R1", "IGH", "P2",
    ]
    assert inventory.loc[0, "chain_source"] == "pcr_target_locus"
    assert inventory.loc[0, "count_fields"] == ("consensus_count",)

    outputs = cl.prepare_airr_dataset(inventory, tmp_path / "output")
    result = pd.read_csv(outputs.loc[0, "filename"], sep="\t")
    assert result.loc[0, "consensus_count"] == 12
    assert pd.isna(result.loc[0, "umi_count"])
    assert pd.isna(result.loc[0, "duplicate_count"])


def test_scan_airr_parallel_matches_sequential_inventory(tmp_path, capsys):
    for repertoire, locus in [("R2", "TRB"), ("R1", "TRA")]:
        pd.DataFrame([_row("1", repertoire, locus)]).to_csv(
            tmp_path / f"{repertoire}.tsv", sep="\t", index=False,
        )
    (tmp_path / "unrelated.tsv").write_text("column\tvalue\na\tb\n", encoding="utf-8")
    (tmp_path / "notes.md").touch()

    parallel = cl.scan_airr_dataset(tmp_path, cpu=2)
    sequential = cl.scan_airr_dataset(tmp_path, cpu=1, verbose=False)

    pd.testing.assert_frame_equal(parallel, sequential)
    assert parallel["repertoire_id"].tolist() == ["R1", "R2"]
    assert "3/3 files processed" in capsys.readouterr().out


@pytest.mark.parametrize("vdjtools", [False, True])
def test_prepare_airr_reuses_completed_outputs(tmp_path, capsys, monkeypatch, vdjtools):
    source = tmp_path / "inputs"
    source.mkdir()
    table = source / "reads.tsv"
    pd.DataFrame([
        _row("1", "R1", "TRA", duplicate_count=2),
        _row("2", "R1", "TRA", duplicate_count=3),
    ]).to_csv(table, sep="\t", index=False)
    inventory = cl.scan_airr_dataset(source, verbose=False)
    inventory["cohort"] = "example"
    output = tmp_path / "prepared"
    first = cl.prepare_airr_dataset(inventory, output, vdjtools=vdjtools, gzip=True)
    messages = capsys.readouterr().out
    assert "Split AIRR sources" in messages and "Write clonosets" in messages
    states = {path.name: path.stat() for path in output.iterdir()}

    def fail_if_recomputed(*args, **kwargs):
        pytest.fail("Preparation reopened its source tables")

    monkeypatch.setattr(_airr_dataset, "_split_sources", fail_if_recomputed)
    cached = cl.prepare_airr_dataset(inventory.copy(), output, vdjtools=vdjtools, gzip=True)
    pd.testing.assert_frame_equal(first, cached)
    assert "was already run" in capsys.readouterr().out
    assert {path.name: path.stat().st_mtime_ns for path in output.iterdir()} == {
        name: state.st_mtime_ns for name, state in states.items()
    }

    record_path = output / _airr_dataset._PREPARATION_RECORD
    record_path.unlink()
    legacy = cl.prepare_airr_dataset(inventory.copy(), output, vdjtools=vdjtools, gzip=True)
    pd.testing.assert_frame_equal(first, legacy)
    assert "was already run" in capsys.readouterr().out
    assert record_path.is_file()
    assert {path.name: path.stat().st_mtime_ns for path in output.iterdir() if path != record_path} == {
        name: state.st_mtime_ns for name, state in states.items() if name != record_path.name
    }

    with pytest.raises(FileExistsError, match="previous preparation does not match"):
        cl.prepare_airr_dataset(inventory, output, vdjtools=vdjtools, gzip=False)
    with pytest.raises(FileExistsError, match="previous preparation does not match"):
        cl.prepare_airr_dataset(inventory.assign(cohort="other"), output, vdjtools=vdjtools, gzip=True)

    original = table.read_text(encoding="utf-8")
    table.write_text(original.replace("\t2\n", "\t7\n"), encoding="utf-8")
    with pytest.raises(FileExistsError, match="previous preparation does not match"):
        cl.prepare_airr_dataset(inventory, output, vdjtools=vdjtools, gzip=True)
    record_path.unlink()
    with pytest.raises(FileExistsError, match="previous preparation does not match"):
        cl.prepare_airr_dataset(inventory, output, vdjtools=vdjtools, gzip=True)
    assert not record_path.exists()


def test_prepare_airr_rejects_missing_cached_output(tmp_path):
    source = tmp_path / "inputs"
    source.mkdir()
    pd.DataFrame([_row("1", "R1", "TRA")]).to_csv(source / "reads.tsv", sep="\t", index=False)
    inventory = cl.scan_airr_dataset(source, verbose=False)
    output = tmp_path / "prepared"
    first = cl.prepare_airr_dataset(inventory, output, verbose=False)
    Path(first.loc[0, "filename"]).unlink()

    with pytest.raises(FileExistsError, match="previous preparation does not match"):
        cl.prepare_airr_dataset(inventory, output, verbose=False)
