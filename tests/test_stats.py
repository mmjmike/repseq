import numpy as np
import pandas as pd
import pytest
from pathlib import Path

from repseq import stats
from repseq.clone_filter import Filter


def test_aa_properties_path_is_relative_to_installed_package(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("HOME", str(tmp_path))

    assert stats.AA_PROPS_PATH == Path(stats.__file__).resolve().parent / "resourses" / "aa_property_table.txt"
    assert "amino_acid" in pd.read_csv(stats.AA_PROPS_PATH, sep="\t", comment="#").columns


def _write_clonoset(path, rows):
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)


def test_calc_clonoset_stats_handles_clonoset_without_umi_columns(tmp_path):
    filename = tmp_path / "sample.tsv"
    _write_clonoset(
        filename,
        [
            {
                "count": 2,
                "freq": 2 / 3,
                "cdr3nt": "TGTGCC",
                "cdr3aa": "CASSLG",
                "v": "TRBV1",
                "d": ".",
                "j": "TRBJ1",
            },
            {
                "count": 1,
                "freq": 1 / 3,
                "cdr3nt": "TGTGCT",
                "cdr3aa": "CAS*LG",
                "v": "TRBV2",
                "d": ".",
                "j": "TRBJ2",
            },
        ],
    )
    clonosets = pd.DataFrame(
        [{"sample_id": "sample1", "chain": "TRB", "filename": str(filename)}]
    )

    result = stats.calc_clonoset_stats(clonosets, verbose=False, cpu=1)

    assert result.loc[0, "clones"] == 2
    assert result.loc[0, "reads"] == 3
    assert result.loc[0, "clones_func"] == 1
    assert result.loc[0, "reads_func"] == 2
    assert pd.isna(result.loc[0, "umi"])
    assert pd.isna(result.loc[0, "reads_per_umi"])
    assert result.columns[-1] == "reads_per_umi"


def test_calc_clonoset_stats_calculates_reads_per_umi_per_sample(tmp_path):
    umi_filename = tmp_path / "sample_with_umi.tsv"
    no_umi_filename = tmp_path / "sample_without_umi.tsv"
    _write_clonoset(
        umi_filename,
        [
            {
                "count": 7,
                "uniqueUMICount": 2,
                "freq": 0.7,
                "cdr3nt": "TGTGCC",
                "cdr3aa": "CASSLG",
                "v": "TRBV1",
                "d": ".",
                "j": "TRBJ1",
            },
            {
                "count": 3,
                "uniqueUMICount": 1,
                "freq": 0.3,
                "cdr3nt": "TGTGCT",
                "cdr3aa": "CASRLG",
                "v": "TRBV2",
                "d": ".",
                "j": "TRBJ2",
            },
        ],
    )
    _write_clonoset(
        no_umi_filename,
        [
            {
                "count": 4,
                "freq": 1.0,
                "cdr3nt": "TGTGCA",
                "cdr3aa": "CASSLA",
                "v": "TRBV3",
                "d": ".",
                "j": "TRBJ1",
            }
        ],
    )
    clonosets = pd.DataFrame(
        [
            {"sample_id": "with_umi", "chain": "TRB", "filename": str(umi_filename)},
            {"sample_id": "without_umi", "chain": "TRB", "filename": str(no_umi_filename)},
        ]
    )

    result = stats.calc_clonoset_stats(clonosets, verbose=False, cpu=1)

    result = result.set_index("sample_id")
    assert result.loc["with_umi", "reads_per_umi"] == 3.33
    assert pd.isna(result.loc["without_umi", "reads_per_umi"])
    assert result.columns[-1] == "reads_per_umi"


@pytest.mark.filterwarnings("error::RuntimeWarning")
@pytest.mark.parametrize("umi_count", [0, None])
def test_calc_clonoset_stats_treats_zero_or_empty_airr_umis_as_missing(tmp_path, umi_count):
    filename = tmp_path / "sample.airr.tsv"
    _write_clonoset(filename, [
        {
            "sequence_id": "1", "junction_aa": "CASSLG", "v_call": "TRBV1", "j_call": "TRBJ1",
            "duplicate_count": 1, "umi_count": umi_count,
        },
        {
            "sequence_id": "2", "junction_aa": "CAS*LG", "v_call": "TRBV2", "j_call": "TRBJ2",
            "duplicate_count": 3, "umi_count": umi_count,
        },
    ])
    clonosets = pd.DataFrame([{"sample_id": "sample", "filename": str(filename)}])

    row = stats.calc_clonoset_stats(clonosets, verbose=False, cpu=1).iloc[0]

    assert row[["umi", "umi_func", "umi_nonfunc", "umi_nonfunc_freq", "reads_per_umi"]].isna().all()
    assert row["reads"] == 4
    assert row["clones_func_singletons"] == 1


def test_generic_calculation_passes_cpu_to_parallel_runner(monkeypatch, tmp_path):
    filename = tmp_path / "sample.tsv"
    _write_clonoset(
        filename,
        [
            {
                "count": 1,
                "freq": 1.0,
                "cdr3nt": "TGTGCC",
                "cdr3aa": "CASSLG",
                "v": "TRBV1",
                "d": ".",
                "j": "TRBJ1",
            }
        ],
    )
    clonosets = pd.DataFrame(
        [{"sample_id": "sample1", "chain": "TRB", "filename": str(filename)}]
    )
    seen_cpu = []

    def fake_run_parallel(function, tasks, program_name, object_name="tasks", verbose=True, cpu=None):
        seen_cpu.append(cpu)
        return [function(task) for task in tasks]

    monkeypatch.setattr(stats, "run_parallel_calculation", fake_run_parallel)

    result = stats.generic_calculation(
        clonosets,
        lambda clonoset: {"clones": len(clonoset)},
        verbose=False,
        cpu=1,
    )

    assert seen_cpu == [1]
    assert result.loc[0, "clones"] == 1


def test_generic_calculation_random_iterations_are_distinct_and_reproducible(tmp_path, monkeypatch):
    filename = tmp_path / "sample.tsv"
    _write_clonoset(
        filename,
        [
            {"count": 10, "freq": 0.25, "cdr3nt": "TGTGCC", "cdr3aa": amino_acid,
             "v": "TRBV1", "d": ".", "j": "TRBJ1"}
            for amino_acid in ("AAA", "BBB", "CCC", "DDD")
        ],
    )
    clonosets = pd.DataFrame([{"sample_id": "sample1", "filename": str(filename)}])
    clonoset_filter = Filter(downsample=8, seed=999)
    observed_seeds = []
    observed_counts = []
    original_apply = Filter.apply

    def record_seed(self, clonoset, colnames=None):
        observed_seeds.append(self.seed)
        return original_apply(self, clonoset, colnames=colnames)

    def calculate_first_count(clonoset):
        count = clonoset.loc[clonoset["cdr3aa"] == "AAA", "count"].sum()
        observed_counts.append(count)
        return {"first_count": count}

    monkeypatch.setattr(Filter, "apply", record_seed)
    results = [
        stats.generic_calculation(
            clonosets, calculate_first_count, clonoset_filter=clonoset_filter,
            iterations=5, seed=41, verbose=False, cpu=1,
        )
        for _ in range(2)
    ]

    assert len(observed_seeds) == 10
    assert all(isinstance(iteration_seed, int) for iteration_seed in observed_seeds)
    assert len(set(observed_seeds[:5])) == 5
    assert observed_seeds[:5] == observed_seeds[5:]
    assert len(set(observed_counts[:5])) > 1
    assert results[0].loc[0, "first_count"] == pytest.approx(np.mean(observed_counts[:5]))
    pd.testing.assert_frame_equal(results[0], results[1])
    assert clonoset_filter.seed == 999


def test_cdr3_length_distributions_long_zero_fill_with_chain(tmp_path):
    file1 = tmp_path / "sample1.tsv"
    file2 = tmp_path / "sample2.tsv"
    _write_clonoset(
        file1,
        [
            {"count": 2, "freq": 0.7, "cdr3nt": "TGTGCC", "cdr3aa": "CASS", "v": "TRBV1", "d": ".", "j": "TRBJ1"},
            {"count": 1, "freq": 0.3, "cdr3nt": "TGTGCT", "cdr3aa": "CASSLG", "v": "TRBV2", "d": ".", "j": "TRBJ2"},
        ],
    )
    _write_clonoset(
        file2,
        [
            {"count": 5, "freq": 1.0, "cdr3nt": "TGT", "cdr3aa": "CAS", "v": "TRBV1", "d": ".", "j": "TRBJ1"},
        ],
    )
    clonosets = pd.DataFrame(
        [
            {"sample_id": "sample1", "chain": "TRB", "filename": str(file1)},
            {"sample_id": "sample2", "chain": "TRB", "filename": str(file2)},
        ]
    )

    result = stats.cdr3_length_distributions(
        clonosets,
        cpu=1,
        verbose=False,
        table="long",
        zero_fill=True,
    )

    assert list(result.columns) == ["sample_id", "chain", "cdr3_length", "freq"]
    values = {
        (row.sample_id, row.cdr3_length): row.freq
        for row in result.itertuples(index=False)
    }
    assert values[("sample1", 3)] == 0
    assert values[("sample1", 4)] == 0.7
    assert values[("sample1", 6)] == 0.3
    assert values[("sample2", 3)] == 1.0
    assert values[("sample2", 4)] == 0
    assert values[("sample2", 6)] == 0


def test_cdr3_length_distributions_long_without_zero_fill(tmp_path):
    file1 = tmp_path / "sample1.tsv"
    file2 = tmp_path / "sample2.tsv"
    _write_clonoset(file1, [{"count": 2, "freq": 1.0, "cdr3nt": "TGTGCC", "cdr3aa": "CASS", "v": "TRBV1", "d": ".", "j": "TRBJ1"}])
    _write_clonoset(file2, [{"count": 5, "freq": 1.0, "cdr3nt": "TGT", "cdr3aa": "CAS", "v": "TRBV1", "d": ".", "j": "TRBJ1"}])
    clonosets = pd.DataFrame(
        [
            {"sample_id": "sample1", "filename": str(file1)},
            {"sample_id": "sample2", "filename": str(file2)},
        ]
    )

    result = stats.cdr3_length_distributions(
        clonosets,
        cpu=1,
        verbose=False,
        zero_fill=False,
    )

    assert "chain" not in result.columns
    assert set(zip(result["sample_id"], result["cdr3_length"])) == {
        ("sample1", 4),
        ("sample2", 3),
    }


def test_cdr3_length_distributions_wide_is_zero_filled_and_counted_by_count(tmp_path):
    file1 = tmp_path / "sample1.tsv"
    file2 = tmp_path / "sample2.tsv"
    _write_clonoset(file1, [{"count": 2, "freq": 1.0, "cdr3nt": "TGTGCC", "cdr3aa": "CASS", "v": "TRBV1", "d": ".", "j": "TRBJ1"}])
    _write_clonoset(file2, [{"count": 5, "freq": 1.0, "cdr3nt": "TGT", "cdr3aa": "CAS", "v": "TRBV1", "d": ".", "j": "TRBJ1"}])
    clonosets = pd.DataFrame(
        [
            {"sample_id": "sample1", "chain": "TRB", "filename": str(file1)},
            {"sample_id": "sample2", "chain": "TRB", "filename": str(file2)},
        ]
    )

    result = stats.cdr3_length_distributions(
        clonosets,
        cpu=1,
        verbose=False,
        count_by_freq=False,
        table="wide",
    )

    assert result.loc[result["sample_id"] == "sample1", 3].iloc[0] == 0
    assert result.loc[result["sample_id"] == "sample1", 4].iloc[0] == 2
    assert result.loc[result["sample_id"] == "sample2", 3].iloc[0] == 5
    assert result.loc[result["sample_id"] == "sample2", 4].iloc[0] == 0


def test_cdr3_length_distributions_nt_lengths(tmp_path):
    filename = tmp_path / "sample.tsv"
    _write_clonoset(
        filename,
        [
            {"count": 2, "freq": 1.0, "cdr3nt": "TGTGCC", "cdr3aa": "C", "v": "TRBV1", "d": ".", "j": "TRBJ1"},
        ],
    )
    clonosets = pd.DataFrame([{"sample_id": "sample1", "filename": str(filename)}])

    result = stats.cdr3_length_distributions(
        clonosets,
        cpu=1,
        verbose=False,
        seq_type="nt",
    )

    assert result.loc[0, "cdr3_length"] == 6
    assert result.loc[0, "freq"] == 1.0


def test_calc_segment_usage_vj_and_vjlen_use_pipe_strings_and_components(tmp_path):
    filename = tmp_path / "sample.tsv"
    _write_clonoset(
        filename,
        [
            {
                "count": 7,
                "freq": 0.7,
                "cdr3nt": "TGTGCC",
                "cdr3aa": "CASS",
                "v": "TRBV2",
                "d": ".",
                "j": "TRBJ1-1",
            },
            {
                "count": 3,
                "freq": 0.3,
                "cdr3nt": "TGTGCT",
                "cdr3aa": "CAS",
                "v": "TRBV10",
                "d": ".",
                "j": "TRBJ2-1",
            },
        ],
    )
    clonosets = pd.DataFrame(
        [{"sample_id": "sample1", "chain": "TRB", "filename": str(filename)}]
    )

    vj = stats.calc_segment_usage(
        clonosets, segment="vj", table="long", cpu=1, verbose=False
    )
    assert list(vj.columns) == ["sample_id", "chain", "v", "j", "vj", "usage"]
    assert set(vj["vj"]) == {"TRBV2|TRBJ1-1", "TRBV10|TRBJ2-1"}
    assert str(vj["vj"].dtype) == "string"
    assert str(vj["v"].dtype) == "string"
    assert str(vj["j"].dtype) == "string"

    vjlen = stats.calc_segment_usage(
        clonosets, segment="vjlen", table="long", cpu=1, verbose=False
    )
    assert list(vjlen.columns) == [
        "sample_id", "chain", "v", "j", "len", "vjlen", "usage"
    ]
    assert set(vjlen["vjlen"]) == {
        "TRBV2|TRBJ1-1|4",
        "TRBV10|TRBJ2-1|3",
    }
    assert pd.api.types.is_integer_dtype(vjlen["len"])
    assert str(vjlen["vjlen"].dtype) == "string"

    vj_wide = stats.calc_segment_usage(
        clonosets, segment="vj", table="wide", cpu=1, verbose=False
    )
    assert all(isinstance(column, str) for column in vj_wide.columns)
    assert "TRBV2|TRBJ1-1" in vj_wide.columns


def test_calc_diversity_stats_passes_cpu_to_generic_calculation(monkeypatch):
    seen = {}

    def fake_generic_calculation(*args, **kwargs):
        seen["cpu"] = kwargs["cpu"]
        return pd.DataFrame([{"sample_id": "sample1", "diversity": 1}])

    monkeypatch.setattr(stats, "generic_calculation", fake_generic_calculation)

    result = stats.calc_diversity_stats(
        pd.DataFrame([{"sample_id": "sample1", "filename": "sample.tsv"}]),
        cpu=1,
        verbose=False,
    )

    assert seen["cpu"] == 1
    assert result.loc[0, "diversity"] == 1


def test_calc_cdr3_properties_passes_cpu_to_generic_calculation(monkeypatch):
    seen = {}

    def fake_generic_calculation(*args, **kwargs):
        seen["cpu"] = kwargs["cpu"]
        return pd.DataFrame([{"sample_id": "sample1", "mean_cdr3nt_len": 6}])

    monkeypatch.setattr(stats, "generic_calculation", fake_generic_calculation)

    result = stats.calc_cdr3_properties(
        pd.DataFrame([{"sample_id": "sample1", "filename": "sample.tsv"}]),
        cpu=1,
        verbose=False,
    )

    assert seen["cpu"] == 1
    assert result.loc[0, "mean_cdr3nt_len"] == 6


def test_calc_convergence_returns_cdr3_v_and_vj_convergence(tmp_path):
    filename = tmp_path / "sample.tsv"
    _write_clonoset(
        filename,
        [
            {"count": 1, "freq": 0.25, "cdr3nt": "AAA", "cdr3aa": "CAS", "v": "TRBV1", "d": ".", "j": "TRBJ1"},
            {"count": 1, "freq": 0.25, "cdr3nt": "AAT", "cdr3aa": "CAS", "v": "TRBV1", "d": ".", "j": "TRBJ1"},
            {"count": 1, "freq": 0.25, "cdr3nt": "AAC", "cdr3aa": "CAS", "v": "TRBV2", "d": ".", "j": "TRBJ1"},
            {"count": 1, "freq": 0.25, "cdr3nt": "AAG", "cdr3aa": "CAT", "v": "TRBV2", "d": ".", "j": "TRBJ2"},
        ],
    )
    clonosets = pd.DataFrame([{"sample_id": "sample1", "filename": str(filename)}])

    result = stats.calc_convergence(clonosets, cpu=1, verbose=False)

    assert result.loc[0, "convergence"] == 2
    assert result.loc[0, "convergence_v"] == pytest.approx(4 / 3)
    assert result.loc[0, "convergence_vj"] == pytest.approx(4 / 3)


def test_calc_convergence_defaults_to_three_iterations_and_prints_settings(monkeypatch, capsys):
    seen = {}

    def fake_generic_calculation(*args, **kwargs):
        seen["iterations"] = kwargs["iterations"]
        return pd.DataFrame([{"sample_id": "sample1", "convergence": 1}])

    monkeypatch.setattr(stats, "generic_calculation", fake_generic_calculation)

    stats.calc_convergence(
        pd.DataFrame([{"sample_id": "sample1", "filename": "sample.tsv"}]),
        cl_filter=Filter(downsample=100),
        seed=123,
    )

    captured = capsys.readouterr().out
    assert seen["iterations"] == 3
    assert "equal downsampling for all samples" not in captured
    assert "seed=123, downsample=100, top=None, iterations=3" in captured


def test_calc_diversity_stats_prints_normalization_settings(monkeypatch, capsys):
    def fake_generic_calculation(*args, **kwargs):
        return pd.DataFrame([{"sample_id": "sample1", "diversity": 1}])

    monkeypatch.setattr(stats, "generic_calculation", fake_generic_calculation)

    stats.calc_diversity_stats(
        pd.DataFrame([{"sample_id": "sample1", "filename": "sample.tsv"}]),
        cl_filter=Filter(top=50),
        seed=7,
        iterations=5,
    )

    captured = capsys.readouterr().out
    assert "equal downsampling for all samples" in captured
    assert "seed=7, downsample=None, top=50, iterations=5" in captured


def test_calc_diversity_stats_prints_recommendation_when_downsample_is_combined_with_extra_filters(monkeypatch, capsys):
    def fake_generic_calculation(*args, **kwargs):
        return pd.DataFrame([{"sample_id": "sample1", "diversity": 1}])

    monkeypatch.setattr(stats, "generic_calculation", fake_generic_calculation)

    stats.calc_diversity_stats(
        pd.DataFrame([{"sample_id": "sample1", "filename": "sample.tsv"}]),
        cl_filter=Filter(downsample=100, count_threshold=2),
        seed=7,
    )

    captured = capsys.readouterr().out
    assert "equal downsampling for all samples" in captured
    assert "seed=7, downsample=100, top=None, iterations=3" in captured


def test_generic_calculation_warns_and_keeps_small_samples_by_default(tmp_path, capsys):
    small_file = tmp_path / "small.tsv"
    large_file = tmp_path / "large.tsv"
    _write_clonoset(
        small_file,
        [{"count": 1, "freq": 1.0, "cdr3nt": "TGT", "cdr3aa": "CAS", "v": "TRBV1", "d": ".", "j": "TRBJ1"}],
    )
    _write_clonoset(
        large_file,
        [
            {"count": 1, "freq": 0.5, "cdr3nt": "TGT", "cdr3aa": "CAS", "v": "TRBV1", "d": ".", "j": "TRBJ1"},
            {"count": 1, "freq": 0.5, "cdr3nt": "TGTGCC", "cdr3aa": "CASS", "v": "TRBV2", "d": ".", "j": "TRBJ2"},
        ],
    )
    clonosets = pd.DataFrame(
        [
            {"sample_id": "small", "filename": str(small_file)},
            {"sample_id": "large", "filename": str(large_file)},
        ]
    )

    result = stats.calc_diversity_stats(
        clonosets,
        cl_filter=Filter(top=2),
        cpu=1,
        verbose=False,
    )

    captured = capsys.readouterr().out
    assert "WARNING! top=2 exceeds available clonotypes for samples: small" in captured
    assert "kept and calculated without top filtering" in captured
    assert result.loc[result["sample_id"] == "small", "diversity"].iloc[0] == 1


def test_generic_calculation_warns_and_drops_small_samples_when_requested(tmp_path, capsys):
    small_file = tmp_path / "small.tsv"
    large_file = tmp_path / "large.tsv"
    _write_clonoset(
        small_file,
        [{"count": 1, "freq": 1.0, "cdr3nt": "TGT", "cdr3aa": "CAS", "v": "TRBV1", "d": ".", "j": "TRBJ1"}],
    )
    _write_clonoset(
        large_file,
        [
            {"count": 1, "freq": 0.5, "cdr3nt": "TGT", "cdr3aa": "CAS", "v": "TRBV1", "d": ".", "j": "TRBJ1"},
            {"count": 1, "freq": 0.5, "cdr3nt": "TGTGCC", "cdr3aa": "CASS", "v": "TRBV2", "d": ".", "j": "TRBJ2"},
        ],
    )
    clonosets = pd.DataFrame(
        [
            {"sample_id": "small", "filename": str(small_file)},
            {"sample_id": "large", "filename": str(large_file)},
        ]
    )

    result = stats.calc_diversity_stats(
        clonosets,
        cl_filter=Filter(top=2),
        drop_small_samples=True,
        cpu=1,
        verbose=False,
    )

    captured = capsys.readouterr().out
    assert "WARNING! top=2 exceeds available clonotypes for samples: small" in captured
    assert "excluded from further calculations" in captured
    assert pd.isna(result.loc[result["sample_id"] == "small", "diversity"].iloc[0])


def test_calc_rarefaction_points_uses_half_order_depths_and_endpoint(tmp_path):
    filename = tmp_path / "sample.tsv"
    _write_clonoset(
        filename,
        [
            {"count": 700, "freq": 0.7, "cdr3nt": "AAA", "cdr3aa": "CASSA", "v": "V1", "d": ".", "j": "J1"},
            {"count": 200, "freq": 0.2, "cdr3nt": "BBB", "cdr3aa": "CASSB", "v": "V2", "d": ".", "j": "J2"},
            {"count": 100, "freq": 0.1, "cdr3nt": "CCC", "cdr3aa": "CASSC", "v": "V3", "d": ".", "j": "J3"},
        ],
    )
    samples = pd.DataFrame([{"sample_id": "sample1", "chain": "TRB", "filename": str(filename)}])

    result = stats.calc_rarefaction_points(
        sample_df=samples, iterations=3, seed=7, cpu=1, verbose=False
    )

    assert list(result.columns) == ["sample_id", "chain", "rarefaction_depth", "diversity"]
    assert result["rarefaction_depth"].tolist() == [32, 100, 316, 1000]
    assert result.iloc[-1]["diversity"] == 3
    assert result["chain"].tolist() == ["TRB"] * 4
    repeated = stats.calc_rarefaction_points(samples, iterations=3, seed=7, cpu=1, verbose=False)
    pd.testing.assert_frame_equal(result, repeated)


def test_calc_rarefaction_points_prefilters_and_retains_duplicate_sample_chains(tmp_path):
    file_tra = tmp_path / "tra.tsv"
    file_trb = tmp_path / "trb.tsv"
    rows = [
        {"count": 40, "freq": 0.5, "cdr3nt": "AAA", "cdr3aa": "CASS", "v": "V1", "d": ".", "j": "J1"},
        {"count": 40, "freq": 0.5, "cdr3nt": "BBB", "cdr3aa": "CAS*", "v": "V2", "d": ".", "j": "J2"},
    ]
    _write_clonoset(file_tra, rows)
    _write_clonoset(file_trb, rows)
    samples = pd.DataFrame([
        {"sample_id": "ucb_ntreg", "chain": "TRA", "filename": str(file_tra)},
        {"sample_id": "ucb_ntreg", "chain": "TRB", "filename": str(file_trb)},
    ])

    result = stats.calc_rarefaction_points(
        samples,
        cl_filter=Filter(functionality="f"),
        iterations=2,
        cpu=1,
        verbose=False,
    )

    assert set(result["chain"]) == {"TRA", "TRB"}
    assert set(result["rarefaction_depth"]) == {32, 40}
    endpoints = result[result["rarefaction_depth"] == 40]
    assert endpoints["diversity"].tolist() == [1, 1]


def test_calc_rarefaction_points_rejects_invalid_iterations():
    with pytest.raises(ValueError, match="positive integer"):
        stats.calc_rarefaction_points(pd.DataFrame(), iterations=0)


def test_clonotypes_coverage_uses_half_order_bins_and_fills_zeros(tmp_path):
    first_file = tmp_path / "first.tsv"
    second_file = tmp_path / "second.tsv"
    base = {"freq": 0.1, "cdr3nt": "AAA", "cdr3aa": "CASS", "v": "V1", "d": ".", "j": "J1"}
    _write_clonoset(
        first_file,
        [dict(base, count=count) for count in [1, 2, 3, 4, 9, 10, 31, 32, 100]],
    )
    _write_clonoset(second_file, [dict(base, count=4)])
    samples = pd.DataFrame([
        {"sample_id": "first", "chain": "TRB", "filename": str(first_file)},
        {"sample_id": "second", "chain": "TRB", "filename": str(second_file)},
    ])

    result = stats.clonotypes_coverage(samples, cpu=1, verbose=False)

    assert list(result.columns) == ["sample_id", "chain", "bin", "value"]
    assert result["bin"].drop_duplicates().tolist() == ["1", "3", "10", "32", "100", "316"]
    first = result[result["sample_id"] == "first"].set_index("bin")["value"]
    assert first.to_dict() == {"1": 1.0, "3": 2.0, "10": 2.0, "32": 2.0, "100": 1.0, "316": 1.0}
    second = result[result["sample_id"] == "second"].set_index("bin")["value"]
    assert second.to_dict() == {"1": 0.0, "3": 0.0, "10": 1.0, "32": 0.0, "100": 0.0, "316": 0.0}


def test_clonotypes_coverage_by_counts_sums_count_values(tmp_path):
    filename = tmp_path / "sample.tsv"
    base = {"freq": 0.25, "cdr3nt": "AAA", "cdr3aa": "CASS", "v": "V1", "d": ".", "j": "J1"}
    _write_clonoset(filename, [dict(base, count=count) for count in [1, 2, 4, 10]])
    samples = pd.DataFrame([{"sample_id": "sample", "filename": str(filename)}])

    result = stats.clonotype_coverage(
        samples, by_counts=True, cpu=1, verbose=False
    ).set_index("bin")["value"]

    assert result.to_dict() == {"1": 1.0, "3": 2.0, "10": 4.0, "32": 10.0}


def test_clonotypes_coverage_cl_puts_zero_and_one_in_upper_bound_one_bin():
    clonoset = pd.DataFrame({"count": [0, 1, 2]})

    result = stats.clonotypes_coverage_cl(
        clonoset,
        colnames={"count_column": "count"},
    )

    assert result == {"1": 2, "3": 1}


def test_clonotypes_coverage_cl_rejects_negative_counts():
    clonoset = pd.DataFrame({"count": [-1]})
    with pytest.raises(ValueError, match="Negative clonotype counts"):
        stats.clonotypes_coverage_cl(
            clonoset,
            colnames={"count_column": "count"},
        )


def _cluster_properties_clonoset():
    return pd.DataFrame(
        {
            "cdr3aa": ["CASS", "CATS", "CARS", "GGGG", "GGGA", "TTTT"],
            "cdr3nt": ["AAA", "AAT", "AAC", "GGG", "GGA", "TTT"],
            "v": ["V1", "V1", "V1", "V2", "V2", "V3"],
            "j": ["J1", "J1", "J1", "J2", "J2", "J3"],
            "count": [5, 4, 3, 2, 2, 1],
            "freq": [5 / 17, 4 / 17, 3 / 17, 2 / 17, 2 / 17, 1 / 17],
        }
    )


def test_calculate_cluster_properties_cl_filters_small_clusters(capsys):
    result = stats.calculate_cluster_properties_cl(
        _cluster_properties_clonoset(),
        overlap_type="aaVJ",
        mismatches=1,
        min_cluster_size=2,
    )

    assert capsys.readouterr().out == ""
    assert result["mean_cluster_size"] == pytest.approx(2.5)
    assert result["diversity"] == 2
    assert result["richness"] == 2
    expected_normalized_shannon = -(
        (3 / 5) * np.log(3 / 5) + (2 / 5) * np.log(2 / 5)
    ) / np.log(2)
    assert result["norm_shannon_wiener"] == pytest.approx(
        expected_normalized_shannon
    )


def test_calculate_cluster_properties_cl_respects_minimum_size():
    result = stats.calculate_cluster_properties_cl(
        _cluster_properties_clonoset(),
        min_cluster_size=3,
    )

    assert result["mean_cluster_size"] == 3
    assert result["diversity"] == 1
    assert result["norm_shannon_wiener"] == 0


def test_cluster_properties_forwards_batch_parameters(monkeypatch):
    captured = {}
    expected = pd.DataFrame(
        [{"sample_id": "sample_1", "mean_cluster_size": 2.5}]
    )

    def fake_generic_calculation(*args, **kwargs):
        captured["args"] = args
        captured["kwargs"] = kwargs
        return expected

    monkeypatch.setattr(stats, "generic_calculation", fake_generic_calculation)
    samples = pd.DataFrame(
        [{"sample_id": "sample_1", "filename": "sample.tsv"}]
    )
    cl_filter = Filter(top=100)

    result = stats.cluster_properties(
        samples,
        cl_filter=cl_filter,
        overlap_type="aaV",
        mismatches=2,
        min_cluster_size=4,
        cpu=3,
        verbose=False,
    )

    assert result is expected
    assert captured["args"][:2] == (
        samples,
        stats.calculate_cluster_properties_cl,
    )
    assert captured["kwargs"]["clonoset_filter"] is cl_filter
    assert captured["kwargs"]["overlap_type"] == "aaV"
    assert captured["kwargs"]["mismatches"] == 2
    assert captured["kwargs"]["min_cluster_size"] == 4
    assert captured["kwargs"]["cpu"] == 3
    assert captured["kwargs"]["verbose"] is False


def test_cluster_properties_validates_minimum_cluster_size():
    samples = pd.DataFrame(
        [{"sample_id": "sample_1", "filename": "sample.tsv"}]
    )
    with pytest.raises(ValueError, match="positive integer"):
        stats.cluster_properties(samples, min_cluster_size=0)


def test_calculate_cluster_properties_cl_handles_empty_input():
    result = stats.calculate_cluster_properties_cl(
        _cluster_properties_clonoset().iloc[0:0],
        min_cluster_size=2,
    )

    assert np.isnan(result["mean_cluster_size"])
    assert result["diversity"] == 0
    assert np.isnan(result["norm_shannon_wiener"])


def test_calculate_cluster_properties_cl_validates_minimum_size():
    with pytest.raises(ValueError, match="positive integer"):
        stats.calculate_cluster_properties_cl(
            _cluster_properties_clonoset(), min_cluster_size=0
        )
