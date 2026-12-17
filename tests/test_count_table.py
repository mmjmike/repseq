import pandas as pd
import pytest
from scipy.sparse import csr_matrix

from repseq.count_table import CountTable


def test_to_pandas_selects_filter_state_and_preserves_index_and_attrs(capsys):
    features = pd.DataFrame(
        {
            "feature": ["a", "b", "c"],
            "prefilter_pass": [True, False, True],
            "postfilter_pass": [False, False, True],
        },
        index=pd.Index([10, 20, 10], name="original"),
    )
    table = CountTable([[1], [2], [3]], features, ["sample"])
    table.attrs["method"] = "example"

    full = table.to_pandas()
    pd.testing.assert_frame_equal(full, features.assign(sample=[1, 2, 3]))
    pd.testing.assert_frame_equal(table.to_pandas(state="prefiltered"), full.iloc[[0, 2]])
    postfiltered = table.to_pandas(state="postfiltered")
    pd.testing.assert_frame_equal(postfiltered, full.iloc[[2]])
    assert postfiltered.attrs == table.attrs

    unfiltered = CountTable(table.matrix, features[["feature"]], table.sample_ids)
    assert unfiltered.to_pandas(state="prefiltered", force_show=True) is None
    assert "prefilter_pass" in capsys.readouterr().out
    with pytest.raises(ValueError, match="state must be"):
        table.to_pandas(state="prefilter")


def test_to_pandas_checks_selected_cell_count_before_densifying(capsys, monkeypatch):
    n_features, n_samples = 50_000, 20_000
    features = pd.DataFrame({"prefilter_pass": [True] + [False] * (n_features - 1)})
    table = CountTable(csr_matrix((n_features, n_samples)), features, range(n_samples))

    assert table.to_pandas(state="prefiltered").shape == (1, n_samples + 1)

    def stop_at_densification(matrix):
        raise RuntimeError("dense conversion requested")

    monkeypatch.setattr(csr_matrix, "toarray", stop_at_densification)
    assert table.to_pandas() is None
    message = capsys.readouterr().out
    assert "1,000,000,000 cells" in message
    assert "force_show=True" in message
    with pytest.raises(RuntimeError, match="dense conversion requested"):
        table.to_pandas(force_show=True)
