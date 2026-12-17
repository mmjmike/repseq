import pandas as pd
import zipfile

import pytest

from repseq import Clonoset
from repseq import io
from repseq.clonoset import standardize_to_vdjtools_columns


def _mixcr_like_table():
    return pd.DataFrame(
        {
            "cloneCount": [10, 5],
            "cloneFraction": [0.667, 0.333],
            "nSeqCDR3": ["TGTGCC", "TGTGCT"],
            "aaSeqCDR3": ["CASSLG", "CASSQG"],
            "allVHitsWithScore": ["TRBV7-9*01(100)", "TRBV5-1*01(90)"],
            "allJHitsWithScore": ["TRBJ2-7*01(80)", "TRBJ1-1*01(70)"],
        }
    )


def test_clonoset_standardizes_mixcr_like_columns():
    clonoset = Clonoset(_mixcr_like_table(), sample_id="sample1", chain="TRB")

    assert clonoset.sample_id == "sample1"
    assert clonoset.chain == "TRB"
    assert {"count", "freq", "cdr3nt", "cdr3aa", "v", "j"}.issubset(
        clonoset.columns
    )
    assert clonoset["count"].tolist() == [10, 5]
    assert clonoset["cdr3aa"].tolist() == ["CASSLG", "CASSQG"]


def test_standardize_to_vdjtools_columns_can_extract_segment_names():
    table = standardize_to_vdjtools_columns(
        _mixcr_like_table(),
        extract_segments=True,
        copy=True,
    )

    assert table["v"].tolist() == ["TRBV7-9", "TRBV5-1"]
    assert table["j"].tolist() == ["TRBJ2-7", "TRBJ1-1"]


def test_read_clonoset_keeps_dataframe_default(tmp_path):
    path = tmp_path / "sample.tsv"
    _mixcr_like_table().to_csv(path, sep="\t", index=False)

    result = io.read_clonoset(path)

    assert isinstance(result, pd.DataFrame)
    assert not isinstance(result, Clonoset)
    assert "cloneCount" in result.columns


def test_read_clonoset_can_return_clonoset(tmp_path):
    path = tmp_path / "sample.tsv"
    _mixcr_like_table().to_csv(path, sep="\t", index=False)

    result = io.read_clonoset(
        path,
        as_clonoset=True,
        sample_id="sample1",
        chain="TRB",
        metadata={"subject": "subject1"},
    )

    assert isinstance(result, Clonoset)
    assert result.sample_id == "sample1"
    assert result.metadata == {"subject": "subject1"}
    assert {"count", "freq", "cdr3nt", "cdr3aa", "v", "j"}.issubset(
        result.columns
    )


@pytest.mark.parametrize(
    ("sequence_column", "count_column"),
    [("cdr3aa", "count"), ("aaSeqCDR3", "readCount")],
)
def test_read_clonoset_fills_entirely_empty_count_column(
    tmp_path, sequence_column, count_column,
):
    path = tmp_path / "sample.tsv"
    pd.DataFrame({
        sequence_column: ["CASSLG", "CASSQG"],
        count_column: [None, None],
    }).to_csv(path, sep="\t", index=False)

    result = io.read_clonoset(path)

    assert result[count_column].tolist() == [1, 1]
    assert str(result[count_column].dtype) == "Int64"
    assert io.read_clonoset(path, standardize=True)["count"].tolist() == [1, 1]


def test_read_clonoset_detects_comma_and_mixcr4_dtypes(tmp_path):
    path = tmp_path / "sample.csv"
    pd.DataFrame(
        {
            "cloneId": [1, 2],
            "readCount": [10, 5],
            "readFraction": [2 / 3, 1 / 3],
            "nSeqCDR3": ["00123", "00456"],
            "aaSeqCDR3": ["CASSLG", "CASSQG"],
        }
    ).to_csv(path, index=False)

    result = io.read_clonoset(path)

    assert str(result["cloneId"].dtype) == "Int64"
    assert result["readFraction"].dtype == "float64"
    assert str(result["nSeqCDR3"].dtype) == "string"
    assert result["nSeqCDR3"].tolist() == ["00123", "00456"]


def test_read_clonoset_accepts_mixcr_region_not_covered_values(tmp_path):
    path = tmp_path / "sample.tsv"
    pd.DataFrame(
        {
            "cloneId": [1],
            "readCount": [10],
            "readFraction": [1.0],
            "nSeqFR1": ["region_not_covered"],
            "minQualFR1": ["region_not_covered"],
            "nSeqCDR1": ["region_not_covered"],
            "minQualCDR1": ["region_not_covered"],
            "nSeqCDR3": ["region_not_covered"],
            "minQualCDR3": ["region_not_covered"],
            "aaSeqCDR3": ["region_not_covered"],
        }
    ).to_csv(path, sep="\t", index=False)

    result = io.read_clonoset(path)

    for column in (
        "nSeqFR1",
        "minQualFR1",
        "nSeqCDR1",
        "minQualCDR1",
        "nSeqCDR3",
        "minQualCDR3",
        "aaSeqCDR3",
    ):
        assert str(result[column].dtype) == "string"
        assert result.loc[0, column] == "region_not_covered"


def test_read_clonoset_detects_airr_types_inside_zip(tmp_path):
    airr_path = tmp_path / "sample.tsv"
    pd.DataFrame(
        {
            "sequence_id": ["clone1", "clone2"],
            "productive": ["T", "F"],
            "v_call": ["TRBV1*01", "TRBV2*01"],
            "j_call": ["TRBJ1*01", "TRBJ2*01"],
            "junction": ["TGTGCC", "TGTGCT"],
            "duplicate_count": [10, None],
        }
    ).to_csv(airr_path, sep="\t", index=False)
    zip_path = tmp_path / "sample.zip"
    with zipfile.ZipFile(zip_path, "w") as archive:
        archive.write(airr_path, arcname="inside.tsv")

    result = io.read_clonoset(zip_path)

    assert str(result["sequence_id"].dtype) == "string"
    assert str(result["productive"].dtype) == "boolean"
    assert result["productive"].tolist() == [True, False]
    assert str(result["duplicate_count"].dtype) == "Int64"
    assert pd.isna(result.loc[1, "duplicate_count"])


def test_detect_clonoset_format_signatures():
    assert io._detect_clonoset_format(["cloneId", "cloneCount", "cloneFraction"]) == "MiXCR3"
    assert io._detect_clonoset_format(["cloneId", "readCount", "readFraction"]) == "MiXCR4"
    assert io._detect_clonoset_format(["count", "freq", "cdr3nt", "cdr3aa"]) == "VDJtools"
    assert io._detect_clonoset_format(["sequence_id", "v_call", "j_call"]) == "AIRR"
    assert io._detect_clonoset_format(["SEQUENCE_ID", "SEQUENCE_INPUT", "V_CALL"]) == "IgBLAST"
    assert io._detect_clonoset_format(["#count", "CDR3nt", "CDR3aa", "V", "J"]) == "TRUST4"


def test_read_clonoset_detects_immunoseq_v2(tmp_path):
    path = tmp_path / "adaptive.tsv"
    path.write_text(
        "nucleotide\taminoAcid\tcount (templates/reads)\tfrequencyCount (%)\t"
        "vMaxResolved\tdMaxResolved\tjMaxResolved\tn1Index\tjIndex\n"
        "TGTGCC\tCA\t4\t100\tTCRBV05-01*002\tTCRBD01-01*01\tTCRBJ01-02*01\t1\t4\n"
    )

    result = io.read_clonoset(path)

    assert result.iloc[0].to_dict() == {
        "count": 4, "freq": 1.0, "cdr3nt": "TGTGCC", "cdr3aa": "CA",
        "v": "TRBV5-1*002", "d": "TRBD1*01", "j": "TRBJ1-2*01",
        "VEnd": 1, "JStart": 4,
    }


def test_read_clonoset_fills_immunoseq_counts_before_calculating_frequencies(tmp_path):
    path = tmp_path / "adaptive.tsv"
    path.write_text(
        "nucleotide\taminoAcid\tcount (templates/reads)\n"
        "TGTGCC\tCA\t\n"
        "TGTGCT\tCA\t\n"
    )

    result = io.read_clonoset(path)

    assert result["count"].tolist() == [1, 1]
    assert result["freq"].tolist() == [0.5, 0.5]


def test_read_clonoset_detects_immunoseq_v3(tmp_path):
    path = tmp_path / "adaptive.csv.gz"
    pd.DataFrame({
        "v_resolved": ["TCRBV07-09*01", "TRBV20*02"],
        "d_resolved": ["TRBD02*02", None],
        "j_resolved": ["TCRBJ02-07*01", "TRBJ01-01"],
        "frame_type": ["In", "Out"],
        "cdr3_amino_acid": ["CA", None],
        "cdr3_rearrangement": ["TGTGCC", "TGTGCT"],
        "templates": [3, 1],
        "sample_name": ["001", "001"],
        "species": ["human", "human"],
        "locus": ["TRB", "TRB"],
        "other_column": [10, 11],
    }).to_csv(path, index=False)

    result = io.read_clonoset(path, as_clonoset=True)

    assert list(result.columns) == [
        "count", "freq", "cdr3nt", "cdr3aa", "v", "d", "j",
        "frame_type", "sample_name", "species", "locus",
    ]
    assert result["count"].tolist() == [3, 1]
    assert result["freq"].tolist() == [0.75, 0.25]
    assert result["cdr3nt"].tolist() == ["TGTGCC", "TGTGCT"]
    assert result["cdr3aa"].tolist() == ["CA", ""]
    assert result["v"].tolist() == ["TRBV7-9*01", "TRBV20-1*02"]
    assert result["d"].tolist() == ["TRBD2*02", "."]
    assert result["j"].tolist() == ["TRBJ2-7*01", "TRBJ1-1"]
    assert result["frame_type"].tolist() == ["In", "Out"]
    assert result["sample_name"].tolist() == ["001", "001"]


@pytest.mark.parametrize(
    ("source", "expected"),
    [
        ("TCRBV05-01*001/TCRBV05-06*02", "TRBV5-1*001"),
        ("TCRAV14-01*02", "TRAV14/DV4*02"),
        ("TRAV38-2/DV8*01", "TRAV38-2/DV8*01"),
        ("TCRBV20/OR09-02*03", "TRBV20/OR9-2*03"),
        ("TCRAJ09*002", "TRAJ9*002"),
        ("IGHV3-23*04", "IGHV3-23*04"),
        ("unresolved", "unresolved"),
    ],
)
def test_recode_adaptive_vdj_names_preserves_alleles(source, expected):
    assert io.recode_vdj_names_bioadaptive(source) == expected


def test_clonoset_normalize_freq_returns_new_object():
    clonoset = Clonoset(_mixcr_like_table())

    normalized = clonoset.normalize_freq()

    assert normalized is not clonoset
    assert normalized["freq"].tolist() == [10 / 15, 5 / 15]
