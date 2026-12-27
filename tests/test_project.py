import json
from pathlib import Path

import pandas as pd
import pytest


ROOT = Path(__file__).resolve().parents[1]


def test_clinical_sample_counts():
    df = pd.read_csv(
        ROOT / "results/cptac_clinical_associations.csv"
    )
    totals = df.groupby("variable")["n_samples"].sum()
    assert len(totals) == 4
    assert (totals == 122).all()


def test_clinical_mutation_counts():
    df = pd.read_csv(
        ROOT / "results/cptac_clinical_associations.csv"
    )

    assert (
        df["n_recorded_mutation"]
        + df["n_no_recorded_mutation"]
        == df["n_samples"]
    ).all()

    totals = df.groupby("variable")[
        "n_recorded_mutation"
    ].sum()

    assert (totals == 52).all()


def test_clinical_frequencies():
    df = pd.read_csv(
        ROOT / "results/cptac_clinical_associations.csv"
    )

    expected = (
        100 * df["n_recorded_mutation"] / df["n_samples"]
    )

    assert df["mutation_frequency_pct"].between(0, 100).all()

    assert df["mutation_frequency_pct"].tolist() == pytest.approx(
        expected.tolist()
    )


def test_statistical_results():
    df = pd.read_csv(
        ROOT / "results/cptac_group_comparisons.csv"
    )

    assert len(df) == 17
    assert df["feature"].is_unique
    assert df["p_value"].between(0, 1).all()
    assert df["fdr_q"].between(0, 1).all()
    assert df["rank_biserial"].between(-1, 1).all()


def test_rna_protein_correlations():
    df = pd.read_csv(
        ROOT / "results/cptac_rna_protein_correlations.csv"
    )

    assert len(df) == 7
    assert df["gene"].is_unique
    assert df["spearman_rho"].between(-1, 1).all()
    assert df["fdr_q"].between(0, 1).all()


def test_nested_cv_results():
    df = pd.read_csv(
        ROOT / "results/cptac_nested_cv_summary.csv",
        index_col=0
    )

    assert len(df) == 6
    assert (df["RMSE_mean"] >= 0).all()
    assert (df["RMSE_sd"] >= 0).all()


def test_benchmark_structure():
    with open(
        ROOT / "benchmarks/scientific_eval_cases.json"
    ) as f:
        cases = json.load(f)

    ids = [case["id"] for case in cases]

    assert len(cases) == 12
    assert len(set(ids)) == 12

    assert sum(
        case["kind"] == "abstention" for case in cases
    ) == 2

    for case in cases:
        assert case["question"]
        assert case["evidence"]

        if case["kind"] == "abstention":
            assert case["expected"] is None
        else:
            assert case["expected"] is not None


def test_llm_evaluation_consistency():
    df = pd.read_csv(
        ROOT / "results/llm_evaluation_cases.csv"
    )

    assert len(df) == 24

    assert df.groupby("condition").size().to_dict() == {
        "focused": 12,
        "mixed": 12
    }

    assert not df.duplicated(
        ["condition", "case_id"]
    ).any()

    expected_pass = (
        df["answer_correct"] & df["evidence_correct"]
    )

    assert (df["strict_pass"] == expected_pass).all()

    assert (df["latency_seconds"] >= 0).all()


@pytest.mark.parametrize("filename,expected_rows", [
    ("cptac_tp53_panel.csv", 122),
    ("prism_nutlin3_panel.csv", 439),
    ("singlecell_tp53_panel.csv", 6226)
])
def test_local_processed_datasets(filename, expected_rows):
    path = ROOT / "data/processed" / filename

    if not path.exists():
        pytest.skip(
            "Local dataset not downloaded or generated"
        )

    df = pd.read_csv(path)

    assert len(df) == expected_rows
