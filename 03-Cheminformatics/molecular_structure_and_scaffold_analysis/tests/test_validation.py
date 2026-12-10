"""Tests for compound dataset validation."""

import pandas as pd
import pytest

from scaffold_analysis.validation import validate_compounds


def test_accepts_valid_compounds():
    compounds_df = pd.DataFrame(
        {
            "compound_id": ["CMP001", "CMP002"],
            "compound_name": ["Aspirin", "Ethanol"],
            "smiles": [
                "CC(=O)Oc1ccccc1C(=O)O",
                "CCO",
            ],
        }
    )

    valid_df, invalid_df = validate_compounds(compounds_df)

    assert len(valid_df) == 2
    assert invalid_df.empty
    assert "validation_errors" not in valid_df.columns


@pytest.mark.parametrize(
    "invalid_id",
    [None, "", "   ", 123],
)
def test_rejects_invalid_compound_ids(invalid_id):
    compounds_df = pd.DataFrame(
        {
            "compound_id": [invalid_id],
            "compound_name": ["Aspirin"],
            "smiles": ["CCO"],
        }
    )

    valid_df, invalid_df = validate_compounds(compounds_df)

    assert valid_df.empty
    assert len(invalid_df) == 1
    assert any(
        error.startswith("compound_id")
        for error in invalid_df.iloc[0]["validation_errors"]
    )


@pytest.mark.parametrize(
    "invalid_name",
    [None, "", "   ", 123],
)
def test_rejects_invalid_compound_names(invalid_name):
    compounds_df = pd.DataFrame(
        {
            "compound_id": ["CMP001"],
            "compound_name": [invalid_name],
            "smiles": ["CCO"],
        }
    )

    valid_df, invalid_df = validate_compounds(compounds_df)

    assert valid_df.empty
    assert len(invalid_df) == 1
    assert any(
        error.startswith("compound_name")
        for error in invalid_df.iloc[0]["validation_errors"]
    )


@pytest.mark.parametrize(
    "invalid_smiles",
    [None, "", "   ", 123],
)
def test_rejects_missing_or_invalid_smiles_fields(invalid_smiles):
    compounds_df = pd.DataFrame(
        {
            "compound_id": ["CMP001"],
            "compound_name": ["Aspirin"],
            "smiles": [invalid_smiles],
        }
    )

    valid_df, invalid_df = validate_compounds(compounds_df)

    assert valid_df.empty
    assert len(invalid_df) == 1
    assert any(
        error.startswith("smiles")
        for error in invalid_df.iloc[0]["validation_errors"]
    )


def test_rejects_malformed_smiles():
    compounds_df = pd.DataFrame(
        {
            "compound_id": ["CMP001"],
            "compound_name": ["Invalid compound"],
            "smiles": ["C1CC"],
        }
    )

    valid_df, invalid_df = validate_compounds(compounds_df)

    assert valid_df.empty
    assert len(invalid_df) == 1
    assert (
        "smiles contains an invalid molecular structure."
        in invalid_df.iloc[0]["validation_errors"]
    )


def test_collects_all_errors_for_one_record():
    compounds_df = pd.DataFrame(
        {
            "compound_id": [None],
            "compound_name": ["   "],
            "smiles": ["C1CC"],
        }
    )

    valid_df, invalid_df = validate_compounds(compounds_df)

    errors = invalid_df.iloc[0]["validation_errors"]

    assert valid_df.empty
    assert len(invalid_df) == 1
    assert len(errors) == 3
    assert any(error.startswith("compound_id") for error in errors)
    assert any(error.startswith("compound_name") for error in errors)
    assert any(error.startswith("smiles") for error in errors)


def test_preserves_original_input_values():
    compounds_df = pd.DataFrame(
        {
            "compound_id": [" CMP001 "],
            "compound_name": [" Aspirin "],
            "smiles": [" CCO "],
        }
    )
    original_df = compounds_df.copy(deep=True)

    valid_df, invalid_df = validate_compounds(compounds_df)

    pd.testing.assert_frame_equal(compounds_df, original_df)

    assert valid_df.iloc[0]["compound_id"] == " CMP001 "
    assert valid_df.iloc[0]["compound_name"] == " Aspirin "
    assert valid_df.iloc[0]["smiles"] == " CCO "
    assert invalid_df.empty


def test_rejects_missing_required_columns():
    compounds_df = pd.DataFrame(
        {
            "compound_id": ["CMP001"],
            "compound_name": ["Aspirin"],
        }
    )

    with pytest.raises(ValueError, match="smiles"):
        validate_compounds(compounds_df)


def test_rejects_non_dataframe_input():
    with pytest.raises(TypeError, match="pandas DataFrame"):
        validate_compounds(["CMP001"])


def test_handles_empty_dataframe():
    compounds_df = pd.DataFrame(
        columns=["compound_id", "compound_name", "smiles"]
    )

    valid_df, invalid_df = validate_compounds(compounds_df)

    assert valid_df.empty
    assert invalid_df.empty
    assert list(valid_df.columns) == list(compounds_df.columns)
    assert list(invalid_df.columns) == [
        *compounds_df.columns,
        "validation_errors",
    ]
