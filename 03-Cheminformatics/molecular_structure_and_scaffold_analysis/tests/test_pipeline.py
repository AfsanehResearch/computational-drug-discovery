"""Integration tests for the molecular scaffold analysis pipeline."""

import json

import pandas as pd
import pytest

from scaffold_analysis.io import (
    ANALYSIS_COLUMNS,
    INVALID_COLUMNS,
    SCAFFOLD_GROUP_COLUMNS,
)
from scaffold_analysis.pipeline import run_pipeline


def create_input_file(tmp_path, records):
    """Create a temporary compound CSV dataset."""
    input_path = tmp_path / "compounds.csv"

    pd.DataFrame(
        records,
        columns=["compound_id", "compound_name", "smiles"],
    ).to_csv(input_path, index=False)

    return input_path


def test_pipeline_processes_valid_compounds(tmp_path):
    """Valid compounds should be analyzed and grouped correctly."""
    records = [
        ("CMP001", "Benzene", "c1ccccc1"),
        ("CMP002", "Toluene", "Cc1ccccc1"),
        ("CMP003", "Ethanol", "CCO"),
    ]

    input_path = create_input_file(tmp_path, records)
    output_dir = tmp_path / "results"

    result = run_pipeline(input_path, output_dir)

    assert len(result["analysis_df"]) == 3
    assert len(result["invalid_df"]) == 0
    assert len(result["scaffold_groups_df"]) == 1

    assert result["validation_report"]["overall_validation_passed"]
    assert result["validation_report"]["input_count"] == 3

    assert set(result["analysis_df"]["scaffold_status"]) == {
        "scaffold_found",
        "acyclic_no_scaffold",
    }

    assert result["scaffold_groups_df"].iloc[0]["compound_count"] == 2

    assert all(path.is_file() for path in result["output_paths"].values())


def test_pipeline_rejects_all_records_with_duplicate_ids(tmp_path):
    """Every record sharing a duplicate ID should be rejected."""
    records = [
        ("DUP001", "Benzene", "c1ccccc1"),
        ("DUP001", "Toluene", "Cc1ccccc1"),
        ("UNIQUE001", "Ethanol", "CCO"),
    ]

    input_path = create_input_file(tmp_path, records)
    result = run_pipeline(input_path, tmp_path / "results")

    assert len(result["analysis_df"]) == 1
    assert result["analysis_df"].iloc[0]["compound_id"] == "UNIQUE001"

    assert len(result["invalid_df"]) == 2
    assert all(
        "duplicate_id" in reasons
        for reasons in result["invalid_df"]["rejection_reasons"]
    )

    assert result["validation_report"]["duplicate_id_record_count"] == 2


def test_pipeline_reports_invalid_smiles_without_stopping(tmp_path):
    """Invalid SMILES should be reported while valid records are analyzed."""
    records = [
        ("CMP001", "Benzene", "c1ccccc1"),
        ("CMP002", "Invalid", "not_a_valid_smiles"),
    ]

    input_path = create_input_file(tmp_path, records)
    result = run_pipeline(input_path, tmp_path / "results")

    assert len(result["analysis_df"]) == 1
    assert len(result["invalid_df"]) == 1

    reasons = result["invalid_df"].iloc[0]["rejection_reasons"]

    assert any("invalid molecular structure" in reason for reason in reasons)


def test_pipeline_reports_invalid_metadata(tmp_path):
    """Records with missing required metadata should be rejected."""
    records = [
        ("", "Benzene", "c1ccccc1"),
        ("CMP002", "", "CCO"),
    ]

    input_path = create_input_file(tmp_path, records)
    result = run_pipeline(input_path, tmp_path / "results")

    assert len(result["analysis_df"]) == 0
    assert len(result["invalid_df"]) == 2

    all_reasons = [
        reason
        for reasons in result["invalid_df"]["rejection_reasons"]
        for reason in reasons
    ]

    assert any("compound_id cannot be empty" in reason for reason in all_reasons)
    assert any("compound_name cannot be empty" in reason for reason in all_reasons)


def test_pipeline_handles_empty_dataset(tmp_path):
    """A header-only input dataset should produce valid empty outputs."""
    input_path = create_input_file(tmp_path, [])

    result = run_pipeline(input_path, tmp_path / "results")

    assert tuple(result["analysis_df"].columns) == ANALYSIS_COLUMNS
    assert tuple(result["scaffold_groups_df"].columns) == SCAFFOLD_GROUP_COLUMNS
    assert tuple(result["invalid_df"].columns) == INVALID_COLUMNS

    assert result["analysis_df"].empty
    assert result["scaffold_groups_df"].empty
    assert result["invalid_df"].empty

    assert result["validation_report"]["overall_validation_passed"]


def test_pipeline_persists_validation_report(tmp_path):
    """The JSON report should match the returned validation report."""
    records = [
        ("CMP001", "Benzene", "c1ccccc1"),
    ]

    input_path = create_input_file(tmp_path, records)
    output_dir = tmp_path / "results"

    result = run_pipeline(input_path, output_dir)

    report_path = output_dir / "validation_report.json"

    with report_path.open(encoding="utf-8") as file:
        saved_report = json.load(file)

    assert saved_report == result["validation_report"]


def test_pipeline_preserves_diagnostics_when_validation_fails(
    tmp_path,
    monkeypatch,
):
    """Diagnostic outputs should be written even if validation reports errors."""
    import scaffold_analysis.pipeline as pipeline_module

    records = [
        ("CMP001", "Benzene", "c1ccccc1"),
    ]

    input_path = create_input_file(tmp_path, records)
    output_dir = tmp_path / "results"

    def fake_validation_errors(analysis_df):
        return pd.DataFrame(
            [
                {
                    "compound_id": "CMP001",
                    "validation_errors": ["simulated validation failure"],
                }
            ],
            columns=["compound_id", "validation_errors"],
        )

    monkeypatch.setattr(
        pipeline_module,
        "validate_analysis_semantics",
        fake_validation_errors,
    )

    result = run_pipeline(input_path, output_dir)

    assert not result["validation_report"]["overall_validation_passed"]
    assert not result["semantic_errors"].empty

    assert (output_dir / "scaffold_analysis.csv").is_file()
    assert (output_dir / "validation_report.json").is_file()


def test_pipeline_rejects_missing_input_file(tmp_path):
    """A missing input file should raise FileNotFoundError."""
    missing_path = tmp_path / "missing.csv"

    with pytest.raises(FileNotFoundError):
        run_pipeline(missing_path, tmp_path / "results")


def test_pipeline_reports_duplicate_id_and_invalid_smiles_together(
    tmp_path,
):
    """Duplicate records with invalid SMILES should retain both rejection reasons."""
    records = [
        ("DUP001", "Benzene", "c1ccccc1"),
        ("DUP001", "Invalid compound", "not_a_valid_smiles"),
    ]

    input_path = create_input_file(tmp_path, records)
    result = run_pipeline(input_path, tmp_path / "results")

    assert result["analysis_df"].empty
    assert len(result["invalid_df"]) == 2

    invalid_record = result["invalid_df"].loc[
        result["invalid_df"]["compound_name"] == "Invalid compound"
    ].iloc[0]

    reasons = invalid_record["rejection_reasons"]

    assert "duplicate_id" in reasons
    assert any("invalid molecular structure" in reason for reason in reasons)

    assert result["validation_report"]["duplicate_id_record_count"] == 2
    assert result["validation_report"]["invalid_compound_count"] == 2
