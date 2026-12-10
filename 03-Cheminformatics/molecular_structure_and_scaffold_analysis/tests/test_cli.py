"""Tests for the scaffold analysis command-line interface."""

import logging
from pathlib import Path

import pandas as pd
import pytest

from scaffold_analysis import cli


def make_pipeline_result(validation_passed: bool) -> dict:
    """Create a minimal pipeline result for CLI tests."""
    return {
        "validation_report": {
            "input_count": 8,
            "valid_compound_count": 8,
            "invalid_compound_count": 0,
            "analysis_record_count": 8,
            "overall_validation_passed": validation_passed,
            "validation": {
                "semantic_validation": {
                    "passed": validation_passed,
                    "error_count": 0 if validation_passed else 1,
                    "errors": [] if validation_passed else [
                        {
                            "compound_id": "CMP001",
                            "validation_errors": ["Test validation error."],
                        }
                    ],
                },
                "structural_cross_validation": {
                    "passed": True,
                    "error_count": 0,
                    "errors": [],
                },
            },
        },
        "scaffold_groups_df": pd.DataFrame(
            [{"scaffold_smiles": "c1ccccc1"}]
        ),
        "output_paths": {
            "scaffold_analysis.csv": Path("results/scaffold_analysis.csv"),
            "validation_report.json": Path("results/validation_report.json"),
        },
    }


def test_cli_success_returns_zero(monkeypatch, caplog):
    """Successful pipeline execution should return exit code zero."""
    expected_result = make_pipeline_result(validation_passed=True)
    captured = {}

    def fake_run_pipeline(input_path, output_dir):
        captured["input_path"] = input_path
        captured["output_dir"] = output_dir
        return expected_result

    monkeypatch.setattr(cli, "run_pipeline", fake_run_pipeline)

    with caplog.at_level(logging.INFO, logger="scaffold_analysis"):
        exit_code = cli.main(
            [
                "--input",
                "data/compounds.csv",
                "--output-dir",
                "results",
            ]
        )

    assert exit_code == 0
    assert captured["input_path"] == Path("data/compounds.csv")
    assert captured["output_dir"] == Path("results")
    assert "Analysis completed successfully." in caplog.text


def test_cli_validation_failure_returns_one(monkeypatch, caplog):
    """Failed output validation should return exit code one."""
    monkeypatch.setattr(
        cli,
        "run_pipeline",
        lambda **kwargs: make_pipeline_result(validation_passed=False),
    )

    with caplog.at_level(logging.ERROR, logger="scaffold_analysis"):
        exit_code = cli.main(["--input", "data/compounds.csv"])

    assert exit_code == 1
    assert "Output validation failed." in caplog.text
    assert "Test validation error." in caplog.text


@pytest.mark.parametrize(
    "exception",
    [
        FileNotFoundError("Input file not found."),
        ValueError("Invalid input data."),
        OSError("Output directory error."),
        TypeError("Invalid argument type."),
    ],
)
def test_cli_pipeline_error_returns_two(monkeypatch, caplog, exception):
    """Expected pipeline exceptions should return exit code two."""

    def fake_run_pipeline(**kwargs):
        raise exception

    monkeypatch.setattr(cli, "run_pipeline", fake_run_pipeline)

    with caplog.at_level(logging.ERROR, logger="scaffold_analysis"):
        exit_code = cli.main(["--input", "data/compounds.csv"])

    assert exit_code == 2
    assert "Pipeline execution failed:" in caplog.text


def test_cli_requires_input_argument():
    """The input argument should be mandatory."""
    with pytest.raises(SystemExit) as exc_info:
        cli.main([])

    assert exc_info.value.code == 2
