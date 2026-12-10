"""Orchestration pipeline for molecular structure and scaffold analysis."""

from pathlib import Path
from typing import Any

import pandas as pd

from .core import analyze_compound, group_scaffolds
from .io import (
    ANALYSIS_COLUMNS,
    INVALID_COLUMNS,
    OUTPUT_FILENAMES,
    identify_duplicate_ids,
    load_compounds,
    write_outputs,
)
from .validation import (
    cross_validate_scaffold_structures,
    validate_analysis_semantics,
    validate_compounds,
)


def _merge_rejection_records(
    invalid_records: list[dict[str, Any]],
) -> pd.DataFrame:
    """Build a standardized DataFrame of rejected input records."""
    records = []

    for record in invalid_records:
        records.append(
            {
                "compound_id": record.get("compound_id", ""),
                "compound_name": record.get("compound_name", ""),
                "smiles": record.get("smiles", ""),
                "rejection_reasons": record["rejection_reasons"],
            }
        )

    return pd.DataFrame(records, columns=INVALID_COLUMNS)


def _collect_invalid_records(
    invalid_df: pd.DataFrame,
    duplicate_df: pd.DataFrame,
) -> pd.DataFrame:
    """Combine validation failures and duplicate-ID rejections."""
    invalid_records: list[dict[str, Any]] = []

    for record in invalid_df.to_dict(orient="records"):
        invalid_records.append(
            {
                **record,
                "rejection_reasons": list(
                    record["validation_errors"]
                ),
            }
        )

    duplicate_valid_df, duplicate_invalid_df = validate_compounds(
        duplicate_df
    )

    for record in duplicate_valid_df.to_dict(orient="records"):
        invalid_records.append(
            {
                **record,
                "rejection_reasons": ["duplicate_id"],
            }
        )

    for record in duplicate_invalid_df.to_dict(orient="records"):
        invalid_records.append(
            {
                **record,
                "rejection_reasons": [
                    "duplicate_id",
                    *record["validation_errors"],
                ],
            }
        )

    return _merge_rejection_records(invalid_records)


def _build_validation_report(
    input_count: int,
    valid_count: int,
    invalid_count: int,
    duplicate_count: int,
    semantic_errors: pd.DataFrame,
    structural_errors: pd.DataFrame,
) -> dict[str, Any]:
    """Build a JSON-serializable summary of pipeline execution."""
    semantic_passed = semantic_errors.empty
    structural_passed = structural_errors.empty

    return {
        "input_count": input_count,
        "valid_compound_count": valid_count,
        "invalid_compound_count": invalid_count,
        "duplicate_id_record_count": duplicate_count,
        "analysis_record_count": valid_count,
        "validation": {
            "semantic_validation": {
                "passed": semantic_passed,
                "error_count": len(semantic_errors),
                "errors": semantic_errors.to_dict(orient="records"),
            },
            "structural_cross_validation": {
                "passed": structural_passed,
                "error_count": len(structural_errors),
                "errors": structural_errors.to_dict(orient="records"),
            },
        },
        "overall_validation_passed": (
            semantic_passed and structural_passed
        ),
    }


def run_pipeline(
    input_path: str | Path,
    output_dir: str | Path,
) -> dict[str, Any]:
    """Run the complete molecular scaffold analysis workflow.

    The pipeline loads compounds, identifies duplicate IDs, validates
    input structures, analyzes valid compounds, groups scaffolds,
    validates the generated analysis, and writes output files.

    Output files and the validation report are written even if semantic
    or structural validation fails. The report records the validation
    status and associated errors for inspection.

    Args:
        input_path: Path to the input compounds CSV file.
        output_dir: Directory where output files will be written.

    Returns:
        Dictionary containing analysis DataFrames, validation results,
        the validation report, and output file paths.

    Raises:
        TypeError: If an input argument has an unsupported type.
        ValueError: If the input or output schema is invalid.
        OSError: If reading or writing files fails.
    """
    compounds_df = load_compounds(input_path)

    unique_df, duplicate_df = identify_duplicate_ids(
        compounds_df
    )

    valid_df, invalid_df = validate_compounds(unique_df)

    rejected_df = _collect_invalid_records(
        invalid_df,
        duplicate_df,
    )

    analysis_records = [
        analyze_compound(
            compound_id=record["compound_id"],
            compound_name=record["compound_name"],
            smiles=record["smiles"],
        )
        for record in valid_df.to_dict(orient="records")
    ]

    analysis_df = pd.DataFrame(
        analysis_records,
        columns=ANALYSIS_COLUMNS,
    )

    scaffold_groups_df = group_scaffolds(analysis_df)

    semantic_errors = validate_analysis_semantics(
        analysis_df
    )

    structural_errors = cross_validate_scaffold_structures(
        analysis_df
    )

    validation_report = _build_validation_report(
        input_count=len(compounds_df),
        valid_count=len(valid_df),
        invalid_count=len(rejected_df),
        duplicate_count=len(duplicate_df),
        semantic_errors=semantic_errors,
        structural_errors=structural_errors,
    )

    write_outputs(
        analysis_df=analysis_df,
        scaffold_groups_df=scaffold_groups_df,
        invalid_df=rejected_df,
        validation_report=validation_report,
        output_dir=output_dir,
    )

    destination = Path(output_dir)

    output_paths = {
        filename: destination / filename
        for filename in OUTPUT_FILENAMES
    }

    return {
        "analysis_df": analysis_df,
        "scaffold_groups_df": scaffold_groups_df,
        "invalid_df": rejected_df,
        "semantic_errors": semantic_errors,
        "structural_errors": structural_errors,
        "validation_report": validation_report,
        "output_paths": output_paths,
    }
