"""Input and output utilities for molecular scaffold analysis."""

import json
import os
import tempfile
from pathlib import Path
from typing import Any

import pandas as pd


REQUIRED_COLUMNS = (
    "compound_id",
    "compound_name",
    "smiles",
)

ANALYSIS_COLUMNS = (
    "compound_id",
    "compound_name",
    "smiles",
    "molecular_weight",
    "scaffold_status",
    "scaffold_smiles",
    "atom_count",
    "bond_count",
    "ring_count",
    "aromatic_atom_count",
    "aromatic_bond_count",
    "carbon_count",
    "heteroatom_count",
    "element_counts",
)

SCAFFOLD_GROUP_COLUMNS = (
    "scaffold_smiles",
    "compound_count",
    "compound_ids",
    "compound_names",
)

INVALID_COLUMNS = (
    "compound_id",
    "compound_name",
    "smiles",
    "rejection_reasons",
)

OUTPUT_FILENAMES = (
    "scaffold_analysis.csv",
    "scaffold_groups.csv",
    "invalid_compounds.csv",
    "validation_report.json",
)


def load_compounds(
    input_path: str | Path,
) -> pd.DataFrame:
    """Load compound records from a CSV file.

    Required molecular data fields are read as strings to preserve
    identifiers, names, and SMILES exactly as represented in the CSV.

    Empty fields are preserved as empty strings so that missing-value
    validation can be handled explicitly by the validation module.

    Args:
        input_path: Path to the input CSV file.

    Returns:
        A DataFrame containing the loaded compound records.

    Raises:
        TypeError: If input_path is not a string or Path.
        ValueError: If the path is empty or required columns are missing.
        FileNotFoundError: If the input file does not exist.
        IsADirectoryError: If the input path points to a directory.
        pd.errors.EmptyDataError: If the CSV file is empty.
        pd.errors.ParserError: If the CSV structure cannot be parsed.
    """
    if not isinstance(input_path, (str, Path)):
        raise TypeError("input_path must be a string or pathlib.Path.")

    if isinstance(input_path, str) and not input_path.strip():
        raise ValueError("input_path cannot be empty.")

    path = Path(input_path)

    if not path.exists():
        raise FileNotFoundError(f"Input file not found: {path}")

    if not path.is_file():
        raise IsADirectoryError(f"Input path is not a file: {path}")

    compounds_df = pd.read_csv(
        path,
        dtype={
            "compound_id": str,
            "compound_name": str,
            "smiles": str,
        },
        keep_default_na=False,
    )

    missing_columns = [
        column
        for column in REQUIRED_COLUMNS
        if column not in compounds_df.columns
    ]

    if missing_columns:
        raise ValueError(
            f"Missing required columns: {missing_columns}"
        )

    return compounds_df


def identify_duplicate_ids(
    compounds_df: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Separate records with unique and duplicate compound IDs.

    Leading and trailing whitespace is ignored when comparing string IDs,
    but original values are preserved in the returned DataFrames.

    Missing IDs and empty or whitespace-only strings are excluded from
    duplicate detection and remain in valid_df for separate validation.

    All records sharing a duplicated, non-missing ID are classified
    as duplicates.

    Args:
        compounds_df: DataFrame containing a compound_id column.

    Returns:
        A tuple containing:
            - valid_df: Records without duplicated non-empty IDs.
            - duplicate_df: All records with duplicated non-empty IDs.

    Raises:
        TypeError: If compounds_df is not a pandas DataFrame.
        ValueError: If the compound_id column is missing.
    """
    if not isinstance(compounds_df, pd.DataFrame):
        raise TypeError("compounds_df must be a pandas DataFrame.")

    if "compound_id" not in compounds_df.columns:
        raise ValueError(
            "Missing required column: 'compound_id'."
        )

    compound_ids = compounds_df["compound_id"]

    normalized_ids = compound_ids.map(
        lambda value: value.strip()
        if isinstance(value, str)
        else value
    )

    eligible_ids = pd.Series(
        [
            pd.notna(value)
            and (not isinstance(value, str) or bool(value))
            for value in normalized_ids
        ],
        index=compounds_df.index,
        dtype=bool,
    )

    duplicate_mask = (
        eligible_ids
        & normalized_ids.duplicated(keep=False)
    )

    valid_df = compounds_df.loc[~duplicate_mask].copy()
    duplicate_df = compounds_df.loc[duplicate_mask].copy()

    return valid_df, duplicate_df


def _validate_output_dataframe(
    dataframe: pd.DataFrame,
    expected_columns: tuple[str, ...],
    argument_name: str,
) -> None:
    """Validate an output DataFrame and its exact column schema."""
    if not isinstance(dataframe, pd.DataFrame):
        raise TypeError(f"{argument_name} must be a pandas DataFrame.")

    actual_columns = list(dataframe.columns)
    expected = list(expected_columns)

    if actual_columns != expected:
        raise ValueError(
            f"{argument_name} must have exactly these columns "
            f"in this order: {expected}. "
            f"Received: {actual_columns}."
        )


def _serialize_json_column(
    dataframe: pd.DataFrame,
    column_name: str,
) -> None:
    """Serialize a DataFrame column as deterministic JSON strings."""
    dataframe[column_name] = dataframe[column_name].map(
        lambda value: json.dumps(
            value,
            ensure_ascii=False,
            sort_keys=True,
            allow_nan=False,
        )
    )


def write_outputs(
    analysis_df: pd.DataFrame,
    scaffold_groups_df: pd.DataFrame,
    invalid_df: pd.DataFrame,
    validation_report: dict[str, Any],
    output_dir: str | Path,
) -> None:
    """Write all scaffold analysis outputs to an output directory.

    Structured DataFrame fields are serialized as JSON strings.
    Files are first written to a temporary directory. Existing output
    files are backed up during replacement and restored if replacement
    fails.

    This provides best-effort recovery across multiple output files;
    it does not guarantee a fully atomic multi-file transaction.

    Args:
        analysis_df: Molecular and scaffold analysis records.
        scaffold_groups_df: Compounds grouped by scaffold.
        invalid_df: Rejected input records and their rejection reasons.
        validation_report: JSON-serializable pipeline summary.
        output_dir: Destination directory for output files.

    Raises:
        TypeError: If an argument has an unsupported type.
        ValueError: If an output schema or JSON value is invalid.
        OSError: If directory creation or file writing fails.
    """
    _validate_output_dataframe(
        analysis_df,
        ANALYSIS_COLUMNS,
        "analysis_df",
    )
    _validate_output_dataframe(
        scaffold_groups_df,
        SCAFFOLD_GROUP_COLUMNS,
        "scaffold_groups_df",
    )
    _validate_output_dataframe(
        invalid_df,
        INVALID_COLUMNS,
        "invalid_df",
    )

    if not isinstance(validation_report, dict):
        raise TypeError("validation_report must be a dictionary.")

    if not isinstance(output_dir, (str, Path)):
        raise TypeError("output_dir must be a string or pathlib.Path.")

    if isinstance(output_dir, str) and not output_dir.strip():
        raise ValueError("output_dir cannot be empty.")

    destination = Path(output_dir)

    if destination.exists() and not destination.is_dir():
        raise NotADirectoryError(
            f"Output path is not a directory: {destination}"
        )

    # Work on copies to avoid modifying the caller's DataFrames.
    analysis_output = analysis_df.copy(deep=True)
    groups_output = scaffold_groups_df.copy(deep=True)
    invalid_output = invalid_df.copy(deep=True)

    _serialize_json_column(analysis_output, "element_counts")
    _serialize_json_column(groups_output, "compound_ids")
    _serialize_json_column(groups_output, "compound_names")
    _serialize_json_column(invalid_output, "rejection_reasons")

    # Validate the report before creating or modifying output files.
    report_json = json.dumps(
        validation_report,
        ensure_ascii=False,
        sort_keys=True,
        indent=2,
        allow_nan=False,
    )

    destination.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory(
        prefix=".scaffold-analysis-",
        dir=destination,
    ) as temporary_directory:
        temporary_path = Path(temporary_directory)
        staging_path = temporary_path / "staging"
        backup_path = temporary_path / "backup"

        staging_path.mkdir()
        backup_path.mkdir()

        # Prepare every output before replacing existing files.
        analysis_output.to_csv(
            staging_path / OUTPUT_FILENAMES[0],
            index=False,
            encoding="utf-8",
        )
        groups_output.to_csv(
            staging_path / OUTPUT_FILENAMES[1],
            index=False,
            encoding="utf-8",
        )
        invalid_output.to_csv(
            staging_path / OUTPUT_FILENAMES[2],
            index=False,
            encoding="utf-8",
        )

        with (staging_path / OUTPUT_FILENAMES[3]).open(
            "w",
            encoding="utf-8",
            newline="\n",
        ) as report_file:
            report_file.write(report_json)
            report_file.write("\n")

        backups: dict[str, Path] = {}
        installed_files: list[str] = []

        try:
            for filename in OUTPUT_FILENAMES:
                target = destination / filename
                staged_file = staging_path / filename

                if target.exists():
                    if not target.is_file():
                        raise IsADirectoryError(
                            f"Output target is not a file: {target}"
                        )

                    backup_file = backup_path / filename
                    os.replace(target, backup_file)
                    backups[filename] = backup_file

                os.replace(staged_file, target)
                installed_files.append(filename)

        except Exception:
            # Remove newly installed files before restoring previous ones.
            for filename in installed_files:
                target = destination / filename
                if target.exists():
                    target.unlink()

            for filename, backup_file in backups.items():
                if backup_file.exists():
                    os.replace(
                        backup_file,
                        destination / filename,
                    )

            raise
