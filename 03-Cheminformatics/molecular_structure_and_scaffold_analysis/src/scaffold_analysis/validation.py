"""Input and output validation utilities for molecular compound datasets."""

import math
from collections import Counter
from numbers import Integral, Real
from typing import Any

import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors
from rdkit.Chem.Scaffolds import MurckoScaffold

from .io import ANALYSIS_COLUMNS


REQUIRED_COLUMNS = (
    "compound_id",
    "compound_name",
    "smiles",
)

COUNT_COLUMNS = (
    "atom_count",
    "bond_count",
    "ring_count",
    "aromatic_atom_count",
    "aromatic_bond_count",
    "carbon_count",
    "heteroatom_count",
)

VALID_SCAFFOLD_STATUSES = {
    "scaffold_found",
    "acyclic_no_scaffold",
}


def _validate_string_field(
    value: Any,
    field_name: str,
) -> str | None:
    """Return a validation error for a missing or invalid string field."""
    if not isinstance(value, str):
        return f"{field_name} must be a string."

    if not value.strip():
        return f"{field_name} cannot be empty."

    return None


def validate_compounds(
    compounds_df: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Validate required fields and SMILES in a compound dataset.

    Original input values are preserved. Each invalid record receives
    a list of all detected validation errors.

    Args:
        compounds_df: DataFrame containing compound records.

    Returns:
        A tuple containing:
            - valid_df: Records passing all input validation checks.
            - invalid_df: Invalid records with validation_errors.

    Raises:
        TypeError: If compounds_df is not a pandas DataFrame.
        ValueError: If required columns are missing.
    """
    if not isinstance(compounds_df, pd.DataFrame):
        raise TypeError("compounds_df must be a pandas DataFrame.")

    missing_columns = [
        column
        for column in REQUIRED_COLUMNS
        if column not in compounds_df.columns
    ]

    if missing_columns:
        raise ValueError(
            f"Missing required columns: {missing_columns}"
        )

    valid_records = []
    invalid_records = []

    for record in compounds_df.to_dict(orient="records"):
        errors = []

        for field_name in ("compound_id", "compound_name"):
            error = _validate_string_field(
                record[field_name],
                field_name,
            )

            if error is not None:
                errors.append(error)

        smiles_error = _validate_string_field(
            record["smiles"],
            "smiles",
        )

        if smiles_error is not None:
            errors.append(smiles_error)
        else:
            mol = Chem.MolFromSmiles(record["smiles"].strip())

            if mol is None:
                errors.append(
                    "smiles contains an invalid molecular structure."
                )

        if errors:
            invalid_record = record.copy()
            invalid_record["validation_errors"] = errors
            invalid_records.append(invalid_record)
        else:
            valid_records.append(record.copy())

    valid_df = pd.DataFrame(
        valid_records,
        columns=compounds_df.columns,
    )

    invalid_df = pd.DataFrame(
        invalid_records,
        columns=[
            *compounds_df.columns,
            "validation_errors",
        ],
    )

    return valid_df, invalid_df


def _validate_analysis_dataframe(
    analysis_df: pd.DataFrame,
) -> None:
    """Validate the type and schema of an analysis DataFrame."""
    if not isinstance(analysis_df, pd.DataFrame):
        raise TypeError("analysis_df must be a pandas DataFrame.")

    missing_columns = [
        column
        for column in ANALYSIS_COLUMNS
        if column not in analysis_df.columns
    ]

    if missing_columns:
        raise ValueError(
            f"Missing required analysis columns: {missing_columns}"
        )


def _is_non_negative_integer(value: Any) -> bool:
    """Return whether a value is a non-negative integer, excluding bool."""
    return (
        isinstance(value, Integral)
        and not isinstance(value, bool)
        and value >= 0
    )


def _is_valid_element_counts(value: Any) -> bool:
    """Check whether element_counts is a valid element-to-count mapping."""
    if not isinstance(value, dict):
        return False

    periodic_table = Chem.GetPeriodicTable()

    for symbol, count in value.items():
        if not isinstance(symbol, str) or not symbol:
            return False

        try:
            atomic_number = periodic_table.GetAtomicNumber(symbol)
        except (RuntimeError, ValueError):
            return False

        if atomic_number <= 0:
            return False

        if not _is_non_negative_integer(count):
            return False

    return True


def _build_validation_errors(
    records: list[dict[str, Any]],
) -> pd.DataFrame:
    """Build a standardized DataFrame containing invalid record errors."""
    return pd.DataFrame(
        records,
        columns=["compound_id", "validation_errors"],
    )


def validate_analysis_semantics(
    analysis_df: pd.DataFrame,
) -> pd.DataFrame:
    """Validate logical consistency of molecular analysis results.

    This function checks numerical values, element counts, scaffold
    status, and relationships between stored descriptors.

    The input DataFrame is never modified.

    Args:
        analysis_df: DataFrame containing molecular analysis results.

    Returns:
        A DataFrame containing compound IDs and lists of validation
        errors. An empty DataFrame indicates that all records passed.

    Raises:
        TypeError: If analysis_df is not a pandas DataFrame.
        ValueError: If required analysis columns are missing.
    """
    _validate_analysis_dataframe(analysis_df)

    invalid_records = []

    for record in analysis_df.to_dict(orient="records"):
        errors = []

        for column in COUNT_COLUMNS:
            if not _is_non_negative_integer(record[column]):
                errors.append(
                    f"{column} must be a non-negative integer."
                )

        molecular_weight = record["molecular_weight"]

        if (
            isinstance(molecular_weight, bool)
            or not isinstance(molecular_weight, Real)
            or not math.isfinite(float(molecular_weight))
            or molecular_weight <= 0
        ):
            errors.append(
                "molecular_weight must be a finite positive number."
            )

        element_counts = record["element_counts"]
        element_counts_valid = _is_valid_element_counts(
            element_counts
        )

        if not element_counts_valid:
            errors.append(
                "element_counts must be a valid mapping of element "
                "symbols to non-negative integer counts."
            )

        if element_counts_valid:
            atom_count = record["atom_count"]
            carbon_count = record["carbon_count"]
            heteroatom_count = record["heteroatom_count"]

            if _is_non_negative_integer(atom_count):
                if sum(element_counts.values()) != atom_count:
                    errors.append(
                        "element_counts must sum to atom_count."
                    )

            expected_carbon_count = element_counts.get("C", 0)

            if _is_non_negative_integer(carbon_count):
                if carbon_count != expected_carbon_count:
                    errors.append(
                        "carbon_count does not match element_counts."
                    )

            if (
                _is_non_negative_integer(atom_count)
                and _is_non_negative_integer(carbon_count)
                and _is_non_negative_integer(heteroatom_count)
            ):
                if heteroatom_count != atom_count - carbon_count:
                    errors.append(
                        "heteroatom_count must equal "
                        "atom_count minus carbon_count."
                    )

        scaffold_status = record["scaffold_status"]
        scaffold_smiles = record["scaffold_smiles"]

        if scaffold_status not in VALID_SCAFFOLD_STATUSES:
            errors.append(
                "scaffold_status must be either "
                "'scaffold_found' or 'acyclic_no_scaffold'."
            )

        elif scaffold_status == "acyclic_no_scaffold":
            if scaffold_smiles != "":
                errors.append(
                    "acyclic_no_scaffold requires an empty scaffold_smiles."
                )

            for column in COUNT_COLUMNS:
                if record[column] != 0:
                    errors.append(
                        f"acyclic_no_scaffold requires {column} to be zero."
                    )

            if element_counts_valid and element_counts != {}:
                errors.append(
                    "acyclic_no_scaffold requires empty element_counts."
                )

        elif scaffold_status == "scaffold_found":
            if (
                not isinstance(scaffold_smiles, str)
                or not scaffold_smiles.strip()
            ):
                errors.append(
                    "scaffold_found requires a non-empty scaffold_smiles."
                )

            if (
                _is_non_negative_integer(record["atom_count"])
                and record["atom_count"] == 0
            ):
                errors.append(
                    "scaffold_found requires a positive atom_count."
                )

            if (
                _is_non_negative_integer(record["ring_count"])
                and record["ring_count"] == 0
            ):
                errors.append(
                    "scaffold_found requires a positive ring_count."
                )

        if errors:
            invalid_records.append(
                {
                    "compound_id": record["compound_id"],
                    "validation_errors": errors,
                }
            )

    return _build_validation_errors(invalid_records)


def _calculate_independent_scaffold_descriptors(
    scaffold: Chem.Mol,
) -> dict[str, Any]:
    """Calculate scaffold descriptors independently of the core module."""
    atoms = list(scaffold.GetAtoms())
    bonds = list(scaffold.GetBonds())

    element_counts = dict(
        sorted(
            Counter(atom.GetSymbol() for atom in atoms).items()
        )
    )

    atom_count = scaffold.GetNumAtoms()
    carbon_count = element_counts.get("C", 0)

    return {
        "atom_count": atom_count,
        "bond_count": scaffold.GetNumBonds(),
        "ring_count": (
            scaffold.GetRingInfo().NumRings()
            if atom_count
            else 0
        ),
        "aromatic_atom_count": sum(
            atom.GetIsAromatic() for atom in atoms
        ),
        "aromatic_bond_count": sum(
            bond.GetIsAromatic() for bond in bonds
        ),
        "carbon_count": carbon_count,
        "heteroatom_count": atom_count - carbon_count,
        "element_counts": element_counts,
    }


def cross_validate_scaffold_structures(
    analysis_df: pd.DataFrame,
) -> pd.DataFrame:
    """Cross-validate stored results against structures reconstructed by RDKit.

    For each record, this function:
        - Recalculates molecular weight from the original SMILES.
        - Re-extracts the Bemis-Murcko scaffold from the original molecule.
        - Reconstructs the stored scaffold from scaffold_smiles.
        - Compares the stored scaffold with the independently extracted one.
        - Recalculates scaffold descriptors and compares them with
          the stored values.

    Descriptor calculations are implemented independently of core.py
    to reduce the risk of common-mode validation errors.

    The input DataFrame is never modified.

    Args:
        analysis_df: DataFrame containing molecular analysis results.

    Returns:
        A DataFrame containing compound IDs and lists of structural
        validation errors. An empty DataFrame indicates that all
        records passed.

    Raises:
        TypeError: If analysis_df is not a pandas DataFrame.
        ValueError: If required analysis columns are missing.
    """
    _validate_analysis_dataframe(analysis_df)

    invalid_records = []

    for record in analysis_df.to_dict(orient="records"):
        errors = []

        original_smiles = record["smiles"]
        original_mol = None

        if not isinstance(original_smiles, str) or not original_smiles.strip():
            errors.append(
                "smiles must be a non-empty string for structural validation."
            )
        else:
            original_mol = Chem.MolFromSmiles(
                original_smiles.strip()
            )

            if original_mol is None:
                errors.append(
                    "smiles could not be reconstructed by RDKit."
                )

        if original_mol is not None:
            expected_molecular_weight = float(
                Descriptors.MolWt(original_mol)
            )
            stored_molecular_weight = record["molecular_weight"]

            if (
                isinstance(stored_molecular_weight, bool)
                or not isinstance(stored_molecular_weight, Real)
                or not math.isfinite(float(stored_molecular_weight))
                or not math.isclose(
                    float(stored_molecular_weight),
                    expected_molecular_weight,
                    rel_tol=1e-9,
                    abs_tol=1e-6,
                )
            ):
                errors.append(
                    "molecular_weight does not match the original smiles."
                )

            expected_scaffold = MurckoScaffold.GetScaffoldForMol(
                original_mol
            )
            expected_scaffold_smiles = Chem.MolToSmiles(
                expected_scaffold,
                canonical=True,
            )

            stored_scaffold_smiles = record["scaffold_smiles"]

            if not isinstance(stored_scaffold_smiles, str):
                errors.append(
                    "scaffold_smiles must be a string."
                )
                reconstructed_scaffold = None

            elif not stored_scaffold_smiles.strip():
                reconstructed_scaffold = Chem.Mol()

            else:
                reconstructed_scaffold = Chem.MolFromSmiles(
                    stored_scaffold_smiles
                )

                if reconstructed_scaffold is None:
                    errors.append(
                        "scaffold_smiles contains an invalid molecular structure."
                    )

            if reconstructed_scaffold is not None:
                reconstructed_scaffold_smiles = Chem.MolToSmiles(
                    reconstructed_scaffold,
                    canonical=True,
                )

                if (
                    reconstructed_scaffold_smiles
                    != expected_scaffold_smiles
                ):
                    errors.append(
                        "scaffold_smiles does not match the "
                        "Bemis-Murcko scaffold extracted from smiles."
                    )

                reconstructed_descriptors = (
                    _calculate_independent_scaffold_descriptors(
                        reconstructed_scaffold
                    )
                )

                for column in COUNT_COLUMNS:
                    if (
                        record[column]
                        != reconstructed_descriptors[column]
                    ):
                        errors.append(
                            f"{column} does not match the reconstructed scaffold."
                        )

                if (
                    record["element_counts"]
                    != reconstructed_descriptors["element_counts"]
                ):
                    errors.append(
                        "element_counts does not match the reconstructed scaffold."
                    )

        if errors:
            invalid_records.append(
                {
                    "compound_id": record["compound_id"],
                    "validation_errors": errors,
                }
            )

    return _build_validation_errors(invalid_records)
