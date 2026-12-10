"""Tests for semantic and structural validation of analysis outputs."""

import pandas as pd
import pytest
from rdkit import Chem
from rdkit.Chem import Descriptors
from rdkit.Chem.Scaffolds import MurckoScaffold


ANALYSIS_COLUMNS = [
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
]


def make_analysis_record(smiles, compound_id="TEST001", compound_name="Test"):
    """Build a valid analysis record directly from an input SMILES."""
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None

    scaffold = MurckoScaffold.GetScaffoldForMol(mol)
    atoms = list(scaffold.GetAtoms())
    bonds = list(scaffold.GetBonds())

    element_counts = {}
    for atom in atoms:
        symbol = atom.GetSymbol()
        element_counts[symbol] = element_counts.get(symbol, 0) + 1

    atom_count = scaffold.GetNumAtoms()
    carbon_count = element_counts.get("C", 0)

    scaffold_status = (
        "acyclic_no_scaffold"
        if atom_count == 0
        else "scaffold_found"
    )

    return {
        "compound_id": compound_id,
        "compound_name": compound_name,
        "smiles": smiles,
        "molecular_weight": float(Descriptors.MolWt(mol)),
        "scaffold_status": scaffold_status,
        "scaffold_smiles": Chem.MolToSmiles(scaffold),
        "atom_count": atom_count,
        "bond_count": scaffold.GetNumBonds(),
        "ring_count": scaffold.GetRingInfo().NumRings() if atom_count else 0,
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


def make_analysis_df(smiles="CC(=O)Oc1ccccc1C(=O)O"):
    """Build a one-record analysis DataFrame."""
    return pd.DataFrame(
        [make_analysis_record(smiles)],
        columns=ANALYSIS_COLUMNS,
    )


def assert_invalid_record(result, expected_error):
    """Assert that a validation result contains the expected error."""
    assert isinstance(result, pd.DataFrame)
    assert len(result) == 1
    assert "validation_errors" in result.columns

    errors = result.iloc[0]["validation_errors"]
    assert any(expected_error in error for error in errors)


# ---------------------------------------------------------------------
# Semantic validation
# ---------------------------------------------------------------------


def test_semantic_validation_accepts_valid_acyclic_compound():
    """A valid acyclic compound should pass semantic validation."""
    from scaffold_analysis.validation import validate_analysis_semantics

    analysis_df = make_analysis_df("CCO")

    invalid_df = validate_analysis_semantics(analysis_df)

    assert invalid_df.empty


def test_semantic_validation_accepts_valid_scaffold():
    """A valid aromatic scaffold should pass semantic validation."""
    from scaffold_analysis.validation import validate_analysis_semantics

    analysis_df = make_analysis_df()

    invalid_df = validate_analysis_semantics(analysis_df)

    assert invalid_df.empty


def test_semantic_validation_rejects_inconsistent_atom_count():
    """Element counts must sum to the total atom count."""
    from scaffold_analysis.validation import validate_analysis_semantics

    analysis_df = make_analysis_df()
    analysis_df.loc[0, "atom_count"] = 7

    invalid_df = validate_analysis_semantics(analysis_df)

    assert_invalid_record(invalid_df, "atom_count")


def test_semantic_validation_rejects_inconsistent_carbon_count():
    """Carbon count must match the carbon entry in element_counts."""
    from scaffold_analysis.validation import validate_analysis_semantics

    analysis_df = make_analysis_df()
    analysis_df.loc[0, "carbon_count"] = 5

    invalid_df = validate_analysis_semantics(analysis_df)

    assert_invalid_record(invalid_df, "carbon_count")


def test_semantic_validation_rejects_inconsistent_heteroatom_count():
    """Heteroatom count must equal atom count minus carbon count."""
    from scaffold_analysis.validation import validate_analysis_semantics

    analysis_df = make_analysis_df()
    analysis_df.loc[0, "heteroatom_count"] = 1

    invalid_df = validate_analysis_semantics(analysis_df)

    assert_invalid_record(invalid_df, "heteroatom_count")


@pytest.mark.parametrize(
    "invalid_element_counts",
    [
        None,
        [],
        {"C": -1},
        {"C": 2.5},
        {"C": True},
        {"Carbon": 6},
    ],
)
def test_semantic_validation_rejects_invalid_element_counts(
    invalid_element_counts,
):
    """Element counts must be a valid element-to-count dictionary."""
    from scaffold_analysis.validation import validate_analysis_semantics

    analysis_df = make_analysis_df()
    analysis_df.at[0, "element_counts"] = invalid_element_counts

    invalid_df = validate_analysis_semantics(analysis_df)

    assert_invalid_record(invalid_df, "element_counts")


@pytest.mark.parametrize(
    "column, invalid_value",
    [
        ("atom_count", -1),
        ("bond_count", -1),
        ("ring_count", -1),
        ("aromatic_atom_count", -1),
        ("aromatic_bond_count", -1),
        ("carbon_count", -1),
        ("heteroatom_count", -1),
        ("atom_count", 2.5),
        ("atom_count", True),
    ],
)
def test_semantic_validation_rejects_invalid_structural_counts(
    column,
    invalid_value,
):
    """Structural counts must be non-negative integers, not booleans."""
    from scaffold_analysis.validation import validate_analysis_semantics

    analysis_df = make_analysis_df()
    analysis_df[column] = analysis_df[column].astype(object)
    analysis_df.at[0, column] = invalid_value

    invalid_df = validate_analysis_semantics(analysis_df)

    assert_invalid_record(invalid_df, column)


@pytest.mark.parametrize(
    "invalid_weight",
    [0, -1, float("nan"), float("inf"), "invalid"],
)
def test_semantic_validation_rejects_invalid_molecular_weight(
    invalid_weight,
):
    """Molecular weight must be finite and positive."""
    from scaffold_analysis.validation import validate_analysis_semantics

    analysis_df = make_analysis_df()
    analysis_df["molecular_weight"] = (
        analysis_df["molecular_weight"].astype(object)
    )
    analysis_df.at[0, "molecular_weight"] = invalid_weight

    invalid_df = validate_analysis_semantics(analysis_df)

    assert_invalid_record(invalid_df, "molecular_weight")


def test_semantic_validation_rejects_unknown_scaffold_status():
    """Only the two defined scaffold statuses are allowed."""
    from scaffold_analysis.validation import validate_analysis_semantics

    analysis_df = make_analysis_df()
    analysis_df.loc[0, "scaffold_status"] = "unknown"

    invalid_df = validate_analysis_semantics(analysis_df)

    assert_invalid_record(invalid_df, "scaffold_status")


def test_semantic_validation_rejects_acyclic_record_with_scaffold():
    """Acyclic records must not contain scaffold descriptors."""
    from scaffold_analysis.validation import validate_analysis_semantics

    analysis_df = make_analysis_df("CCO")
    analysis_df.loc[0, "atom_count"] = 1

    invalid_df = validate_analysis_semantics(analysis_df)

    assert_invalid_record(invalid_df, "acyclic_no_scaffold")


def test_semantic_validation_rejects_scaffold_record_without_smiles():
    """A record with a scaffold must have non-empty scaffold SMILES."""
    from scaffold_analysis.validation import validate_analysis_semantics

    analysis_df = make_analysis_df()
    analysis_df.loc[0, "scaffold_smiles"] = ""

    invalid_df = validate_analysis_semantics(analysis_df)

    assert_invalid_record(invalid_df, "scaffold_smiles")


def test_semantic_validation_rejects_missing_columns():
    """Missing analysis columns should raise ValueError."""
    from scaffold_analysis.validation import validate_analysis_semantics

    analysis_df = make_analysis_df().drop(columns=["atom_count"])

    with pytest.raises(ValueError, match="atom_count"):
        validate_analysis_semantics(analysis_df)


def test_semantic_validation_rejects_non_dataframe_input():
    """Non-DataFrame input should raise TypeError."""
    from scaffold_analysis.validation import validate_analysis_semantics

    with pytest.raises(TypeError, match="pandas DataFrame"):
        validate_analysis_semantics([])


def test_semantic_validation_handles_empty_dataframe():
    """An empty DataFrame with the complete schema should pass."""
    from scaffold_analysis.validation import validate_analysis_semantics

    analysis_df = pd.DataFrame(columns=ANALYSIS_COLUMNS)

    invalid_df = validate_analysis_semantics(analysis_df)

    assert invalid_df.empty
    assert list(invalid_df.columns) == [
        "compound_id",
        "validation_errors",
    ]


def test_semantic_validation_does_not_modify_input():
    """Validation must not modify the original DataFrame."""
    from scaffold_analysis.validation import validate_analysis_semantics

    analysis_df = make_analysis_df()
    original_df = analysis_df.copy(deep=True)

    validate_analysis_semantics(analysis_df)

    pd.testing.assert_frame_equal(analysis_df, original_df)


# ---------------------------------------------------------------------
# Structural cross-validation
# ---------------------------------------------------------------------


def test_structural_validation_accepts_valid_scaffold():
    """A valid benzene scaffold should pass structural validation."""
    from scaffold_analysis.validation import cross_validate_scaffold_structures

    analysis_df = make_analysis_df()

    invalid_df = cross_validate_scaffold_structures(analysis_df)

    assert invalid_df.empty


def test_structural_validation_accepts_acyclic_compound():
    """An acyclic compound should pass structural validation."""
    from scaffold_analysis.validation import cross_validate_scaffold_structures

    analysis_df = make_analysis_df("CCO")

    invalid_df = cross_validate_scaffold_structures(analysis_df)

    assert invalid_df.empty


def test_structural_validation_rejects_invalid_scaffold_smiles():
    """An invalid scaffold SMILES must be reported."""
    from scaffold_analysis.validation import cross_validate_scaffold_structures

    analysis_df = make_analysis_df()
    analysis_df.loc[0, "scaffold_smiles"] = "C1CC"

    invalid_df = cross_validate_scaffold_structures(analysis_df)

    assert_invalid_record(invalid_df, "scaffold_smiles")


def test_structural_validation_rejects_incorrect_atom_count():
    """Stored atom count must match the reconstructed scaffold."""
    from scaffold_analysis.validation import cross_validate_scaffold_structures

    analysis_df = make_analysis_df()
    analysis_df.loc[0, "atom_count"] = 10

    invalid_df = cross_validate_scaffold_structures(analysis_df)

    assert_invalid_record(invalid_df, "atom_count")


def test_structural_validation_rejects_incorrect_bond_count():
    """Stored bond count must match the reconstructed scaffold."""
    from scaffold_analysis.validation import cross_validate_scaffold_structures

    analysis_df = make_analysis_df()
    analysis_df.loc[0, "bond_count"] = 10

    invalid_df = cross_validate_scaffold_structures(analysis_df)

    assert_invalid_record(invalid_df, "bond_count")


def test_structural_validation_rejects_incorrect_ring_count():
    """Stored ring count must match the reconstructed scaffold."""
    from scaffold_analysis.validation import cross_validate_scaffold_structures

    analysis_df = make_analysis_df()
    analysis_df.loc[0, "ring_count"] = 2

    invalid_df = cross_validate_scaffold_structures(analysis_df)

    assert_invalid_record(invalid_df, "ring_count")


def test_structural_validation_rejects_incorrect_aromatic_counts():
    """Stored aromatic counts must match the reconstructed scaffold."""
    from scaffold_analysis.validation import cross_validate_scaffold_structures

    analysis_df = make_analysis_df()
    analysis_df.loc[0, "aromatic_atom_count"] = 0

    invalid_df = cross_validate_scaffold_structures(analysis_df)

    assert_invalid_record(invalid_df, "aromatic_atom_count")


def test_structural_validation_rejects_incorrect_element_counts():
    """Stored element counts must match the reconstructed scaffold."""
    from scaffold_analysis.validation import cross_validate_scaffold_structures

    analysis_df = make_analysis_df()
    analysis_df.at[0, "element_counts"] = {"C": 5}

    invalid_df = cross_validate_scaffold_structures(analysis_df)

    assert_invalid_record(invalid_df, "element_counts")


def test_structural_validation_rejects_incorrect_molecular_weight():
    """Stored molecular weight must match the original molecule."""
    from scaffold_analysis.validation import cross_validate_scaffold_structures

    analysis_df = make_analysis_df()
    analysis_df.loc[0, "molecular_weight"] = 999.0

    invalid_df = cross_validate_scaffold_structures(analysis_df)

    assert_invalid_record(invalid_df, "molecular_weight")


def test_structural_validation_rejects_missing_columns():
    """Missing analysis columns should raise ValueError."""
    from scaffold_analysis.validation import cross_validate_scaffold_structures

    analysis_df = make_analysis_df().drop(columns=["scaffold_smiles"])

    with pytest.raises(ValueError, match="scaffold_smiles"):
        cross_validate_scaffold_structures(analysis_df)


def test_structural_validation_rejects_non_dataframe_input():
    """Non-DataFrame input should raise TypeError."""
    from scaffold_analysis.validation import cross_validate_scaffold_structures

    with pytest.raises(TypeError, match="pandas DataFrame"):
        cross_validate_scaffold_structures(None)


def test_structural_validation_handles_empty_dataframe():
    """An empty DataFrame with the complete schema should pass."""
    from scaffold_analysis.validation import cross_validate_scaffold_structures

    analysis_df = pd.DataFrame(columns=ANALYSIS_COLUMNS)

    invalid_df = cross_validate_scaffold_structures(analysis_df)

    assert invalid_df.empty
    assert list(invalid_df.columns) == [
        "compound_id",
        "validation_errors",
    ]


def test_structural_validation_does_not_modify_input():
    """Structural validation must not modify the original DataFrame."""
    from scaffold_analysis.validation import cross_validate_scaffold_structures

    analysis_df = make_analysis_df()
    original_df = analysis_df.copy(deep=True)

    cross_validate_scaffold_structures(analysis_df)

    pd.testing.assert_frame_equal(analysis_df, original_df)


@pytest.mark.parametrize(
    "invalid_element_counts",
    [
        {"": 1},
        {1: 1},
    ],
)
def test_semantic_validation_rejects_invalid_element_symbols(
    invalid_element_counts,
):
    """Element symbols must be non-empty strings."""
    from scaffold_analysis.validation import validate_analysis_semantics

    analysis_df = make_analysis_df()
    analysis_df.at[0, "element_counts"] = invalid_element_counts

    invalid_df = validate_analysis_semantics(analysis_df)

    assert_invalid_record(invalid_df, "element_counts")


def test_semantic_validation_rejects_nonempty_acyclic_element_counts():
    """Acyclic records must have empty element counts."""
    from scaffold_analysis.validation import validate_analysis_semantics

    analysis_df = make_analysis_df("CCO")
    analysis_df.at[0, "element_counts"] = {"C": 1}

    invalid_df = validate_analysis_semantics(analysis_df)

    assert_invalid_record(invalid_df, "empty element_counts")


@pytest.mark.parametrize(
    "column",
    ["atom_count", "ring_count"],
)
def test_semantic_validation_rejects_zero_scaffold_counts(column):
    """A scaffold_found record must have positive atom and ring counts."""
    from scaffold_analysis.validation import validate_analysis_semantics

    analysis_df = make_analysis_df()
    analysis_df[column] = 0

    invalid_df = validate_analysis_semantics(analysis_df)

    assert_invalid_record(invalid_df, column)


@pytest.mark.parametrize("symbol", ["Xx", "*"])
def test_semantic_validation_rejects_unknown_element_symbol(symbol):
    """Unknown symbols and zero-atomic-number symbols must be rejected."""
    from scaffold_analysis.validation import validate_analysis_semantics

    analysis_df = make_analysis_df()
    analysis_df.at[0, "element_counts"] = {symbol: 6}

    invalid_df = validate_analysis_semantics(analysis_df)

    assert_invalid_record(invalid_df, "element_counts")


def test_semantic_validation_rejects_nonempty_acyclic_scaffold_smiles():
    """Acyclic records must have an empty scaffold SMILES."""
    from scaffold_analysis.validation import validate_analysis_semantics

    analysis_df = make_analysis_df("CCO")
    analysis_df.loc[0, "scaffold_smiles"] = "C"

    invalid_df = validate_analysis_semantics(analysis_df)

    assert_invalid_record(invalid_df, "empty scaffold_smiles")


@pytest.mark.parametrize(
    "invalid_smiles",
    ["", "not_a_valid_smiles"],
)
def test_structural_validation_rejects_invalid_original_smiles(
    invalid_smiles,
):
    """Structural validation must reject empty or invalid original SMILES."""
    from scaffold_analysis.validation import cross_validate_scaffold_structures

    analysis_df = make_analysis_df()
    analysis_df.loc[0, "smiles"] = invalid_smiles

    invalid_df = cross_validate_scaffold_structures(analysis_df)

    assert len(invalid_df) == 1


def test_structural_validation_rejects_non_string_scaffold_smiles():
    """Stored scaffold SMILES must be a string."""
    from scaffold_analysis.validation import cross_validate_scaffold_structures

    analysis_df = make_analysis_df()
    analysis_df.at[0, "scaffold_smiles"] = None

    invalid_df = cross_validate_scaffold_structures(analysis_df)

    assert_invalid_record(invalid_df, "scaffold_smiles")


def test_structural_validation_rejects_mismatched_scaffold_structure():
    """Stored scaffold must match the scaffold extracted from original SMILES."""
    from scaffold_analysis.validation import cross_validate_scaffold_structures

    analysis_df = make_analysis_df()
    analysis_df.loc[0, "scaffold_smiles"] = "c1ccncc1"

    invalid_df = cross_validate_scaffold_structures(analysis_df)

    assert_invalid_record(invalid_df, "Bemis-Murcko scaffold")
