"""Tests for core molecular analysis functions."""

import pytest
from rdkit import Chem

from scaffold_analysis.core import (
    analyze_compound,
    calculate_molecular_weight,
    calculate_scaffold_descriptors,
    extract_scaffold,
    group_scaffolds,
    parse_smiles,
)


def test_parse_smiles_returns_rdkit_molecule():
    """Valid SMILES should produce an RDKit molecule."""
    mol = parse_smiles("CCO")

    assert isinstance(mol, Chem.Mol)
    assert mol.GetNumAtoms() == 3


def test_parse_smiles_rejects_empty_string():
    """Empty SMILES should raise ValueError."""
    with pytest.raises(ValueError, match="cannot be empty"):
        parse_smiles("")


def test_parse_smiles_rejects_invalid_smiles():
    """Invalid SMILES should raise ValueError."""
    with pytest.raises(ValueError, match="Invalid SMILES"):
        parse_smiles("invalid_smiles")


def test_parse_smiles_rejects_non_string_input():
    """Non-string input should raise TypeError."""
    with pytest.raises(TypeError, match="must be a string"):
        parse_smiles(123)


def test_calculate_molecular_weight():
    """Ethanol molecular weight should match the expected value."""
    mol = parse_smiles("CCO")

    molecular_weight = calculate_molecular_weight(mol)

    assert molecular_weight == pytest.approx(46.069, abs=0.001)


def test_extract_scaffold_from_aspirin():
    """Aspirin should produce a benzene Bemis-Murcko scaffold."""
    mol = parse_smiles("CC(=O)Oc1ccccc1C(=O)O")

    scaffold = extract_scaffold(mol)

    assert Chem.MolToSmiles(scaffold) == "c1ccccc1"
    assert scaffold.GetNumAtoms() == 6
    assert scaffold.GetNumBonds() == 6


def test_analyze_acyclic_compound():
    """Acyclic compounds should be identified as having no scaffold."""
    result = analyze_compound(
        compound_id="TEST001",
        compound_name="Ethanol",
        smiles="CCO",
    )

    assert result["scaffold_status"] == "acyclic_no_scaffold"
    assert result["scaffold_smiles"] == ""
    assert result["atom_count"] == 0
    assert result["bond_count"] == 0


def test_calculate_scaffold_descriptors():
    """Benzene scaffold descriptors should be calculated correctly."""
    mol = parse_smiles("c1ccccc1")
    scaffold = extract_scaffold(mol)

    descriptors = calculate_scaffold_descriptors(scaffold)

    assert descriptors["atom_count"] == 6
    assert descriptors["bond_count"] == 6
    assert descriptors["ring_count"] == 1
    assert descriptors["aromatic_atom_count"] == 6
    assert descriptors["aromatic_bond_count"] == 6
    assert descriptors["carbon_count"] == 6
    assert descriptors["heteroatom_count"] == 0
    assert descriptors["element_counts"] == {"C": 6}


def test_group_scaffolds_groups_identical_scaffolds():
    """Compounds with identical scaffolds should belong to one group."""
    import pandas as pd

    analysis_df = pd.DataFrame(
        [
            {
                "compound_id": "CMP001",
                "compound_name": "Aspirin",
                "scaffold_status": "scaffold_found",
                "scaffold_smiles": "c1ccccc1",
            },
            {
                "compound_id": "CMP002",
                "compound_name": "Salicylic acid",
                "scaffold_status": "scaffold_found",
                "scaffold_smiles": "c1ccccc1",
            },
            {
                "compound_id": "CMP003",
                "compound_name": "Naproxen",
                "scaffold_status": "scaffold_found",
                "scaffold_smiles": "c1ccc2ccccc2c1",
            },
        ]
    )

    result = group_scaffolds(analysis_df)

    assert len(result) == 2

    benzene_group = result[
        result["scaffold_smiles"] == "c1ccccc1"
    ].iloc[0]

    assert benzene_group["compound_count"] == 2
    assert benzene_group["compound_ids"] == ["CMP001", "CMP002"]
    assert benzene_group["compound_names"] == [
        "Aspirin",
        "Salicylic acid",
    ]


def test_group_scaffolds_excludes_acyclic_compounds():
    """Compounds without scaffolds should not appear in scaffold groups."""
    import pandas as pd

    analysis_df = pd.DataFrame(
        [
            {
                "compound_id": "CMP001",
                "compound_name": "Aspirin",
                "scaffold_status": "scaffold_found",
                "scaffold_smiles": "c1ccccc1",
            },
            {
                "compound_id": "CMP002",
                "compound_name": "Ethanol",
                "scaffold_status": "acyclic_no_scaffold",
                "scaffold_smiles": "",
            },
        ]
    )

    result = group_scaffolds(analysis_df)

    assert len(result) == 1
    assert result.iloc[0]["compound_ids"] == ["CMP001"]


def test_group_scaffolds_rejects_missing_columns():
    """Missing required columns should raise ValueError."""
    import pandas as pd

    analysis_df = pd.DataFrame(
        [{"compound_id": "CMP001"}]
    )

    with pytest.raises(ValueError, match="Missing required columns"):
        group_scaffolds(analysis_df)


def test_group_scaffolds_rejects_non_dataframe_input():
    """Non-DataFrame input should raise TypeError."""
    with pytest.raises(TypeError, match="must be a pandas DataFrame"):
        group_scaffolds(None)


def test_group_scaffolds_handles_empty_dataframe():
    """Empty DataFrame with required columns should return an empty result."""
    import pandas as pd

    analysis_df = pd.DataFrame(
        columns=[
            "compound_id",
            "compound_name",
            "scaffold_status",
            "scaffold_smiles",
        ]
    )

    result = group_scaffolds(analysis_df)

    assert result.empty
    assert list(result.columns) == [
        "scaffold_smiles",
        "compound_count",
        "compound_ids",
        "compound_names",
    ]


def test_group_scaffolds_rejects_empty_scaffold_smiles():
    """A compound marked as scaffold_found must have a valid scaffold SMILES."""
    import pandas as pd

    analysis_df = pd.DataFrame(
        [
            {
                "compound_id": "CMP001",
                "compound_name": "Invalid",
                "scaffold_status": "scaffold_found",
                "scaffold_smiles": "",
            }
        ]
    )

    with pytest.raises(
        ValueError,
        match="non-empty scaffold_smiles",
    ):
        group_scaffolds(analysis_df)


def test_calculate_molecular_weight_rejects_invalid_input():
    """Molecular weight calculation must reject non-RDKit inputs."""
    with pytest.raises(
        TypeError,
        match="mol must be a valid RDKit Mol object",
    ):
        calculate_molecular_weight(None)


def test_extract_scaffold_rejects_invalid_input():
    """Scaffold extraction must reject non-RDKit inputs."""
    with pytest.raises(
        TypeError,
        match="mol must be a valid RDKit Mol object",
    ):
        extract_scaffold(None)


def test_calculate_scaffold_descriptors_rejects_invalid_input():
    """Scaffold descriptor calculation must reject non-RDKit inputs."""
    with pytest.raises(
        TypeError,
        match="scaffold must be a valid RDKit Mol object",
    ):
        calculate_scaffold_descriptors(None)


def test_parse_smiles_rejects_none_input():
    """SMILES parser must reject None as a non-string input."""
    with pytest.raises(
        TypeError,
        match="SMILES must be a string",
    ):
        parse_smiles(None)


def test_analyze_compound_rejects_invalid_smiles():
    """Compound analysis must reject invalid SMILES."""
    with pytest.raises(
        ValueError,
        match="Invalid SMILES",
    ):
        analyze_compound(
            compound_id="CMP_INVALID",
            compound_name="Invalid Compound",
            smiles="INVALID_SMILES",
        )


@pytest.mark.parametrize(
    "compound_id",
    [None, "", "   ", 123],
)
def test_analyze_compound_rejects_invalid_compound_id(compound_id):
    """Reject missing, empty, whitespace-only, or non-string IDs."""
    expected_exception = TypeError if not isinstance(compound_id, str) else ValueError

    with pytest.raises(expected_exception):
        analyze_compound(compound_id, "Aspirin", "CCO")


@pytest.mark.parametrize(
    "compound_name",
    [None, "", "   ", 123],
)
def test_analyze_compound_rejects_invalid_compound_name(compound_name):
    """Reject missing, empty, whitespace-only, or non-string names."""
    expected_exception = TypeError if not isinstance(compound_name, str) else ValueError

    with pytest.raises(expected_exception):
        analyze_compound("CMP001", compound_name, "CCO")


def test_analyze_compound_strips_whitespace_from_metadata():
    """Strip leading and trailing whitespace from compound metadata."""
    result = analyze_compound(
        "  CMP001  ",
        "  Aspirin  ",
        "CCO",
    )

    assert result["compound_id"] == "CMP001"
    assert result["compound_name"] == "Aspirin"
