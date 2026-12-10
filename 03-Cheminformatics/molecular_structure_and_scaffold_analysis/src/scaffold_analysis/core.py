"""Core molecular and Bemis-Murcko scaffold analysis functions."""

from collections import Counter, defaultdict
from typing import Any

import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors
from rdkit.Chem.Scaffolds import MurckoScaffold


def _validate_non_empty_string(value: str, field_name: str) -> str:
    """Validate a non-empty string and return its stripped value.

    Raises:
        TypeError: If value is not a string.
        ValueError: If value is empty or contains only whitespace.
    """
    if not isinstance(value, str):
        raise TypeError(f"{field_name} must be a string.")

    value = value.strip()

    if not value:
        raise ValueError(f"{field_name} cannot be empty.")

    return value


def parse_smiles(smiles: str) -> Chem.Mol:
    """Parse a SMILES string into an RDKit molecule.

    Raises:
        TypeError: If smiles is not a string.
        ValueError: If the SMILES string is empty or invalid.
    """
    if not isinstance(smiles, str):
        raise TypeError("SMILES must be a string.")

    smiles = smiles.strip()
    if not smiles:
        raise ValueError("SMILES cannot be empty.")

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES: {smiles!r}")

    return mol


def calculate_molecular_weight(mol: Chem.Mol) -> float:
    """Calculate molecular weight using RDKit."""
    if not isinstance(mol, Chem.Mol):
        raise TypeError("mol must be a valid RDKit Mol object.")

    return float(Descriptors.MolWt(mol))


def extract_scaffold(mol: Chem.Mol) -> Chem.Mol:
    """Extract the Bemis-Murcko scaffold from a molecule."""
    if not isinstance(mol, Chem.Mol):
        raise TypeError("mol must be a valid RDKit Mol object.")

    return MurckoScaffold.GetScaffoldForMol(mol)


def calculate_scaffold_descriptors(scaffold: Chem.Mol) -> dict[str, Any]:
    """Calculate structural descriptors for a Bemis-Murcko scaffold."""
    if not isinstance(scaffold, Chem.Mol):
        raise TypeError("scaffold must be a valid RDKit Mol object.")

    if scaffold.GetNumAtoms() == 0:
        return {
            "atom_count": 0,
            "bond_count": 0,
            "ring_count": 0,
            "aromatic_atom_count": 0,
            "aromatic_bond_count": 0,
            "carbon_count": 0,
            "heteroatom_count": 0,
            "element_counts": {},
        }

    atoms = scaffold.GetAtoms()
    bonds = scaffold.GetBonds()

    element_counts = dict(
        sorted(Counter(atom.GetSymbol() for atom in atoms).items())
    )

    carbon_count = element_counts.get("C", 0)
    atom_count = scaffold.GetNumAtoms()

    return {
        "atom_count": atom_count,
        "bond_count": scaffold.GetNumBonds(),
        "ring_count": scaffold.GetRingInfo().NumRings(),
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


def analyze_compound(
    compound_id: str,
    compound_name: str,
    smiles: str,
) -> dict[str, Any]:
    """Analyze one compound and return a standardized record."""
    compound_id = _validate_non_empty_string(
        compound_id, "compound_id"
    )
    compound_name = _validate_non_empty_string(
        compound_name, "compound_name"
    )

    mol = parse_smiles(smiles)

    scaffold = extract_scaffold(mol)
    descriptors = calculate_scaffold_descriptors(scaffold)

    scaffold_status = (
        "acyclic_no_scaffold"
        if scaffold.GetNumAtoms() == 0
        else "scaffold_found"
    )

    return {
        "compound_id": compound_id,
        "compound_name": compound_name,
        "smiles": smiles.strip(),
        "molecular_weight": calculate_molecular_weight(mol),
        "scaffold_status": scaffold_status,
        "scaffold_smiles": Chem.MolToSmiles(scaffold),
        **descriptors,
    }


def group_scaffolds(
    analysis_df: pd.DataFrame,
) -> pd.DataFrame:
    """Group analyzed compounds by their scaffold SMILES."""
    if not isinstance(analysis_df, pd.DataFrame):
        raise TypeError("analysis_df must be a pandas DataFrame.")

    required_columns = {
        "compound_id",
        "compound_name",
        "scaffold_status",
        "scaffold_smiles",
    }

    missing_columns = required_columns.difference(analysis_df.columns)
    if missing_columns:
        raise ValueError(
            f"Missing required columns: {sorted(missing_columns)}"
        )

    scaffold_groups: dict[str, dict[str, Any]] = defaultdict(
        lambda: {
            "compound_ids": [],
            "compound_names": [],
        }
    )

    valid_scaffolds = analysis_df[
        analysis_df["scaffold_status"] == "scaffold_found"
    ]

    for record in valid_scaffolds.to_dict(orient="records"):
        scaffold_smiles = record["scaffold_smiles"]

        if not isinstance(scaffold_smiles, str) or not scaffold_smiles.strip():
            raise ValueError(
                "A compound marked as 'scaffold_found' must have a non-empty scaffold_smiles."
            )

        scaffold_groups[scaffold_smiles]["compound_ids"].append(
            record["compound_id"]
        )
        scaffold_groups[scaffold_smiles]["compound_names"].append(
            record["compound_name"]
        )

    records = []

    for scaffold_smiles, group in sorted(scaffold_groups.items()):
        compound_ids = group["compound_ids"]
        compound_names = group["compound_names"]

        records.append(
            {
                "scaffold_smiles": scaffold_smiles,
                "compound_count": len(compound_ids),
                "compound_ids": compound_ids,
                "compound_names": compound_names,
            }
        )

    return pd.DataFrame(
        records,
        columns=[
            "scaffold_smiles",
            "compound_count",
            "compound_ids",
            "compound_names",
        ],
    )
