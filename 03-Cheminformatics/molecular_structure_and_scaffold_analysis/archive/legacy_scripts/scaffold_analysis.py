from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold
from collections import Counter
import pandas as pd
from pathlib import Path
import json


PROJECT_ROOT = Path(__file__).resolve().parent.parent
DATA_FILE = PROJECT_ROOT / "data" / "compounds.csv"

RESULTS_DIR = PROJECT_ROOT / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)
OUTPUT_FILE = RESULTS_DIR / "scaffold_analysis.csv"
compounds = pd.read_csv(DATA_FILE)

print(compounds.head())

scaffold_groups = {}
scaffold_records = []

for _, compound in compounds.iterrows():
    smiles = compound["smiles"]

    mol = Chem.MolFromSmiles(smiles)

    if mol is None:
        raise ValueError(f"Invalid SMILES: {smiles}")

    scaffold = MurckoScaffold.GetScaffoldForMol(mol)

    if scaffold.GetNumAtoms() == 0:
        print(
            f'{compound["compound_name"]}: '
            "No Bemis-Murcko scaffold (acyclic molecule)"
        )
        continue

    scaffold_smiles = Chem.MolToSmiles(scaffold)
    scaffold_groups.setdefault(scaffold_smiles, []).append(compound["compound_name"])

    atom_count = scaffold.GetNumAtoms()
    bond_count = scaffold.GetNumBonds()
    ring_count = scaffold.GetRingInfo().NumRings()
    aromatic_atom_count = sum(
        atom.GetIsAromatic()
        for atom in scaffold.GetAtoms()
    )


    aromatic_bond_count = sum(
        bond.GetIsAromatic()
        for bond in scaffold.GetBonds()
    )


    atom_symbols = [
        atom.GetSymbol()
        for atom in scaffold.GetAtoms()
    ]

    element_counts = Counter(atom_symbols)


    carbon_count = atom_symbols.count("C")

    heteroatom_count = sum(
        symbol not in ("C", "H")
        for symbol in atom_symbols
    )

    record = {
        "compound_id": compound["compound_id"],
        "compound_name": compound["compound_name"],
        "scaffold_smiles": scaffold_smiles,
        "atom_count": atom_count,
        "bond_count": bond_count,
        "ring_count": ring_count,
        "aromatic_atom_count": aromatic_atom_count,
        "aromatic_bond_count": aromatic_bond_count,
        "carbon_count": carbon_count,
        "heteroatom_count": heteroatom_count,
        "element_counts": json.dumps(dict(element_counts))
    }
    scaffold_records.append(record)

    print(f"Original SMILES: {smiles}")
    print(f"Bemis-Murcko Scaffold: {scaffold_smiles}")
    print(type(scaffold))
    print(f"Scaffold atom count: {atom_count}")
    print(f"Scaffold bond count: {bond_count}")
    print(f"Scaffold ring count: {ring_count}")
    print(f"Scaffold aromatic atom count: {aromatic_atom_count}")
    print(f"Scaffold aromatic bond count: {aromatic_bond_count}")
    print(f"Scaffold carbon count: {carbon_count}")
    print(f"Scaffold heteroatom count: {heteroatom_count}")
    print(f"Scaffold element counts: {dict(element_counts)}")


print("\nScaffold groups:")

for scaffold_smiles, compound_names in scaffold_groups.items():
    print(f"{scaffold_smiles}: {compound_names}")

scaffold_df = pd.DataFrame(scaffold_records)

print("\nScaffold Analysis Dataset:")
print(scaffold_df)
scaffold_df.to_csv(OUTPUT_FILE, index=False)
loaded_df = pd.read_csv(OUTPUT_FILE)
loaded_df["element_counts"] = loaded_df["element_counts"].apply(json.loads)

validation_results = loaded_df.apply(
    lambda row: sum(row["element_counts"].values()) == row["atom_count"],
    axis=1
)

print(validation_results.value_counts())

print(loaded_df["element_counts"].apply(type).value_counts())
