import pandas as pd
from rdkit import Chem
from pathlib import Path
from rdkit.Chem import Descriptors

PROJECT_ROOT = Path(__file__).resolve().parent.parent
DATA_FILE = PROJECT_ROOT / "data" / "compounds.csv"

def load_compounds(file_path):
    """Load compound data from a CSV file."""
    return pd.read_csv(file_path)


def parse_smiles(smiles):
    """Convert a SMILES string into an RDKit molecule object."""
    return Chem.MolFromSmiles(smiles)

def calculate_molecular_weight(mol):
    """Calculate the average molecular weight of a molecule."""
    return Descriptors.MolWt(mol)


def main():
    compounds = load_compounds(DATA_FILE)

    for _, compound in compounds.iterrows():
        mol = parse_smiles(compound["smiles"])

        if mol is not None:
            molecular_weight = calculate_molecular_weight(mol)

            print(
                f'{compound["compound_name"]}: '
                f'Valid SMILES | Molecular Weight: {molecular_weight:.2f} g/mol'
            )

        else:
            print(f'{compound["compound_name"]}: Invalid SMILES')

if __name__ == "__main__":
    main()