# Molecular Structure and Bemis–Murcko Scaffold Analysis

A reproducible, validation-driven cheminformatics pipeline for molecular structure processing, molecular weight calculation, Bemis–Murcko scaffold extraction, scaffold characterization, and scaffold-based compound grouping.

The project is implemented in Python using RDKit and Pandas. It provides a modular analysis package, a command-line interface (CLI), structured output files, independent validation procedures, and an automated test suite.

## Overview

Molecular scaffolds provide a useful structural abstraction for organizing and comparing compounds in chemical libraries.

This project extracts **Bemis–Murcko scaffolds** from molecular structures represented as SMILES, calculates structural descriptors for each scaffold, and groups compounds that share the same scaffold representation.

The workflow is designed with an emphasis on:

- Reproducibility
- Input data validation
- Explicit error reporting
- Independent validation of calculated results
- Modular and maintainable code
- Automated testing

This is a cheminformatics and structural analysis tool. It does not predict biological activity, binding affinity, pharmacokinetic properties, or drug efficacy.

## Features

- Load compound datasets from CSV files.
- Validate required input fields and SMILES structures.
- Detect duplicate compound identifiers.
- Calculate molecular weight for each valid molecule.
- Extract Bemis–Murcko scaffolds using RDKit.
- Calculate scaffold-level structural descriptors.
- Group compounds by scaffold SMILES.
- Record invalid compounds and their rejection reasons.
- Perform semantic validation of calculated descriptors.
- Perform structural cross-validation by independently reconstructing scaffolds and recalculating descriptors.
- Export structured CSV files and a JSON validation report.
- Run the workflow through a command-line interface.
- Execute automated tests with pytest.

## Scientific Methodology

### SMILES parsing

Molecular structures are provided as SMILES strings and parsed using RDKit.

Invalid or empty SMILES strings are rejected during input validation and recorded in the invalid-compound output.

### Molecular weight

Molecular weight is calculated for the complete molecule using:

`rdkit.Chem.Descriptors.MolWt`

The molecular weight reported in the analysis output refers to the original molecule, not its scaffold.

### Bemis–Murcko scaffold extraction

Scaffolds are extracted using:

`rdkit.Chem.Scaffolds.MurckoScaffold.GetScaffoldForMol`

The resulting framework retains the molecular ring systems and connecting linkers while removing peripheral substituents.

This implementation uses the standard Bemis–Murcko scaffold representation. It does not convert scaffolds into generic atom and bond representations.

Acyclic molecules may produce an empty Bemis–Murcko scaffold. Such compounds are retained in the analysis with the status `acyclic_no_scaffold`.

### Scaffold descriptors

The following structural descriptors are calculated for each extracted scaffold:

| Descriptor | Description |
|---|---|
| `atom_count` | Number of atoms in the scaffold |
| `bond_count` | Number of bonds in the scaffold |
| `ring_count` | Ring count reported by RDKit RingInfo |
| `aromatic_atom_count` | Number of aromatic atoms |
| `aromatic_bond_count` | Number of aromatic bonds |
| `carbon_count` | Number of carbon atoms |
| `heteroatom_count` | Number of scaffold atoms whose element is not carbon |
| `element_counts` | Element symbols and their corresponding atom counts |

**Important interpretation notes:**

- Scaffold descriptors describe the extracted scaffold, whereas `molecular_weight` describes the complete molecule.
- `heteroatom_count` is implemented as the number of non-carbon atoms in the scaffold.
- `ring_count` uses RDKit's `RingInfo.NumRings()` implementation. Ring-counting conventions can differ between cheminformatics methods.
- Compounds sharing a scaffold are not necessarily identical molecules. Their peripheral substituents may differ.

## Workflow

```text
Input CSV
   |
   v
Input loading and schema validation
   |
   v
Duplicate compound ID detection
   |
   v
SMILES validation
   |
   +----------------------+
   |                      |
   v                      v
Valid compounds       Rejected records
   |
   v
Molecular weight calculation
   |
   v
Bemis–Murcko scaffold extraction
   |
   v
Scaffold descriptor calculation
   |
   v
Scaffold-based grouping
   |
   v
Semantic validation
   |
   v
Structural cross-validation
   |
   v
CSV outputs + JSON validation report
```

## Project Structure

```text
molecular_structure_and_scaffold_analysis/
├── archive/
│   └── legacy_scripts/
│       ├── molecular_analysis.py
│       └── scaffold_analysis.py
├── data/
│   └── compounds.csv
├── results/
│   ├── scaffold_analysis.csv
│   ├── scaffold_groups.csv
│   ├── invalid_compounds.csv
│   └── validation_report.json
├── src/
│   └── scaffold_analysis/
│       ├── __init__.py
│       ├── core.py
│       ├── io.py
│       ├── validation.py
│       ├── pipeline.py
│       └── cli.py
├── tests/
│   ├── test_core.py
│   ├── test_io.py
│   ├── test_validation.py
│   ├── test_output_validation.py
│   ├── test_pipeline.py
│   └── test_cli.py
├── .gitignore
├── pyproject.toml
└── README.md
```

## Requirements

- Python 3.14+ (tested with Python 3.14.6)
- RDKit 2026.03.5
- Pandas 3.0.5
- pytest>=8.0 (tested with 9.2.0; development dependency)
- pytest-cov>=7.1 (development dependency)

The project dependencies are specified in `pyproject.toml`.

## Installation

Create and activate a virtual environment.

### Windows (Git Bash)

```bash
python -m venv .venv
source .venv/Scripts/activate
```

### Linux and macOS

```bash
python -m venv .venv
source .venv/bin/activate
```

Install the project and its development dependencies:

```bash
python -m pip install -e ".[dev]"
```

## Input Data

The input must be a CSV file containing the following columns:

| Column | Description |
|---|---|
| `compound_id` | Unique compound identifier |
| `compound_name` | Compound name |
| `smiles` | Molecular structure represented as SMILES |

Example:

```csv
compound_id,compound_name,smiles
CMP001,Aspirin,CC(=O)Oc1ccccc1C(=O)O
CMP002,Salicylic acid,O=C(O)c1ccccc1O
CMP003,Methyl salicylate,COC(=O)c1ccccc1O
```

All three fields are expected to contain non-empty string values.

Invalid structures and duplicate identifiers are excluded from molecular analysis and recorded in the rejection report.

The included dataset is a small illustrative dataset for demonstrating and testing the workflow. It is not a biological activity benchmark.

## Usage

After installation, run the analysis from the project root:

```bash
scaffold-analysis --input data/compounds.csv --output-dir results
```

Display available command-line options:

```bash
scaffold-analysis --help
```

The module can also be executed directly:

```bash
python -m scaffold_analysis.cli --input data/compounds.csv --output-dir results
```

Enable more detailed logging:

```bash
scaffold-analysis --input data/compounds.csv --output-dir results --verbose
```

## Output Files

The pipeline generates four output files.

### 1. `scaffold_analysis.csv`

Contains one analysis record for each valid compound.

| Column | Description |
|---|---|
| `compound_id` | Compound identifier |
| `compound_name` | Compound name |
| `smiles` | Input SMILES |
| `molecular_weight` | Molecular weight of the complete molecule |
| `scaffold_status` | Scaffold extraction status |
| `scaffold_smiles` | Extracted scaffold represented as SMILES |
| `atom_count` | Scaffold atom count |
| `bond_count` | Scaffold bond count |
| `ring_count` | RDKit scaffold ring count |
| `aromatic_atom_count` | Aromatic atom count |
| `aromatic_bond_count` | Aromatic bond count |
| `carbon_count` | Scaffold carbon atom count |
| `heteroatom_count` | Scaffold non-carbon atom count |
| `element_counts` | JSON-serialized scaffold element counts |

Possible scaffold statuses:

- `scaffold_found`
- `acyclic_no_scaffold`

### 2. `scaffold_groups.csv`

Contains scaffold-level groups with the following columns:

- `scaffold_smiles`
- `compound_count`
- `compound_ids`
- `compound_names`

The compound identifier and name collections are serialized as JSON strings in the CSV output.

### 3. `invalid_compounds.csv`

Contains rejected input records and their rejection reasons.

Columns:

- `compound_id`
- `compound_name`
- `smiles`
- `rejection_reasons`

Possible rejection reasons include invalid or missing input fields, invalid SMILES, and duplicate compound identifiers.

### 4. `validation_report.json`

Contains execution statistics and validation results, including:

- Input record count
- Valid compound count
- Invalid compound count
- Duplicate identifier record count
- Analysis record count
- Semantic validation status and errors
- Structural cross-validation status and errors
- Overall validation status

The overall validation status is true only when both semantic validation and structural cross-validation pass.

Output files are written even when generated analysis records fail these validation checks, allowing the results and diagnostic report to be inspected.

## Validation Strategy

The project applies two complementary validation procedures.

### Semantic validation

Checks logical consistency between calculated values, including:

- Non-negative integer requirements for structural counts
- Finite and positive molecular weights
- Valid element-count dictionaries
- Consistency between atom counts and element counts
- Consistency of carbon and non-carbon atom counts
- Valid scaffold statuses
- Correct empty-scaffold representation for acyclic compounds

### Structural cross-validation

Independently reconstructs scaffold structures from the original molecular SMILES and compares the results with the stored analysis.

It also independently recalculates scaffold descriptors and checks their consistency with the reported values.

These checks help detect inconsistencies that may not be identified by basic data-type or range validation alone.

## Automated Tests

Run the complete test suite:

```bash
python -m pytest -v
```

The test suite covers core cheminformatics functions, input/output handling, validation logic, pipeline behavior, and command-line execution.

## Reproducibility

The project supports reproducible execution through:

- Explicit dependency versions in `pyproject.toml`
- A modular processing pipeline
- Deterministic scaffold extraction and grouping
- Structured output schemas
- Independent validation of generated results
- Automated regression tests

RDKit version and implementation details can affect cheminformatics results. Reproducibility therefore requires retaining the software environment and dependency versions used for an analysis.

## Testing

Run the complete automated test suite:

```bash
python -m pytest
```

Run tests with code coverage reporting:

```bash
python -m pytest --cov=scaffold_analysis --cov-report=term-missing
```

The test suite covers molecular analysis, input/output handling, validation,
pipeline execution, and command-line interface behavior.
## Limitations

This project focuses on molecular structure and scaffold analysis.

It does not currently perform:

- Biological activity prediction
- QSAR modeling
- ADMET prediction
- Molecular docking
- Protein–ligand interaction analysis
- Molecular dynamics simulations
- Pharmacophore modeling

A shared Bemis–Murcko scaffold does not establish shared biological activity, binding affinity, or pharmacological behavior.

Scaffold analysis is a structural organization method and should be interpreted alongside complementary chemical and biological evidence.

## Scientific Reference

Bemis, G. W.; Murcko, M. A.
The properties of known drugs. 1. Molecular frameworks.
*Journal of Medicinal Chemistry* **1996**, 39 (15), 2887–2893.
https://doi.org/10.1021/jm9602928

## License

This project is licensed under the MIT License.

Copyright (c) 2026 Afsaneh Seifi.

You are free to use, modify, distribute, and use this software commercially,
subject to the terms and conditions of the MIT License.

See the [LICENSE](LICENSE) file for the complete license text.

## Citation

If you use this software in research or academic work, please cite it using
the metadata provided in [CITATION.cff](CITATION.cff).
