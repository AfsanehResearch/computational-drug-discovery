"""Tests for input and output utilities."""

import json

import pandas as pd
import pytest

from scaffold_analysis.io import (
    identify_duplicate_ids,
    load_compounds,
    write_outputs,
)


def test_load_compounds_reads_csv(tmp_path):
    csv_path = tmp_path / "compounds.csv"

    compounds_df = pd.DataFrame(
        {
            "compound_id": ["CMP001", "CMP002"],
            "compound_name": ["Aspirin", "Ethanol"],
            "smiles": [
                "CC(=O)Oc1ccccc1C(=O)O",
                "CCO",
            ],
        }
    )
    compounds_df.to_csv(csv_path, index=False)

    loaded_df = load_compounds(csv_path)

    pd.testing.assert_frame_equal(loaded_df, compounds_df)


def test_load_compounds_preserves_leading_zeros_in_ids(tmp_path):
    csv_path = tmp_path / "compounds.csv"

    csv_path.write_text(
        "compound_id,compound_name,smiles\n"
        "00123,Compound A,CCO\n"
        "00045,Compound B,CC\n",
        encoding="utf-8",
    )

    loaded_df = load_compounds(csv_path)

    assert loaded_df["compound_id"].tolist() == [
        "00123",
        "00045",
    ]


def test_load_compounds_preserves_empty_strings(tmp_path):
    csv_path = tmp_path / "compounds.csv"

    csv_path.write_text(
        "compound_id,compound_name,smiles\n"
        "CMP001,Aspirin,CCO\n"
        "CMP002,,\n",
        encoding="utf-8",
    )

    loaded_df = load_compounds(csv_path)

    assert loaded_df.loc[1, "compound_name"] == ""
    assert loaded_df.loc[1, "smiles"] == ""


def test_load_compounds_rejects_missing_file(tmp_path):
    csv_path = tmp_path / "missing.csv"

    with pytest.raises(FileNotFoundError, match="not found"):
        load_compounds(csv_path)


def test_load_compounds_rejects_directory(tmp_path):
    with pytest.raises(IsADirectoryError, match="not a file"):
        load_compounds(tmp_path)


def test_load_compounds_rejects_empty_path():
    with pytest.raises(ValueError, match="cannot be empty"):
        load_compounds("   ")


def test_load_compounds_rejects_non_string_path():
    with pytest.raises(TypeError, match="string or pathlib.Path"):
        load_compounds(123)


def test_load_compounds_rejects_missing_required_columns(tmp_path):
    csv_path = tmp_path / "incomplete.csv"

    csv_path.write_text(
        "compound_id,compound_name\n"
        "CMP001,Aspirin\n",
        encoding="utf-8",
    )

    with pytest.raises(ValueError, match="smiles"):
        load_compounds(csv_path)


def test_load_compounds_rejects_empty_csv(tmp_path):
    csv_path = tmp_path / "empty.csv"
    csv_path.write_text("", encoding="utf-8")

    with pytest.raises(pd.errors.EmptyDataError):
        load_compounds(csv_path)


def test_identifies_duplicate_ids():
    compounds_df = pd.DataFrame(
        {
            "compound_id": ["CMP001", "CMP002", "CMP001", "CMP003"],
            "compound_name": ["A", "B", "C", "D"],
        }
    )

    valid_df, duplicate_df = identify_duplicate_ids(compounds_df)

    assert valid_df["compound_id"].tolist() == ["CMP002", "CMP003"]
    assert duplicate_df["compound_id"].tolist() == ["CMP001", "CMP001"]


def test_classifies_all_occurrences_of_duplicate_ids():
    compounds_df = pd.DataFrame(
        {
            "compound_id": ["CMP001", "CMP002", "CMP001", "CMP001"],
            "compound_name": ["A", "B", "C", "D"],
        }
    )

    valid_df, duplicate_df = identify_duplicate_ids(compounds_df)

    assert valid_df["compound_id"].tolist() == ["CMP002"]
    assert duplicate_df["compound_id"].tolist() == [
        "CMP001",
        "CMP001",
        "CMP001",
    ]


def test_ignores_surrounding_whitespace_when_comparing_ids():
    compounds_df = pd.DataFrame(
        {
            "compound_id": ["CMP001", " CMP001 ", "CMP002"],
            "compound_name": ["A", "B", "C"],
        }
    )

    valid_df, duplicate_df = identify_duplicate_ids(compounds_df)

    assert valid_df["compound_id"].tolist() == ["CMP002"]
    assert duplicate_df["compound_id"].tolist() == [
        "CMP001",
        " CMP001 ",
    ]


def test_preserves_missing_and_empty_ids_for_separate_validation():
    compounds_df = pd.DataFrame(
        {
            "compound_id": [
                "CMP001",
                None,
                "",
                "   ",
                float("nan"),
                "CMP001",
            ],
            "compound_name": ["A", "B", "C", "D", "E", "F"],
        }
    )

    valid_df, duplicate_df = identify_duplicate_ids(compounds_df)

    assert valid_df["compound_name"].tolist() == ["B", "C", "D", "E"]
    assert duplicate_df["compound_name"].tolist() == ["A", "F"]


def test_handles_empty_dataframe():
    compounds_df = pd.DataFrame(
        columns=["compound_id", "compound_name"]
    )

    valid_df, duplicate_df = identify_duplicate_ids(compounds_df)

    assert valid_df.empty
    assert duplicate_df.empty
    assert list(valid_df.columns) == list(compounds_df.columns)
    assert list(duplicate_df.columns) == list(compounds_df.columns)


def test_rejects_missing_compound_id_column():
    compounds_df = pd.DataFrame(
        {"compound_name": ["A", "B"]}
    )

    with pytest.raises(ValueError, match="compound_id"):
        identify_duplicate_ids(compounds_df)


def test_rejects_non_dataframe_input():
    with pytest.raises(TypeError, match="pandas DataFrame"):
        identify_duplicate_ids(["CMP001", "CMP002"])


def test_handles_duplicate_dataframe_indices():
    compounds_df = pd.DataFrame(
        {
            "compound_id": ["CMP001", "CMP002", "CMP001"],
            "compound_name": ["A", "B", "C"],
        },
        index=[0, 0, 1],
    )

    valid_df, duplicate_df = identify_duplicate_ids(compounds_df)

    assert valid_df["compound_name"].tolist() == ["B"]
    assert duplicate_df["compound_name"].tolist() == ["A", "C"]


def test_does_not_modify_original_dataframe():
    compounds_df = pd.DataFrame(
        {
            "compound_id": ["CMP001", " CMP001 ", "CMP002"],
            "compound_name": ["A", "B", "C"],
        }
    )
    original_df = compounds_df.copy(deep=True)

    identify_duplicate_ids(compounds_df)

    pd.testing.assert_frame_equal(compounds_df, original_df)


def _create_output_test_data():
    """Create representative DataFrames and a validation report."""
    analysis_columns = [
        "compound_id", "compound_name", "smiles", "molecular_weight",
        "scaffold_status", "scaffold_smiles", "atom_count", "bond_count",
        "ring_count", "aromatic_atom_count", "aromatic_bond_count",
        "carbon_count", "heteroatom_count", "element_counts",
    ]
    groups_columns = [
        "scaffold_smiles", "compound_count", "compound_ids", "compound_names",
    ]
    invalid_columns = [
        "compound_id", "compound_name", "smiles", "rejection_reasons",
    ]

    analysis_df = pd.DataFrame(
        [
            {
                "compound_id": "CMP001",
                "compound_name": "Aspirin",
                "smiles": "CC(=O)Oc1ccccc1C(=O)O",
                "molecular_weight": 180.159,
                "scaffold_status": "scaffold_found",
                "scaffold_smiles": "c1ccccc1",
                "atom_count": 6,
                "bond_count": 6,
                "ring_count": 1,
                "aromatic_atom_count": 6,
                "aromatic_bond_count": 6,
                "carbon_count": 6,
                "heteroatom_count": 0,
                "element_counts": {"C": 6},
            },
            {
                "compound_id": "CMP002",
                "compound_name": "Ethanol",
                "smiles": "CCO",
                "molecular_weight": 46.069,
                "scaffold_status": "acyclic_no_scaffold",
                "scaffold_smiles": "",
                "atom_count": 0,
                "bond_count": 0,
                "ring_count": 0,
                "aromatic_atom_count": 0,
                "aromatic_bond_count": 0,
                "carbon_count": 0,
                "heteroatom_count": 0,
                "element_counts": {},
            },
        ],
        columns=analysis_columns,
    )

    scaffold_groups_df = pd.DataFrame(
        [
            {
                "scaffold_smiles": "c1ccccc1",
                "compound_count": 1,
                "compound_ids": ["CMP001"],
                "compound_names": ["Aspirin"],
            }
        ],
        columns=groups_columns,
    )

    invalid_df = pd.DataFrame(
        [
            {
                "compound_id": "CMP003",
                "compound_name": "Invalid compound",
                "smiles": "INVALID",
                "rejection_reasons": [
                    "smiles contains an invalid molecular structure."
                ],
            }
        ],
        columns=invalid_columns,
    )

    report = {
        "total_input_records": 3,
        "valid_records": 2,
        "invalid_records": 1,
        "validation_passed": True,
    }

    return analysis_df, scaffold_groups_df, invalid_df, report


def test_write_outputs_creates_all_output_files(tmp_path):
    data = _create_output_test_data()
    output_dir = tmp_path / "results"

    write_outputs(*data, output_dir=output_dir)

    assert {
        path.name for path in output_dir.iterdir()
    } == {
        "scaffold_analysis.csv",
        "scaffold_groups.csv",
        "invalid_compounds.csv",
        "validation_report.json",
    }


def test_write_outputs_preserves_analysis_column_order(tmp_path):
    data = _create_output_test_data()
    output_dir = tmp_path / "results"

    write_outputs(*data, output_dir=output_dir)

    result_df = pd.read_csv(
        output_dir / "scaffold_analysis.csv",
        keep_default_na=False,
    )

    assert list(result_df.columns) == list(data[0].columns)


def test_write_outputs_serializes_structured_fields_as_json(tmp_path):
    data = _create_output_test_data()
    output_dir = tmp_path / "results"

    write_outputs(*data, output_dir=output_dir)

    analysis_df = pd.read_csv(
        output_dir / "scaffold_analysis.csv",
        keep_default_na=False,
    )
    groups_df = pd.read_csv(
        output_dir / "scaffold_groups.csv",
        keep_default_na=False,
    )
    invalid_df = pd.read_csv(
        output_dir / "invalid_compounds.csv",
        keep_default_na=False,
    )

    assert json.loads(analysis_df.loc[0, "element_counts"]) == {"C": 6}
    assert json.loads(analysis_df.loc[1, "element_counts"]) == {}
    assert json.loads(groups_df.loc[0, "compound_ids"]) == ["CMP001"]
    assert json.loads(groups_df.loc[0, "compound_names"]) == ["Aspirin"]
    assert json.loads(invalid_df.loc[0, "rejection_reasons"]) == [
        "smiles contains an invalid molecular structure."
    ]


def test_write_outputs_preserves_empty_scaffold_smiles(tmp_path):
    data = _create_output_test_data()
    output_dir = tmp_path / "results"

    write_outputs(*data, output_dir=output_dir)

    result_df = pd.read_csv(
        output_dir / "scaffold_analysis.csv",
        keep_default_na=False,
    )

    assert result_df.loc[1, "scaffold_smiles"] == ""
    assert result_df.loc[1, "scaffold_status"] == "acyclic_no_scaffold"


def test_write_outputs_writes_headers_for_empty_dataframes(tmp_path):
    data = _create_output_test_data()
    empty_analysis = data[0].iloc[0:0]
    empty_groups = data[1].iloc[0:0]
    empty_invalid = data[2].iloc[0:0]
    output_dir = tmp_path / "results"

    write_outputs(
        empty_analysis,
        empty_groups,
        empty_invalid,
        {"total_input_records": 0},
        output_dir=output_dir,
    )

    for filename, expected_columns in [
        ("scaffold_analysis.csv", list(data[0].columns)),
        ("scaffold_groups.csv", list(data[1].columns)),
        ("invalid_compounds.csv", list(data[2].columns)),
    ]:
        result_df = pd.read_csv(
            output_dir / filename,
            keep_default_na=False,
        )
        assert list(result_df.columns) == expected_columns


def test_write_outputs_creates_missing_output_directory(tmp_path):
    data = _create_output_test_data()
    output_dir = tmp_path / "nested" / "results"

    write_outputs(*data, output_dir=output_dir)

    assert output_dir.is_dir()


def test_write_outputs_saves_valid_json_report(tmp_path):
    data = _create_output_test_data()
    output_dir = tmp_path / "results"

    write_outputs(*data, output_dir=output_dir)

    report_path = output_dir / "validation_report.json"
    loaded_report = json.loads(report_path.read_text(encoding="utf-8"))

    assert loaded_report == data[3]


def test_write_outputs_rejects_non_dictionary_validation_report(tmp_path):
    data = _create_output_test_data()

    with pytest.raises(TypeError, match="validation_report must be a dictionary"):
        write_outputs(
            data[0],
            data[1],
            data[2],
            ["invalid report"],
            tmp_path / "results",
        )


@pytest.mark.parametrize("output_dir", ["", "   "])
def test_write_outputs_rejects_empty_output_directory(output_dir):
    data = _create_output_test_data()

    with pytest.raises(ValueError, match="output_dir cannot be empty"):
        write_outputs(*data, output_dir=output_dir)


def test_write_outputs_rejects_non_string_output_directory(tmp_path):
    data = _create_output_test_data()

    with pytest.raises(TypeError, match="string or pathlib.Path"):
        write_outputs(*data, output_dir=123)


def test_write_outputs_rejects_file_as_output_directory(tmp_path):
    data = _create_output_test_data()
    output_file = tmp_path / "results"
    original_content = "This is an existing file."
    output_file.write_text(original_content, encoding="utf-8")

    with pytest.raises(NotADirectoryError, match="Output path is not a directory"):
        write_outputs(*data, output_dir=output_file)

    assert output_file.is_file()
    assert output_file.read_text(encoding="utf-8") == original_content


def test_write_outputs_rejects_directory_as_output_file(tmp_path):
    data = _create_output_test_data()
    output_dir = tmp_path / "results"
    output_dir.mkdir()

    protected_directory = output_dir / "scaffold_analysis.csv"
    protected_directory.mkdir()
    marker_file = protected_directory / "keep.txt"
    marker_file.write_text("Preserve this content.", encoding="utf-8")

    with pytest.raises(IsADirectoryError, match="Output target is not a file"):
        write_outputs(*data, output_dir=output_dir)

    assert protected_directory.is_dir()
    assert marker_file.read_text(encoding="utf-8") == "Preserve this content."


def test_write_outputs_restores_existing_files_after_replacement_failure(
    tmp_path,
    monkeypatch,
):
    import scaffold_analysis.io as io_module

    data = _create_output_test_data()
    output_dir = tmp_path / "results"
    output_dir.mkdir()

    original_contents = {}

    for filename in io_module.OUTPUT_FILENAMES:
        file_path = output_dir / filename
        content = f"Original content of {filename}"
        file_path.write_text(content, encoding="utf-8")
        original_contents[filename] = content

    original_replace = io_module.os.replace
    replacement_count = 0

    def failing_replace(source, destination):
        nonlocal replacement_count
        replacement_count += 1

        if replacement_count == 3:
            raise OSError("Simulated replacement failure")

        original_replace(source, destination)

    monkeypatch.setattr(io_module.os, "replace", failing_replace)

    with pytest.raises(OSError, match="Simulated replacement failure"):
        write_outputs(*data, output_dir=output_dir)

    for filename, expected_content in original_contents.items():
        file_path = output_dir / filename

        assert file_path.is_file()
        assert file_path.read_text(encoding="utf-8") == expected_content


def test_write_outputs_rejects_non_dataframe_analysis_input(tmp_path):
    data = _create_output_test_data()
    data = (data[0].to_dict(), data[1], data[2], data[3])

    with pytest.raises(
        TypeError,
        match="analysis_df must be a pandas DataFrame",
    ):
        write_outputs(*data, output_dir=tmp_path / "results")


@pytest.mark.parametrize(
    "column_change",
    [
        "renamed",
        "extra",
    ],
)
def test_write_outputs_rejects_incorrect_analysis_columns(
    tmp_path,
    column_change,
):
    data = list(_create_output_test_data())
    analysis_df = data[0].copy()

    if column_change == "renamed":
        analysis_df = analysis_df.rename(
            columns={"compound_id": "molecule_id"}
        )
    else:
        analysis_df["unexpected_column"] = "unexpected"

    data[0] = analysis_df

    with pytest.raises(
        ValueError,
        match="analysis_df must have exactly these columns",
    ):
        write_outputs(*data, output_dir=tmp_path / "results")


def test_write_outputs_rejects_incorrect_analysis_column_order(tmp_path):
    data = list(_create_output_test_data())
    data[0] = data[0].loc[
        :,
        list(reversed(data[0].columns)),
    ]

    with pytest.raises(
        ValueError,
        match="analysis_df must have exactly these columns",
    ):
        write_outputs(*data, output_dir=tmp_path / "results")
