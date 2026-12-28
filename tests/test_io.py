from __future__ import annotations

import csv
import json

import pytest

from mole.engine import InputDataError, screen_records
from mole.io import (
    load_molecules_csv,
    write_report_json,
    write_results_csv,
    write_similarity_csv,
    write_similarity_report_json,
)
from mole.models import ScreeningConfig
from mole.similarity import rank_similar_molecules


def test_load_csv_case_insensitive_headers(tmp_path) -> None:
    source = tmp_path / "input.csv"
    source.write_text("Molecule_ID,SMILES\nethanol,CCO\n", encoding="utf-8")

    records = load_molecules_csv(source)

    assert records == [{"molecule_id": "ethanol", "smiles": "CCO"}]


def test_load_csv_requires_smiles_column(tmp_path) -> None:
    source = tmp_path / "input.csv"
    source.write_text("molecule_id,name\n1,ethanol\n", encoding="utf-8")

    with pytest.raises(InputDataError, match="SMILES"):
        load_molecules_csv(source)


def test_load_csv_rejects_duplicate_headers(tmp_path) -> None:
    source = tmp_path / "input.csv"
    source.write_text("smiles,SMILES\nCCO,CCC\n", encoding="utf-8")

    with pytest.raises(InputDataError, match="duplicate"):
        load_molecules_csv(source)


def test_load_csv_rejects_extra_row_values(tmp_path) -> None:
    source = tmp_path / "input.csv"
    source.write_text("molecule_id,smiles\na,CCO,unexpected\n", encoding="utf-8")

    with pytest.raises(InputDataError, match="more values"):
        load_molecules_csv(source)


def test_load_csv_rejects_invalid_utf8(tmp_path) -> None:
    source = tmp_path / "input.csv"
    source.write_bytes(b"molecule_id,smiles\n\xff,CCO\n")

    with pytest.raises(InputDataError, match="UTF-8"):
        load_molecules_csv(source)


def test_output_csv_and_json_report_are_complete(tmp_path) -> None:
    results = screen_records([{"molecule_id": "ethanol", "smiles": "CCO"}])
    output = tmp_path / "results.csv"
    report = tmp_path / "report.json"

    write_results_csv(output, results)
    write_report_json(report, results, ScreeningConfig(), "input.csv")

    with output.open(encoding="utf-8", newline="") as handle:
        row = next(csv.DictReader(handle))
    payload = json.loads(report.read_text(encoding="utf-8"))
    assert row["molecule_id"] == "ethanol"
    assert row["valid"] == "True"
    assert payload["summary"]["valid_molecules"] == 1
    assert payload["summary"]["molecules_with_structural_alerts"] == 0
    assert payload["summary"]["unique_murcko_scaffolds"] == 0
    assert payload["ranking_metric"].startswith("RDKit QED")
    assert payload["structural_alert_catalogs"] == ["PAINS", "BRENK", "NIH"]
    assert payload["top_scaffolds"] == []
    assert row["murcko_scaffold_smiles"] == ""
    assert row["has_structural_alerts"] == "False"
    assert row["structural_alerts"] == ""
    assert "not a binding-affinity" in payload["limitations"][0]


def test_writer_replaces_existing_file_atomically(tmp_path) -> None:
    results = screen_records([{"molecule_id": "ethanol", "smiles": "CCO"}])
    output = tmp_path / "results.csv"
    output.write_text("old content", encoding="utf-8")

    write_results_csv(output, results)

    assert "old content" not in output.read_text(encoding="utf-8")


def test_csv_export_escapes_spreadsheet_formula_like_text(tmp_path) -> None:
    results = screen_records(
        [
            {
                "molecule_id": '=HYPERLINK("https://example.invalid","click")',
                "smiles": "CCO",
            }
        ]
    )
    output = tmp_path / "safe.csv"

    write_results_csv(output, results)

    with output.open(encoding="utf-8", newline="") as handle:
        row = next(csv.DictReader(handle))
    assert row["molecule_id"].startswith("'=")
    assert row["smiles"] == "CCO"


def test_json_report_counts_repeated_murcko_scaffolds(tmp_path) -> None:
    results = screen_records(
        [
            {"molecule_id": "toluene", "smiles": "Cc1ccccc1"},
            {"molecule_id": "ethylbenzene", "smiles": "CCc1ccccc1"},
        ]
    )
    report = tmp_path / "scaffolds.json"

    write_report_json(report, results, ScreeningConfig(), "input.csv")

    payload = json.loads(report.read_text(encoding="utf-8"))
    assert payload["summary"]["unique_murcko_scaffolds"] == 1
    assert payload["top_scaffolds"] == [
        {"scaffold": "c1ccccc1", "molecule_count": 2}
    ]


def test_similarity_writers_preserve_rank_and_run_metadata(tmp_path) -> None:
    report = rank_similar_molecules(
        "CCO",
        [
            {"molecule_id": "propane", "smiles": "CCC"},
            {"molecule_id": "ethanol", "smiles": "OCC"},
            {"molecule_id": "invalid", "smiles": "not-a-smiles"},
        ],
    )
    output = tmp_path / "similarity.csv"
    json_output = tmp_path / "similarity.json"

    write_similarity_csv(output, report)
    write_similarity_report_json(json_output, report)

    with output.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    payload = json.loads(json_output.read_text(encoding="utf-8"))
    assert rows[0]["molecule_id"] == "ethanol"
    assert rows[0]["rank"] == "1"
    assert payload["summary"]["invalid_candidates"] == 1
    assert payload["method"]["fingerprint"] == "Morgan"


def test_json_report_lists_exact_canonical_duplicates_without_collapsing_stereo(tmp_path) -> None:
    results = screen_records(
        [
            {"molecule_id": "ethanol-b", "smiles": "OCC"},
            {"molecule_id": "ethanol-a", "smiles": "CCO"},
            {"molecule_id": "lactate-r", "smiles": "C[C@@H](O)C(=O)O"},
            {"molecule_id": "lactate-s", "smiles": "C[C@H](O)C(=O)O"},
        ]
    )
    report = tmp_path / "duplicate-structures.json"

    write_report_json(report, results, ScreeningConfig(), "input.csv")

    payload = json.loads(report.read_text(encoding="utf-8"))
    assert payload["duplicate_structures"] == [
        {
            "canonical_smiles": "CCO",
            "molecule_count": 2,
            "molecule_ids": ["ethanol-a", "ethanol-b"],
        }
    ]
    assert payload["summary"]["unique_canonical_structures"] == 3
    assert payload["summary"]["duplicate_structure_groups"] == 1
    assert payload["summary"]["duplicate_structure_records"] == 1
    assert "isomeric SMILES equality" in payload["duplicate_structure_method"]
