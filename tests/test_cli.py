from __future__ import annotations

import csv
import json
import subprocess
import sys
from pathlib import Path


def run_cli(*args: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, "-m", "mole", *args],
        check=False,
        capture_output=True,
        text=True,
    )


def test_analyze_json_command() -> None:
    result = run_cli("analyze", "--smiles", "CCO", "--json")

    assert result.returncode == 0
    payload = json.loads(result.stdout)
    assert payload["valid"] is True
    assert payload["canonical_smiles"] == "CCO"


def test_analyze_invalid_smiles_returns_nonzero() -> None:
    result = run_cli("analyze", "--smiles", "invalid-smiles")

    assert result.returncode == 2
    assert "could not parse" in result.stderr.lower()


def test_screen_command_writes_csv_and_report(tmp_path) -> None:
    source = tmp_path / "molecules.csv"
    output = tmp_path / "screened.csv"
    report = tmp_path / "report.json"
    source.write_text("molecule_id,smiles\nethanol,CCO\nbad,invalid-smiles\n", encoding="utf-8")

    result = run_cli(
        "screen", "--input", str(source), "--output", str(output), "--report", str(report)
    )

    assert result.returncode == 0
    assert output.exists()
    payload = json.loads(result.stdout)
    assert payload["summary"]["total_molecules"] == 2
    assert payload["summary"]["invalid_molecules"] == 1
    assert json.loads(report.read_text(encoding="utf-8"))["summary"]["invalid_molecules"] == 1


def test_screen_fail_on_invalid_returns_one_after_writing(tmp_path) -> None:
    source = tmp_path / "molecules.csv"
    output = tmp_path / "screened.csv"
    source.write_text("smiles\ninvalid-smiles\n", encoding="utf-8")

    result = run_cli(
        "screen", "--input", str(source), "--output", str(output), "--fail-on-invalid"
    )

    assert result.returncode == 1
    assert output.exists()


def test_screen_refuses_to_overwrite_input(tmp_path) -> None:
    source = tmp_path / "molecules.csv"
    source.write_text("smiles\nCCO\n", encoding="utf-8")

    result = run_cli("screen", "--input", str(source), "--output", str(source))

    assert result.returncode == 2
    assert "must be different" in result.stderr
    assert source.read_text(encoding="utf-8") == "smiles\nCCO\n"


def test_direct_source_launcher_works_without_install_lookup() -> None:
    script = Path(__file__).resolve().parents[1] / "main.py"
    result = subprocess.run(
        [sys.executable, str(script), "analyze", "--smiles", "CCO", "--json"],
        check=False,
        capture_output=True,
        text=True,
    )

    assert result.returncode == 0
    assert json.loads(result.stdout)["valid"] is True


def test_similarity_command_writes_ranked_csv_and_report(tmp_path) -> None:
    source = tmp_path / "molecules.csv"
    output = tmp_path / "similarity.csv"
    report = tmp_path / "similarity.json"
    source.write_text(
        "molecule_id,smiles\npropane,CCC\nethanol,OCC\ninvalid,not-a-smiles\n",
        encoding="utf-8",
    )

    result = run_cli(
        "similarity",
        "--query-smiles",
        "CCO",
        "--input",
        str(source),
        "--output",
        str(output),
        "--report",
        str(report),
        "--top-k",
        "2",
    )

    assert result.returncode == 0
    summary = json.loads(result.stdout)["summary"]
    assert summary == {
        "total_candidates": 3,
        "valid_candidates": 2,
        "invalid_candidates": 1,
        "matches_returned": 2,
    }
    with output.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    assert rows[0]["molecule_id"] == "ethanol"
    assert rows[0]["tanimoto_similarity"] == "1.0"
    report_payload = json.loads(report.read_text(encoding="utf-8"))
    assert report_payload["invalid_candidates"][0]["molecule_id"] == "invalid"


def test_similarity_command_rejects_invalid_query(tmp_path) -> None:
    source = tmp_path / "molecules.csv"
    output = tmp_path / "similarity.csv"
    source.write_text("smiles\nCCO\n", encoding="utf-8")

    result = run_cli(
        "similarity",
        "--query-smiles",
        "invalid-smiles",
        "--input",
        str(source),
        "--output",
        str(output),
    )

    assert result.returncode == 2
    assert "Query SMILES" in result.stderr
    assert not output.exists()
