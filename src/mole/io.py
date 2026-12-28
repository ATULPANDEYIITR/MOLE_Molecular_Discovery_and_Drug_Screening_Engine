"""Bounded CSV input and atomic CSV/JSON output helpers."""

from __future__ import annotations

import csv
import json
import os
import tempfile
from pathlib import Path
from typing import Any

from .engine import MAX_INPUT_BYTES, MAX_RECORDS, InputDataError, summarize_results
from .models import MoleculeResult, ScreeningConfig
from .similarity import SimilaritySearchReport


def load_molecules_csv(
    path: str | Path,
    smiles_column: str = "smiles",
    id_column: str = "molecule_id",
) -> list[dict[str, str]]:
    """Load a UTF-8 CSV with a case-insensitive SMILES header and bounded size."""
    input_path = Path(path)
    try:
        file_size = input_path.stat().st_size
    except OSError as exc:
        raise InputDataError(f"Cannot access input file '{input_path}': {exc}") from exc
    if file_size > MAX_INPUT_BYTES:
        raise InputDataError(f"Input file exceeds the {MAX_INPUT_BYTES // (1024 * 1024)} MiB limit")

    try:
        with input_path.open("r", encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle)
            if not reader.fieldnames:
                raise InputDataError("CSV must include a header row")
            normalized_headers = [
                header.strip().casefold()
                for header in reader.fieldnames
                if header is not None
            ]
            if len(normalized_headers) != len(reader.fieldnames) or any(
                not header for header in normalized_headers
            ):
                raise InputDataError("CSV contains an empty column name")
            if len(set(normalized_headers)) != len(normalized_headers):
                raise InputDataError("CSV contains duplicate column names")
            header_lookup = {header.strip().casefold(): header for header in reader.fieldnames}
            smiles_header = header_lookup.get(smiles_column.strip().casefold())
            if smiles_header is None:
                raise InputDataError(f"CSV is missing the required SMILES column '{smiles_column}'")
            id_header = header_lookup.get(id_column.strip().casefold()) if id_column else None

            records: list[dict[str, str]] = []
            for row_number, row in enumerate(reader, start=2):
                if row_number > MAX_RECORDS + 1:
                    raise InputDataError(f"CSV exceeds the limit of {MAX_RECORDS:,} molecules")
                if None in row:
                    raise InputDataError(
                        f"CSV row {row_number} contains more values than the header"
                    )
                records.append(
                    {
                        "smiles": row.get(smiles_header) or "",
                        "molecule_id": row.get(id_header) or "" if id_header else "",
                    }
                )
    except UnicodeDecodeError as exc:
        raise InputDataError("Input CSV must use UTF-8 encoding") from exc
    except csv.Error as exc:
        raise InputDataError(f"Could not parse CSV: {exc}") from exc
    except OSError as exc:
        raise InputDataError(f"Could not read input CSV: {exc}") from exc

    if not records:
        raise InputDataError("CSV contains no molecule records")
    return records


def _atomic_write(path: str | Path, writer: Any) -> None:
    destination = Path(path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary_path: str | None = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="w", encoding="utf-8", newline="", dir=destination.parent, delete=False
        ) as handle:
            temporary_path = handle.name
            writer(handle)
        os.replace(temporary_path, destination)
        temporary_path = None
    finally:
        if temporary_path and os.path.exists(temporary_path):
            os.unlink(temporary_path)


def _spreadsheet_safe(value: Any) -> Any:
    """Escape untrusted text that spreadsheet applications may treat as formulas."""
    if not isinstance(value, str):
        return value
    first_non_space = value.lstrip(" \t\r\n")
    if value.startswith(("\t", "\r", "\n")) or (
        first_non_space and first_non_space[0] in "=+-@"
    ):
        return "'" + value
    return value


def write_results_csv(path: str | Path, results: list[MoleculeResult]) -> None:
    """Write complete per-molecule results without partial destination files.

    Text fields that resemble spreadsheet formulas are prefixed with an
    apostrophe to reduce CSV formula-injection risk when opened in office tools.
    """
    fieldnames = [
        "rank",
        "molecule_id",
        "smiles",
        "canonical_smiles",
        "murcko_scaffold_smiles",
        "generic_scaffold_smiles",
        "has_structural_alerts",
        "structural_alerts",
        "valid",
        "error",
        "molecular_weight",
        "logp",
        "hydrogen_bond_donors",
        "hydrogen_bond_acceptors",
        "tpsa",
        "rotatable_bonds",
        "aromatic_rings",
        "fraction_csp3",
        "qed",
        "lipinski_violations",
        "passes_lipinski",
        "passes_veber",
        "passes_all_filters",
    ]

    def write(handle: Any) -> None:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for result in results:
            row = result.as_dict()
            row["lipinski_violations"] = ";".join(result.lipinski_violations)
            row["structural_alerts"] = ";".join(result.structural_alerts)
            writer.writerow({key: _spreadsheet_safe(value) for key, value in row.items()})

    _atomic_write(path, write)


def write_report_json(
    path: str | Path,
    results: list[MoleculeResult],
    config: ScreeningConfig,
    input_file: str | Path,
) -> None:
    """Write reproducibility metadata, count summary, and ranked valid records."""
    ranked = sorted(
        (result for result in results if result.valid),
        key=lambda result: result.rank or 10**12,
    )
    scaffold_counts: dict[str, int] = {}
    for result in ranked:
        if result.murcko_scaffold_smiles:
            scaffold_counts[result.murcko_scaffold_smiles] = (
                scaffold_counts.get(result.murcko_scaffold_smiles, 0) + 1
            )
    top_scaffolds = sorted(
        (
            {"scaffold": scaffold, "molecule_count": count}
            for scaffold, count in scaffold_counts.items()
        ),
        key=lambda item: (-item["molecule_count"], item["scaffold"]),
    )[:10]
    canonical_groups: dict[str, list[str]] = {}
    for result in ranked:
        if result.canonical_smiles:
            canonical_groups.setdefault(result.canonical_smiles, []).append(result.molecule_id)
    duplicate_structures = sorted(
        (
            {
                "canonical_smiles": canonical_smiles,
                "molecule_count": len(molecule_ids),
                "molecule_ids": sorted(
                    molecule_ids, key=lambda value: (value.casefold(), value)
                ),
            }
            for canonical_smiles, molecule_ids in canonical_groups.items()
            if len(molecule_ids) > 1
        ),
        key=lambda item: (-item["molecule_count"], item["canonical_smiles"]),
    )
    payload = {
        "engine": "MOLE",
        "engine_version": "0.1.0",
        "rdkit_version": __import__("rdkit").__version__,
        "input_file": str(input_file),
        "screening_scope": (
            "descriptor analysis, advisory structural-alert triage, and "
            "rule-based prioritization only"
        ),
        "structural_alert_catalogs": ["PAINS", "BRENK", "NIH"],
        "scaffold_method": "RDKit Bemis-Murcko scaffold decomposition",
        "top_scaffolds": top_scaffolds,
        "duplicate_structure_method": (
            "RDKit canonical isomeric SMILES equality; no salt or tautomer normalization"
        ),
        "duplicate_structures": duplicate_structures,
        "summary": summarize_results(results),
        "criteria": config.as_dict(),
        "ranking_metric": "RDKit QED (drug-likeness estimate), descending",
        "top_candidates": [result.as_dict() for result in ranked[:10]],
        "limitations": [
            "QED is a drug-likeness estimate, not a binding-affinity or potency prediction.",
            (
                "Rule filters are heuristic and do not establish safety, efficacy, "
                "or clinical suitability."
            ),
            (
                "PAINS, Brenk, and NIH catalog matches are advisory structural alerts; "
                "they do not prove toxicity, assay interference, or lack of suitability."
            ),
            (
                "Structural-alert catalogs may produce context-dependent false positives "
                "and false negatives and require expert review."
            ),
            (
                "No docking, target-specific scoring, ADMET prediction, "
                "or experimental validation is performed."
            ),
        ],
    }
    _atomic_write(path, lambda handle: json.dump(payload, handle, indent=2, sort_keys=True))


def write_similarity_csv(path: str | Path, report: SimilaritySearchReport) -> None:
    """Write ranked similarity matches as an atomic, spreadsheet-safe CSV."""
    fieldnames = [
        "rank",
        "molecule_id",
        "smiles",
        "canonical_smiles",
        "tanimoto_similarity",
    ]

    def write(handle: Any) -> None:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for hit in report.hits:
            writer.writerow(
                {key: _spreadsheet_safe(value) for key, value in hit.as_dict().items()}
            )

    _atomic_write(path, write)


def write_similarity_report_json(path: str | Path, report: SimilaritySearchReport) -> None:
    """Write the complete similarity method, ranked results, and invalid-row diagnostics."""
    _atomic_write(
        path,
        lambda handle: json.dump(report.as_dict(), handle, indent=2, sort_keys=True),
    )
