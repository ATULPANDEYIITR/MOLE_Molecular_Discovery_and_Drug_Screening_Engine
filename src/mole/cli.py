"""Command-line interface for MOLE."""

from __future__ import annotations

import argparse
import json
import sys
from collections.abc import Sequence
from pathlib import Path

from .engine import (
    DEFAULT_CONFIG,
    InputDataError,
    analyze_smiles,
    screen_records,
    summarize_results,
)
from .io import load_molecules_csv, write_report_json, write_results_csv


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="mole",
        description="RDKit-backed molecular descriptor analysis and transparent rule screening.",
    )
    subparsers = parser.add_subparsers(dest="command", required=True)

    analyze = subparsers.add_parser("analyze", help="Analyze one SMILES string")
    analyze.add_argument("--smiles", required=True, help="Input SMILES")
    analyze.add_argument("--id", default="MOL-000001", help="Molecule identifier")
    analyze.add_argument("--json", action="store_true", help="Print machine-readable JSON")

    screen = subparsers.add_parser("screen", help="Screen molecules from a CSV file")
    screen.add_argument("--input", required=True, type=Path, help="Input CSV with a SMILES column")
    screen.add_argument("--output", required=True, type=Path, help="Per-molecule output CSV")
    screen.add_argument("--report", type=Path, help="Optional JSON summary report")
    screen.add_argument("--smiles-column", default="smiles", help="SMILES header (default: smiles)")
    screen.add_argument(
        "--id-column", default="molecule_id", help="ID header (default: molecule_id)"
    )
    screen.add_argument(
        "--fail-on-invalid",
        action="store_true",
        help="Return exit code 1 after writing outputs if any input molecule is invalid",
    )
    return parser


def _same_path(first: Path, second: Path) -> bool:
    return first.expanduser().resolve() == second.expanduser().resolve()


def main(argv: Sequence[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    try:
        if args.command == "analyze":
            result = analyze_smiles(args.smiles, molecule_id=args.id)
            if args.json:
                print(json.dumps(result.as_dict(), indent=2, sort_keys=True))
            elif result.valid:
                print(f"Molecule: {result.molecule_id}")
                print(f"Canonical SMILES: {result.canonical_smiles}")
                print(
                    f"Murcko scaffold: {result.murcko_scaffold_smiles or 'None (acyclic molecule)'}"
                )
                print(
                    "Generic scaffold: "
                    f"{result.generic_scaffold_smiles or 'None (acyclic molecule)'}"
                )
                if result.structural_alerts:
                    print(f"Structural alerts ({len(result.structural_alerts)}):")
                    for alert in result.structural_alerts[:10]:
                        print(f"  - {alert}")
                    if len(result.structural_alerts) > 10:
                        print(f"  ... {len(result.structural_alerts) - 10} more in JSON output")
                else:
                    print("Structural alerts: none detected in PAINS/Brenk/NIH catalogs")
                print(f"Molecular weight: {result.molecular_weight:.3f} g/mol")
                print(f"LogP: {result.logp:.3f}")
                print(f"TPSA: {result.tpsa:.3f} Å²")
                print(
                    f"HBD / HBA: {result.hydrogen_bond_donors} / "
                    f"{result.hydrogen_bond_acceptors}"
                )
                print(f"Rotatable bonds: {result.rotatable_bonds}")
                print(f"QED: {result.qed:.4f}")
                print(f"Lipinski: {'PASS' if result.passes_lipinski else 'CHECK'}")
                print(f"Veber: {'PASS' if result.passes_veber else 'CHECK'}")
                print(
                    "Note: heuristic descriptors only; not a potency, safety, "
                    "or efficacy prediction."
                )
            else:
                error_output = json.dumps(result.as_dict(), indent=2) if args.json else result.error
                print(error_output, file=sys.stderr)
                return 2
            return 0

        if args.command == "screen":
            if _same_path(args.input, args.output):
                raise InputDataError("Input and output paths must be different")
            if args.report and (
                _same_path(args.input, args.report) or _same_path(args.output, args.report)
            ):
                raise InputDataError("Input, output, and report paths must be different")
            records = load_molecules_csv(args.input, args.smiles_column, args.id_column)
            results = screen_records(
                records,
                smiles_column="smiles",
                id_column="molecule_id",
                config=DEFAULT_CONFIG,
            )
            write_results_csv(args.output, results)
            if args.report:
                write_report_json(args.report, results, DEFAULT_CONFIG, args.input)
            summary = summarize_results(results)
            output_summary = {
                "summary": summary,
                "output_csv": str(args.output),
                "report": str(args.report) if args.report else None,
            }
            print(json.dumps(output_summary, indent=2))
            return 1 if args.fail_on_invalid and summary["invalid_molecules"] else 0

        raise AssertionError("Unhandled command")
    except (InputDataError, OSError, ValueError) as exc:
        print(f"mole: error: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
