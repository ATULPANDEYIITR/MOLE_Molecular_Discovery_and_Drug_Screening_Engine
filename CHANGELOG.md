# Changelog

## [Unreleased]

### Added

- Add chirality-aware Morgan/Tanimoto candidate similarity search with deterministic top-k ranking, invalid-row diagnostics, CSV export, and JSON provenance.
- Report exact canonical-structure duplicate groups and duplicate-record counts while preserving stereochemical distinctions and input rows.
- Extract Bemis-Murcko scaffolds and generic frameworks for molecule-series grouping.
- Report advisory PAINS, Brenk, and NIH substructure-alert matches and batch scaffold frequencies.

### Changed

- Generate missing molecule IDs without colliding with explicit IDs elsewhere in a batch.
- Escape spreadsheet-formula-like text values in CSV exports to reduce formula-injection risk.
- Permit finite negative LogP cut-offs for stricter hydrophilic-compound screens.

## [0.1.0] - 2026-12-23

### Added

- RDKit-based SMILES parsing, canonicalization, and molecular descriptors.
- Lipinski and Veber heuristic filters and QED-based drug-likeness ordering.
- Batch CSV screening with retained invalid rows and optional JSON run reports.
- `mole analyze` and `mole screen` command-line workflows.
- Sample molecular dataset, automated tests, Python packaging, and GitHub Actions CI.
- Architecture, setup, usage, scope, and troubleshooting documentation.

### Changed

- Replaced the initialization-only scaffold with a Python/RDKit application.
- Removed unused C++ hello-world and CMake bootstrap files.

### Scientific limitations

- No docking, target-specific affinity, potency, ADMET, toxicity, efficacy, or clinical predictions are included.
