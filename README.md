# MOLE: Molecular Discovery and Drug Screening Engine

MOLE is a local, reproducible cheminformatics command-line tool built on [RDKit](https://www.rdkit.org/). It analyzes SMILES strings, calculates molecular descriptors, applies transparent structural heuristics, and orders valid records by RDKit's quantitative estimate of drug-likeness (QED).

**Scientific scope:** MOLE is a descriptor and rule-based screening aid. It does not perform molecular docking or predict target binding, potency, ADMET, toxicity, clinical efficacy, or experimental suitability. A passing rule filter is not evidence that a compound is safe or effective.

## Features

- Parse, validate, and canonicalize SMILES.
- Calculate molecular weight, calculated LogP, hydrogen-bond donors and acceptors, topological polar surface area (TPSA), rotatable bonds, aromatic ring count, fraction Csp3, and QED.
- Apply Lipinski's rule of five (zero or one violation passes) and Veber-style limits (at most 10 rotatable bonds and TPSA at most 140 Å² by default).
- Screen batches from UTF-8 CSV files, retain invalid structures with row-level errors, and rank valid molecules by QED.
- Export detailed CSV results and an optional JSON summary containing criteria, RDKit version, counts, top candidates, and limitations.
- Rank candidate datasets against a query SMILES using chirality-aware Morgan fingerprints and Tanimoto similarity, with configurable radius, fingerprint size, minimum score, and top-k results.
- Bound input size and row counts, generate collision-free IDs, reject duplicate explicit IDs, escape spreadsheet-formula-like text fields in CSV exports, and write output files atomically.

## Requirements

- Python 3.10 to 3.13
- RDKit 2024.3.1 or newer, below 2027

RDKit is installed as a Python dependency when using the commands below. The package does not require an API key, database, cloud service, or environment variables.

## Installation

```bash
python -m venv .venv
```

Activate the environment:

```bash
# Linux / macOS
source .venv/bin/activate

# Windows PowerShell
.venv\Scripts\Activate.ps1
```

Install MOLE and development tools:

```bash
python -m pip install --upgrade pip
python -m pip install -e ".[dev]"
```

## Usage

Analyze one molecule:

```bash
mole analyze --smiles "CCO" --id ethanol
```

Print a machine-readable result:

```bash
python -m mole analyze --smiles "CCO" --json
```

The repository also provides a direct-source entry point that works without an editable install:

```bash
python main.py analyze --smiles "CCO" --json
```

Screen the included example dataset:

```bash
mole screen --input data/sample_molecules.csv --output results/screened.csv --report results/report.json
```

The CSV must contain a `smiles` column. A `molecule_id` column is optional; missing IDs are generated after reserving explicit IDs in the full batch, so generated IDs cannot collide with later supplied IDs. Duplicate explicit IDs are retained as invalid rows. Header matching is case-insensitive. Additional source columns are ignored by the screening engine.

Return a non-zero exit status after saving results when any structure is invalid:

```bash
mole screen --input data/sample_molecules.csv --output results/screened.csv --fail-on-invalid
```

Invalid structures remain in the results CSV. Their `valid` field is false and `error` describes the parsing or validation problem. Valid rows receive a `rank` based on descending QED; output row order remains the same as input order. Text cells that begin with spreadsheet formula markers (`=`, `+`, `-`, or `@`) or control whitespace are prefixed with an apostrophe in the CSV export to reduce formula-injection risk when opened in spreadsheet software.

### Molecular similarity search

Rank candidate molecules against a reference structure using chirality-aware Morgan fingerprints and Tanimoto similarity:

~~~bash
mole similarity --query-smiles "CCO" --input data/sample_molecules.csv --output results/similarity.csv --report results/similarity.json --top-k 20 --min-similarity 0.30
~~~

The similarity CSV contains ranked valid candidates. The JSON report records the canonical query, RDKit version, fingerprint radius and size, threshold, top-k limit, invalid-candidate diagnostics, and explicit scientific limitations. Invalid candidate rows are reported rather than silently counted as valid. Scores measure fingerprint overlap only; they do not predict binding, potency, efficacy, toxicity, ADMET, or clinical suitability.

## Python API

```python
from mole import (
    ScreeningConfig,
    analyze_smiles,
    rank_similar_molecules,
    screen_records,
    tanimoto_similarity,
)

result = analyze_smiles("CCO", molecule_id="ethanol")
print(result.as_dict())

criteria = ScreeningConfig(max_molecular_weight=500, max_logp=5)
results = screen_records(
    [
        {"molecule_id": "ethanol", "smiles": "CCO"},
        {"molecule_id": "aspirin", "smiles": "CC(=O)Oc1ccccc1C(=O)O"},
    ],
    config=criteria,
)
for molecule in results:
    print(molecule.molecule_id, molecule.qed, molecule.passes_all_filters)

similarity = rank_similar_molecules(
    "CCO",
    [{"molecule_id": "propanol", "smiles": "CCCO"}],
    min_similarity=0.2,
)
print(similarity.hits[0].molecule_id, similarity.hits[0].tanimoto_similarity)
print(tanimoto_similarity("CCO", "CCCO"))
```

`ScreeningConfig` supports `max_molecular_weight`, `max_logp`, `max_hydrogen_bond_donors`, `max_hydrogen_bond_acceptors`, `max_tpsa`, `max_rotatable_bonds`, and `max_smiles_length`. All numeric cut-offs must be finite; negative `max_logp` values are supported for stricter hydrophilic-compound screens. Invalid thresholds raise `ValueError`.

## Output fields

| Field | Meaning |
|---|---|
| `molecular_weight` | RDKit calculated molecular weight in g/mol |
| `logp` | RDKit calculated octanol/water partition coefficient estimate |
| `hydrogen_bond_donors`, `hydrogen_bond_acceptors` | RDKit donor and acceptor counts |
| `tpsa` | Topological polar surface area in Å² |
| `rotatable_bonds` | RDKit rotatable-bond count |
| `aromatic_rings` | RDKit aromatic ring count |
| `fraction_csp3` | Fraction of carbon atoms that are sp3 hybridized |
| `murcko_scaffold_smiles` | Atom/bond-preserving Bemis-Murcko scaffold; blank for acyclic molecules |
| `generic_scaffold_smiles` | Generic Murcko framework with atom and bond types generalized |
| `structural_alerts` | Matching catalog and filter-description labels from PAINS, Brenk, and NIH |
| `has_structural_alerts` | Whether at least one selected catalog entry matched |
| `qed` | RDKit quantitative estimate of drug-likeness, between 0 and 1 |
| `lipinski_violations` | Rule-of-five limits exceeded by the molecule |
| `passes_lipinski` | True when no more than one rule-of-five limit is exceeded |
| `passes_veber` | True when configured TPSA and rotatable-bond limits are met |
| `passes_all_filters` | True when both heuristic checks pass |

These values are calculated molecular descriptors and heuristic flags. They are not experimental measurements.

Structural alerts are separate from the Lipinski/Veber pass flags and do not change QED ranking. The JSON report also includes the selected alert catalogs, the ten most frequent Murcko scaffolds, and exact canonical-structure duplicate groups. Duplicate detection uses RDKit canonical isomeric SMILES equality, so stereoisomers remain distinct; salts and tautomers are not normalized.

### Structural alert interpretation

MOLE checks the RDKit PAINS, Brenk, and NIH filter catalogs and reports the matching catalog label and filter description. These libraries are triage tools, not binary safety or toxicity classifiers. A match is not proof of harm, assay interference, or lack of drug-likeness. No match is not proof of safety. Review matches in chemical and experimental context. See the [RDKit FilterCatalog documentation](https://www.rdkit.org/docs/source/rdkit.Chem.rdfiltercatalog.html) and [RDKit Getting Started guide](https://www.rdkit.org/docs/GettingStartedInPython.html).

The atom-preserving Murcko scaffold removes side chains while retaining the core ring/linker framework. The generic scaffold further generalizes atom and bond types for coarse scaffold grouping. Acyclic molecules have no Murcko scaffold. See the [RDKit MurckoScaffold API](https://www.rdkit.org/docs/source/rdkit.Chem.Scaffolds.MurckoScaffold.html).

## Configuration and input limits

No `.env` settings are needed. The example `.env.example` documents that configuration is handled through the Python API.

Default screening criteria:

- Molecular weight: at most 500 g/mol
- Calculated LogP: at most 5
- Hydrogen-bond donors: at most 5
- Hydrogen-bond acceptors: at most 10
- TPSA: at most 140 Å²
- Rotatable bonds: at most 10
- SMILES length: at most 4,096 characters

Input CSV files are limited to 10 MiB and 100,000 molecule records. Molecule IDs are limited to 128 characters and must be unique within a batch. Invalid molecules do not abort the batch.

## Architecture

See [docs/architecture.md](docs/architecture.md) for module responsibilities, [docs/similarity.md](docs/similarity.md) for fingerprint methodology, and [docs/development-roadmap.md](docs/development-roadmap.md) for prioritized development opportunities. `src/mole` contains the package, `tests` contains unit and integration tests, and `.github/workflows/ci.yml` defines the Python CI matrix.

## Development and tests

```bash
ruff check src tests
pytest
python -m build
python -m mole analyze --smiles "CCO" --json
```

GitHub Actions runs linting, tests, package building, and a CLI smoke test on Python 3.10 through 3.13 for pushes and pull requests targeting `main`.

## Deployment

MOLE is a local command-line scientific utility and has no web server or hosted runtime. Install it in a virtual environment or package it for an internal workstation. No cloud deployment is required or configured.

## Troubleshooting

- **`mole: command not found`:** activate the virtual environment or run `python -m mole`.
- **RDKit installation fails:** use a supported Python version (3.10–3.13) and a current pip, then retry `python -m pip install -e ".[dev]"`.
- **CSV is missing a SMILES column:** add a `smiles` header, or provide the correct name with `--smiles-column`.
- **Invalid SMILES:** check atom symbols, ring closure digits, branch parentheses, and stereochemistry notation. Invalid rows are kept in the CSV output.
- **Output path is invalid:** ensure the parent directory is writable. MOLE creates missing output directories and writes files atomically.

## Project status

See [PLAN.md](PLAN.md), [PROGRESS.md](PROGRESS.md), and [CHANGELOG.md](CHANGELOG.md) for scope, completion tracking, and release history.
