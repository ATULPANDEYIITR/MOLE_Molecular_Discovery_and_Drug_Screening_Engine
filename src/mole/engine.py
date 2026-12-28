"""RDKit-backed molecular analysis and transparent screening rules."""

from __future__ import annotations

import math
from collections.abc import Iterable, Mapping
from dataclasses import replace
from functools import lru_cache
from typing import Any

from rdkit import Chem, rdBase
from rdkit.Chem import QED, Crippen, Descriptors, Lipinski, rdMolDescriptors
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams
from rdkit.Chem.Scaffolds import MurckoScaffold

from .models import MoleculeResult, ScreeningConfig

DEFAULT_CONFIG = ScreeningConfig()
MAX_INPUT_BYTES = 10 * 1024 * 1024
MAX_RECORDS = 100_000
MAX_MOLECULE_ID_LENGTH = 128


@lru_cache(maxsize=1)
def _structural_alert_catalog() -> FilterCatalog:
    """Build the read-only RDKit advisory catalog once per process."""
    params = FilterCatalogParams()
    params.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)
    params.AddCatalog(FilterCatalogParams.FilterCatalogs.BRENK)
    params.AddCatalog(FilterCatalogParams.FilterCatalogs.NIH)
    return FilterCatalog(params)


def _find_structural_alerts(molecule: Chem.Mol) -> tuple[str, ...]:
    """Return stable catalog labels for matches in the selected RDKit catalogs."""
    alerts: set[str] = set()
    for entry in _structural_alert_catalog().GetMatches(molecule):
        catalog = entry.GetProp("FilterSet") if entry.HasProp("FilterSet") else "RDKit"
        alerts.add(f"{catalog}:{entry.GetDescription()}")
    return tuple(sorted(alerts))


def _scaffold_smiles(molecule: Chem.Mol) -> tuple[str | None, str | None]:
    """Return specific and generic Bemis-Murcko scaffolds, or None for acyclic molecules."""
    scaffold = MurckoScaffold.GetScaffoldForMol(molecule)
    if scaffold.GetNumAtoms() == 0:
        return None, None
    generic = MurckoScaffold.MakeScaffoldGeneric(scaffold)
    return (
        Chem.MolToSmiles(scaffold, canonical=True),
        Chem.MolToSmiles(generic, canonical=True),
    )


class InputDataError(ValueError):
    """Raised when an input dataset cannot be read safely or consistently."""


def _invalid_result(molecule_id: str, smiles: str, message: str) -> MoleculeResult:
    return MoleculeResult(
        molecule_id=molecule_id,
        smiles=smiles,
        valid=False,
        error=message,
    )


def analyze_smiles(
    smiles: str,
    molecule_id: str = "MOL-000001",
    config: ScreeningConfig = DEFAULT_CONFIG,
) -> MoleculeResult:
    """Calculate descriptors and transparent structural filters for one SMILES.

    This function does not predict target binding, potency, toxicity, clinical
    efficacy, or experimental suitability.
    """
    if not isinstance(smiles, str):
        return _invalid_result(str(molecule_id), "", "SMILES must be a string")

    normalized_smiles = smiles.strip()
    normalized_id = str(molecule_id).strip()

    if not normalized_id:
        normalized_id = "MOL-000001"
    if len(normalized_id) > MAX_MOLECULE_ID_LENGTH:
        return _invalid_result(
            normalized_id, normalized_smiles, "Molecule ID exceeds 128 characters"
        )
    if not normalized_smiles:
        return _invalid_result(normalized_id, normalized_smiles, "SMILES is empty")
    if len(normalized_smiles) > config.max_smiles_length:
        return _invalid_result(
            normalized_id,
            normalized_smiles,
            f"SMILES exceeds the configured limit of {config.max_smiles_length} characters",
        )

    try:
        with rdBase.BlockLogs():
            molecule = Chem.MolFromSmiles(normalized_smiles)
        if molecule is None:
            return _invalid_result(
                normalized_id, normalized_smiles, "RDKit could not parse the SMILES"
            )

        molecular_weight = float(Descriptors.MolWt(molecule))
        logp = float(Crippen.MolLogP(molecule))
        hbd = int(Lipinski.NumHDonors(molecule))
        hba = int(Lipinski.NumHAcceptors(molecule))
        tpsa = float(rdMolDescriptors.CalcTPSA(molecule))
        rotatable_bonds = int(Lipinski.NumRotatableBonds(molecule))
        aromatic_rings = int(rdMolDescriptors.CalcNumAromaticRings(molecule))
        fraction_csp3 = float(rdMolDescriptors.CalcFractionCSP3(molecule))
        qed = float(QED.qed(molecule))
        numeric_values = (molecular_weight, logp, tpsa, fraction_csp3, qed)
        if not all(math.isfinite(value) for value in numeric_values):
            return _invalid_result(
                normalized_id, normalized_smiles, "RDKit returned a non-finite descriptor"
            )

        murcko_scaffold, generic_scaffold = _scaffold_smiles(molecule)
        structural_alerts = _find_structural_alerts(molecule)

        violations: list[str] = []
        if molecular_weight > config.max_molecular_weight:
            violations.append("molecular_weight")
        if logp > config.max_logp:
            violations.append("logp")
        if hbd > config.max_hydrogen_bond_donors:
            violations.append("hydrogen_bond_donors")
        if hba > config.max_hydrogen_bond_acceptors:
            violations.append("hydrogen_bond_acceptors")

        # Lipinski's rule of five convention allows up to one violation.
        passes_lipinski = len(violations) <= 1
        passes_veber = (
            rotatable_bonds <= config.max_rotatable_bonds and tpsa <= config.max_tpsa
        )
        return MoleculeResult(
            molecule_id=normalized_id,
            smiles=normalized_smiles,
            valid=True,
            canonical_smiles=Chem.MolToSmiles(molecule, canonical=True),
            murcko_scaffold_smiles=murcko_scaffold,
            generic_scaffold_smiles=generic_scaffold,
            structural_alerts=structural_alerts,
            has_structural_alerts=bool(structural_alerts),
            molecular_weight=molecular_weight,
            logp=logp,
            hydrogen_bond_donors=hbd,
            hydrogen_bond_acceptors=hba,
            tpsa=tpsa,
            rotatable_bonds=rotatable_bonds,
            aromatic_rings=aromatic_rings,
            fraction_csp3=fraction_csp3,
            qed=qed,
            lipinski_violations=tuple(violations),
            passes_lipinski=passes_lipinski,
            passes_veber=passes_veber,
            passes_all_filters=passes_lipinski and passes_veber,
        )
    except (ArithmeticError, RuntimeError, ValueError, TypeError) as exc:
        return _invalid_result(normalized_id, normalized_smiles, f"Molecule analysis failed: {exc}")


def screen_records(
    records: Iterable[Mapping[str, Any]],
    smiles_column: str = "smiles",
    id_column: str = "molecule_id",
    config: ScreeningConfig = DEFAULT_CONFIG,
) -> list[MoleculeResult]:
    """Analyze input mappings, retaining invalid records and input order."""
    if not smiles_column:
        raise InputDataError("SMILES column name cannot be empty")

    materialized_records: list[Mapping[str, Any]] = []
    for index, record in enumerate(records, start=1):
        if index > MAX_RECORDS:
            raise InputDataError(f"Input exceeds the limit of {MAX_RECORDS:,} molecules")
        if not isinstance(record, Mapping):
            raise InputDataError(f"Record {index} is not a mapping")
        materialized_records.append(record)

    if not materialized_records:
        raise InputDataError("Input dataset contains no molecule records")

    # Reserve explicit IDs before generating any missing IDs. This prevents a
    # generated ID on an early row from colliding with a supplied ID later on.
    reserved_ids: set[str] = set()
    for record in materialized_records:
        raw_id = record.get(id_column) if id_column else None
        explicit_id = str(raw_id).strip() if raw_id is not None else ""
        if explicit_id and len(explicit_id) <= MAX_MOLECULE_ID_LENGTH:
            reserved_ids.add(explicit_id)

    results: list[MoleculeResult] = []
    seen_ids: set[str] = set()
    for index, record in enumerate(materialized_records, start=1):
        raw_id = record.get(id_column) if id_column else None
        molecule_id = str(raw_id).strip() if raw_id is not None else ""
        if not molecule_id:
            base_id = f"MOL-{index:06d}"
            molecule_id = base_id
            suffix = 1
            while molecule_id in reserved_ids or molecule_id in seen_ids:
                molecule_id = f"{base_id}-{suffix}"
                suffix += 1

        raw_smiles = record.get(smiles_column)
        smiles = (
            raw_smiles
            if isinstance(raw_smiles, str)
            else ("" if raw_smiles is None else str(raw_smiles))
        )

        if molecule_id in seen_ids:
            result = _invalid_result(molecule_id, smiles.strip(), "Duplicate molecule ID")
        elif len(molecule_id) > MAX_MOLECULE_ID_LENGTH:
            result = _invalid_result(
                molecule_id, smiles.strip(), "Molecule ID exceeds 128 characters"
            )
        else:
            seen_ids.add(molecule_id)
            result = analyze_smiles(smiles, molecule_id=molecule_id, config=config)
        results.append(result)

    if not results:
        raise InputDataError("Input dataset contains no molecule records")

    ranked = sorted(
        (result for result in results if result.valid and result.qed is not None),
        key=lambda result: (-float(result.qed), result.molecule_id),
    )
    ranks = {result.molecule_id: rank for rank, result in enumerate(ranked, start=1)}
    return [replace(result, rank=ranks.get(result.molecule_id)) for result in results]


def summarize_results(results: Iterable[MoleculeResult]) -> dict[str, int]:
    """Return quality, filter, scaffold, and exact-structure summary counts."""
    items = list(results)
    valid = [item for item in items if item.valid]
    canonical_counts: dict[str, int] = {}
    for item in valid:
        if item.canonical_smiles:
            canonical_counts[item.canonical_smiles] = (
                canonical_counts.get(item.canonical_smiles, 0) + 1
            )
    return {
        "total_molecules": len(items),
        "valid_molecules": len(valid),
        "invalid_molecules": len(items) - len(valid),
        "passes_lipinski": sum(item.passes_lipinski is True for item in valid),
        "passes_veber": sum(item.passes_veber is True for item in valid),
        "passes_all_filters": sum(item.passes_all_filters is True for item in valid),
        "molecules_with_structural_alerts": sum(
            item.has_structural_alerts is True for item in valid
        ),
        "unique_murcko_scaffolds": len(
            {item.murcko_scaffold_smiles for item in valid if item.murcko_scaffold_smiles}
        ),
        "unique_canonical_structures": len(canonical_counts),
        "duplicate_structure_groups": sum(count > 1 for count in canonical_counts.values()),
        "duplicate_structure_records": sum(
            count - 1 for count in canonical_counts.values() if count > 1
        ),
    }
