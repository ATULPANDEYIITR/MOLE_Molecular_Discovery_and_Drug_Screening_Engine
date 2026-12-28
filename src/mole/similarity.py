"""Morgan-fingerprint similarity search for molecular candidate datasets."""

from __future__ import annotations

import math
from collections.abc import Iterable, Mapping
from dataclasses import asdict, dataclass
from typing import Any

from rdkit import Chem, DataStructs, rdBase
from rdkit.Chem import rdFingerprintGenerator

from .engine import MAX_MOLECULE_ID_LENGTH, MAX_RECORDS, MAX_SMILES_LENGTH, InputDataError

DEFAULT_RADIUS = 2
DEFAULT_FP_SIZE = 2048
MAX_FINGERPRINT_RADIUS = 6
MAX_FINGERPRINT_SIZE = 65_536


@dataclass(frozen=True, slots=True)
class SimilarityHit:
    """A valid candidate ranked against a query molecule."""

    rank: int
    molecule_id: str
    smiles: str
    canonical_smiles: str
    tanimoto_similarity: float

    def as_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True, slots=True)
class InvalidCandidate:
    """A candidate excluded from similarity ranking, with a row-level reason."""

    molecule_id: str
    smiles: str
    error: str

    def as_dict(self) -> dict[str, str]:
        return asdict(self)


@dataclass(frozen=True, slots=True)
class SimilaritySearchReport:
    """Reproducible result and diagnostics for one similarity-search run."""

    query_smiles: str
    canonical_query_smiles: str
    radius: int
    fingerprint_size: int
    min_similarity: float
    top_k: int
    total_candidates: int
    valid_candidates: int
    hits: tuple[SimilarityHit, ...]
    invalid_candidates: tuple[InvalidCandidate, ...]

    def as_dict(self) -> dict[str, Any]:
        """Return a JSON-serializable report with method and scope metadata."""
        return {
            "engine": "MOLE",
            "engine_version": "0.1.0",
            "rdkit_version": rdBase.rdkitVersion,
            "query": {
                "input_smiles": self.query_smiles,
                "canonical_smiles": self.canonical_query_smiles,
            },
            "method": {
                "fingerprint": "Morgan",
                "radius": self.radius,
                "size_bits": self.fingerprint_size,
                "include_chirality": True,
                "similarity_metric": "Tanimoto",
            },
            "criteria": {
                "minimum_similarity": self.min_similarity,
                "top_k": self.top_k,
            },
            "summary": {
                "total_candidates": self.total_candidates,
                "valid_candidates": self.valid_candidates,
                "invalid_candidates": len(self.invalid_candidates),
                "matches_returned": len(self.hits),
            },
            "results": [hit.as_dict() for hit in self.hits],
            "invalid_candidates": [item.as_dict() for item in self.invalid_candidates],
            "limitations": [
                (
                    "Fingerprint similarity measures representation overlap, not target binding, "
                    "potency, efficacy, toxicity, ADMET, or clinical suitability."
                ),
                (
                    "Results depend on the fingerprint radius, size, chirality setting, and "
                    "threshold; review close analogues in chemical and experimental context."
                ),
            ],
        }


def _validated_options(radius: int, fp_size: int) -> None:
    if isinstance(radius, bool) or not isinstance(radius, int):
        raise InputDataError("Fingerprint radius must be an integer")
    if not 0 <= radius <= MAX_FINGERPRINT_RADIUS:
        raise InputDataError(
            f"Fingerprint radius must be between 0 and {MAX_FINGERPRINT_RADIUS}"
        )
    if isinstance(fp_size, bool) or not isinstance(fp_size, int):
        raise InputDataError("Fingerprint size must be an integer")
    if not 128 <= fp_size <= MAX_FINGERPRINT_SIZE:
        raise InputDataError(
            f"Fingerprint size must be between 128 and {MAX_FINGERPRINT_SIZE:,} bits"
        )


def _parse_smiles(smiles: str, *, label: str) -> Chem.Mol:
    if not isinstance(smiles, str):
        raise InputDataError(f"{label} SMILES must be a string")
    normalized = smiles.strip()
    if not normalized:
        raise InputDataError(f"{label} SMILES is empty")
    if len(normalized) > MAX_SMILES_LENGTH:
        raise InputDataError(f"{label} SMILES exceeds {MAX_SMILES_LENGTH:,} characters")
    try:
        with rdBase.BlockLogs():
            molecule = Chem.MolFromSmiles(normalized)
    except (RuntimeError, TypeError, ValueError) as exc:
        raise InputDataError(f"{label} SMILES could not be parsed: {exc}") from exc
    if molecule is None:
        raise InputDataError(f"{label} SMILES could not be parsed by RDKit")
    return molecule


def _generator(radius: int, fp_size: int):
    return rdFingerprintGenerator.GetMorganGenerator(
        radius=radius,
        fpSize=fp_size,
        includeChirality=True,
    )


def tanimoto_similarity(
    first_smiles: str,
    second_smiles: str,
    *,
    radius: int = DEFAULT_RADIUS,
    fp_size: int = DEFAULT_FP_SIZE,
) -> float:
    """Calculate chirality-aware Morgan/Tanimoto similarity for two SMILES."""
    _validated_options(radius, fp_size)
    first = _parse_smiles(first_smiles, label="First molecule")
    second = _parse_smiles(second_smiles, label="Second molecule")
    generator = _generator(radius, fp_size)
    first_fp = generator.GetFingerprint(first)
    second_fp = generator.GetFingerprint(second)
    return float(DataStructs.TanimotoSimilarity(first_fp, second_fp))


def rank_similar_molecules(
    query_smiles: str,
    records: Iterable[Mapping[str, Any]],
    *,
    smiles_column: str = "smiles",
    id_column: str = "molecule_id",
    top_k: int = 10,
    min_similarity: float = 0.0,
    radius: int = DEFAULT_RADIUS,
    fp_size: int = DEFAULT_FP_SIZE,
) -> SimilaritySearchReport:
    """Rank valid candidates by Morgan/Tanimoto similarity to a query.

    Input order is retained only for row diagnostics. Matches are sorted by
    descending similarity, then case-insensitive and exact molecule ID for
    deterministic ties. Invalid candidates are reported rather than discarded
    silently. This is structural similarity search, not activity prediction.
    """
    _validated_options(radius, fp_size)
    if isinstance(top_k, bool) or not isinstance(top_k, int) or not 1 <= top_k <= MAX_RECORDS:
        raise InputDataError(f"top_k must be an integer between 1 and {MAX_RECORDS:,}")
    if (
        isinstance(min_similarity, bool)
        or not isinstance(min_similarity, (int, float))
        or not math.isfinite(min_similarity)
        or not 0.0 <= min_similarity <= 1.0
    ):
        raise InputDataError("Minimum similarity must be a finite number between 0 and 1")
    if not isinstance(smiles_column, str) or not smiles_column.strip():
        raise InputDataError("SMILES column name cannot be empty")
    if id_column is not None and not isinstance(id_column, str):
        raise InputDataError("ID column name must be a string")

    query_molecule = _parse_smiles(query_smiles, label="Query")
    normalized_query = query_smiles.strip()
    canonical_query = Chem.MolToSmiles(query_molecule, canonical=True)
    generator = _generator(radius, fp_size)
    query_fingerprint = generator.GetFingerprint(query_molecule)

    materialized: list[Mapping[str, Any]] = []
    for index, record in enumerate(records, start=1):
        if index > MAX_RECORDS:
            raise InputDataError(f"Input exceeds the limit of {MAX_RECORDS:,} molecules")
        if not isinstance(record, Mapping):
            raise InputDataError(f"Record {index} is not a mapping")
        materialized.append(record)
    if not materialized:
        raise InputDataError("Input dataset contains no molecule records")

    reserved_ids: set[str] = set()
    for record in materialized:
        raw_id = record.get(id_column) if id_column else None
        explicit_id = str(raw_id).strip() if raw_id is not None else ""
        if explicit_id and len(explicit_id) <= MAX_MOLECULE_ID_LENGTH:
            reserved_ids.add(explicit_id)

    seen_ids: set[str] = set()
    scored: list[tuple[float, str, str, str]] = []
    invalid: list[InvalidCandidate] = []
    valid_count = 0

    for index, record in enumerate(materialized, start=1):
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
        normalized_smiles = smiles.strip()

        if molecule_id in seen_ids:
            invalid.append(
                InvalidCandidate(molecule_id, normalized_smiles, "Duplicate molecule ID")
            )
            continue
        seen_ids.add(molecule_id)
        if len(molecule_id) > MAX_MOLECULE_ID_LENGTH:
            invalid.append(
                InvalidCandidate(
                    molecule_id, normalized_smiles, "Molecule ID exceeds 128 characters"
                )
            )
            continue

        try:
            candidate = _parse_smiles(normalized_smiles, label=f"Candidate '{molecule_id}'")
            fingerprint = generator.GetFingerprint(candidate)
            similarity = float(DataStructs.TanimotoSimilarity(query_fingerprint, fingerprint))
            canonical = Chem.MolToSmiles(candidate, canonical=True)
        except InputDataError as exc:
            invalid.append(InvalidCandidate(molecule_id, normalized_smiles, str(exc)))
            continue
        valid_count += 1
        if similarity >= float(min_similarity):
            scored.append((similarity, molecule_id, normalized_smiles, canonical))

    scored.sort(key=lambda item: (-item[0], item[1].casefold(), item[1], item[3]))
    hits = tuple(
        SimilarityHit(
            rank=rank,
            molecule_id=molecule_id,
            smiles=smiles,
            canonical_smiles=canonical,
            tanimoto_similarity=similarity,
        )
        for rank, (similarity, molecule_id, smiles, canonical) in enumerate(
            scored[:top_k], start=1
        )
    )
    return SimilaritySearchReport(
        query_smiles=normalized_query,
        canonical_query_smiles=canonical_query,
        radius=radius,
        fingerprint_size=fp_size,
        min_similarity=float(min_similarity),
        top_k=top_k,
        total_candidates=len(materialized),
        valid_candidates=valid_count,
        hits=hits,
        invalid_candidates=tuple(invalid),
    )
