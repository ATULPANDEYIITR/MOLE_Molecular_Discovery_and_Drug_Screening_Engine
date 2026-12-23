"""Typed result models used by the MOLE screening engine."""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass
from typing import Any


@dataclass(frozen=True, slots=True)
class ScreeningConfig:
    """Transparent descriptor cut-offs used by the screening rules."""

    max_molecular_weight: float = 500.0
    max_logp: float = 5.0
    max_hydrogen_bond_donors: int = 5
    max_hydrogen_bond_acceptors: int = 10
    max_tpsa: float = 140.0
    max_rotatable_bonds: int = 10
    max_smiles_length: int = 4096

    def __post_init__(self) -> None:
        numeric_positive = {
            "max_molecular_weight": self.max_molecular_weight,
            "max_tpsa": self.max_tpsa,
        }
        for name, value in numeric_positive.items():
            valid_number = (
                not isinstance(value, bool)
                and isinstance(value, (int, float))
                and math.isfinite(value)
                and value > 0
            )
            if not valid_number:
                raise ValueError(f"{name} must be a finite positive number")
        valid_logp = (
            not isinstance(self.max_logp, bool)
            and isinstance(self.max_logp, (int, float))
            and math.isfinite(self.max_logp)
        )
        if not valid_logp:
            raise ValueError("max_logp must be a finite number")
        integer_limits = {
            "max_hydrogen_bond_donors": self.max_hydrogen_bond_donors,
            "max_hydrogen_bond_acceptors": self.max_hydrogen_bond_acceptors,
            "max_rotatable_bonds": self.max_rotatable_bonds,
            "max_smiles_length": self.max_smiles_length,
        }
        for name, value in integer_limits.items():
            if isinstance(value, bool) or not isinstance(value, int) or value < 0:
                raise ValueError(f"{name} must be a non-negative integer")
        if self.max_smiles_length == 0:
            raise ValueError("max_smiles_length must be a positive integer")

    def as_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True, slots=True)
class MoleculeResult:
    """Analysis result for one input molecule; invalid rows are retained."""

    molecule_id: str
    smiles: str
    valid: bool
    canonical_smiles: str | None = None
    murcko_scaffold_smiles: str | None = None
    generic_scaffold_smiles: str | None = None
    structural_alerts: tuple[str, ...] = ()
    has_structural_alerts: bool | None = None
    error: str | None = None
    molecular_weight: float | None = None
    logp: float | None = None
    hydrogen_bond_donors: int | None = None
    hydrogen_bond_acceptors: int | None = None
    tpsa: float | None = None
    rotatable_bonds: int | None = None
    aromatic_rings: int | None = None
    fraction_csp3: float | None = None
    qed: float | None = None
    lipinski_violations: tuple[str, ...] = ()
    passes_lipinski: bool | None = None
    passes_veber: bool | None = None
    passes_all_filters: bool | None = None
    rank: int | None = None

    def as_dict(self) -> dict[str, Any]:
        data = asdict(self)
        data["lipinski_violations"] = list(self.lipinski_violations)
        data["structural_alerts"] = list(self.structural_alerts)
        return data
