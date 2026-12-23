from __future__ import annotations

import pytest

from mole.engine import InputDataError, analyze_smiles, screen_records, summarize_results
from mole.models import ScreeningConfig


def test_analyze_smiles_returns_expected_descriptors() -> None:
    result = analyze_smiles("CCO", molecule_id="ethanol")

    assert result.valid is True
    assert result.canonical_smiles == "CCO"
    assert result.molecular_weight == pytest.approx(46.069, abs=0.01)
    assert result.hydrogen_bond_donors == 1
    assert result.hydrogen_bond_acceptors == 1
    assert 0 <= result.qed <= 1
    assert result.passes_lipinski is True
    assert result.passes_veber is True


def test_invalid_smiles_is_a_result_not_a_crash() -> None:
    result = analyze_smiles("not-a-smiles")

    assert result.valid is False
    assert result.error
    assert result.canonical_smiles is None


@pytest.mark.parametrize("value", ["", "   "])
def test_empty_smiles_is_rejected(value: str) -> None:
    assert analyze_smiles(value).valid is False


def test_smiles_length_is_bounded() -> None:
    config = ScreeningConfig(max_smiles_length=3)
    result = analyze_smiles("CCCC", config=config)

    assert result.valid is False
    assert "configured limit" in result.error


def test_molecule_id_length_is_bounded() -> None:
    result = analyze_smiles("CCO", molecule_id="x" * 129)

    assert result.valid is False
    assert "Molecule ID" in result.error


def test_lipinski_accepts_one_violation_but_not_two() -> None:
    one_violation = analyze_smiles("CCO", config=ScreeningConfig(max_molecular_weight=10))
    two_violations = analyze_smiles(
        "CCCCCC", config=ScreeningConfig(max_molecular_weight=10, max_logp=0)
    )

    assert one_violation.lipinski_violations == ("molecular_weight",)
    assert one_violation.passes_lipinski is True
    assert len(two_violations.lipinski_violations) == 2
    assert two_violations.passes_lipinski is False


def test_screen_records_preserves_rows_and_ranks_valid_records() -> None:
    results = screen_records(
        [
            {"molecule_id": "ethanol", "smiles": "CCO"},
            {"molecule_id": "bad", "smiles": "not-a-smiles"},
            {"molecule_id": "caffeine", "smiles": "Cn1c(=O)c2c(ncn2C)n(C)c1=O"},
        ]
    )

    assert [result.molecule_id for result in results] == ["ethanol", "bad", "caffeine"]
    assert results[0].valid is True
    assert results[1].valid is False
    assert results[0].rank in (1, 2)
    assert results[1].rank is None
    assert results[2].rank in (1, 2)
    assert summarize_results(results) == {
        "total_molecules": 3,
        "valid_molecules": 2,
        "invalid_molecules": 1,
        "passes_lipinski": 2,
        "passes_veber": 2,
        "passes_all_filters": 2,
    }


def test_duplicate_ids_are_flagged_without_discarding_rows() -> None:
    results = screen_records(
        [
            {"molecule_id": "same", "smiles": "CCO"},
            {"molecule_id": "same", "smiles": "CCC"},
        ]
    )

    assert results[0].valid is True
    assert results[1].valid is False
    assert results[1].error == "Duplicate molecule ID"


def test_missing_ids_are_generated() -> None:
    result = screen_records([{"smiles": "CCO"}])[0]
    assert result.molecule_id == "MOL-000001"


def test_empty_dataset_is_rejected() -> None:
    with pytest.raises(InputDataError, match="no molecule records"):
        screen_records([])


def test_screening_config_rejects_invalid_thresholds() -> None:
    with pytest.raises(ValueError, match="max_rotatable_bonds"):
        ScreeningConfig(max_rotatable_bonds=-1)


def test_screening_config_allows_negative_logp_cutoff() -> None:
    config = ScreeningConfig(max_logp=-0.01)

    assert config.max_logp == pytest.approx(-0.01)


def test_screening_config_rejects_non_finite_thresholds() -> None:
    with pytest.raises(ValueError, match="finite"):
        ScreeningConfig(max_molecular_weight=float("nan"))


def test_generated_ids_do_not_collide_with_later_explicit_ids() -> None:
    results = screen_records(
        [
            {"smiles": "CCO"},
            {"molecule_id": "MOL-000001", "smiles": "CCC"},
        ]
    )

    assert results[0].molecule_id == "MOL-000001-1"
    assert results[1].molecule_id == "MOL-000001"
    assert all(result.valid for result in results)
