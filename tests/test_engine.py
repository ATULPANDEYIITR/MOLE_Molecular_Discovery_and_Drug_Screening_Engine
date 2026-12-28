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
    summary = summarize_results(results)
    assert summary["total_molecules"] == 3
    assert summary["valid_molecules"] == 2
    assert summary["invalid_molecules"] == 1
    assert summary["passes_lipinski"] == 2
    assert summary["passes_veber"] == 2
    assert summary["passes_all_filters"] == 2
    assert summary["molecules_with_structural_alerts"] == sum(
        result.has_structural_alerts is True for result in results if result.valid
    )
    assert summary["unique_murcko_scaffolds"] == len(
        {result.murcko_scaffold_smiles for result in results if result.murcko_scaffold_smiles}
    )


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


def test_acyclic_molecule_has_no_murcko_scaffold_or_alerts() -> None:
    result = analyze_smiles("CCO", molecule_id="ethanol")

    assert result.valid is True
    assert result.murcko_scaffold_smiles is None
    assert result.generic_scaffold_smiles is None
    assert result.structural_alerts == ()
    assert result.has_structural_alerts is False


def test_murcko_and_generic_scaffolds_are_extracted() -> None:
    toluene = analyze_smiles("Cc1ccccc1", molecule_id="toluene")
    pyridine = analyze_smiles("c1ccncc1", molecule_id="pyridine")

    assert toluene.murcko_scaffold_smiles == "c1ccccc1"
    assert toluene.generic_scaffold_smiles == "C1CCCCC1"
    assert pyridine.murcko_scaffold_smiles != toluene.murcko_scaffold_smiles
    assert pyridine.generic_scaffold_smiles == toluene.generic_scaffold_smiles


def test_structural_alerts_are_advisory_and_do_not_change_rule_results() -> None:
    eltrombopag = (
        "CC1=C(C=C(C=C1)N2C(=O)C(=C(N2)C)N=NC3=CC=CC(=C3O)"
        "C4=CC(=CC=C4)C(=O)O)C"
    )
    permissive_config = ScreeningConfig(
        max_molecular_weight=2000,
        max_logp=100,
        max_hydrogen_bond_donors=100,
        max_hydrogen_bond_acceptors=100,
        max_tpsa=1000,
        max_rotatable_bonds=100,
    )

    result = analyze_smiles(
        eltrombopag, molecule_id="alert-example", config=permissive_config
    )

    assert result.valid is True
    assert result.structural_alerts
    assert result.has_structural_alerts is True
    assert any(
        alert.split(":", 1)[0].casefold().startswith(("pains", "brenk", "nih"))
        for alert in result.structural_alerts
    )
    assert result.passes_all_filters is True
    assert result.murcko_scaffold_smiles is not None


def test_exact_structure_duplicates_are_counted_and_stereochemistry_is_preserved() -> None:
    results = screen_records(
        [
            {"molecule_id": "ethanol-a", "smiles": "CCO"},
            {"molecule_id": "ethanol-b", "smiles": "OCC"},
            {"molecule_id": "lactate-r", "smiles": "C[C@@H](O)C(=O)O"},
            {"molecule_id": "lactate-s", "smiles": "C[C@H](O)C(=O)O"},
        ]
    )

    summary = summarize_results(results)
    assert summary["valid_molecules"] == 4
    assert summary["unique_canonical_structures"] == 3
    assert summary["duplicate_structure_groups"] == 1
    assert summary["duplicate_structure_records"] == 1
