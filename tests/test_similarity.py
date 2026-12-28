from __future__ import annotations

import json

import pytest

from mole.engine import InputDataError
from mole.similarity import rank_similar_molecules, tanimoto_similarity


def test_identical_smiles_have_maximum_similarity() -> None:
    assert tanimoto_similarity("CCO", "OCC") == pytest.approx(1.0)


def test_similarity_is_symmetric_and_bounded() -> None:
    forward = tanimoto_similarity("CCO", "CCCO")
    backward = tanimoto_similarity("CCCO", "CCO")
    assert forward == pytest.approx(backward)
    assert 0.0 <= forward <= 1.0


def test_chirality_is_part_of_morgan_fingerprint() -> None:
    first = "N[C@@](C)(O)C(=O)O"
    second = "N[C@](C)(O)C(=O)O"
    assert tanimoto_similarity(first, second) < 1.0


def test_invalid_query_is_rejected() -> None:
    with pytest.raises(InputDataError, match="Query SMILES"):
        rank_similar_molecules("not-a-smiles", [{"smiles": "CCO"}])


def test_candidates_are_ranked_and_invalid_rows_are_reported() -> None:
    report = rank_similar_molecules(
        "CCO",
        [
            {"molecule_id": "propane", "smiles": "CCC"},
            {"molecule_id": "ethanol", "smiles": "OCC"},
            {"molecule_id": "invalid", "smiles": "not-a-smiles"},
        ],
    )
    assert report.total_candidates == 3
    assert report.valid_candidates == 2
    assert len(report.invalid_candidates) == 1
    assert report.invalid_candidates[0].molecule_id == "invalid"
    assert report.hits[0].molecule_id == "ethanol"
    assert report.hits[0].tanimoto_similarity == pytest.approx(1.0)
    assert report.hits[0].rank == 1


def test_minimum_similarity_and_top_k_are_applied() -> None:
    report = rank_similar_molecules(
        "CCO",
        [
            {"molecule_id": "ethanol", "smiles": "CCO"},
            {"molecule_id": "propane", "smiles": "CCC"},
            {"molecule_id": "benzene", "smiles": "c1ccccc1"},
        ],
        min_similarity=0.5,
        top_k=1,
    )
    assert [hit.molecule_id for hit in report.hits] == ["ethanol"]
    assert report.hits[0].tanimoto_similarity >= 0.5


@pytest.mark.parametrize(
    "kwargs",
    [
        {"top_k": 0},
        {"top_k": True},
        {"min_similarity": -0.1},
        {"min_similarity": 1.1},
        {"min_similarity": float("nan")},
        {"radius": -1},
        {"radius": 7},
        {"fp_size": 64},
        {"fp_size": 100_000},
    ],
)
def test_search_options_are_validated(kwargs: dict[str, object]) -> None:
    with pytest.raises(InputDataError):
        rank_similar_molecules("CCO", [{"smiles": "CCO"}], **kwargs)


def test_duplicate_ids_are_reported_without_corrupting_ranking() -> None:
    report = rank_similar_molecules(
        "CCO",
        [
            {"molecule_id": "same", "smiles": "CCO"},
            {"molecule_id": "same", "smiles": "CCC"},
        ],
    )
    assert len(report.hits) == 1
    assert report.hits[0].molecule_id == "same"
    assert report.invalid_candidates[0].error == "Duplicate molecule ID"


def test_generated_ids_do_not_collide_with_explicit_ids() -> None:
    report = rank_similar_molecules(
        "CCO",
        [
            {"smiles": "CCO"},
            {"molecule_id": "MOL-000001", "smiles": "CCC"},
        ],
    )
    assert {hit.molecule_id for hit in report.hits} == {
        "MOL-000001-1",
        "MOL-000001",
    }


def test_report_is_json_serializable_and_records_method() -> None:
    report = rank_similar_molecules("CCO", [{"molecule_id": "ethanol", "smiles": "CCO"}])
    payload = report.as_dict()
    json.dumps(payload)
    assert payload["method"] == {
        "fingerprint": "Morgan",
        "radius": 2,
        "size_bits": 2048,
        "include_chirality": True,
        "similarity_metric": "Tanimoto",
    }
    assert payload["summary"]["matches_returned"] == 1
    assert "potency" in payload["limitations"][0]
