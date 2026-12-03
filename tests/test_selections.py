"""Tests for selection normalization and Selection builder."""

from __future__ import annotations

import pytest

from anypy3dmol import AtomInfo, ResidueInfo, Selection, make_residue_key, normalize_selection


def test_make_residue_key():
    assert make_residue_key("A", 42, "model_1") == "model_1:A:42"
    assert make_residue_key("B", 10, None, "A") == "*:B:10A"


def test_selection_builder_and_combinators():
    sel = Selection.chain("A") & Selection.resi(range(10, 13))
    assert sel.to_dict() == {"chain": "A", "resi": [10, 11, 12]}

    combined = Selection.chain("A") | Selection.het()
    assert combined.to_dict() == {"or": [{"chain": "A"}, {"hetflag": True}]}

    inverted = ~Selection.water()
    assert inverted.to_dict() == {"not": {"resn": ["HOH", "WAT", "DOD"]}}

    near = Selection.within(5.0, Selection.resn("LIG"))
    assert near.to_dict() == {"within": {"distance": 5.0, "sel": {"resn": "LIG"}}}


def test_normalize_selection_variants():
    assert normalize_selection(None) == {}
    assert normalize_selection(None, model="model_1") == {"model": "model_1"}
    assert normalize_selection(("A", 42)) == {"chain": "A", "resi": 42}

    res1 = ResidueInfo(chain="A", resi=10, resn="ALA", model_id="model_1")
    res2 = ResidueInfo(chain="A", resi=12, resn="GLY", model_id="model_1")
    res3 = ResidueInfo(chain="B", resi=5, resn="VAL", model_id="model_1")

    assert normalize_selection(res1) == {"chain": "A", "resi": 10, "model": "model_1"}
    assert normalize_selection([res1, res2]) == {
        "chain": "A",
        "resi": [10, 12],
        "model": "model_1",
    }
    assert normalize_selection([res1, res3]) == {
        "or": [
            {"chain": "A", "resi": 10, "model": "model_1"},
            {"chain": "B", "resi": 5, "model": "model_1"},
        ]
    }
    assert normalize_selection([]) == {"resi": []}


def test_atom_info_to_selection():
    atom = AtomInfo(chain="A", resi=7, resn="TYR", atom="CA", serial=55, model_id="model_1")
    assert atom.to_selection() == {"model": "model_1", "serial": 55}
    assert atom.residue == ResidueInfo(chain="A", resi=7, resn="TYR", model_id="model_1")


def test_normalize_selection_invalid_type():
    with pytest.raises(TypeError):
        normalize_selection(12345)
