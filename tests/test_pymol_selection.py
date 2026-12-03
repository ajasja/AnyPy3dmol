"""Comprehensive tests for PyMOL Selection Algebra parsing, snapshot resolution, and Viewer integration."""

from __future__ import annotations

import pytest

from anypy3dmol import (
    Selection,
    SelectionSyntaxError,
    Viewer,
    normalize_selection,
    parse_pymol_selection,
)
from anypy3dmol.pymol_selection import resolve_pymol_ast

MINI_PDB = """\
ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 10.00           N
ATOM      2  CA  ALA A   1       1.458   0.000   0.000  1.00 10.00           C
ATOM      3  N   CYS A   3       3.320   1.550   0.000  1.00 12.00           N
ATOM      4  CA  CYS A   3       3.950   2.860   0.000  1.00 12.00           C
END
"""


def test_generic_operators():
    assert parse_pymol_selection("all") == {"op": "all"}
    assert parse_pymol_selection("*") == {"op": "all"}
    assert parse_pymol_selection("none") == {"op": "none"}
    assert parse_pymol_selection("enabled") == {"op": "enabled"}
    assert parse_pymol_selection("") == {"op": "all"}


def test_logical_operators_and_precedence():
    # `and` binds tighter than `or`
    ast = parse_pymol_selection("chain A and resi 10 or chain B and resi 20")
    assert ast["op"] == "or"
    assert len(ast["args"]) == 2
    assert ast["args"][0]["op"] == "and"
    assert ast["args"][1]["op"] == "and"

    # Parentheses override precedence
    ast_p = parse_pymol_selection("chain A and (resi 10 or resi 20)")
    assert ast_p["op"] == "and"
    assert ast_p["args"][1]["op"] == "or"

    # Symbol aliases: !, &, |
    ast_sym = parse_pymol_selection("!solvent & (chain A | chain B)")
    assert ast_sym == {
        "op": "and",
        "args": [
            {"op": "not", "expr": {"op": "chem", "class": "solvent"}},
            {
                "op": "or",
                "args": [
                    {"op": "id", "field": "chain", "items": [{"value": "A"}]},
                    {"op": "id", "field": "chain", "items": [{"value": "B"}]},
                ],
            },
        ],
    }

    # Implicit `or` (`S1 S2`)
    ast_imp = parse_pymol_selection("resi 10 resi 20")
    assert ast_imp["op"] == "or"
    assert len(ast_imp["args"]) == 2

    # `first` and `last`
    assert parse_pymol_selection("first chain A") == {
        "op": "first",
        "expr": {"op": "id", "field": "chain", "items": [{"value": "A"}]},
    }
    assert parse_pymol_selection("last (polymer.protein and name CA)")["op"] == "last"


def test_user_example_and_identifiers():
    # User prompt example: `resi 3 or name CYS+HIS`
    ast = parse_pymol_selection("resi 3 or name CYS+HIS")
    assert ast == {
        "op": "or",
        "args": [
            {"op": "id", "field": "resi", "items": [{"value": 3}]},
            {"op": "id", "field": "name", "items": [{"value": "CYS"}, {"value": "HIS"}]},
        ],
    }

    # All identifier aliases
    assert parse_pymol_selection("m. 1ubq") == {
        "op": "id",
        "field": "model",
        "items": [{"value": "1ubq"}],
    }
    assert parse_pymol_selection("c. A+B") == {
        "op": "id",
        "field": "chain",
        "items": [{"value": "A"}, {"value": "B"}],
    }
    assert parse_pymol_selection("s. SEG1") == {
        "op": "id",
        "field": "segi",
        "items": [{"value": "SEG1"}],
    }
    assert parse_pymol_selection("r. ALA+GLY") == {
        "op": "id",
        "field": "resn",
        "items": [{"value": "ALA"}, {"value": "GLY"}],
    }
    assert parse_pymol_selection("i. 100-200") == {
        "op": "id",
        "field": "resi",
        "items": [{"start": 100, "end": 200}],
    }
    assert parse_pymol_selection("n. CA+C4'") == {
        "op": "id",
        "field": "name",
        "items": [{"value": "CA"}, {"value": "C4'"}],
    }
    assert parse_pymol_selection('alt ""') == {
        "op": "id",
        "field": "alt",
        "items": [{"value": ""}],
    }
    assert parse_pymol_selection("idx. 1-50") == {
        "op": "id",
        "field": "index",
        "items": [{"start": 1, "end": 50}],
    }
    assert parse_pymol_selection("id 10+20+30-40") == {
        "op": "id",
        "field": "id",
        "items": [{"value": 10}, {"value": 20}, {"start": 30, "end": 40}],
    }
    assert parse_pymol_selection("rank 0-10") == {
        "op": "id",
        "field": "rank",
        "items": [{"start": 0, "end": 10}],
    }
    assert parse_pymol_selection("ps. ACDEF") == {
        "op": "id",
        "field": "pepseq",
        "items": [{"value": "ACDEF"}],
    }
    assert parse_pymol_selection('label "Hello World"') == {
        "op": "id",
        "field": "label",
        "items": [{"value": "Hello World"}],
    }


def test_resi_ranges_negative_and_icodes():
    assert parse_pymol_selection("resi -20")["items"] == [{"start": None, "end": 20}]
    assert parse_pymol_selection("resi 20-")["items"] == [{"start": 20, "end": None}]
    assert parse_pymol_selection(r"resi \-5")["items"] == [{"value": -5}]
    assert parse_pymol_selection(r"resi \-10-5")["items"] == [{"start": -10, "end": 5}]
    assert parse_pymol_selection("resi -10--2")["items"] == [{"start": -10, "end": -2}]
    assert parse_pymol_selection("resi 10A+10B")["items"] == [
        {"value": 10, "icode": "A"},
        {"value": 10, "icode": "B"},
    ]


def test_selection_macros():
    # Leading slash: left-aligned /model/segi/chain/resi/name
    assert parse_pymol_selection("/1crn") == {
        "op": "id",
        "field": "model",
        "items": [{"value": "1crn"}],
    }
    assert parse_pymol_selection("/1crn//A/10-20/CA") == {
        "op": "and",
        "args": [
            {"op": "id", "field": "model", "items": [{"value": "1crn"}]},
            {"op": "id", "field": "chain", "items": [{"value": "A"}]},
            {"op": "id", "field": "resi", "items": [{"start": 10, "end": 20}]},
            {"op": "id", "field": "name", "items": [{"value": "CA"}]},
        ],
    }
    assert parse_pymol_selection("///A/4+16/SG") == {
        "op": "and",
        "args": [
            {"op": "id", "field": "chain", "items": [{"value": "A"}]},
            {"op": "id", "field": "resi", "items": [{"value": 4}, {"value": 16}]},
            {"op": "id", "field": "name", "items": [{"value": "SG"}]},
        ],
    }

    # No leading slash: right-aligned [model/][segi/][chain/]resi/name
    assert parse_pymol_selection("142/") == {
        "op": "id",
        "field": "resi",
        "items": [{"value": 142}],
    }
    assert parse_pymol_selection("156/CA") == {
        "op": "and",
        "args": [
            {"op": "id", "field": "resi", "items": [{"value": 156}]},
            {"op": "id", "field": "name", "items": [{"value": "CA"}]},
        ],
    }
    assert parse_pymol_selection("A/10-20/CA") == {
        "op": "and",
        "args": [
            {"op": "id", "field": "chain", "items": [{"value": "A"}]},
            {"op": "id", "field": "resi", "items": [{"start": 10, "end": 20}]},
            {"op": "id", "field": "name", "items": [{"value": "CA"}]},
        ],
    }
    assert parse_pymol_selection("A//") == {
        "op": "id",
        "field": "chain",
        "items": [{"value": "A"}],
    }
    assert parse_pymol_selection("///A/CYS`4/SG") == {
        "op": "and",
        "args": [
            {"op": "id", "field": "chain", "items": [{"value": "A"}]},
            {"op": "id", "field": "resn", "items": [{"value": "CYS"}]},
            {"op": "id", "field": "resi", "items": [{"value": 4}]},
            {"op": "id", "field": "name", "items": [{"value": "SG"}]},
        ],
    }


@pytest.mark.parametrize(
    ("expr", "expected_class"),
    [
        ("organic", "organic"),
        ("org.", "organic"),
        ("inorganic", "inorganic"),
        ("ino.", "inorganic"),
        ("solvent", "solvent"),
        ("sol.", "solvent"),
        ("polymer", "polymer"),
        ("pol.", "polymer"),
        ("polymer.protein", "polymer.protein"),
        ("polymer.nucleic", "polymer.nucleic"),
        ("guide", "guide"),
        ("hetatm", "hetatm"),
        ("hydrogens", "hydrogens"),
        ("h.", "hydrogens"),
        ("backbone", "backbone"),
        ("bb.", "backbone"),
        ("sidechain", "sidechain"),
        ("sc.", "sidechain"),
        ("metals", "metals"),
        ("donors", "donors"),
        ("don.", "donors"),
        ("acceptors", "acceptors"),
        ("acc.", "acceptors"),
    ],
)
def test_chemical_classes(expr: str, expected_class: str):
    assert parse_pymol_selection(expr) == {"op": "chem", "class": expected_class}


def test_style_operators():
    assert parse_pymol_selection("visible") == {"op": "style", "attr": "visible"}
    assert parse_pymol_selection("v.") == {"op": "style", "attr": "visible"}
    assert parse_pymol_selection("rep cartoon") == {
        "op": "style",
        "attr": "rep",
        "values": ["cartoon"],
    }
    assert parse_pymol_selection("rep cartoon+sticks") == {
        "op": "style",
        "attr": "rep",
        "values": ["cartoon", "sticks"],
    }
    assert parse_pymol_selection("color blue") == {
        "op": "style",
        "attr": "color",
        "values": ["blue"],
    }
    assert parse_pymol_selection("cartoon_color cyan") == {
        "op": "style",
        "attr": "cartoon_color",
        "values": ["cyan"],
    }
    assert parse_pymol_selection("ribbon_color red") == {
        "op": "style",
        "attr": "ribbon_color",
        "values": ["red"],
    }


def test_named_selections_syntax_and_snapshot_resolution():
    assert parse_pymol_selection("sele") == {
        "op": "named",
        "name": "sele",
        "optional": False,
    }
    assert parse_pymol_selection("%pocket") == {
        "op": "named",
        "name": "pocket",
        "optional": False,
    }
    assert parse_pymol_selection("% pocket") == {
        "op": "named",
        "name": "pocket",
        "optional": False,
    }
    assert parse_pymol_selection("?maybe") == {
        "op": "named",
        "name": "maybe",
        "optional": True,
    }

    # Optional `?missing` resolves to `none` without error
    assert resolve_pymol_ast(parse_pymol_selection("?missing")) == {"op": "none"}

    # Strict `%missing` raises SelectionSyntaxError
    with pytest.raises(SelectionSyntaxError):
        resolve_pymol_ast(parse_pymol_selection("%missing"))


def test_viewer_pymol_strings_named_selections_and_sele_snapshot():
    v = Viewer()
    m = v.add_model(MINI_PDB, format="pdb", name="1crn")

    # 1. Direct PyMOL string in add_cartoon / add_stick / add_surface
    r1 = v.add_cartoon("polymer.protein and chain A", color="spectrum")
    assert "__pymol__" in r1.selection
    assert r1.selection["__pymol__"]["op"] == "and"

    # 2. Named selection referencing loaded model name (`1crn`)
    r_model = v.add_line("1crn and name CA")
    model_node = r_model.selection["__pymol__"]["args"][0]
    assert model_node == {"op": "id", "field": "model", "items": [{"value": m.id}]}

    # 3. Built-in `sele` snapshot from viewer.selected_residues
    v.select_residue("A", 3, resn="CYS")
    r_sele = v.add_stick("sele", color="red")
    snapshot_sel = r_sele.selection
    # Clearing selection later does NOT mutate the snapshot representation!
    v.clear_selection()
    assert r_sele.selection == snapshot_sel
    assert snapshot_sel["__pymol__"]["op"] == "and"

    # When nothing is selected, `sele` resolves to `none`
    r_empty_sele = v.add_sphere("sele")
    assert r_empty_sele.selection["__pymol__"] == {"op": "none"}

    # 4. Custom named selection via viewer.select(name, expr) (snapshot semantics!)
    v.select("active_site", "chain A and resi 3")
    r_custom = v.add_stick("%active_site and sidechain", color="yellow")
    custom_snapshot = r_custom.selection
    # Redefining `active_site` later does not alter the already-added rep
    v.select("active_site", "resi 1")
    assert r_custom.selection == custom_snapshot
    assert v.delete_selection("active_site") is True
    assert v.delete_selection("active_site") is False

    # 5. Optional `?nonexistent` works cleanly
    r_opt = v.add_sphere("?nonexistent or resi 3")
    assert r_opt.selection["__pymol__"]["args"][0] == {"op": "none"}

    # 6. Unknown bare/percent name raises clear SelectionSyntaxError
    with pytest.raises(SelectionSyntaxError):
        v.add_stick("%does_not_exist")

    # 7. Composing Selection with PyMOL strings
    composed = Selection("resi 3 or resn CYS+HIS") & Selection.chain("A")
    assert "__pymol__" in composed.to_dict()
    assert composed.to_dict()["chain"] == "A"
    assert normalize_selection("resi 3 or name CYS+HIS")["__pymol__"]["op"] == "or"


def test_extended_aliases_and_typo_suggestions():
    assert parse_pymol_selection("resname cys") == {
        "op": "id",
        "field": "resn",
        "items": [{"value": "cys"}],
    }
    assert parse_pymol_selection("resid 10-20") == {
        "op": "id",
        "field": "resi",
        "items": [{"start": 10, "end": 20}],
    }
    assert parse_pymol_selection("segid S1") == {
        "op": "id",
        "field": "segi",
        "items": [{"value": "S1"}],
    }
    assert parse_pymol_selection("altloc A") == {
        "op": "id",
        "field": "alt",
        "items": [{"value": "A"}],
    }
    assert parse_pymol_selection("repr cartoon") == {
        "op": "style",
        "attr": "rep",
        "values": ["cartoon"],
    }
    assert parse_pymol_selection("protein and not water") == {
        "op": "and",
        "args": [
            {"op": "chem", "class": "polymer.protein"},
            {"op": "not", "expr": {"op": "chem", "class": "solvent"}},
        ],
    }

    with pytest.raises(SelectionSyntaxError, match="Did you mean"):
        resolve_pymol_ast(parse_pymol_selection("resnam cys"))


def test_syntax_errors():
    with pytest.raises(SelectionSyntaxError):
        parse_pymol_selection("(chain A and resi 10")
    with pytest.raises(SelectionSyntaxError):
        parse_pymol_selection("chain A)")
    with pytest.raises(SelectionSyntaxError):
        parse_pymol_selection("resi")
    with pytest.raises(SelectionSyntaxError):
        parse_pymol_selection("resi abc")
    with pytest.raises(SelectionSyntaxError):
        parse_pymol_selection('label "unterminated')
    with pytest.raises(SelectionSyntaxError):
        parse_pymol_selection("/a/b/c/d/e/f")
