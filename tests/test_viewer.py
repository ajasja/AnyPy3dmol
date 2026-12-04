"""Unit tests for Viewer state management, representations, camera, clicks, and py3Dmol aliases."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import pytest

from anypy3dmol import AtomInfo, ResidueInfo, Selection, Viewer

MINI_PDB = """\
ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 10.00           N
ATOM      2  CA  ALA A   1       1.458   0.000   0.000  1.00 10.00           C
ATOM      3  C   ALA A   1       2.009   1.420   0.000  1.00 10.00           C
ATOM      4  O   ALA A   1       1.251   2.390   0.000  1.00 10.00           O
ATOM      5  N   GLY A   2       3.320   1.550   0.000  1.00 12.00           N
ATOM      6  CA  GLY A   2       3.950   2.860   0.000  1.00 12.00           C
ATOM      7  C   GLY A   2       5.460   2.780   0.000  1.00 12.00           C
ATOM      8  O   GLY A   2       6.050   1.710   0.000  1.00 12.00           O
END
"""


def test_viewer_initialization_defaults_and_offline():
    v = Viewer(width=800, height=450, background_color="#111111")
    assert v.width == "800px"
    assert v.height == "450px"
    assert v.background_color == "#111111"
    assert v.selection_mode == "toggle"
    assert v.highlight_selected is True
    assert v.three_dmol_source == ""
    assert "3dmol" in v.three_dmol_url

    v_offline = Viewer(offline=True)
    assert len(v_offline.three_dmol_source) > 100_000
    assert "3Dmol" in v_offline.three_dmol_source


def test_add_update_hide_remove_representations_preserves_models_and_camera():
    v = Viewer()
    m = v.add_model(MINI_PDB, format="pdb", name="peptide")
    assert len(v.models) == 1
    assert m.is_active is True

    # Simulate an established camera orientation
    saved_cam = [1.0, 2.0, 3.0, 45.0, 0.0, 0.1, 0.0, 0.995]
    v.set_view(saved_cam)

    # Track sent custom messages so we verify no unexpected zoomTo is emitted
    sent_messages: list[Any] = []
    v.send = lambda msg, buffers=None: sent_messages.append(msg)  # type: ignore[method-assign]

    cartoon = v.add_representation("cartoon", color="spectrum", name="main_cartoon")
    sticks = v.add_stick(selection=Selection.chain("A") & Selection.resi(1), color="orange")
    surf = v.add_surface(selection={"chain": "A"}, surface_type="SES", opacity=0.6)

    assert len(v.representations) == 3
    assert cartoon.rep_type == "cartoon"
    assert sticks.rep_type == "stick"
    assert surf.kind == "surface"
    assert surf.spec["surface_type"] == "SES"

    # Update in-place (passing None unsets an option cleanly)
    cartoon.update(color="white", opacity=0.75)
    assert cartoon.style == {"color": "white", "opacity": 0.75}
    cartoon.update(color=None, colorscheme="chain")
    assert cartoon.style == {"opacity": 0.75, "colorscheme": "chain"}

    # Hide / show without deleting
    sticks.hide()
    assert sticks.visible is False
    sticks.show()
    assert sticks.visible is True

    # Remove single representation by handle and by name
    assert v.remove_representation(sticks) is True
    assert sticks.is_active is False
    assert len(v.representations) == 2

    assert v.remove_representation("main_cartoon") is True
    assert len(v.representations) == 1
    assert v.representations[0] == surf

    # Verify models and camera were untouched and no camera reset message was sent
    assert len(v.models) == 1
    assert v.get_view() == saved_cam
    assert sent_messages == []


def test_model_scoped_representations_and_removal():
    v = Viewer()
    m1 = v.add_model(MINI_PDB, name="m1")
    m2 = v.add_model(MINI_PDB, name="m2")

    r_global = v.add_cartoon(color="white")
    r_m1 = m1.add_stick(color="cyan")
    r_m2 = m2.add_sphere(scale=0.3)

    assert r_m1.selection == {"model": m1.id}
    assert r_m2.selection == {"model": m2.id}

    # Removing m1 removes m1-scoped rep, keeps m2 and global rep
    assert m1.remove() is True
    assert m1.is_active is False
    assert [m.id for m in v.models] == [m2.id]
    assert [r.id for r in v.representations] == [r_global.id, r_m2.id]


def test_labels_and_shapes_incremental_crud():
    v = Viewer()
    lbl = v.add_label("Site 1", selection={"chain": "A", "resi": 1}, font_size=14)
    shp = v.add_sphere_shape({"x": 1.0, "y": 2.0, "z": 3.0}, radius=1.5, color="red")
    cyl = v.add_cylinder({"x": 0, "y": 0, "z": 0}, {"x": 1, "y": 1, "z": 1})

    assert len(v.labels) == 1
    assert lbl.spec["options"]["fontSize"] == 14
    assert len(v.shapes) == 2

    assert lbl.remove() is True
    assert len(v.labels) == 0

    assert shp.remove() is True
    assert [s.id for s in v.shapes] == [cyl.id]

    v.clear_shapes()
    assert len(v.shapes) == 0


def test_residue_selection_and_click_callbacks():
    v = Viewer()
    m = v.add_model(MINI_PDB, name="pep")

    clicked_atoms: list[AtomInfo] = []
    clicked_residues: list[ResidueInfo] = []
    selection_snapshots: list[list[ResidueInfo]] = []

    unsub_atom = v.on_atom_click(clicked_atoms.append)
    unsub_res = v.on_residue_click(clicked_residues.append)
    unsub_sel = v.on_selection_change(selection_snapshots.append)

    # Programmatic selection from Python
    r1 = v.select_residue("A", 1, resn="ALA")
    assert r1.model_id == m.id
    assert len(v.selected_residues) == 1
    assert len(selection_snapshots) == 1
    assert selection_snapshots[-1] == [r1]

    # Duplicate select is idempotent
    v.select_residue("A", 1, resn="ALA")
    assert len(v.selected_residues) == 1

    # Simulate frontend click custom message + trait update
    atom_payload = {
        "model_id": m.id,
        "model": 0,
        "chain": "A",
        "resi": 2,
        "resn": "GLY",
        "atom": "CA",
        "elem": "C",
        "serial": 6,
        "x": 3.95,
        "y": 2.86,
        "z": 0.0,
    }
    res_payload = {
        "model_id": m.id,
        "model": 0,
        "chain": "A",
        "resi": 2,
        "resn": "GLY",
        "icode": "",
        "key": f"{m.id}:A:2",
    }
    v.selected_residues = [*v.selected_residues, res_payload]
    v._handle_frontend_message(v, {"type": "atom_click", "atom": atom_payload, "residue": res_payload}, [])

    assert len(clicked_atoms) == 1
    assert clicked_atoms[0].atom == "CA"
    assert clicked_atoms[0].resi == 2
    assert len(clicked_residues) == 1
    assert clicked_residues[0].resn == "GLY"
    assert [r.resi for r in v.get_selected_residues()] == [1, 2]

    # Deselect and clear
    assert v.deselect_residue("A", 1) is True
    assert [r.resi for r in v.get_selected_residues()] == [2]

    v.clear_selection()
    assert v.selected_residues == []

    # Unsubscribe stops callbacks
    unsub_atom()
    unsub_res()
    unsub_sel()
    v._handle_frontend_message(v, {"type": "atom_click", "atom": atom_payload, "residue": res_payload}, [])
    v.select_residue("A", 1)
    assert len(clicked_atoms) == 1
    assert len(clicked_residues) == 1


def test_pymol_string_residue_selection_requests():
    v = Viewer()
    m = v.add_model(MINI_PDB, name="pep")

    v.select_residues("resn ALA")
    v.deselect_residues("resi 2", model=m)
    reqs = v._selection_requests
    assert [r["action"] for r in reqs] == ["add", "remove"]
    assert [r["id"] for r in reqs] == [1, 2]
    assert "__pymol__" in reqs[0]["selection"]
    assert reqs[1]["selection"]["model"] == m.id

    # `set` supersedes pending requests
    v.set_selected_residues("chain A")
    assert [r["action"] for r in v._selection_requests] == ["set"]
    set_id = v._selection_requests[0]["id"]
    assert set_id == 3

    # Frontend acknowledgement prunes applied requests
    v.select_residues("resi 1")
    v._selection_requests_applied = set_id
    assert [r["action"] for r in v._selection_requests] == ["add"]

    # clear_selection drops pending requests
    v.clear_selection()
    assert v._selection_requests == []

    # `sele` in selection requests is left for the frontend to evaluate live...
    v.select_residue("A", 1)
    v.select_residues("sele or resi 2")
    live = v._selection_requests[-1]["selection"]["__pymol__"]
    assert {"op": "sele"} in live["args"]
    # ...while representations and named selections keep snapshot semantics
    rep = v.add_stick("sele")
    assert "sele" not in str(rep.spec["selection"])
    v.select("snap", "sele")
    assert {"op": "sele"} != v.named_selections["snap"]["__pymol__"]
    assert "'sele'" not in str(v.named_selections["snap"])
    v.clear_selection()

    # Only PyMOL strings are accepted; invalid syntax / names raise eagerly
    with pytest.raises(TypeError):
        v.select_residues([("A", 1)])  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        v.select_residues("%undefined_name")


def test_py3dmol_compatible_aliases():
    v = Viewer()
    m = v.addModel(MINI_PDB, "pdb")
    assert m.is_active

    # 1-arg and 2-arg setStyle / addStyle
    r1 = v.setStyle({"cartoon": {"color": "spectrum"}})
    assert r1.spec["mode"] == "set"
    assert r1.spec["selection"] == {}

    r2 = v.addStyle({"chain": "A", "resi": 1}, {"stick": {"color": "red"}})
    assert r2.spec["mode"] == "add"
    assert len(v.representations) == 2

    # Surface added via py3Dmol signature (int surface type)
    surf = v.addSurface(1, {"opacity": 0.5, "color": "white"}, {"chain": "A"})
    assert surf.kind == "surface"
    assert surf.spec["surface_type"] == "VDW"
    assert len(v.representations) == 3

    # setStyle({}, ...) replaces style reps ONLY, leaving surfaces intact!
    v.setStyle({}, {"line": {}})
    kinds = [r.kind for r in v.representations]
    assert kinds == ["surface", "style"]

    v.removeAllSurfaces()
    assert [r.kind for r in v.representations] == ["style"]

    v.setBackgroundColor("black", 0.9)
    assert v.background_color == "black"
    assert v.background_alpha == pytest.approx(0.9)

    v.setProjection("orthographic")
    assert v.orthographic is True

    # Camera commands emit custom messages cleanly
    msgs: list[Any] = []
    v.send = lambda msg, buffers=None: msgs.append(msg)  # type: ignore[method-assign]
    v.zoomTo({"chain": "A"}, 250)
    assert msgs[-1] == {
        "type": "camera",
        "action": "zoomTo",
        "selection": {"chain": "A"},
        "duration": 250,
    }


def test_add_model_from_file(tmp_path: Path):
    p = tmp_path / "test_peptide.pdb"
    p.write_text(MINI_PDB, encoding="utf-8")
    v = Viewer()
    m = v.add_model_from_file(p)
    assert m.format == "pdb"
    assert m.name == "test_peptide"
