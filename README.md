# AnyPy3Dmol

**AnyWidget-compatible Python wrapper around [3Dmol.js](https://github.com/3dmol/3Dmol.js).**  
Works seamlessly in **JupyterLab**, **VS Code Notebooks**, **Marimo**, and **Google Colab**.

![Interactive residue selection demo](assets/select_animation.gif)

## Key Features

- **Incremental, non-destructive updates:** Adding, updating, hiding, or removing representations, surfaces, models, labels, or shapes never rebuilds the viewer and **always preserves your camera orientation**.
- **Pythonic handle-based API + `py3Dmol` aliases:** Manipulate representations directly via handles (`rep.update(...)`, `rep.hide()`, `rep.remove()`) or use familiar `py3Dmol`-style methods (`setStyle`, `addStyle`, `addSurface`, `zoomTo`, etc.).
- **Bidirectional atom & residue click selection:** Clicking residues/atoms in the 3D canvas toggles them in `viewer.selected_residues` (synced to Python via traitlets), highlights them visually in-place, and triggers Python callbacks (`on_atom_click`, `on_residue_click`, `on_selection_change`). Select residues from Python with PyMOL selection strings via `viewer.select_residues(...)` / `viewer.deselect_residues(...)`.
- **Zero-build ESM + optional offline bundle:** Loads 3Dmol.js from CDN (`esm.sh`) by default for lightweight notebooks, or pass `Viewer(offline=True)` to use the bundled offline copy of `3Dmol-min.js`.

## Installation

```bash
pip install git+https://github.com/ajasja/anypy3dmol.git
```

For local development with `uv`:

```bash
uv pip install -e ".[dev]"
```

## Quick Start

```python
from anypy3dmol import Selection, Viewer

viewer = Viewer(height=500, background_color="white")
model = viewer.add_pdb("1ATP", format="pdb")

# Add representations using PyMOL selection strings, dicts, or Selection builders
cartoon = viewer.add_representation("cartoon", "polymer.protein", color="spectrum")
sticks_rep = viewer.add_stick(
    selection="resname cys",
    colorscheme="yellowCarbon",
    name="cys",
)

viewer
```

## PyMOL Selection Syntax

Any `selection` argument accepts [PyMOL Selection Algebra](https://pymolwiki.org/Selection_Algebra) strings (as well as 3Dmol dicts, `Selection` builders, `ResidueInfo`, or lists of residues):

- **Generic:** `all`, `*`, `none`, `enabled`
- **Named selections (snapshot):** `sele` (auto-bound to clicked `viewer.selected_residues`), `%name`, `?name` (empty if undefined), loaded model names, and custom selections via `viewer.select("pocket", "chain A and resi 10-20")`
- **Logical:** `not`/`!`, `and`/`&`, `or`/`|`, implicit `or` (`S1 S2`), parentheses `(...)`, `first`, `last`
- **Identifiers & Selection Macros:** `model`/`m.`, `chain`/`c.`, `segi`/`s.`, `resn`/`r.`, `resi`/`i.` (with `+` lists, ranges `10-20`, `-20`, `20-`, negative `\-5`, insertion codes `10A`), `name`/`n.`, `alt`, `index`/`idx.`, `id`, `rank`, `pepseq`/`ps.`, `label "..."`, plus slash macros (`///A/10-20/CA`, `156/CA`, `/1crn//A/4+16/SG`)
- **Chemical classes:** `organic`/`org.`, `inorganic`/`ino.`, `solvent`/`sol.`, `polymer`/`pol.`, `polymer.protein`, `polymer.nucleic`, `guide`, `hetatm`, `hydrogens`/`h.`, `backbone`/`bb.`, `sidechain`/`sc.`, `metals`, `donors`/`don.`, `acceptors`/`acc.`
- **Style:** `visible`/`v.`, `rep cartoon`, `color blue`, `cartoon_color cyan`, `ribbon_color red`

```python
# PyMOL string examples
viewer.add_cartoon("polymer.protein and chain A", color="spectrum")
viewer.add_stick("resi 3 or resn CYS+HIS and sidechain", colorscheme="orangeCarbon")
viewer.add_sphere("metals or inorganic", scale=0.6)
viewer.add_stick("///A/4+16/SG", color="yellow")

# Define a named selection (resolved as a snapshot when referenced)
viewer.select("disulfides", "resn CYS and sidechain")
viewer.add_stick("%disulfides", color="gold")

# Style whatever residues the user currently clicked in the viewer (`sele`)
viewer.add_stick("sele", color="magenta")
```

In a subsequent cell — **without resetting the camera or rebuilding models**:

```python
# Update style in-place
cartoon.update(color="cyan")

# Add a translucent surface (keep inner reps opaque so 3Dmol renders them through the surface)
surf = viewer.add_surface(surface_type="VDW", opacity=0.45, color="lightblue")

# Toggle visibility or remove individual representations
active_site.hide()
active_site.show()
surf.remove()
```

## Clicking Residues & Bidirectional Selection

By default (`selection_mode="toggle"`), clicking any residue in the viewer adds or removes it from `viewer.selected_residues` and highlights it with `selection_style`:

```python
# Inspect currently selected residues in Python
viewer.selected_residues          # list[dict] (synced traitlet)
viewer.get_selected_residues()    # list[ResidueInfo]

# Register event callbacks
unsub = viewer.on_residue_click(lambda res: print("Clicked:", res.label))
viewer.on_atom_click(lambda atom: print(atom.resn, atom.resi, atom.atom, atom.x, atom.y, atom.z))
viewer.on_selection_change(lambda residues: print("Selected count:", len(residues)))

# Programmatically modify the selection with PyMOL selection strings (updates highlights in viewer)
viewer.select_residues("chain I")                 # add every residue matching the selection
viewer.select_residues("chain E and resn CYS")
viewer.deselect_residues("chain I and resi 5-10") # remove matching residues
viewer.set_selected_residues("resn CYS+HIS")      # replace the whole selection
viewer.clear_selection()
```

`select_residues`, `deselect_residues`, and `set_selected_residues` select whole residues (any residue with at least one matching atom). The selection string is evaluated by the viewer against the loaded structures, so `viewer.selected_residues` and `on_selection_change` callbacks update once the viewer has applied it — inspect the result in a later cell. Requests made before the viewer is displayed are applied when it first renders.

### Reactive Selection in Marimo

Wrap `Viewer` with `mo.ui.anywidget(...)` so downstream Marimo cells automatically react whenever the user clicks residues:

```python
import marimo as mo
from anypy3dmol import Viewer

v = Viewer()
v.add_pdb("1CRN")
v.add_cartoon(color="spectrum")

widget = mo.ui.anywidget(v)
widget
```

In another cell:

```python
# Re-runs automatically on every residue click!
widget.value["selected_residues"]
```

See [examples/demo_marimo.py](examples/demo_marimo.py) for a complete interactive Marimo demo and [examples/demo_jupyter.ipynb](examples/demo_jupyter.ipynb) for a Jupyter / VS Code notebook walkthrough, or [examples/demo_googlecolab.ipynb](examples/demo_googlecolab.ipynb) [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/ajasja/anypy3dmol/blob/main/examples/demo_googlecolab.ipynb) for Google Colab.

## Offline Mode

By default, `Viewer` imports `3dmol` from `esm.sh`. For air-gapped or offline environments, pass `offline=True` (uses the bundled `3Dmol-min.js`) or provide a custom local file path:

```python
viewer = Viewer(offline=True)
# Or a custom local build:
viewer = Viewer(three_dmol_path="/path/to/3Dmol-min.js")
```

## `py3Dmol`-Compatible Aliases

If you're migrating from `py3Dmol`, familiar methods work out of the box while benefiting from incremental updates and camera preservation:

```python
v = Viewer()
v.addModel(pdb_str, "pdb")
v.setStyle({}, {"cartoon": {"color": "spectrum"}})
v.addStyle({"chain": "A", "resi": [10, 20]}, {"stick": {"color": "orange"}})
s = v.addSurface("VDW", {"opacity": 0.6, "color": "white"}, {"chain": "A"})
v.removeSurface(s)
v.zoomTo()
```
