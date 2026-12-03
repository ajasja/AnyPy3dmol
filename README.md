# AnyPy3dmol

**AnyWidget-compatible Python wrapper around [3Dmol.js](https://github.com/3dmol/3Dmol.js).**  
Works seamlessly in **JupyterLab**, **VS Code Notebooks**, **Marimo**, and **Google Colab**.

## Key Features

- **Incremental, non-destructive updates:** Adding, updating, hiding, or removing representations, surfaces, models, labels, or shapes never rebuilds the viewer and **always preserves your camera orientation**.
- **Pythonic handle-based API + `py3Dmol` aliases:** Manipulate representations directly via handles (`rep.update(...)`, `rep.hide()`, `rep.remove()`) or use familiar `py3Dmol`-style methods (`setStyle`, `addStyle`, `addSurface`, `zoomTo`, etc.).
- **Bidirectional atom & residue click selection:** Clicking residues/atoms in the 3D canvas toggles them in `viewer.selected_residues` (synced to Python via traitlets), highlights them visually in-place, and triggers Python callbacks (`on_atom_click`, `on_residue_click`, `on_selection_change`).
- **Zero-build ESM + optional offline bundle:** Loads 3Dmol.js from CDN (`esm.sh`) by default for lightweight notebooks, or pass `Viewer(offline=True)` to use the bundled offline copy of `3Dmol-min.js`.

## Installation

```bash
pip install anypy3dmol
```

For local development with `uv`:

```bash
uv pip install -e ".[dev]"
```

## Quick Start

```python
from anypy3dmol import Selection, Viewer

viewer = Viewer(height=500, background_color="white")
model = viewer.add_pdb("1CRN", format="pdb")

# Add representations and keep handles
cartoon = viewer.add_representation("cartoon", color="spectrum")
active_site = viewer.add_stick(
    selection=Selection.chain("A") & Selection.resi([4, 16, 26, 32]),
    colorscheme="yellowCarbon",
)

viewer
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

# Programmatically modify selection from Python (updates highlights in viewer)
viewer.select_residue("A", 16)
viewer.deselect_residue("A", 16)
viewer.clear_selection()
```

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

See [examples/demo_marimo.py](examples/demo_marimo.py) for a complete interactive Marimo demo and [examples/demo_jupyter.ipynb](examples/demo_jupyter.ipynb) for a Jupyter / VS Code notebook walkthrough.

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
