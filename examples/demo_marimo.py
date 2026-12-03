"""Interactive Marimo notebook demonstrating AnyPy3dmol.

Run with:
    marimo edit examples/demo_marimo.py
"""

import marimo

__generated_with = "0.10.0"
app = marimo.App(width="medium")


@app.cell
def _():
    import marimo as mo
    from anypy3dmol import Selection, Viewer

    return Selection, Viewer, mo


@app.cell
def _(Viewer, mo):
    # Create viewer once; all subsequent updates mutate representations in-place
    # without rebuilding the viewer or resetting your camera angle.
    viewer = Viewer(
        height=520,
        background_color="#0f172a",
        selection_mode="toggle",
        selection_labels=True,
    )
    viewer.add_pdb("1ATP", format="pdb")
    cartoon_rep = viewer.add_cartoon(color="spectrum", name="cartoon")
    sticks_rep = viewer.add_stick(
        selection={"resi": [4, 16, 26, 32]},
        colorscheme="yellowCarbon",
        name="disulfides",
    )

    # Wrap with mo.ui.anywidget so downstream cells react automatically to clicks!
    viewer_ui = mo.ui.anywidget(viewer)
    return cartoon_rep, viewer, sticks_rep, viewer_ui


@app.cell
def _(mo):
    show_cartoon = mo.ui.checkbox(value=True, label="Show cartoon")
    show_sticks = mo.ui.checkbox(value=True, label="Show disulfide sticks")
    show_surface = mo.ui.checkbox(value=False, label="Show translucent VDW surface")
    color_scheme = mo.ui.dropdown(
        options=["spectrum", "white", "cyan", "chain", "ssJmol"],
        value="spectrum",
        label="Cartoon color",
    )
    mo.hstack([show_cartoon, show_sticks, show_surface, color_scheme], gap=1.5)
    return color_scheme, show_cartoon, show_sticks, show_surface


@app.cell
def _(cartoon_rep, color_scheme, viewer, show_cartoon, show_sticks, show_surface, sticks_rep):
    # Incremental updates: rotate the camera first, then toggle controls above!
    # The camera orientation is preserved across every change.
    cartoon_rep.visible = show_cartoon.value
    if color_scheme.value in {"spectrum", "white", "cyan"}:
        cartoon_rep.update(color=color_scheme.value, colorscheme=None)
    else:
        cartoon_rep.update(color=None, colorscheme=color_scheme.value)

    sticks_rep.visible = show_sticks.value

    existing_surf = viewer.get_representation("main_surface")
    if show_surface.value and existing_surf is None:
        viewer.add_surface(
            name="main_surface",
            surface_type="VDW",
            opacity=0.45,
            color="#38bdf8",
        )
    elif not show_surface.value and existing_surf is not None:
        existing_surf.remove()
    return


@app.cell
def _(viewer_ui):
    viewer_ui
    return


@app.cell
def _(mo, viewer, viewer_ui):
    # Reactive readout updated whenever the user clicks residues in the 3D canvas
    _ = viewer_ui.value  # subscribe cell to widget trait updates
    selected = viewer.get_selected_residues()

    if not selected:
        summary = mo.md("**Selected residues:** *(click any residue in the viewer to toggle selection)*")
    else:
        rows = [
            {
                "Model": r.model_id or "",
                "Chain": r.chain,
                "Residue": r.resn,
                "Number": r.resi,
                "Label": r.label,
            }
            for r in selected
        ]
        summary = mo.vstack([
            mo.md(f"**Selected residues ({len(selected)}):**"),
            mo.ui.table(rows),
        ])
    summary
    return


if __name__ == "__main__":
    app.run()
