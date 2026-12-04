"""Interactive Marimo notebook demonstrating AnyPy3dmol.

Run with:
    marimo edit examples/demo_marimo.py
"""

import marimo

__generated_with = "0.26.0"
app = marimo.App(width="medium")


@app.cell
def _():
    import marimo as mo
    from anypy3dmol import Selection, Viewer

    return Viewer, mo


@app.cell
def _(Viewer, mo):
    # Create viewer once; all subsequent updates mutate representations in-place
    # without rebuilding the viewer or resetting your camera angle.
    viewer = Viewer(
        height=520,
        background_color="white",
        selection_mode="toggle",
        selection_labels=False,
    )
    viewer.add_pdb("1ATP", format="pdb")
    cartoon_rep = viewer.add_cartoon(color="spectrum", name="cartoon")
    sticks_rep = viewer.add_stick(
        selection="resname cys",
        colorscheme="yellowCarbon",
        name="cys",
    )

    # Wrap with mo.ui.anywidget so downstream cells react automatically to clicks!
    viewer_ui = mo.ui.anywidget(viewer)
    return cartoon_rep, sticks_rep, viewer, viewer_ui


@app.cell
def _(mo):
    show_cartoon = mo.ui.checkbox(value=True, label="Show cartoon")
    show_sticks = mo.ui.checkbox(value=True, label="Show cys")
    show_surface = mo.ui.checkbox(value=False, label="Show translucent VDW surface")
    color_scheme = mo.ui.dropdown(
        options=["spectrum", "white", "cyan", "chain", "ssJmol"],
        value="spectrum",
        label="Cartoon color",
    )
    mo.hstack([show_cartoon, show_sticks, show_surface, color_scheme], gap=1.5)
    return color_scheme, show_cartoon, show_sticks, show_surface


@app.cell
def _(
    cartoon_rep,
    color_scheme,
    show_cartoon,
    show_sticks,
    show_surface,
    sticks_rep,
    viewer,
):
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
            opacity=0.3,
            color="#38bdf8",
        )
    elif not show_surface.value and existing_surf is not None:
        existing_surf.remove()


@app.cell
def _(viewer_ui):
    viewer_ui


@app.cell
def _(mo):
    # Select / deselect residues from Python with PyMOL selection strings
    sele_text = mo.ui.text(value="chain I", label="PyMOL selection", full_width=True)
    select_btn = mo.ui.run_button(label="Select")
    deselect_btn = mo.ui.run_button(label="Deselect")
    mo.hstack([sele_text, select_btn, deselect_btn], gap=1, align="end")
    return deselect_btn, sele_text, select_btn


@app.cell
def _(deselect_btn, mo, sele_text, select_btn, viewer):
    try:
        if select_btn.value:
            viewer.select_residues(sele_text.value)
        elif deselect_btn.value:
            viewer.deselect_residues(sele_text.value)
    except ValueError as err:
        mo.output.replace(mo.md(f"**Invalid selection:** `{err}`"))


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


if __name__ == "__main__":
    app.run()
