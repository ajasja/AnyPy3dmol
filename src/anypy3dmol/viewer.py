"""Core AnyWidget-based 3Dmol.js viewer with incremental updates and click selection."""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from pathlib import Path
from typing import Any

import anywidget
import traitlets

from .loaders import fetch_alphafold, fetch_pdb, load_structure_file
from .models import (
    AtomInfo,
    LabelHandle,
    ModelHandle,
    RepresentationHandle,
    ResidueInfo,
    ShapeHandle,
)
from .selections import make_residue_key, normalize_selection, resolve_selection_spec

_STATIC_DIR = Path(__file__).parent / "static"
_BUNDLED_3DMOL_PATH = _STATIC_DIR / "vendor" / "3Dmol-min.js"
DEFAULT_3DMOL_CDN_URL = "https://esm.sh/3dmol@2.5.4?bundle"

_SURFACE_TYPE_INTS: dict[int, str] = {
    1: "VDW",
    2: "MS",
    3: "SAS",
    4: "SES",
}

_STYLE_ALIASES: dict[str, str] = {
    "cartoon": "cartoon",
    "stick": "stick",
    "sticks": "stick",
    "line": "line",
    "lines": "line",
    "cross": "cross",
    "sphere": "sphere",
    "spheres": "sphere",
    "vdw_spheres": "sphere",
    "clicksphere": "clicksphere",
    "ball_and_stick": "ball_and_stick",
    "ball+stick": "ball_and_stick",
    "ballandstick": "ball_and_stick",
    "custom": "custom",
}

_SURFACE_TYPES: dict[str, str] = {
    "vdw": "VDW",
    "ms": "MS",
    "sas": "SAS",
    "ses": "SES",
}

_DEFAULT_SELECTION_STYLE: dict[str, Any] = {
    "stick": {"color": "#f59e0b", "radius": 0.26},
    "sphere": {"color": "#f59e0b", "scale": 0.22},
}


def _normalize_dimension(value: int | str) -> str:
    if isinstance(value, (int, float)):
        return f"{int(value)}px"
    return str(value)


def _camel_case_options(options: Mapping[str, Any]) -> dict[str, Any]:
    """Convert snake_case Python kwargs (e.g. ``background_color``) to 3Dmol camelCase."""
    result: dict[str, Any] = {}
    for key, val in options.items():
        if val is None:
            continue
        if "_" in key:
            parts = key.split("_")
            camel = parts[0] + "".join(p.capitalize() for p in parts[1:] if p)
            result[camel] = val
        else:
            result[key] = val
    return result


class Viewer(anywidget.AnyWidget):
    """Interactive 3Dmol.js molecular viewer built on AnyWidget.

    Works seamlessly across **JupyterLab**, **VS Code Notebooks**, **Marimo**
    (including ``mo.ui.anywidget(viewer)``), and **Google Colab**.

    Key design guarantees:
    - Incremental updates: adding, modifying, hiding, or removing representations,
      models, labels, or shapes never rebuilds the viewer or resets the camera.
    - Bidirectional residue/atom selection: clicking residues/atoms in the 3D
      canvas updates :attr:`selected_residues`, :attr:`last_clicked_atom`, and
      :attr:`last_clicked_residue` on the Python side and triggers registered
      callbacks.
    """

    _esm = _STATIC_DIR / "widget.js"
    _css = _STATIC_DIR / "widget.css"

    # Frontend library loading (CDN by default, or offline bundled / local file)
    three_dmol_url = traitlets.Unicode(DEFAULT_3DMOL_CDN_URL).tag(sync=True)
    three_dmol_source = traitlets.Unicode("").tag(sync=True)

    # Viewport & rendering appearance
    width = traitlets.Unicode("100%").tag(sync=True)
    height = traitlets.Unicode("500px").tag(sync=True)
    background_color = traitlets.Unicode("white").tag(sync=True)
    background_alpha = traitlets.Float(1.0).tag(sync=True)
    orthographic = traitlets.Bool(False).tag(sync=True)
    auto_zoom = traitlets.Bool(True).tag(sync=True)
    show_status = traitlets.Bool(True).tag(sync=True)

    # Interactivity & click selection settings
    clickable = traitlets.Bool(True).tag(sync=True)
    selection_mode = traitlets.CaselessStrEnum(
        ["toggle", "replace", "none"],
        default_value="toggle",
    ).tag(sync=True)
    selection_granularity = traitlets.CaselessStrEnum(
        ["residue", "atom"],
        default_value="residue",
    ).tag(sync=True)
    highlight_selected = traitlets.Bool(True).tag(sync=True)
    selection_style = traitlets.Dict().tag(sync=True)
    selection_labels = traitlets.Bool(False).tag(sync=True)

    # Synchronized bidirectional state
    camera_view = traitlets.List(traitlets.Float()).tag(sync=True)
    selected_residues = traitlets.List(traitlets.Dict()).tag(sync=True)
    selected_atoms = traitlets.List(traitlets.Dict()).tag(sync=True)
    last_clicked_atom = traitlets.Dict(allow_none=True, default_value=None).tag(sync=True)
    last_clicked_residue = traitlets.Dict(allow_none=True, default_value=None).tag(sync=True)

    # Declarative scene state (mutated via immutable copies for reliable traitlet sync)
    _models = traitlets.List(traitlets.Dict()).tag(sync=True)
    _representations = traitlets.List(traitlets.Dict()).tag(sync=True)
    _labels = traitlets.List(traitlets.Dict()).tag(sync=True)
    _shapes = traitlets.List(traitlets.Dict()).tag(sync=True)

    # Queue of PyMOL-selection-based residue (de)selection requests. They are
    # resolved against the loaded structures by the frontend (which owns the
    # parsed atoms), applied to ``selected_residues``, and acknowledged via
    # ``_selection_requests_applied`` (highest applied request id).
    _selection_requests = traitlets.List(traitlets.Dict()).tag(sync=True)
    _selection_requests_applied = traitlets.Int(0).tag(sync=True)

    @traitlets.default("selection_style")
    def _default_selection_style(self) -> dict[str, Any]:
        return {
            k: dict(v) if isinstance(v, dict) else v
            for k, v in _DEFAULT_SELECTION_STYLE.items()
        }

    def __init__(
        self,
        *,
        width: int | str = "100%",
        height: int | str = 500,
        background_color: str = "white",
        background_alpha: float = 1.0,
        orthographic: bool = False,
        clickable: bool = True,
        selection_mode: str = "toggle",
        selection_granularity: str = "residue",
        highlight_selected: bool = True,
        selection_style: Mapping[str, Any] | None = None,
        selection_labels: bool = False,
        auto_zoom: bool = True,
        show_status: bool = True,
        offline: bool = False,
        three_dmol_url: str = DEFAULT_3DMOL_CDN_URL,
        three_dmol_path: str | Path | None = None,
        **kwargs: Any,
    ) -> None:
        self._id_counters: dict[str, int] = {
            "model": 0,
            "rep": 0,
            "label": 0,
            "shape": 0,
            "selreq": 0,
        }
        self._atom_click_callbacks: list[Callable[[AtomInfo], None]] = []
        self._residue_click_callbacks: list[Callable[[ResidueInfo], None]] = []
        self._selection_change_callbacks: list[Callable[[list[ResidueInfo]], None]] = []
        self._named_selections: dict[str, dict[str, Any]] = {}

        three_dmol_source = ""
        if three_dmol_path is not None:
            three_dmol_source = Path(three_dmol_path).read_text(encoding="utf-8")
        elif offline:
            if not _BUNDLED_3DMOL_PATH.exists():
                raise FileNotFoundError(
                    f"Bundled 3Dmol.js not found at {_BUNDLED_3DMOL_PATH}."
                )
            three_dmol_source = _BUNDLED_3DMOL_PATH.read_text(encoding="utf-8")

        init_kwargs: dict[str, Any] = {
            "width": _normalize_dimension(width),
            "height": _normalize_dimension(height),
            "background_color": background_color,
            "background_alpha": float(background_alpha),
            "orthographic": bool(orthographic),
            "clickable": bool(clickable),
            "selection_mode": selection_mode,
            "selection_granularity": selection_granularity,
            "highlight_selected": bool(highlight_selected),
            "selection_labels": bool(selection_labels),
            "auto_zoom": bool(auto_zoom),
            "show_status": bool(show_status),
            "three_dmol_url": str(three_dmol_url),
            "three_dmol_source": three_dmol_source,
            **kwargs,
        }
        if selection_style is not None:
            init_kwargs["selection_style"] = dict(selection_style)

        super().__init__(**init_kwargs)
        self.on_msg(self._handle_frontend_message)
        self.observe(self._notify_selection_change, names=["selected_residues"])
        self.observe(self._prune_selection_requests, names=["_selection_requests_applied"])

    # ------------------------------------------------------------------
    # Internal ID & lookup helpers
    # ------------------------------------------------------------------
    def _next_id(self, prefix: str) -> str:
        self._id_counters[prefix] = self._id_counters.get(prefix, 0) + 1
        return f"{prefix}_{self._id_counters[prefix]}"

    def _get_model_spec(self, model_ref: str | ModelHandle) -> dict[str, Any] | None:
        target = model_ref.id if isinstance(model_ref, ModelHandle) else str(model_ref)
        for spec in self._models:
            if spec["id"] == target or spec["name"] == target:
                return spec
        return None

    def _get_representation_spec(
        self, rep_ref: str | RepresentationHandle
    ) -> dict[str, Any] | None:
        target = rep_ref.id if isinstance(rep_ref, RepresentationHandle) else str(rep_ref)
        for spec in self._representations:
            if spec["id"] == target or spec["name"] == target:
                return spec
        return None

    def _get_label_spec(self, label_ref: str | LabelHandle) -> dict[str, Any] | None:
        target = label_ref.id if isinstance(label_ref, LabelHandle) else str(label_ref)
        for spec in self._labels:
            if spec["id"] == target:
                return spec
        return None

    def _get_shape_spec(self, shape_ref: str | ShapeHandle) -> dict[str, Any] | None:
        target = shape_ref.id if isinstance(shape_ref, ShapeHandle) else str(shape_ref)
        for spec in self._shapes:
            if spec["id"] == target:
                return spec
        return None

    def _model_name_map(self) -> dict[str, str]:
        mapping: dict[str, str] = {}
        for spec in self._models:
            mapping[spec["id"]] = spec["id"]
            mapping[spec["name"]] = spec["id"]
        return mapping

    def _normalize_selection(
        self,
        selection: Any = None,
        *,
        model: str | int | ModelHandle | None = None,
        live_sele: bool = False,
    ) -> dict[str, Any]:
        """Normalize a selection (including PyMOL strings) and snapshot-resolve named references.

        With ``live_sele=True`` the built-in ``sele`` is left for the frontend to
        evaluate against the residue selection current at evaluation time.
        """
        raw = normalize_selection(selection, model=model)
        return resolve_selection_spec(
            raw,
            named_selections=self._named_selections,
            model_name_to_id=self._model_name_map(),
            selected_residues=self.selected_residues,
            strict=True,
            live_sele=live_sele,
        )

    # ------------------------------------------------------------------
    # Named selections (PyMOL `select name, expr` with snapshot semantics)
    # ------------------------------------------------------------------
    @property
    def named_selections(self) -> dict[str, dict[str, Any]]:
        """Copy of currently defined custom named selections."""
        return {k: dict(v) for k, v in self._named_selections.items()}

    def select(
        self,
        name: str,
        selection: Any,
        *,
        model: str | int | ModelHandle | None = None,
    ) -> dict[str, Any]:
        """Define or overwrite a named selection (resolved as a snapshot at call time).

        Once defined, ``name`` can be referenced in PyMOL selection strings via
        ``name``, ``%name``, or ``?name``.

        Notes
        -----
        The built-in name ``"sele"`` automatically resolves to the snapshot of
        :attr:`selected_residues` unless explicitly overridden via ``select("sele", ...)``.
        """
        clean_name = name.strip()
        if not clean_name:
            raise ValueError("Named selection name must be non-empty.")
        resolved = self._normalize_selection(selection, model=model)
        self._named_selections[clean_name] = resolved
        return dict(resolved)

    define_selection = select

    def delete_selection(self, name: str) -> bool:
        """Delete a previously defined named selection."""
        if name in self._named_selections:
            del self._named_selections[name]
            return True
        return False

    # ------------------------------------------------------------------
    # Model management
    # ------------------------------------------------------------------
    @property
    def models(self) -> list[ModelHandle]:
        """List of active :class:`ModelHandle` objects currently loaded."""
        return [ModelHandle(self, spec["id"]) for spec in self._models]

    def get_model(self, model_ref: str | ModelHandle) -> ModelHandle | None:
        spec = self._get_model_spec(model_ref)
        return ModelHandle(self, spec["id"]) if spec is not None else None

    def add_model(
        self,
        data: str,
        format: str = "pdb",
        *,
        name: str | None = None,
        options: Mapping[str, Any] | None = None,
        zoom: bool | None = None,
    ) -> ModelHandle:
        """Load molecular structure data into the viewer without rebuilding existing models.

        Parameters
        ----------
        data:
            Structure text (PDB, mmCIF, SDF, MOL2, XYZ, etc.).
        format:
            3Dmol.js format identifier (e.g. ``"pdb"``, ``"cif"``, ``"sdf"``, ``"mol2"``, ``"xyz"``).
        name:
            Optional human-readable identifier for lookup via :meth:`get_model` / :meth:`remove_model`.
        options:
            Optional 3Dmol.js ``addModel`` parser options dict (e.g. ``{"keepH": True}``).
        zoom:
            If ``True``, zoom the camera to fit this model. If ``False``, never move the camera.
            If ``None`` (default), only auto-zooms if this is the very first model and
            :attr:`auto_zoom` is ``True`` and no :attr:`camera_view` has been set.
        """
        if not isinstance(data, str) or not data.strip():
            raise ValueError("`data` must be a non-empty structure string.")

        model_id = self._next_id("model")
        model_name = name or model_id
        if any(m["name"] == model_name for m in self._models):
            raise ValueError(f"A model named {model_name!r} already exists in this viewer.")

        spec: dict[str, Any] = {
            "id": model_id,
            "name": model_name,
            "data": data,
            "format": format.strip().lower(),
            "options": dict(options) if options else {},
        }
        was_empty = len(self._models) == 0
        self._models = [*self._models, spec]

        if zoom is True:
            self.zoom_to(model=model_id)
        elif zoom is None and was_empty and self.auto_zoom and not self.camera_view:
            # Frontend automatically handles initial zoom on first mount/load
            pass

        return ModelHandle(self, model_id)

    def add_model_from_file(
        self,
        path: str | Path,
        *,
        format: str | None = None,
        name: str | None = None,
        options: Mapping[str, Any] | None = None,
        zoom: bool | None = None,
    ) -> ModelHandle:
        """Load a structure from a local file (supports ``.pdb``, ``.cif``, ``.sdf``, ``.gz``, etc.)."""
        p = Path(path)
        data, fmt = load_structure_file(p, format=format)
        return self.add_model(
            data,
            format=fmt,
            name=name or p.stem,
            options=options,
            zoom=zoom,
        )

    def add_pdb(
        self,
        pdb_id: str,
        *,
        format: str = "cif",
        name: str | None = None,
        options: Mapping[str, Any] | None = None,
        zoom: bool | None = None,
        timeout: float = 30.0,
    ) -> ModelHandle:
        """Download and load a structure from RCSB PDB by 4-character PDB ID."""
        data, fmt = fetch_pdb(pdb_id, format=format, timeout=timeout)
        return self.add_model(
            data,
            format=fmt,
            name=name or pdb_id.strip().upper(),
            options=options,
            zoom=zoom,
        )

    def add_alphafold(
        self,
        uniprot_id: str,
        *,
        format: str = "cif",
        version: int = 4,
        name: str | None = None,
        options: Mapping[str, Any] | None = None,
        zoom: bool | None = None,
        timeout: float = 30.0,
    ) -> ModelHandle:
        """Download and load a predicted structure from the AlphaFold Database."""
        data, fmt = fetch_alphafold(
            uniprot_id,
            format=format,
            version=version,
            timeout=timeout,
        )
        return self.add_model(
            data,
            format=fmt,
            name=name or f"AF-{uniprot_id.strip().upper()}",
            options=options,
            zoom=zoom,
        )

    def remove_model(
        self,
        model: str | ModelHandle,
        *,
        remove_representations: bool = True,
    ) -> bool:
        """Remove a single model by handle, ID, or name without affecting other models or camera."""
        spec = self._get_model_spec(model)
        if spec is None:
            return False
        model_id = spec["id"]

        self._models = [m for m in self._models if m["id"] != model_id]

        if remove_representations:
            self._representations = [
                r
                for r in self._representations
                if r.get("model_id") != model_id
                and r.get("selection", {}).get("model") != model_id
            ]

        # Clean up selected residues/atoms belonging to the removed model
        if any(r.get("model_id") == model_id for r in self.selected_residues):
            self.selected_residues = [
                r for r in self.selected_residues if r.get("model_id") != model_id
            ]
        if any(a.get("model_id") == model_id for a in self.selected_atoms):
            self.selected_atoms = [
                a for a in self.selected_atoms if a.get("model_id") != model_id
            ]
        return True

    def clear_models(self, *, clear_representations: bool = True) -> None:
        """Remove all models (and optionally all representations) while preserving viewer instance."""
        self._models = []
        if clear_representations:
            self._representations = []
        if self.selected_residues:
            self.selected_residues = []
        if self.selected_atoms:
            self.selected_atoms = []

    # ------------------------------------------------------------------
    # Representation management (incremental, camera-preserving!)
    # ------------------------------------------------------------------
    @property
    def representations(self) -> list[RepresentationHandle]:
        """Ordered list of active :class:`RepresentationHandle` objects."""
        return [RepresentationHandle(self, spec["id"]) for spec in self._representations]

    def get_representation(
        self, rep_ref: str | RepresentationHandle
    ) -> RepresentationHandle | None:
        spec = self._get_representation_spec(rep_ref)
        return RepresentationHandle(self, spec["id"]) if spec is not None else None

    def add_representation(
        self,
        rep_type: str = "cartoon",
        selection: Any = None,
        *,
        model: str | int | ModelHandle | None = None,
        name: str | None = None,
        visible: bool = True,
        style: Mapping[str, Any] | None = None,
        surface_type: str | int = "VDW",
        all_selection: Any = None,
        mode: str = "add",
        **style_kwargs: Any,
    ) -> RepresentationHandle:
        """Add a visual representation without rebuilding models or resetting camera.

        Parameters
        ----------
        rep_type:
            Representation type. Style types: ``"cartoon"``, ``"stick"``, ``"line"``,
            ``"cross"``, ``"sphere"``, ``"clicksphere"``, ``"ball_and_stick"``, ``"custom"``.
            Surface types: ``"surface"``, ``"vdw"``, ``"ms"``, ``"sas"``, ``"ses"``.
        selection:
            Atom selection (``dict``, :class:`Selection`, :class:`ResidueInfo`,
            list of residues, ``(chain, resi)`` tuple, or ``None`` for all atoms).
        model:
            Optional :class:`ModelHandle`, model ID/name, or integer index to scope to.
        name:
            Optional unique name for easy lookup/removal later.
        visible:
            Whether the representation is initially visible (default ``True``).
        style:
            Optional 3Dmol style dictionary (merged with ``**style_kwargs``).
        surface_type:
            Surface algorithm when ``rep_type == "surface"``: ``"VDW"``, ``"MS"``,
            ``"SAS"``, or ``"SES"`` (default ``"VDW"``).
        all_selection:
            Optional secondary atom selection passed as ``allsel`` to 3Dmol ``addSurface``.
        **style_kwargs:
            3Dmol style parameters (e.g. ``color="spectrum"``, ``opacity=0.8``,
            ``colorscheme="greenCarbon"``, ``radius=0.2``).

        Returns
        -------
        RepresentationHandle
            Handle supporting ``.update(...)``, ``.hide()``, ``.show()``, ``.remove()``.
        """
        raw_type = rep_type.strip().lower()
        resolved_model_id: str | int | None = None
        if isinstance(model, ModelHandle):
            resolved_model_id = model.id
        elif isinstance(model, str):
            m_spec = self._get_model_spec(model)
            resolved_model_id = m_spec["id"] if m_spec is not None else model
        elif isinstance(model, int):
            resolved_model_id = model

        norm_sel = self._normalize_selection(selection, model=resolved_model_id)
        merged_style = dict(style) if style else {}
        if style_kwargs:
            for k, v in style_kwargs.items():
                if v is not None:
                    merged_style[k] = v

        rep_id = self._next_id("rep")
        rep_name = name or rep_id
        if any(r["name"] == rep_name for r in self._representations):
            raise ValueError(
                f"A representation named {rep_name!r} already exists in this viewer."
            )

        if raw_type == "surface" or raw_type in _SURFACE_TYPES:
            kind = "surface"
            canonical_type = "surface"
            if raw_type in _SURFACE_TYPES:
                resolved_surface_type: str | None = _SURFACE_TYPES[raw_type]
            elif isinstance(surface_type, int):
                resolved_surface_type = _SURFACE_TYPE_INTS.get(surface_type)
            else:
                resolved_surface_type = _SURFACE_TYPES.get(surface_type.strip().lower())
            if resolved_surface_type is None:
                raise ValueError(
                    f"Unknown surface_type {surface_type!r}. "
                    f"Expected one of: {', '.join(sorted(_SURFACE_TYPES.values()))}."
                )
            norm_all_sel = (
                self._normalize_selection(all_selection, model=resolved_model_id)
                if all_selection is not None
                else None
            )
        elif raw_type in _STYLE_ALIASES:
            kind = "style"
            canonical_type = _STYLE_ALIASES[raw_type]
            resolved_surface_type = None
            norm_all_sel = None
        else:
            valid = sorted(set(_STYLE_ALIASES) | {"surface"} | set(_SURFACE_TYPES))
            raise ValueError(
                f"Unknown representation type {rep_type!r}. "
                f"Supported types: {', '.join(valid)}."
            )

        if mode not in {"add", "set"}:
            raise ValueError(f"Representation mode must be 'add' or 'set', got {mode!r}.")

        spec: dict[str, Any] = {
            "id": rep_id,
            "name": rep_name,
            "kind": kind,
            "rep_type": canonical_type,
            "mode": mode,
            "selection": norm_sel,
            "style": merged_style,
            "visible": bool(visible),
            "model_id": resolved_model_id,
            "surface_type": resolved_surface_type,
            "all_selection": norm_all_sel,
        }
        self._representations = [*self._representations, spec]
        return RepresentationHandle(self, rep_id)

    def set_representation(
        self,
        rep_type: str = "cartoon",
        selection: Any = None,
        *,
        model: str | int | ModelHandle | None = None,
        **kwargs: Any,
    ) -> RepresentationHandle:
        """Replace all current representations (or those on ``model``) with a single one."""
        if model is None:
            self._representations = []
        else:
            target_id = model.id if isinstance(model, ModelHandle) else model
            self._representations = [
                r
                for r in self._representations
                if r.get("model_id") != target_id
                and r.get("selection", {}).get("model") != target_id
            ]
        return self.add_representation(
            rep_type=rep_type,
            selection=selection,
            model=model,
            **kwargs,
        )

    def update_representation(
        self,
        rep: str | RepresentationHandle,
        *,
        selection: Any = ...,
        model: str | int | ModelHandle | None = ...,
        visible: bool | None = None,
        style: Mapping[str, Any] | None = None,
        surface_type: str | None = None,
        all_selection: Any = ...,
        replace_style: bool = False,
        **style_kwargs: Any,
    ) -> RepresentationHandle:
        """Update an existing representation in-place without resetting the camera."""
        existing = self._get_representation_spec(rep)
        if existing is None:
            raise KeyError(f"Representation {rep!r} not found in viewer.")

        updated = dict(existing)

        if model is not ...:
            if isinstance(model, ModelHandle):
                updated["model_id"] = model.id
            elif isinstance(model, str):
                m_spec = self._get_model_spec(model)
                updated["model_id"] = m_spec["id"] if m_spec is not None else model
            else:
                updated["model_id"] = model

        if selection is not ...:
            updated["selection"] = self._normalize_selection(selection, model=updated["model_id"])
        elif model is not ...:
            sel_copy = dict(updated["selection"])
            if updated["model_id"] is None:
                sel_copy.pop("model", None)
            else:
                sel_copy["model"] = updated["model_id"]
            updated["selection"] = sel_copy

        if visible is not None:
            updated["visible"] = bool(visible)

        if surface_type is not None:
            resolved_st = _SURFACE_TYPES.get(surface_type.strip().lower())
            if resolved_st is None:
                raise ValueError(f"Unknown surface_type {surface_type!r}.")
            updated["surface_type"] = resolved_st

        if all_selection is not ...:
            updated["all_selection"] = (
                self._normalize_selection(all_selection, model=updated["model_id"])
                if all_selection is not None
                else None
            )

        if style is not None or style_kwargs:
            new_style = {} if replace_style else dict(existing["style"])
            if style is not None:
                for k, v in style.items():
                    if v is None:
                        new_style.pop(k, None)
                    else:
                        new_style[k] = v
            if style_kwargs:
                for k, v in style_kwargs.items():
                    if v is None:
                        new_style.pop(k, None)
                    else:
                        new_style[k] = v
            updated["style"] = new_style

        self._representations = [
            updated if r["id"] == existing["id"] else r
            for r in self._representations
        ]
        return RepresentationHandle(self, existing["id"])

    def remove_representation(self, rep: str | RepresentationHandle) -> bool:
        """Remove a representation by handle, ID, or name without rebuilding models or camera."""
        spec = self._get_representation_spec(rep)
        if spec is None:
            return False
        rep_id = spec["id"]
        self._representations = [r for r in self._representations if r["id"] != rep_id]
        return True

    def clear_representations(self) -> None:
        """Remove all representations while keeping loaded models and camera orientation."""
        if self._representations:
            self._representations = []

    # Ergonomic shorthand representation builders
    def add_cartoon(self, selection: Any = None, **kwargs: Any) -> RepresentationHandle:
        return self.add_representation("cartoon", selection=selection, **kwargs)

    def add_stick(self, selection: Any = None, **kwargs: Any) -> RepresentationHandle:
        return self.add_representation("stick", selection=selection, **kwargs)

    def add_sphere(self, selection: Any = None, **kwargs: Any) -> RepresentationHandle:
        return self.add_representation("sphere", selection=selection, **kwargs)

    def add_line(self, selection: Any = None, **kwargs: Any) -> RepresentationHandle:
        return self.add_representation("line", selection=selection, **kwargs)

    def add_cross(self, selection: Any = None, **kwargs: Any) -> RepresentationHandle:
        return self.add_representation("cross", selection=selection, **kwargs)

    def add_ball_and_stick(self, selection: Any = None, **kwargs: Any) -> RepresentationHandle:
        return self.add_representation("ball_and_stick", selection=selection, **kwargs)

    def add_surface(
        self,
        selection: Any = None,
        *,
        surface_type: str = "VDW",
        all_selection: Any = None,
        **kwargs: Any,
    ) -> RepresentationHandle:
        return self.add_representation(
            "surface",
            selection=selection,
            surface_type=surface_type,
            all_selection=all_selection,
            **kwargs,
        )

    # ------------------------------------------------------------------
    # Labels & 3D Shapes (incremental & removable)
    # ------------------------------------------------------------------
    @property
    def labels(self) -> list[LabelHandle]:
        return [LabelHandle(self, spec["id"]) for spec in self._labels]

    def add_label(
        self,
        text: str,
        *,
        selection: Any = None,
        position: Mapping[str, float] | None = None,
        model: str | int | ModelHandle | None = None,
        **options: Any,
    ) -> LabelHandle:
        """Add a 3D text label anchored to an atom selection or explicit ``{x, y, z}`` position."""
        label_id = self._next_id("label")
        opts = _camel_case_options(options)
        if position is not None:
            opts["position"] = dict(position)

        norm_sel = (
            self._normalize_selection(selection, model=model)
            if selection is not None or model is not None
            else None
        )
        spec: dict[str, Any] = {
            "id": label_id,
            "text": str(text),
            "options": opts,
            "selection": norm_sel,
        }
        self._labels = [*self._labels, spec]
        return LabelHandle(self, label_id)

    def remove_label(self, label: str | LabelHandle) -> bool:
        spec = self._get_label_spec(label)
        if spec is None:
            return False
        self._labels = [lbl for lbl in self._labels if lbl["id"] != spec["id"]]
        return True

    def clear_labels(self) -> None:
        if self._labels:
            self._labels = []

    @property
    def shapes(self) -> list[ShapeHandle]:
        return [ShapeHandle(self, spec["id"]) for spec in self._shapes]

    def _add_shape(self, shape_type: str, spec_data: Mapping[str, Any]) -> ShapeHandle:
        shape_id = self._next_id("shape")
        spec = {
            "id": shape_id,
            "shape_type": shape_type,
            "spec": _camel_case_options(spec_data),
        }
        self._shapes = [*self._shapes, spec]
        return ShapeHandle(self, shape_id)

    def add_sphere_shape(
        self,
        center: Mapping[str, float],
        radius: float = 1.0,
        *,
        color: str = "red",
        opacity: float = 0.8,
        **kwargs: Any,
    ) -> ShapeHandle:
        return self._add_shape(
            "sphere",
            {"center": dict(center), "radius": float(radius), "color": color, "opacity": float(opacity), **kwargs},
        )

    def add_cylinder(
        self,
        start: Mapping[str, float],
        end: Mapping[str, float],
        *,
        radius: float = 0.15,
        color: str = "blue",
        opacity: float = 1.0,
        **kwargs: Any,
    ) -> ShapeHandle:
        return self._add_shape(
            "cylinder",
            {
                "start": dict(start),
                "end": dict(end),
                "radius": float(radius),
                "color": color,
                "opacity": float(opacity),
                **kwargs,
            },
        )

    def add_arrow(
        self,
        start: Mapping[str, float],
        end: Mapping[str, float],
        *,
        radius: float = 0.15,
        color: str = "green",
        opacity: float = 1.0,
        **kwargs: Any,
    ) -> ShapeHandle:
        return self._add_shape(
            "arrow",
            {
                "start": dict(start),
                "end": dict(end),
                "radius": float(radius),
                "color": color,
                "opacity": float(opacity),
                **kwargs,
            },
        )

    def add_line_shape(
        self,
        start: Mapping[str, float],
        end: Mapping[str, float],
        *,
        color: str = "black",
        dashed: bool = False,
        **kwargs: Any,
    ) -> ShapeHandle:
        return self._add_shape(
            "line",
            {
                "start": dict(start),
                "end": dict(end),
                "color": color,
                "dashed": bool(dashed),
                **kwargs,
            },
        )

    def add_box(
        self,
        center: Mapping[str, float],
        dimensions: Mapping[str, float],
        *,
        color: str = "gray",
        opacity: float = 0.5,
        **kwargs: Any,
    ) -> ShapeHandle:
        return self._add_shape(
            "box",
            {
                "center": dict(center),
                "dimensions": dict(dimensions),
                "color": color,
                "opacity": float(opacity),
                **kwargs,
            },
        )

    def remove_shape(self, shape: str | ShapeHandle) -> bool:
        spec = self._get_shape_spec(shape)
        if spec is None:
            return False
        self._shapes = [s for s in self._shapes if s["id"] != spec["id"]]
        return True

    def clear_shapes(self) -> None:
        if self._shapes:
            self._shapes = []

    # ------------------------------------------------------------------
    # Camera control (explicit commands; updates never reset camera!)
    # ------------------------------------------------------------------
    def get_view(self) -> list[float]:
        """Return the last synchronized 8-element 3Dmol camera view array."""
        return list(self.camera_view)

    def set_view(self, view: Sequence[float]) -> None:
        """Restore an exact 8-element 3Dmol camera view ``[x, y, z, zoom, qx, qy, qz, qw]``."""
        vals = [float(v) for v in view]
        if len(vals) != 8:
            raise ValueError(f"3Dmol camera view must have 8 floats, got {len(vals)}.")
        self.camera_view = vals

    def zoom_to(
        self,
        selection: Any = None,
        *,
        model: str | int | ModelHandle | None = None,
        duration: int = 0,
    ) -> None:
        """Zoom camera to fit ``selection`` (or entire scene if omitted)."""
        sel = self._normalize_selection(selection, model=model)
        self.send({"type": "camera", "action": "zoomTo", "selection": sel, "duration": int(duration)})

    def center(
        self,
        selection: Any = None,
        *,
        model: str | int | ModelHandle | None = None,
        duration: int = 0,
    ) -> None:
        """Center camera on ``selection`` without changing zoom."""
        sel = self._normalize_selection(selection, model=model)
        self.send({"type": "camera", "action": "center", "selection": sel, "duration": int(duration)})

    def zoom(self, factor: float = 1.2, *, duration: int = 0) -> None:
        """Zoom camera by a multiplicative ``factor``."""
        self.send({"type": "camera", "action": "zoom", "factor": float(factor), "duration": int(duration)})

    def rotate(self, angle: float = 90.0, axis: str = "y", *, duration: int = 0) -> None:
        """Rotate camera by ``angle`` degrees around ``axis`` (``'x'``, ``'y'``, or ``'z'``)."""
        self.send({"type": "camera", "action": "rotate", "angle": float(angle), "axis": axis, "duration": int(duration)})

    def translate(self, x: float = 0.0, y: float = 0.0, *, duration: int = 0) -> None:
        """Translate camera in screen coordinates."""
        self.send({"type": "camera", "action": "translate", "x": float(x), "y": float(y), "duration": int(duration)})

    def spin(self, axis: str | bool = "y", speed: float = 1.0) -> None:
        """Start or stop continuous camera spin (pass ``axis=False`` or ``speed=0`` to stop)."""
        self.send({"type": "camera", "action": "spin", "axis": axis, "speed": float(speed)})

    def render(self) -> None:
        """Trigger an explicit WebGL redraw on the frontend (rarely needed)."""
        self.send({"type": "render"})

    # ------------------------------------------------------------------
    # Click callbacks & bidirectional residue/atom selection
    # ------------------------------------------------------------------
    def on_atom_click(self, callback: Callable[[AtomInfo], None]) -> Callable[[], None]:
        """Register a callback invoked with :class:`AtomInfo` whenever an atom is clicked.

        Returns an ``unsubscribe`` function that removes the callback.
        """
        self._atom_click_callbacks.append(callback)

        def unsubscribe() -> None:
            if callback in self._atom_click_callbacks:
                self._atom_click_callbacks.remove(callback)

        return unsubscribe

    def on_residue_click(self, callback: Callable[[ResidueInfo], None]) -> Callable[[], None]:
        """Register a callback invoked with :class:`ResidueInfo` whenever a residue is clicked.

        Returns an ``unsubscribe`` function that removes the callback.
        """
        self._residue_click_callbacks.append(callback)

        def unsubscribe() -> None:
            if callback in self._residue_click_callbacks:
                self._residue_click_callbacks.remove(callback)

        return unsubscribe

    def on_selection_change(
        self, callback: Callable[[list[ResidueInfo]], None]
    ) -> Callable[[], None]:
        """Register a callback invoked with ``list[ResidueInfo]`` whenever selection changes.

        Returns an ``unsubscribe`` function that removes the callback.
        """
        self._selection_change_callbacks.append(callback)

        def unsubscribe() -> None:
            if callback in self._selection_change_callbacks:
                self._selection_change_callbacks.remove(callback)

        return unsubscribe

    def _handle_frontend_message(
        self,
        _widget: Any,
        content: Any,
        _buffers: Any,
    ) -> None:
        if not isinstance(content, Mapping):
            return
        msg_type = content.get("type")
        if msg_type == "atom_click":
            atom_data = content.get("atom")
            residue_data = content.get("residue")
            if isinstance(atom_data, Mapping):
                atom_info = AtomInfo.from_dict(atom_data)
                for cb in list(self._atom_click_callbacks):
                    cb(atom_info)
            if isinstance(residue_data, Mapping):
                res_info = ResidueInfo.from_dict(residue_data)
                for cb in list(self._residue_click_callbacks):
                    cb(res_info)

    def _notify_selection_change(self, _change: Any) -> None:
        residues = self.get_selected_residues()
        for cb in list(self._selection_change_callbacks):
            cb(residues)

    def get_selected_residues(self) -> list[ResidueInfo]:
        """Return currently selected residues as typed :class:`ResidueInfo` objects."""
        return [ResidueInfo.from_dict(item) for item in self.selected_residues]

    def get_selected_atoms(self) -> list[AtomInfo]:
        """Return currently selected atoms as typed :class:`AtomInfo` objects."""
        return [AtomInfo.from_dict(item) for item in self.selected_atoms]

    def _resolve_default_model_id(
        self, model: str | int | ModelHandle | None
    ) -> str | None:
        if isinstance(model, ModelHandle):
            return model.id
        if isinstance(model, str):
            spec = self._get_model_spec(model)
            return spec["id"] if spec is not None else model
        if isinstance(model, int):
            if 0 <= model < len(self._models):
                return self._models[model]["id"]
            return None
        if len(self._models) == 1:
            return self._models[0]["id"]
        return None

    def select_residue(
        self,
        chain: str,
        resi: int | str,
        *,
        resn: str = "",
        model: str | int | ModelHandle | None = None,
        icode: str = "",
    ) -> ResidueInfo:
        """Programmatically add a residue to :attr:`selected_residues` (synced to the viewer)."""
        model_id = self._resolve_default_model_id(model)
        info = ResidueInfo(
            chain=str(chain),
            resi=resi,
            resn=str(resn),
            model_id=model_id,
            icode=str(icode),
        )
        entry = info.to_dict()
        existing_keys = {r.get("key") for r in self.selected_residues}
        if entry["key"] not in existing_keys:
            self.selected_residues = [*self.selected_residues, entry]
        return info

    def deselect_residue(
        self,
        chain: str,
        resi: int | str,
        *,
        model: str | int | ModelHandle | None = None,
        icode: str = "",
    ) -> bool:
        """Programmatically remove a residue from :attr:`selected_residues`."""
        model_id = self._resolve_default_model_id(model)
        target_key = make_residue_key(
            chain=str(chain),
            resi=resi,
            model_id=model_id,
            icode=str(icode),
        )
        new_list = [
            r
            for r in self.selected_residues
            if r.get("key") != target_key
            and not (
                model is None
                and str(r.get("chain", "")) == str(chain)
                and str(r.get("resi")) == str(resi)
                and str(r.get("icode", "") or "") == str(icode)
            )
        ]
        if len(new_list) == len(self.selected_residues):
            return False
        self.selected_residues = new_list
        return True

    def _queue_selection_request(
        self,
        action: str,
        selection: str,
        model: str | int | ModelHandle | None,
    ) -> None:
        if not isinstance(selection, str):
            raise TypeError(
                f"Expected a PyMOL selection string, got {type(selection).__name__!r}."
            )
        # `sele` is evaluated by the frontend when the request is applied, so it
        # reflects earlier requests that were still pending when this one was queued.
        resolved = self._normalize_selection(selection, model=model, live_sele=True)
        # Ids must stay above whatever the frontend has already acknowledged.
        req_id = max(self._id_counters["selreq"], self._selection_requests_applied) + 1
        self._id_counters["selreq"] = req_id
        request = {"id": req_id, "action": action, "selection": resolved}
        # A "set" request supersedes every pending request queued before it.
        pending = [] if action == "set" else list(self._selection_requests)
        self._selection_requests = [*pending, request]

    def _prune_selection_requests(self, change: Any) -> None:
        applied = int(change["new"])
        remaining = [r for r in self._selection_requests if int(r.get("id", 0)) > applied]
        if len(remaining) != len(self._selection_requests):
            self._selection_requests = remaining

    def select_residues(
        self,
        selection: str,
        *,
        model: str | int | ModelHandle | None = None,
    ) -> None:
        """Add every residue matching a PyMOL selection string to :attr:`selected_residues`.

        Any residue with at least one atom matching ``selection`` is selected
        (e.g. ``"chain A and resi 10-20"``, ``"resn CYS+HIS"``, ``"%pocket"``).

        The selection is evaluated by the viewer frontend against the loaded
        structures, so :attr:`selected_residues` (and the ``on_selection_change``
        callbacks) update asynchronously once the viewer is displayed. Requests
        made before the viewer is displayed are applied when it first renders.
        """
        self._queue_selection_request("add", selection, model)

    def deselect_residues(
        self,
        selection: str,
        *,
        model: str | int | ModelHandle | None = None,
    ) -> None:
        """Remove every residue matching a PyMOL selection string from :attr:`selected_residues`.

        Updates asynchronously; see :meth:`select_residues`.
        """
        self._queue_selection_request("remove", selection, model)

    def set_selected_residues(
        self,
        selection: str,
        *,
        model: str | int | ModelHandle | None = None,
    ) -> None:
        """Replace the current residue selection with the residues matching a PyMOL selection string.

        Updates asynchronously; see :meth:`select_residues`.
        """
        self._queue_selection_request("set", selection, model)

    def clear_selection(self) -> None:
        """Clear all selected residues and atoms (synced to the viewer).

        Also discards pending :meth:`select_residues` / :meth:`deselect_residues`
        requests that the viewer has not applied yet.
        """
        if self._selection_requests:
            self._selection_requests = []
        if self.selected_residues:
            self.selected_residues = []
        if self.selected_atoms:
            self.selected_atoms = []

    # ------------------------------------------------------------------
    # py3Dmol-compatible camelCase aliases (all incremental & camera-safe)
    # ------------------------------------------------------------------
    def addModel(
        self,
        data: str,
        format: str = "pdb",
        options: Mapping[str, Any] | None = None,
    ) -> ModelHandle:
        """py3Dmol-compatible alias for :meth:`add_model`."""
        return self.add_model(data, format=format, options=options)

    def removeModel(self, model: str | ModelHandle) -> bool:
        """py3Dmol-compatible alias for :meth:`remove_model`."""
        return self.remove_model(model)

    def removeAllModels(self) -> None:
        """py3Dmol-compatible alias for :meth:`clear_models`."""
        self.clear_models()

    def setStyle(
        self,
        sel: Any = None,
        style: Mapping[str, Any] | None = None,
    ) -> RepresentationHandle:
        """py3Dmol-compatible ``setStyle(sel, style)`` (or 1-arg ``setStyle(style)``).

        If ``sel`` is empty (``{}`` or ``None``), replaces existing style
        representations while preserving models, surfaces, labels, shapes, and camera.
        If ``sel`` targets a subset of atoms, sets the style for that selection.
        """
        if style is None and isinstance(sel, Mapping):
            # 1-argument py3Dmol shorthand: viewer.setStyle({'cartoon': {...}})
            style = sel
            sel = {}
        norm_sel = self._normalize_selection(sel)
        if not norm_sel:
            # Keep non-style representations (surfaces) intact!
            self._representations = [
                r for r in self._representations if r.get("kind") != "style"
            ]
        return self.add_representation(
            "custom",
            selection=norm_sel,
            style=dict(style) if style else {},
            mode="set",
        )

    def addStyle(
        self,
        sel: Any = None,
        style: Mapping[str, Any] | None = None,
    ) -> RepresentationHandle:
        """py3Dmol-compatible ``addStyle(sel, style)`` (or 1-arg ``addStyle(style)``)."""
        if style is None and isinstance(sel, Mapping):
            style = sel
            sel = {}
        return self.add_representation(
            "custom",
            selection=sel,
            style=dict(style) if style else {},
            mode="add",
        )

    def addSurface(
        self,
        surface_type: str | int = "VDW",
        style: Mapping[str, Any] | None = None,
        atomsel: Any = None,
        allsel: Any = None,
    ) -> RepresentationHandle:
        """py3Dmol-compatible ``addSurface(type, style, atomsel, allsel)``."""
        return self.add_representation(
            "surface",
            selection=atomsel,
            surface_type=surface_type,
            style=dict(style) if style else {},
            all_selection=allsel,
        )

    def removeSurface(self, surface: str | RepresentationHandle) -> bool:
        """py3Dmol-compatible alias for removing a single surface representation."""
        return self.remove_representation(surface)

    def removeAllSurfaces(self) -> None:
        """Remove all surface representations while keeping styles, models, and camera."""
        self._representations = [
            r for r in self._representations if r.get("kind") != "surface"
        ]

    def addLabel(
        self,
        text: str,
        options: Mapping[str, Any] | None = None,
        sel: Any = None,
    ) -> LabelHandle:
        """py3Dmol-compatible ``addLabel(text, options, sel)``."""
        opts = dict(options) if options else {}
        pos = opts.pop("position", None)
        return self.add_label(text, selection=sel, position=pos, **opts)

    def removeLabel(self, label: str | LabelHandle) -> bool:
        """py3Dmol-compatible alias for :meth:`remove_label`."""
        return self.remove_label(label)

    def removeAllLabels(self) -> None:
        """py3Dmol-compatible alias for :meth:`clear_labels`."""
        self.clear_labels()

    def addSphere(self, spec: Mapping[str, Any]) -> ShapeHandle:
        """py3Dmol-compatible ``addSphere(spec)``."""
        return self._add_shape("sphere", spec)

    def addCylinder(self, spec: Mapping[str, Any]) -> ShapeHandle:
        """py3Dmol-compatible ``addCylinder(spec)``."""
        return self._add_shape("cylinder", spec)

    def addArrow(self, spec: Mapping[str, Any]) -> ShapeHandle:
        """py3Dmol-compatible ``addArrow(spec)``."""
        return self._add_shape("arrow", spec)

    def addLine(self, spec: Mapping[str, Any]) -> ShapeHandle:
        """py3Dmol-compatible ``addLine(spec)``."""
        return self._add_shape("line", spec)

    def addBox(self, spec: Mapping[str, Any]) -> ShapeHandle:
        """py3Dmol-compatible ``addBox(spec)``."""
        return self._add_shape("box", spec)

    def removeShape(self, shape: str | ShapeHandle) -> bool:
        """py3Dmol-compatible alias for :meth:`remove_shape`."""
        return self.remove_shape(shape)

    def removeAllShapes(self) -> None:
        """py3Dmol-compatible alias for :meth:`clear_shapes`."""
        self.clear_shapes()

    def setBackgroundColor(self, color: str, alpha: float = 1.0) -> None:
        """py3Dmol-compatible background color setter (preserves camera & scene)."""
        self.background_color = str(color)
        self.background_alpha = float(alpha)

    def setProjection(self, mode: str) -> None:
        """py3Dmol-compatible projection setter (``'perspective'`` or ``'orthographic'``)."""
        m = mode.strip().lower()
        if m == "orthographic":
            self.orthographic = True
        elif m == "perspective":
            self.orthographic = False
        else:
            raise ValueError(f"Projection mode must be 'perspective' or 'orthographic', got {mode!r}.")

    def zoomTo(self, sel: Any = None, animationDuration: int = 0) -> None:
        """py3Dmol-compatible alias for :meth:`zoom_to`."""
        self.zoom_to(selection=sel, duration=animationDuration)

    def setView(self, view: Sequence[float]) -> None:
        """py3Dmol-compatible alias for :meth:`set_view`."""
        self.set_view(view)

    def getView(self) -> list[float]:
        """py3Dmol-compatible alias for :meth:`get_view`."""
        return self.get_view()
