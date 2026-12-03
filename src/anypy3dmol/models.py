"""Typed handles and event dataclasses for AnyPy3dmol."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any

from .selections import make_residue_key

if TYPE_CHECKING:
    from .viewer import Viewer


@dataclass(frozen=True)
class ResidueInfo:
    """Represents a clicked or selected residue."""

    chain: str
    resi: int | str
    resn: str = ""
    model_id: str | None = None
    model: int | None = None
    icode: str = ""

    @property
    def key(self) -> str:
        return make_residue_key(
            chain=self.chain,
            resi=self.resi,
            model_id=self.model_id,
            icode=self.icode,
        )

    @property
    def label(self) -> str:
        name = f"{self.resn} " if self.resn else ""
        chain = f":{self.chain}" if self.chain else ""
        return f"{name}{self.resi}{self.icode}{chain}".strip()

    def to_dict(self) -> dict[str, Any]:
        return {
            "model_id": self.model_id,
            "model": self.model,
            "chain": self.chain,
            "resi": self.resi,
            "resn": self.resn,
            "icode": self.icode,
            "key": self.key,
        }

    def to_selection(self) -> dict[str, Any]:
        sel: dict[str, Any] = {"chain": self.chain, "resi": self.resi}
        if self.model_id is not None:
            sel["model"] = self.model_id
        elif self.model is not None:
            sel["model"] = self.model
        return sel

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> ResidueInfo:
        return cls(
            chain=str(data.get("chain", "")),
            resi=data.get("resi", 0),
            resn=str(data.get("resn", "")),
            model_id=data.get("model_id"),
            model=data.get("model"),
            icode=str(data.get("icode", "") or ""),
        )

    def __getitem__(self, item: str) -> Any:
        return self.to_dict()[item]


@dataclass(frozen=True)
class AtomInfo:
    """Represents a clicked or selected atom with full 3Dmol metadata."""

    chain: str
    resi: int | str
    resn: str
    atom: str
    elem: str = ""
    serial: int | None = None
    index: int | None = None
    model_id: str | None = None
    model: int | None = None
    icode: str = ""
    x: float | None = None
    y: float | None = None
    z: float | None = None
    b: float | None = None
    ss: str = ""
    hetflag: bool = False
    shift_key: bool = False
    ctrl_key: bool = False
    alt_key: bool = False
    meta_key: bool = False

    @property
    def residue(self) -> ResidueInfo:
        return ResidueInfo(
            chain=self.chain,
            resi=self.resi,
            resn=self.resn,
            model_id=self.model_id,
            model=self.model,
            icode=self.icode,
        )

    @property
    def key(self) -> str:
        model_part = str(self.model_id) if self.model_id is not None else "*"
        atom_id = self.serial if self.serial is not None else self.index
        return f"{model_part}:{self.chain}:{self.resi}{self.icode}:{self.atom}:{atom_id}"

    def to_dict(self) -> dict[str, Any]:
        return {
            "model_id": self.model_id,
            "model": self.model,
            "chain": self.chain,
            "resi": self.resi,
            "resn": self.resn,
            "icode": self.icode,
            "atom": self.atom,
            "elem": self.elem,
            "serial": self.serial,
            "index": self.index,
            "x": self.x,
            "y": self.y,
            "z": self.z,
            "b": self.b,
            "ss": self.ss,
            "hetflag": self.hetflag,
            "shift_key": self.shift_key,
            "ctrl_key": self.ctrl_key,
            "alt_key": self.alt_key,
            "meta_key": self.meta_key,
            "key": self.key,
        }

    def to_selection(self) -> dict[str, Any]:
        sel: dict[str, Any] = {}
        if self.model_id is not None:
            sel["model"] = self.model_id
        elif self.model is not None:
            sel["model"] = self.model
        if self.serial is not None:
            sel["serial"] = self.serial
        else:
            sel["chain"] = self.chain
            sel["resi"] = self.resi
            sel["atom"] = self.atom
        return sel

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> AtomInfo:
        return cls(
            chain=str(data.get("chain", "")),
            resi=data.get("resi", 0),
            resn=str(data.get("resn", "")),
            atom=str(data.get("atom", "")),
            elem=str(data.get("elem", "")),
            serial=data.get("serial"),
            index=data.get("index"),
            model_id=data.get("model_id"),
            model=data.get("model"),
            icode=str(data.get("icode", "") or ""),
            x=data.get("x"),
            y=data.get("y"),
            z=data.get("z"),
            b=data.get("b"),
            ss=str(data.get("ss", "") or ""),
            hetflag=bool(data.get("hetflag", False)),
            shift_key=bool(data.get("shift_key", False)),
            ctrl_key=bool(data.get("ctrl_key", False)),
            alt_key=bool(data.get("alt_key", False)),
            meta_key=bool(data.get("meta_key", False)),
        )

    def __getitem__(self, item: str) -> Any:
        return self.to_dict()[item]


class ModelHandle:
    """Pythonic handle to a molecular model loaded into a :class:`Viewer`."""

    def __init__(self, viewer: Viewer, model_id: str) -> None:
        self._viewer = viewer
        self._id = model_id

    @property
    def id(self) -> str:
        return self._id

    @property
    def spec(self) -> dict[str, Any] | None:
        return self._viewer._get_model_spec(self._id)

    @property
    def name(self) -> str:
        s = self.spec
        return s["name"] if s is not None else self._id

    @property
    def format(self) -> str:
        s = self.spec
        return s["format"] if s is not None else ""

    @property
    def is_active(self) -> bool:
        return self.spec is not None

    def add_representation(
        self,
        rep_type: str = "cartoon",
        selection: Any = None,
        *,
        name: str | None = None,
        visible: bool = True,
        style: Mapping[str, Any] | None = None,
        surface_type: str = "VDW",
        all_selection: Any = None,
        **style_kwargs: Any,
    ) -> RepresentationHandle:
        """Add a representation scoped to this model."""
        return self._viewer.add_representation(
            rep_type=rep_type,
            selection=selection,
            model=self,
            name=name,
            visible=visible,
            style=style,
            surface_type=surface_type,
            all_selection=all_selection,
            **style_kwargs,
        )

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

    def zoom_to(self, selection: Any = None, duration: int = 0) -> None:
        self._viewer.zoom_to(selection=selection, model=self, duration=duration)

    def center(self, selection: Any = None, duration: int = 0) -> None:
        self._viewer.center(selection=selection, model=self, duration=duration)

    def remove(self) -> bool:
        """Remove this model from the viewer without affecting other models or camera."""
        return self._viewer.remove_model(self._id)

    def __repr__(self) -> str:
        status = "active" if self.is_active else "removed"
        return f"ModelHandle(id={self._id!r}, format={self.format!r}, status={status!r})"

    def __eq__(self, other: object) -> bool:
        if isinstance(other, ModelHandle):
            return self._viewer is other._viewer and self._id == other._id
        return NotImplemented

    def __hash__(self) -> int:
        return hash((id(self._viewer), self._id))


class RepresentationHandle:
    """Pythonic handle to a style or surface representation on a :class:`Viewer`.

    Updating, hiding, showing, or removing a representation modifies only that
    representation in-place without rebuilding models or resetting the camera.
    """

    def __init__(self, viewer: Viewer, rep_id: str) -> None:
        self._viewer = viewer
        self._id = rep_id

    @property
    def id(self) -> str:
        return self._id

    @property
    def spec(self) -> dict[str, Any] | None:
        return self._viewer._get_representation_spec(self._id)

    @property
    def is_active(self) -> bool:
        return self.spec is not None

    @property
    def name(self) -> str:
        s = self.spec
        return s["name"] if s is not None else self._id

    @property
    def rep_type(self) -> str:
        s = self.spec
        return s["rep_type"] if s is not None else ""

    @property
    def kind(self) -> str:
        s = self.spec
        return s["kind"] if s is not None else ""

    @property
    def selection(self) -> dict[str, Any]:
        s = self.spec
        return dict(s["selection"]) if s is not None else {}

    @property
    def style(self) -> dict[str, Any]:
        s = self.spec
        return dict(s["style"]) if s is not None else {}

    @property
    def visible(self) -> bool:
        s = self.spec
        return bool(s["visible"]) if s is not None else False

    @visible.setter
    def visible(self, value: bool) -> None:
        self._viewer.update_representation(self._id, visible=bool(value))

    def update(
        self,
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
        """Update this representation's style, selection, or visibility in-place."""
        self._viewer.update_representation(
            self._id,
            selection=selection,
            model=model,
            visible=visible,
            style=style,
            surface_type=surface_type,
            all_selection=all_selection,
            replace_style=replace_style,
            **style_kwargs,
        )
        return self

    def set_selection(
        self,
        selection: Any,
        *,
        model: str | int | ModelHandle | None = ...,
    ) -> RepresentationHandle:
        return self.update(selection=selection, model=model)

    def set_style(
        self,
        style: Mapping[str, Any] | None = None,
        **style_kwargs: Any,
    ) -> RepresentationHandle:
        return self.update(style=style, replace_style=True, **style_kwargs)

    def show(self) -> RepresentationHandle:
        self.visible = True
        return self

    def hide(self) -> RepresentationHandle:
        self.visible = False
        return self

    def toggle(self) -> RepresentationHandle:
        self.visible = not self.visible
        return self

    def remove(self) -> bool:
        """Remove this representation from the viewer."""
        return self._viewer.remove_representation(self._id)

    def __repr__(self) -> str:
        s = self.spec
        if s is None:
            return f"RepresentationHandle(id={self._id!r}, status='removed')"
        return (
            f"RepresentationHandle(id={self._id!r}, rep_type={s['rep_type']!r}, "
            f"visible={s['visible']!r}, selection={s['selection']!r})"
        )

    def __eq__(self, other: object) -> bool:
        if isinstance(other, RepresentationHandle):
            return self._viewer is other._viewer and self._id == other._id
        return NotImplemented

    def __hash__(self) -> int:
        return hash((id(self._viewer), self._id))


class LabelHandle:
    """Pythonic handle to a 3D label attached to a :class:`Viewer`."""

    def __init__(self, viewer: Viewer, label_id: str) -> None:
        self._viewer = viewer
        self._id = label_id

    @property
    def id(self) -> str:
        return self._id

    @property
    def spec(self) -> dict[str, Any] | None:
        return self._viewer._get_label_spec(self._id)

    @property
    def is_active(self) -> bool:
        return self.spec is not None

    def remove(self) -> bool:
        return self._viewer.remove_label(self._id)

    def __repr__(self) -> str:
        s = self.spec
        if s is None:
            return f"LabelHandle(id={self._id!r}, status='removed')"
        return f"LabelHandle(id={self._id!r}, text={s['text']!r})"


class ShapeHandle:
    """Pythonic handle to a 3D geometric shape (sphere, cylinder, arrow, line, box)."""

    def __init__(self, viewer: Viewer, shape_id: str) -> None:
        self._viewer = viewer
        self._id = shape_id

    @property
    def id(self) -> str:
        return self._id

    @property
    def spec(self) -> dict[str, Any] | None:
        return self._viewer._get_shape_spec(self._id)

    @property
    def is_active(self) -> bool:
        return self.spec is not None

    def remove(self) -> bool:
        return self._viewer.remove_shape(self._id)

    def __repr__(self) -> str:
        s = self.spec
        if s is None:
            return f"ShapeHandle(id={self._id!r}, status='removed')"
        return f"ShapeHandle(id={self._id!r}, shape_type={s['shape_type']!r})"
