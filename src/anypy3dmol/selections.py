"""Selection utilities and canonical residue/atom key helpers for AnyPy3dmol."""

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence
from typing import TYPE_CHECKING, Any

from .pymol_selection import parse_pymol_selection, resolve_pymol_ast

if TYPE_CHECKING:
    from .models import AtomInfo, ModelHandle, ResidueInfo


def make_residue_key(
    chain: str = "",
    resi: int | str = 0,
    model_id: str | None = None,
    icode: str = "",
) -> str:
    """Create a stable canonical identifier for a residue."""
    model_part = str(model_id) if model_id is not None else "*"
    chain_part = "" if chain is None else str(chain)
    resi_part = str(resi)
    icode_part = "" if icode is None else str(icode)
    return f"{model_part}:{chain_part}:{resi_part}{icode_part}"


def normalize_selection(
    selection: Any = None,
    *,
    model: str | int | ModelHandle | None = None,
) -> dict[str, Any]:
    """Normalize various Pythonic selection inputs into a 3Dmol AtomSelectionSpec dict.

    Supported inputs:
    - ``None`` or ``{}``: selects all atoms (optionally scoped to ``model``)
    - ``str``: PyMOL Selection Algebra string (e.g. ``"resi 3 or name CYS+HIS"``,
      ``"polymer.protein and chain A"``, ``"//A/10-20/CA"``, ``"sele"``)
    - ``dict`` / ``Mapping``: copied and normalized (e.g., ``ModelHandle`` in ``"model"`` resolved)
    - ``ResidueInfo`` / ``AtomInfo``: converted via ``.to_selection()``
    - ``Selection``: converted via ``.to_dict()``
    - ``(chain, resi)`` tuple: ``{"chain": chain, "resi": resi}``
    - Iterable of ``ResidueInfo`` or ``(chain, resi)`` tuples: grouped into an ``or`` / ``resi`` spec
    """
    from .models import AtomInfo, ModelHandle, ResidueInfo

    spec: dict[str, Any]
    if selection is None:
        spec = {}
    elif isinstance(selection, str):
        spec = {"__pymol__": parse_pymol_selection(selection)}
    elif isinstance(selection, Selection):
        spec = selection.to_dict()
    elif isinstance(selection, (ResidueInfo, AtomInfo)):
        spec = selection.to_selection()
    elif isinstance(selection, Mapping):
        spec = _normalize_mapping(selection)
    elif (
        isinstance(selection, tuple)
        and len(selection) == 2
        and isinstance(selection[0], str)
        and isinstance(selection[1], (int, str))
    ):
        spec = {"chain": selection[0], "resi": selection[1]}
    elif isinstance(selection, Iterable) and not isinstance(selection, (str, bytes)):
        spec = _normalize_residue_iterable(selection)
    else:
        raise TypeError(
            f"Unsupported selection type {type(selection).__name__!r}. "
            "Expected str (PyMOL syntax), dict, Selection, ResidueInfo, AtomInfo, "
            "(chain, resi) tuple, iterable of residues, or None."
        )

    if model is not None:
        model_ref = model.id if isinstance(model, ModelHandle) else model
        spec = dict(spec)
        spec["model"] = model_ref

    return spec


def resolve_selection_spec(
    spec: Mapping[str, Any],
    *,
    named_selections: Mapping[str, Mapping[str, Any]] | None = None,
    model_name_to_id: Mapping[str, str] | None = None,
    selected_residues: Sequence[Mapping[str, Any]] | None = None,
    strict: bool = True,
    live_sele: bool = False,
) -> dict[str, Any]:
    """Recursively resolve any ``__pymol__`` AST nodes inside a normalized selection dict."""
    out: dict[str, Any] = {}
    for key, val in spec.items():
        if key == "__pymol__" and isinstance(val, Mapping):
            out[key] = resolve_pymol_ast(
                val,
                named_selections=named_selections,
                model_name_to_id=model_name_to_id,
                selected_residues=selected_residues,
                strict=strict,
                live_sele=live_sele,
            )
        elif key in {"or", "and"} and isinstance(val, list):
            out[key] = [
                resolve_selection_spec(
                    item,
                    named_selections=named_selections,
                    model_name_to_id=model_name_to_id,
                    selected_residues=selected_residues,
                    strict=strict,
                    live_sele=live_sele,
                )
                if isinstance(item, Mapping)
                else item
                for item in val
            ]
        elif key == "not" and isinstance(val, Mapping):
            out[key] = resolve_selection_spec(
                val,
                named_selections=named_selections,
                model_name_to_id=model_name_to_id,
                selected_residues=selected_residues,
                strict=strict,
                live_sele=live_sele,
            )
        elif key == "within" and isinstance(val, Mapping):
            w_copy = dict(val)
            if isinstance(w_copy.get("sel"), Mapping):
                w_copy["sel"] = resolve_selection_spec(
                    w_copy["sel"],
                    named_selections=named_selections,
                    model_name_to_id=model_name_to_id,
                    selected_residues=selected_residues,
                    strict=strict,
                    live_sele=live_sele,
                )
            out[key] = w_copy
        else:
            out[key] = val
    return out


def _normalize_mapping(mapping: Mapping[str, Any]) -> dict[str, Any]:
    from .models import ModelHandle

    out: dict[str, Any] = {}
    for key, val in mapping.items():
        if key == "model" and isinstance(val, ModelHandle):
            out[key] = val.id
        elif isinstance(val, (set, tuple)):
            out[key] = list(val)
        elif isinstance(val, Mapping):
            out[key] = _normalize_mapping(val)
        elif isinstance(val, list):
            out[key] = [
                _normalize_mapping(item) if isinstance(item, Mapping) else item
                for item in val
            ]
        else:
            out[key] = val
    return out


def _normalize_residue_iterable(items: Iterable[Any]) -> dict[str, Any]:
    from .models import AtomInfo, ResidueInfo

    items_list = list(items)
    if not items_list:
        # Match nothing cleanly when an empty list of residues is passed
        return {"resi": []}

    # Fast-path: list of ints/strings -> residue indices
    if all(isinstance(x, (int, str)) for x in items_list):
        return {"resi": items_list}

    # Group by (model_id, chain) for compact 3Dmol selection specs
    grouped: dict[tuple[Any, str], list[int | str]] = {}
    clauses: list[dict[str, Any]] = []

    for item in items_list:
        if isinstance(item, ResidueInfo):
            grouped.setdefault((item.model_id, item.chain), []).append(item.resi)
        elif isinstance(item, AtomInfo):
            clauses.append(item.to_selection())
        elif (
            isinstance(item, tuple)
            and len(item) == 2
            and isinstance(item[0], str)
            and isinstance(item[1], (int, str))
        ):
            grouped.setdefault((None, item[0]), []).append(item[1])
        elif isinstance(item, Mapping):
            if "chain" in item and "resi" in item and set(item.keys()) <= {
                "chain",
                "resi",
                "model",
                "model_id",
                "resn",
                "icode",
                "key",
            }:
                model_ref = item.get("model_id", item.get("model"))
                grouped.setdefault((model_ref, str(item["chain"])), []).append(
                    item["resi"]
                )
            else:
                clauses.append(_normalize_mapping(item))
        else:
            raise TypeError(f"Unsupported item in selection iterable: {item!r}")

    for (model_ref, chain), resis in grouped.items():
        clause: dict[str, Any] = {"chain": chain, "resi": resis if len(resis) > 1 else resis[0]}
        if model_ref is not None:
            clause["model"] = model_ref
        clauses.append(clause)

    if len(clauses) == 1:
        return clauses[0]
    return {"or": clauses}


class Selection:
    """Fluent, composable builder for 3Dmol.js ``AtomSelectionSpec`` dictionaries.

    Examples
    --------
    >>> Selection(chain="A", resi=[10, 11, 12]).to_dict()
    {'chain': 'A', 'resi': [10, 11, 12]}
    >>> (Selection.chain("A") & Selection.resi(range(10, 20))).to_dict()
    {'chain': 'A', 'resi': [10, 11, 12, 13, 14, 15, 16, 17, 18, 19]}
    >>> (Selection.chain("A") | Selection.het()).to_dict()
    {'or': [{'chain': 'A'}, {'hetflag': True}]}
    """

    def __init__(self, expr: str | None = None, **spec: Any) -> None:
        normalized: dict[str, Any] = {}
        if expr is not None:
            normalized["__pymol__"] = parse_pymol_selection(expr)
        for key, value in spec.items():
            if value is None:
                continue
            if isinstance(value, range):
                normalized[key] = list(value)
            elif isinstance(value, (set, tuple)):
                normalized[key] = list(value)
            else:
                normalized[key] = value
        self._spec = _normalize_mapping(normalized)

    @classmethod
    def pymol(cls, expr: str) -> Selection:
        """Create a :class:`Selection` from a PyMOL selection algebra string."""
        return cls(expr)

    @classmethod
    def all(cls) -> Selection:
        return cls()

    @classmethod
    def chain(cls, chain: str | Iterable[str]) -> Selection:
        if isinstance(chain, str):
            return cls(chain=chain)
        return cls(chain=list(chain))

    @classmethod
    def resi(cls, resi: int | str | Iterable[int | str]) -> Selection:
        if isinstance(resi, (int, str)):
            return cls(resi=resi)
        return cls(resi=list(resi))

    @classmethod
    def resn(cls, resn: str | Iterable[str]) -> Selection:
        if isinstance(resn, str):
            return cls(resn=resn)
        return cls(resn=list(resn))

    @classmethod
    def atom(cls, atom: str | Iterable[str]) -> Selection:
        if isinstance(atom, str):
            return cls(atom=atom)
        return cls(atom=list(atom))

    @classmethod
    def elem(cls, elem: str | Iterable[str]) -> Selection:
        if isinstance(elem, str):
            return cls(elem=elem)
        return cls(elem=list(elem))

    @classmethod
    def het(cls, is_het: bool = True) -> Selection:
        return cls(hetflag=is_het)

    @classmethod
    def protein(cls) -> Selection:
        return cls(hetflag=False)

    @classmethod
    def ligand(cls) -> Selection:
        return cls(hetflag=True, invert=False, not_={"resn": ["HOH", "WAT", "DOD"]})

    @classmethod
    def water(cls) -> Selection:
        return cls(resn=["HOH", "WAT", "DOD"])

    @classmethod
    def within(cls, distance: float, target: Selection | Mapping[str, Any]) -> Selection:
        target_dict = target.to_dict() if isinstance(target, Selection) else normalize_selection(target)
        return cls(within={"distance": float(distance), "sel": target_dict})

    @classmethod
    def byres(cls, inner: Selection | Mapping[str, Any]) -> Selection:
        d = inner.to_dict() if isinstance(inner, Selection) else normalize_selection(inner)
        d["byres"] = True
        return cls(**d)

    def to_dict(self) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for k, v in self._spec.items():
            # Map Python-safe `not_` key to 3Dmol's `not` key
            out["not" if k == "not_" else k] = v
        return out

    def __and__(self, other: Selection | str | Mapping[str, Any]) -> Selection:
        other_dict = other.to_dict() if isinstance(other, Selection) else normalize_selection(other)
        mine = self.to_dict()
        # Merge cleanly if keys don't collide; otherwise wrap in 3Dmol `and`
        if not (set(mine) & set(other_dict)):
            return Selection(**{**mine, **other_dict})
        return Selection(**{"and": [mine, other_dict]})

    def __or__(self, other: Selection | str | Mapping[str, Any]) -> Selection:
        other_dict = other.to_dict() if isinstance(other, Selection) else normalize_selection(other)
        mine = self.to_dict()
        clauses: list[dict[str, Any]] = []
        for d in (mine, other_dict):
            if list(d.keys()) == ["or"] and isinstance(d["or"], list):
                clauses.extend(d["or"])
            else:
                clauses.append(d)
        return Selection(**{"or": clauses})

    def __invert__(self) -> Selection:
        return Selection(**{"not": self.to_dict()})

    def __repr__(self) -> str:
        return f"Selection({self.to_dict()!r})"

    def __eq__(self, other: object) -> bool:
        if isinstance(other, Selection):
            return self.to_dict() == other.to_dict()
        if isinstance(other, Mapping):
            return self.to_dict() == dict(other)
        return NotImplemented
