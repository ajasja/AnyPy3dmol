"""PyMOL Selection Algebra parser and snapshot resolver for AnyPy3dmol.

Implements the following PyMOL Selection Algebra categories
(https://pymolwiki.org/Selection_Algebra):

- **Generic**: ``all`` (``*``), ``none``, ``enabled``
- **Named selections**: ``sele``, ``%sele``, ``?sele`` (plus loaded model names)
- **Logical**: ``not`` (``!``), ``and`` (``&``), ``or`` (``|``), implicit ``or``,
  parentheses ``(...)``, ``first``, ``last``
- **Identifiers**: ``model`` (``m.``), ``chain`` (``c.``), ``segi`` (``s.``),
  ``resn`` (``r.``), ``resi`` (``i.``), ``name`` (``n.``), ``alt``,
  ``index`` (``idx.``), ``id``, ``rank``, ``pepseq`` (``ps.``), ``label``,
  plus **Selection Macros** (``/model/segi/chain/resi/name``, ``//A/10-20/CA``, ``10/CA``)
- **Chemical classes**: ``organic`` (``org.``), ``inorganic`` (``ino.``),
  ``solvent`` (``sol.``), ``polymer`` (``pol.``), ``polymer.protein``,
  ``polymer.nucleic``, ``guide``, ``hetatm``, ``hydrogens`` (``h.``),
  ``backbone`` (``bb.``), ``sidechain`` (``sc.``), ``metals``,
  ``donors`` (``don.``), ``acceptors`` (``acc.``)
- **Style**: ``visible`` (``v.``), ``rep``, ``color``, ``cartoon_color``,
  ``ribbon_color``
"""

from __future__ import annotations

import copy
import difflib
import re
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any


class SelectionSyntaxError(ValueError):
    """Raised when a PyMOL selection string has invalid syntax or an unknown reference."""


# ---------------------------------------------------------------------------
# Keyword tables (all matched case-insensitively)
# ---------------------------------------------------------------------------
_GENERIC_KEYWORDS: dict[str, str] = {
    "all": "all",
    "*": "all",
    "none": "none",
    "enabled": "enabled",
}

_CHEM_KEYWORDS: dict[str, str] = {
    "organic": "organic",
    "org.": "organic",
    "org": "organic",
    "inorganic": "inorganic",
    "ino.": "inorganic",
    "ino": "inorganic",
    "solvent": "solvent",
    "sol.": "solvent",
    "sol": "solvent",
    "water": "solvent",
    "waters": "solvent",
    "polymer": "polymer",
    "pol.": "polymer",
    "pol": "polymer",
    "polymer.protein": "polymer.protein",
    "protein": "polymer.protein",
    "polymer.nucleic": "polymer.nucleic",
    "nucleic": "polymer.nucleic",
    "guide": "guide",
    "hetatm": "hetatm",
    "het": "hetatm",
    "hydrogens": "hydrogens",
    "hydrogen": "hydrogens",
    "hydro": "hydrogens",
    "h.": "hydrogens",
    "backbone": "backbone",
    "bb.": "backbone",
    "sidechain": "sidechain",
    "sc.": "sidechain",
    "metals": "metals",
    "metal": "metals",
    "donors": "donors",
    "donor": "donors",
    "don.": "donors",
    "acceptors": "acceptors",
    "acceptor": "acceptors",
    "acc.": "acceptors",
}

_IDENTIFIER_KEYWORDS: dict[str, str] = {
    "model": "model",
    "m.": "model",
    "object": "model",
    "chain": "chain",
    "c.": "chain",
    "segi": "segi",
    "segid": "segi",
    "s.": "segi",
    "resn": "resn",
    "resname": "resn",
    "r.": "resn",
    "resi": "resi",
    "resid": "resi",
    "resnum": "resi",
    "i.": "resi",
    "name": "name",
    "n.": "name",
    "alt": "alt",
    "altloc": "alt",
    "index": "index",
    "idx.": "index",
    "id": "id",
    "serial": "id",
    "rank": "rank",
    "pepseq": "pepseq",
    "ps.": "pepseq",
    "label": "label",
}

_STYLE_ZERO_ARG_KEYWORDS: dict[str, str] = {
    "visible": "visible",
    "v.": "visible",
}

_STYLE_ARG_KEYWORDS: dict[str, str] = {
    "rep": "rep",
    "repr": "rep",
    "representation": "rep",
    "color": "color",
    "cartoon_color": "cartoon_color",
    "ribbon_color": "ribbon_color",
}

_ALL_KNOWN_KEYWORDS: tuple[str, ...] = tuple(
    sorted(
        set(_GENERIC_KEYWORDS)
        | set(_CHEM_KEYWORDS)
        | set(_IDENTIFIER_KEYWORDS)
        | set(_STYLE_ZERO_ARG_KEYWORDS)
        | set(_STYLE_ARG_KEYWORDS)
        | {"and", "or", "not", "first", "last"}
    )
)

_UNARY_KEYWORDS: dict[str, str] = {
    "not": "not",
    "!": "not",
    "first": "first",
    "last": "last",
}

_NUMERIC_IDENTIFIER_FIELDS = {"resi", "index", "id", "rank"}


# ---------------------------------------------------------------------------
# Tokenizer
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class _Token:
    kind: str  # "LPAREN", "RPAREN", "BANG", "AMP", "PIPE", "PERCENT", "QMARK", "STRING", "WORD"
    value: str
    pos: int


def _tokenize(expr: str) -> list[_Token]:
    tokens: list[_Token] = []
    i = 0
    n = len(expr)

    while i < n:
        ch = expr[i]
        if ch.isspace():
            i += 1
            continue
        if ch == "(":
            tokens.append(_Token("LPAREN", "(", i))
            i += 1
            continue
        if ch == ")":
            tokens.append(_Token("RPAREN", ")", i))
            i += 1
            continue
        if ch == "!":
            tokens.append(_Token("BANG", "!", i))
            i += 1
            continue
        if ch == "&":
            tokens.append(_Token("AMP", "&", i))
            i += 1
            continue
        if ch == "|":
            tokens.append(_Token("PIPE", "|", i))
            i += 1
            continue
        if ch == "%":
            tokens.append(_Token("PERCENT", "%", i))
            i += 1
            continue
        if ch == "?":
            tokens.append(_Token("QMARK", "?", i))
            i += 1
            continue
        if ch == '"':
            start = i
            i += 1
            buf: list[str] = []
            while i < n and expr[i] != '"':
                if expr[i] == "\\" and i + 1 < n:
                    i += 1
                    buf.append(expr[i])
                else:
                    buf.append(expr[i])
                i += 1
            if i >= n:
                raise SelectionSyntaxError(
                    f"Unterminated double-quoted string starting at position {start}."
                )
            i += 1  # consume closing quote
            tokens.append(_Token("STRING", "".join(buf), start))
            continue

        # Single-quoted string (only when starting a token with ')
        if ch == "'":
            start = i
            i += 1
            buf = []
            while i < n and expr[i] != "'":
                if expr[i] == "\\" and i + 1 < n:
                    i += 1
                    buf.append(expr[i])
                else:
                    buf.append(expr[i])
                i += 1
            if i >= n:
                raise SelectionSyntaxError(
                    f"Unterminated single-quoted string starting at position {start}."
                )
            i += 1
            tokens.append(_Token("STRING", "".join(buf), start))
            continue

        # General word / macro / identifier value (preserves internal primes like C4', wildcards *, +, -, /, \, .)
        start = i
        buf = []
        while i < n:
            c = expr[i]
            if c.isspace() or c in "()!&|%?\"":
                break
            if c == "\\" and i + 1 < n:
                # Preserve escape for negative residue numbers like \-5 while consuming escaped char
                buf.append("\\")
                buf.append(expr[i + 1])
                i += 2
                continue
            buf.append(c)
            i += 1
        tokens.append(_Token("WORD", "".join(buf), start))

    return tokens


# ---------------------------------------------------------------------------
# Argument parsers (lists `+`, numeric ranges `-`, insertion codes, macros)
# ---------------------------------------------------------------------------
_RESI_SINGLE_RE = re.compile(r"^([+-]?\d+)([A-Za-z]?)$")
_INT_SINGLE_RE = re.compile(r"^([+-]?\d+)$")


def _unescape(text: str) -> str:
    return re.sub(r"\\(.)", r"\1", text)


def _split_plus(raw: str) -> list[str]:
    """Split a PyMOL ``+``-separated list while respecting escaped ``\\+``."""
    parts: list[str] = []
    buf: list[str] = []
    i = 0
    while i < len(raw):
        if raw[i] == "\\" and i + 1 < len(raw):
            buf.append(raw[i : i + 2])
            i += 2
        elif raw[i] == "+":
            parts.append("".join(buf))
            buf = []
            i += 1
        else:
            buf.append(raw[i])
            i += 1
    parts.append("".join(buf))
    return parts


def _parse_numeric_item(item_raw: str, *, allow_icode: bool, field: str) -> dict[str, Any]:
    """Parse one ``+``-delimited item for ``resi``, ``id``, ``index``, or ``rank``."""
    if not item_raw:
        raise SelectionSyntaxError(f"Empty value in `{field}` selection.")

    # Normalize PyMOL escaped minus `\-` to a sentinel so we can distinguish
    # negative numbers (`\-5` or `-5` at start / after `-`) from the range separator `-`.
    # Examples:
    #   "10"       -> exact 10
    #   "10A"      -> exact 10, icode "A"
    #   "10-20"    -> range 10..20
    #   "-20"      -> open-start range <= 20
    #   "20-"      -> open-end range >= 20
    #   "\-5"      -> exact -5
    #   "\-10--2"  -> range -10..-2
    #   "\-10-5"   -> range -10..5
    #   "-10--2"   -> range -10..-2
    if item_raw == "*":
        return {"wildcard": "*"}

    s = item_raw
    # Leading escaped minus => literal negative sign
    neg_start = False
    if s.startswith(r"\-"):
        neg_start = True
        s = s[2:]

    # Open-start range: `-20` (un-escaped leading `-` with no other range dash)
    if not neg_start and s.startswith("-"):
        rest = s[1:]
        # Check if there's another `-` (e.g. `-10--2` means range from -10 to -2)
        if "-" in rest:
            neg_start = True
            s = rest
        else:
            end_val, end_ic = _parse_bound(rest, allow_icode=allow_icode, field=field)
            out: dict[str, Any] = {"start": None, "end": end_val}
            if end_ic:
                out["end_icode"] = end_ic
            return out

    # Look for a range separator `-` (not escaped `\-`)
    dash_idx = -1
    i = 0
    while i < len(s):
        if s[i] == "\\" and i + 1 < len(s):
            i += 2
            continue
        if s[i] == "-":
            dash_idx = i
            break
        i += 1

    if dash_idx != -1:
        left = s[:dash_idx]
        right = s[dash_idx + 1 :]
        if not left:
            raise SelectionSyntaxError(f"Invalid `{field}` range {item_raw!r}.")
        start_str = ("-" + left) if neg_start else left
        start_val, start_ic = _parse_bound(start_str, allow_icode=allow_icode, field=field)
        if not right:
            out = {"start": start_val, "end": None}
            if start_ic:
                out["start_icode"] = start_ic
            return out
        right_clean = ("-" + right[2:]) if right.startswith(r"\-") else right
        end_val, end_ic = _parse_bound(right_clean, allow_icode=allow_icode, field=field)
        out = {"start": start_val, "end": end_val}
        if start_ic:
            out["start_icode"] = start_ic
        if end_ic:
            out["end_icode"] = end_ic
        return out

    # Single value
    val_str = ("-" + s) if neg_start else s
    val_num, ic = _parse_bound(val_str, allow_icode=allow_icode, field=field)
    out = {"value": val_num}
    if ic:
        out["icode"] = ic
    return out


def _parse_bound(text: str, *, allow_icode: bool, field: str) -> tuple[int, str]:
    clean = _unescape(text)
    if allow_icode:
        m = _RESI_SINGLE_RE.match(clean)
        if not m:
            raise SelectionSyntaxError(
                f"Invalid residue identifier {text!r} in `{field}`."
            )
        return int(m.group(1)), m.group(2)
    m = _INT_SINGLE_RE.match(clean)
    if not m:
        raise SelectionSyntaxError(f"Invalid integer {text!r} in `{field}`.")
    return int(m.group(1)), ""


def _parse_identifier_items(field: str, raw: str, *, is_quoted: bool) -> list[dict[str, Any]]:
    if field == "label":
        return [{"value": _unescape(raw)}]
    if is_quoted:
        # Quoted values represent exact strings (e.g. `alt ""` or `chain "A"`)
        if field in _NUMERIC_IDENTIFIER_FIELDS:
            return [
                _parse_numeric_item(part, allow_icode=(field == "resi"), field=field)
                for part in _split_plus(raw)
            ]
        return [{"value": raw}]

    parts = _split_plus(raw)
    if field in _NUMERIC_IDENTIFIER_FIELDS:
        return [
            _parse_numeric_item(part, allow_icode=(field == "resi"), field=field)
            for part in parts
        ]
    return [{"value": _unescape(part)} for part in parts]


def _parse_macro_token(raw: str, pos: int) -> dict[str, Any]:
    """Parse a PyMOL slash-delimited Selection Macro into an AST node.

    - Leading ``/``: left-aligned ``/model/segi/chain/resi/name``
    - No leading ``/``: right-aligned ``[model/][segi/][chain/]resi/name``
    """
    fields_order = ["model", "segi", "chain", "resi", "name"]
    if raw.startswith("/"):
        parts = raw[1:].split("/")
        if len(parts) > 5:
            raise SelectionSyntaxError(
                f"Selection macro {raw!r} at position {pos} has too many fields (max 5)."
            )
        mapped = list(zip(fields_order[: len(parts)], parts))
    else:
        parts = raw.split("/")
        if len(parts) > 5:
            raise SelectionSyntaxError(
                f"Selection macro {raw!r} at position {pos} has too many fields (max 5)."
            )
        mapped = list(zip(fields_order[5 - len(parts) :], parts))

    clauses: list[dict[str, Any]] = []
    for field, val in mapped:
        if val == "" or val == "*":
            continue
        if field == "resi" and "`" in val:
            # PyMOL macro supports `RESN`RESI` in the 4th field (e.g. `//A/CYS`4/SG`)
            resn_part, resi_part = val.split("`", 1)
            if resn_part and resn_part != "*":
                clauses.append(
                    {
                        "op": "id",
                        "field": "resn",
                        "items": _parse_identifier_items("resn", resn_part, is_quoted=False),
                    }
                )
            if resi_part and resi_part != "*":
                clauses.append(
                    {
                        "op": "id",
                        "field": "resi",
                        "items": _parse_identifier_items("resi", resi_part, is_quoted=False),
                    }
                )
        else:
            clauses.append(
                {
                    "op": "id",
                    "field": field,
                    "items": _parse_identifier_items(field, val, is_quoted=False),
                }
            )

    if not clauses:
        return {"op": "all"}
    if len(clauses) == 1:
        return clauses[0]
    return {"op": "and", "args": clauses}


# ---------------------------------------------------------------------------
# Recursive-descent parser
# ---------------------------------------------------------------------------
class _Parser:
    def __init__(self, tokens: list[_Token], source: str) -> None:
        self.tokens = tokens
        self.source = source
        self.pos = 0

    def peek(self) -> _Token | None:
        if self.pos < len(self.tokens):
            return self.tokens[self.pos]
        return None

    def consume(self) -> _Token:
        tok = self.tokens[self.pos]
        self.pos += 1
        return tok

    def parse(self) -> dict[str, Any]:
        if not self.tokens:
            return {"op": "all"}
        node = self.parse_or()
        if self.peek() is not None:
            tok = self.peek()
            assert tok is not None
            raise SelectionSyntaxError(
                f"Unexpected token {tok.value!r} at position {tok.pos} in selection {self.source!r}."
            )
        return node

    def _starts_primary(self, tok: _Token | None) -> bool:
        if tok is None:
            return False
        if tok.kind in {"RPAREN", "AMP", "PIPE"}:
            return False
        if tok.kind == "WORD" and tok.value.lower() in {"and", "or"}:
            return False
        return True

    def parse_or(self) -> dict[str, Any]:
        args = [self.parse_and()]
        while True:
            tok = self.peek()
            if tok is None:
                break
            if tok.kind == "PIPE" or (tok.kind == "WORD" and tok.value.lower() == "or"):
                self.consume()
                args.append(self.parse_and())
            elif self._starts_primary(tok):
                # PyMOL implicit `or`: `S1 S2`
                args.append(self.parse_and())
            else:
                break
        return args[0] if len(args) == 1 else {"op": "or", "args": args}

    def parse_and(self) -> dict[str, Any]:
        args = [self.parse_unary()]
        while True:
            tok = self.peek()
            if tok is None:
                break
            if tok.kind == "AMP" or (tok.kind == "WORD" and tok.value.lower() == "and"):
                self.consume()
                args.append(self.parse_unary())
            else:
                break
        return args[0] if len(args) == 1 else {"op": "and", "args": args}

    def parse_unary(self) -> dict[str, Any]:
        tok = self.peek()
        if tok is None:
            raise SelectionSyntaxError(
                f"Unexpected end of selection expression in {self.source!r}."
            )
        if tok.kind == "BANG":
            self.consume()
            return {"op": "not", "expr": self.parse_unary()}
        if tok.kind == "WORD" and tok.value.lower() in _UNARY_KEYWORDS:
            op = _UNARY_KEYWORDS[tok.value.lower()]
            self.consume()
            return {"op": op, "expr": self.parse_unary()}
        return self.parse_primary()

    def _consume_value_token(self, keyword: str, kw_pos: int) -> _Token:
        val_tok = self.peek()
        if val_tok is None or val_tok.kind not in {"WORD", "STRING"}:
            raise SelectionSyntaxError(
                f"Expected a value after `{keyword}` at position {kw_pos} in {self.source!r}."
            )
        return self.consume()

    def parse_primary(self) -> dict[str, Any]:
        tok = self.peek()
        if tok is None:
            raise SelectionSyntaxError(
                f"Unexpected end of selection expression in {self.source!r}."
            )

        if tok.kind == "LPAREN":
            self.consume()
            inner = self.parse_or()
            closing = self.peek()
            if closing is None or closing.kind != "RPAREN":
                raise SelectionSyntaxError(
                    f"Missing closing ')' for '(' at position {tok.pos} in {self.source!r}."
                )
            self.consume()
            return inner

        if tok.kind in {"PERCENT", "QMARK"}:
            optional = tok.kind == "QMARK"
            self.consume()
            name_tok = self._consume_value_token(tok.value, tok.pos)
            return {"op": "named", "name": _unescape(name_tok.value), "optional": optional}

        if tok.kind == "STRING":
            self.consume()
            return {"op": "named", "name": tok.value, "optional": False}

        if tok.kind != "WORD":
            raise SelectionSyntaxError(
                f"Unexpected token {tok.value!r} at position {tok.pos} in {self.source!r}."
            )

        self.consume()
        raw = tok.value
        low = raw.lower()

        # Selection macros contain `/`
        if "/" in raw:
            return _parse_macro_token(raw, tok.pos)

        # Generic operators (`all`, `*`, `none`, `enabled`)
        if low in _GENERIC_KEYWORDS:
            return {"op": _GENERIC_KEYWORDS[low]}

        # Chemical classes (`organic`, `polymer.protein`, `backbone`, `metals`, ...)
        if low in _CHEM_KEYWORDS:
            return {"op": "chem", "class": _CHEM_KEYWORDS[low]}

        # Zero-arg Style operators (`visible`, `v.`)
        if low in _STYLE_ZERO_ARG_KEYWORDS:
            return {"op": "style", "attr": _STYLE_ZERO_ARG_KEYWORDS[low]}

        # One-arg Style operators (`rep`, `color`, `cartoon_color`, `ribbon_color`)
        if low in _STYLE_ARG_KEYWORDS:
            attr = _STYLE_ARG_KEYWORDS[low]
            val_tok = self._consume_value_token(raw, tok.pos)
            values = (
                [val_tok.value]
                if val_tok.kind == "STRING"
                else [_unescape(p) for p in _split_plus(val_tok.value)]
            )
            return {"op": "style", "attr": attr, "values": values}

        # Identifier operators (`model`, `chain`, `segi`, `resn`, `resi`, `name`, `alt`, `index`, `id`, `rank`, `pepseq`, `label`)
        if low in _IDENTIFIER_KEYWORDS:
            field = _IDENTIFIER_KEYWORDS[low]
            val_tok = self._consume_value_token(raw, tok.pos)
            items = _parse_identifier_items(
                field,
                val_tok.value,
                is_quoted=(val_tok.kind == "STRING"),
            )
            return {"op": "id", "field": field, "items": items}

        # Otherwise treat as bare named selection or object/model name (e.g. `sele` or `1crn`)
        return {"op": "named", "name": _unescape(raw), "optional": False}


def parse_pymol_selection(expr: str) -> dict[str, Any]:
    """Parse a PyMOL selection algebra string into a JSON-serializable AST dict.

    Raises
    ------
    SelectionSyntaxError
        If the expression has invalid syntax.
    """
    if not isinstance(expr, str):
        raise TypeError(f"Expected selection string, got {type(expr).__name__!r}.")
    tokens = _tokenize(expr.strip())
    return _Parser(tokens, expr).parse()


# ---------------------------------------------------------------------------
# Snapshot resolution for Named selections (`sele`, `%name`, `?name`, models)
# ---------------------------------------------------------------------------
def _residues_to_ast(residues: Sequence[Mapping[str, Any]]) -> dict[str, Any]:
    """Convert a snapshot of ``selected_residues`` dicts into a PyMOL AST."""
    if not residues:
        return {"op": "none"}

    clauses: list[dict[str, Any]] = []
    for res in residues:
        sub: list[dict[str, Any]] = []
        model_id = res.get("model_id")
        if model_id is not None and model_id != "":
            sub.append({"op": "id", "field": "model", "items": [{"value": str(model_id)}]})
        chain = res.get("chain")
        if chain is not None:
            sub.append({"op": "id", "field": "chain", "items": [{"value": str(chain)}]})
        resi = res.get("resi")
        if resi is not None:
            item: dict[str, Any] = {"value": int(resi) if isinstance(resi, int) else resi}
            icode = res.get("icode")
            if icode:
                item["icode"] = str(icode)
            sub.append({"op": "id", "field": "resi", "items": [item]})
        if len(sub) == 1:
            clauses.append(sub[0])
        elif sub:
            clauses.append({"op": "and", "args": sub})

    if not clauses:
        return {"op": "none"}
    if len(clauses) == 1:
        return clauses[0]
    return {"op": "or", "args": clauses}


def _selection_dict_to_ast(sel: Mapping[str, Any]) -> dict[str, Any]:
    """Convert an arbitrary normalized selection dict into a PyMOL AST node."""
    if "__pymol__" in sel and len(sel) == 1:
        return copy.deepcopy(sel["__pymol__"])
    return {"op": "raw_3dmol", "spec": copy.deepcopy(dict(sel))}


def resolve_pymol_ast(
    ast: Mapping[str, Any],
    *,
    named_selections: Mapping[str, Mapping[str, Any]] | None = None,
    model_name_to_id: Mapping[str, str] | None = None,
    selected_residues: Sequence[Mapping[str, Any]] | None = None,
    strict: bool = True,
    live_sele: bool = False,
) -> dict[str, Any]:
    """Resolve ``named`` nodes in a PyMOL AST as a point-in-time snapshot.

    Resolution priority for a named reference ``name``:
    1. Explicit named selection in ``named_selections`` (exact or case-insensitive).
    2. Built-in ``sele`` -> snapshot of ``selected_residues`` (or, if ``live_sele=True``,
       a ``{"op": "sele"}`` node that the frontend evaluates against the selection
       current at evaluation time).
    3. Loaded model name or model ID in ``model_name_to_id``.
    4. If ``optional=True`` (``?name``), resolves to ``{"op": "none"}``.
    5. If ``strict=True`` and unresolved, raises :class:`SelectionSyntaxError`.
    """
    named = named_selections or {}
    named_lower = {k.lower(): v for k, v in named.items()}
    models = model_name_to_id or {}
    models_lower = {k.lower(): v for k, v in models.items()}

    def _walk(node: Mapping[str, Any]) -> dict[str, Any]:
        op = node.get("op")
        if op in {"and", "or"}:
            return {"op": op, "args": [_walk(arg) for arg in node["args"]]}
        if op in {"not", "first", "last"}:
            return {"op": op, "expr": _walk(node["expr"])}
        if op == "id" and node.get("field") == "model":
            # Map known model names to stable model IDs while preserving wildcards
            new_items: list[dict[str, Any]] = []
            for item in node["items"]:
                val = str(item.get("value", ""))
                if val in models:
                    new_items.append({"value": models[val]})
                elif val.lower() in models_lower:
                    new_items.append({"value": models_lower[val.lower()]})
                else:
                    new_items.append(dict(item))
            return {"op": "id", "field": "model", "items": new_items}
        if op == "named":
            ref_name = str(node["name"])
            optional = bool(node.get("optional", False))

            # 1. Explicit named selection
            if ref_name in named:
                return _selection_dict_to_ast(named[ref_name])
            if ref_name.lower() in named_lower:
                return _selection_dict_to_ast(named_lower[ref_name.lower()])

            # 2. Built-in `sele` bound to clicked `selected_residues`
            if ref_name.lower() == "sele" and live_sele:
                return {"op": "sele"}
            if ref_name.lower() == "sele" and selected_residues is not None:
                return _residues_to_ast(selected_residues)

            # 3. Loaded model name / ID
            if ref_name in models:
                return {
                    "op": "id",
                    "field": "model",
                    "items": [{"value": models[ref_name]}],
                }
            if ref_name.lower() in models_lower:
                return {
                    "op": "id",
                    "field": "model",
                    "items": [{"value": models_lower[ref_name.lower()]}],
                }

            # 4. Optional `?name` -> empty selection
            if optional:
                return {"op": "none"}

            # 5. Unresolved
            if strict:
                suggestions = difflib.get_close_matches(
                    ref_name.lower(), _ALL_KNOWN_KEYWORDS, n=3, cutoff=0.6
                )
                hint = f" Did you mean {', '.join(repr(s) for s in suggestions)}?" if suggestions else ""
                raise SelectionSyntaxError(
                    f"Unknown named selection or model {ref_name!r}.{hint} "
                    "Define it with `viewer.select(name, expr)`, load a model with that name, "
                    "or use `?name` for an optional reference."
                )
            return dict(node)

        return copy.deepcopy(dict(node))

    return _walk(ast)
