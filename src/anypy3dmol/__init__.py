"""AnyPy3dmol: AnyWidget-compatible Python wrapper for 3Dmol.js."""

from .loaders import fetch_alphafold, fetch_pdb, infer_format, load_structure_file
from .models import (
    AtomInfo,
    LabelHandle,
    ModelHandle,
    RepresentationHandle,
    ResidueInfo,
    ShapeHandle,
)
from .pymol_selection import SelectionSyntaxError, parse_pymol_selection
from .selections import Selection, make_residue_key, normalize_selection
from .viewer import Viewer

__all__ = [
    "Viewer",
    "ModelHandle",
    "RepresentationHandle",
    "LabelHandle",
    "ShapeHandle",
    "ResidueInfo",
    "AtomInfo",
    "Selection",
    "SelectionSyntaxError",
    "parse_pymol_selection",
    "make_residue_key",
    "normalize_selection",
    "infer_format",
    "load_structure_file",
    "fetch_pdb",
    "fetch_alphafold",
]

__version__ = "0.1.0"
