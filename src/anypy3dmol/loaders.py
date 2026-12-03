"""Structure loading utilities (local files, RCSB PDB, AlphaFold DB)."""

from __future__ import annotations

import gzip
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

_EXTENSION_TO_FORMAT: dict[str, str] = {
    ".pdb": "pdb",
    ".ent": "pdb",
    ".cif": "cif",
    ".mmcif": "cif",
    ".bcif": "bcif",
    ".sdf": "sdf",
    ".sd": "sdf",
    ".mol": "sdf",
    ".mol2": "mol2",
    ".xyz": "xyz",
    ".gro": "gro",
    ".pqr": "pqr",
    ".cube": "cube",
    ".vasp": "vasp",
    ".lammpstrj": "lammpstrj",
    ".mmtf": "mmtf",
    ".prmtop": "prmtop",
}


def infer_format(path: str | Path) -> str:
    """Infer 3Dmol.js molecular format string from a file path (including ``.gz``)."""
    p = Path(path)
    suffixes = [s.lower() for s in p.suffixes]
    if suffixes and suffixes[-1] == ".gz":
        suffixes = suffixes[:-1]
    if suffixes and suffixes[-1] in _EXTENSION_TO_FORMAT:
        return _EXTENSION_TO_FORMAT[suffixes[-1]]
    raise ValueError(
        f"Cannot infer structure format from path {str(path)!r}. "
        "Please pass `format=...` explicitly (e.g. 'pdb', 'cif', 'sdf', 'mol2', 'xyz')."
    )


def load_structure_file(
    path: str | Path,
    format: str | None = None,
) -> tuple[str, str]:
    """Read a structure file (plain text or gzip-compressed) and return ``(data, format)``."""
    p = Path(path)
    fmt = format.lower() if format else infer_format(p)
    if p.suffix.lower() == ".gz":
        with gzip.open(p, "rt", encoding="utf-8") as fh:
            data = fh.read()
    else:
        data = p.read_text(encoding="utf-8")
    return data, fmt


def fetch_pdb(
    pdb_id: str,
    *,
    format: str = "cif",
    timeout: float = 30.0,
) -> tuple[str, str]:
    """Fetch a structure from RCSB PDB by 4-character PDB ID.

    Parameters
    ----------
    pdb_id:
        RCSB PDB identifier (e.g. ``"1CRN"`` or ``"4HHB"``).
    format:
        ``"cif"`` (mmCIF, default) or ``"pdb"``.
    timeout:
        HTTP request timeout in seconds.

    Returns
    -------
    tuple[str, str]
        ``(structure_text, format_name)`` ready for ``Viewer.add_model``.
    """
    code = pdb_id.strip().upper()
    fmt = format.strip().lower()
    if fmt in {"mmcif", "cif"}:
        ext = "cif"
        out_fmt = "cif"
    elif fmt == "pdb":
        ext = "pdb"
        out_fmt = "pdb"
    else:
        raise ValueError(f"Unsupported RCSB PDB format {format!r}; use 'cif' or 'pdb'.")

    url = f"https://files.rcsb.org/download/{code}.{ext}"
    req = Request(url, headers={"User-Agent": "anypy3dmol/0.1"})
    try:
        with urlopen(req, timeout=timeout) as resp:
            data = resp.read().decode("utf-8")
    except (HTTPError, URLError) as exc:
        raise RuntimeError(f"Failed to fetch PDB {code!r} from {url}: {exc}") from exc
    return data, out_fmt


def fetch_alphafold(
    uniprot_id: str,
    *,
    format: str = "cif",
    version: int = 4,
    timeout: float = 30.0,
) -> tuple[str, str]:
    """Fetch a predicted structure from the AlphaFold Protein Structure Database.

    Parameters
    ----------
    uniprot_id:
        UniProt accession (e.g. ``"P01542"``).
    format:
        ``"cif"`` (default) or ``"pdb"``.
    version:
        AlphaFold DB model version (default ``4``).
    timeout:
        HTTP request timeout in seconds.
    """
    acc = uniprot_id.strip().upper()
    fmt = format.strip().lower()
    if fmt in {"mmcif", "cif"}:
        ext = "cif"
        out_fmt = "cif"
    elif fmt == "pdb":
        ext = "pdb"
        out_fmt = "pdb"
    else:
        raise ValueError(f"Unsupported AlphaFold format {format!r}; use 'cif' or 'pdb'.")

    url = f"https://alphafold.ebi.ac.uk/files/AF-{acc}-F1-model_v{version}.{ext}"
    req = Request(url, headers={"User-Agent": "anypy3dmol/0.1"})
    try:
        with urlopen(req, timeout=timeout) as resp:
            data = resp.read().decode("utf-8")
    except (HTTPError, URLError) as exc:
        raise RuntimeError(
            f"Failed to fetch AlphaFold structure for {acc!r} from {url}: {exc}"
        ) from exc
    return data, out_fmt
