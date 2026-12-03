"""Tests for structure file loaders and format inference."""

from __future__ import annotations

import gzip
from pathlib import Path

import pytest

from anypy3dmol.loaders import infer_format, load_structure_file


def test_infer_format():
    assert infer_format("protein.pdb") == "pdb"
    assert infer_format("structure.mmcif") == "cif"
    assert infer_format("structure.cif.gz") == "cif"
    assert infer_format("ligand.sdf") == "sdf"
    assert infer_format("coords.xyz") == "xyz"
    with pytest.raises(ValueError):
        infer_format("unknown.foo")


def test_load_plain_and_gzipped_files(tmp_path: Path):
    sample = "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 10.00           C\nEND\n"

    pdb_file = tmp_path / "mini.pdb"
    pdb_file.write_text(sample, encoding="utf-8")
    data, fmt = load_structure_file(pdb_file)
    assert fmt == "pdb"
    assert data == sample

    gz_file = tmp_path / "mini.pdb.gz"
    with gzip.open(gz_file, "wt", encoding="utf-8") as fh:
        fh.write(sample)
    gz_data, gz_fmt = load_structure_file(gz_file)
    assert gz_fmt == "pdb"
    assert gz_data == sample
