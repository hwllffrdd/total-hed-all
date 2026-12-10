"""
Grantham amino acid distance matrix and HED calculation.

Matrix values from: Grantham R. Science. 1974;185(4154):862-4.
Loaded from AAdistMatrix_Grantham.cnv (Lenz SourceForge package).

Algorithm mirrors the Lenz Perl script exactly:
  HED = sum(Grantham(aa1_i, aa2_i)) / n_valid_positions
where n_valid_positions excludes any site where either residue is
not a standard amino acid (i.e. not in ARNDCQEGHILKMFPSTWYV).
"""

import os
from pathlib import Path

STANDARD_AA = set("ARNDCQEGHILKMFPSTWYV")

# ── Load the Grantham matrix from the .cnv file ────────────────────────────

def _load_matrix(cnv_path: str) -> dict:
    """Parse the tab-delimited Grantham matrix file into a nested dict."""
    matrix = {}
    with open(cnv_path, encoding="utf-8") as f:
        header = f.readline().strip().split("\t")
        col_aas = header  # list of AA letters in column order
        for line in f:
            line = line.rstrip("\n")
            if not line:
                continue
            parts = line.split("\t")
            row_aa = parts[0]
            matrix[row_aa] = {}
            for col_aa, val in zip(col_aas, parts[1:]):
                matrix[row_aa][col_aa] = int(val)
    return matrix


def _find_cnv() -> str:
    """Locate AAdistMatrix_Grantham.cnv relative to this file."""
    here = Path(__file__).parent
    candidates = [
        here / "data" / "AAdistMatrix_Grantham.cnv",
        here.parent / "total_hed-all" / "GranthamDist" / "AAdistMatrix_Grantham.cnv",
    ]
    for p in candidates:
        if p.exists():
            return str(p)
    raise FileNotFoundError(
        "AAdistMatrix_Grantham.cnv not found. Expected in hed/data/ or "
        "total_hed-all/GranthamDist/"
    )


GRANTHAM: dict = _load_matrix(_find_cnv())


# ── Core HED function ──────────────────────────────────────────────────────

def hed(seq1: str, seq2: str) -> float | None:
    """
    Compute HED between two aligned amino acid sequences.

    Returns the mean Grantham distance over all valid (standard AA) positions.
    Returns None if sequences are empty or have no valid positions.
    Raises ValueError if sequences have different lengths.
    """
    if len(seq1) != len(seq2):
        raise ValueError(
            f"Sequences must be the same length ({len(seq1)} vs {len(seq2)})"
        )
    total = 0
    n_valid = 0
    for a, b in zip(seq1, seq2):
        if a in STANDARD_AA and b in STANDARD_AA:
            total += GRANTHAM[a][b]
            n_valid += 1
    if n_valid == 0:
        return None
    return total / n_valid
