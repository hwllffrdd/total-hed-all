"""
Input file parser for HLA genotype data.

Supports multiple formats with auto-detection:

1. cHED format (CSV, comma-separated):
   ID, A_1, A_2, B_1, B_2, C_1, C_2, DRB1_1, DRB1_2, DQB1_1, DQB1_2, ...

2. HLA-HED format (TSV, tab-separated):
   Sample, A1, A2, B1, B2, C1, C2

3. Extended format:
   Any CSV/TSV combining any of the above columns.

4. T1K single-sample format (one _hla_genotype.tsv per sample):
   col0=gene (e.g. HLA-DPB1), col2=allele_1, col5=allele_2

5. T1K long format (extracted multi-sample CSV):
   Columns include Sample_ID, Gene, Allele_1, Allele_2 (one locus per row,
   multiple rows per sample). Rows for the same Sample_ID are grouped.

All formats return a list of sample dicts:
    [{"id": "...", "alleles": {"A": ("A*01:01", "A*02:01"), ...}}, ...]

Allele values of ".", "", "NA" are treated as missing.
"""

import csv
import io
import re

LOCUS_COLUMN_MAPS = {
    # cHED style
    "A_1":    ("A", 1), "A_2":    ("A", 2),
    "B_1":    ("B", 1), "B_2":    ("B", 2),
    "C_1":    ("C", 1), "C_2":    ("C", 2),
    "DRB1_1": ("DRB1", 1), "DRB1_2": ("DRB1", 2),
    "DQB1_1": ("DQB1", 1), "DQB1_2": ("DQB1", 2),
    "DPB1_1": ("DPB1", 1), "DPB1_2": ("DPB1", 2),
    "DQA1_1": ("DQA1", 1), "DQA1_2": ("DQA1", 2),
    "DPA1_1": ("DPA1", 1), "DPA1_2": ("DPA1", 2),
    # HLA-HED style
    "A1": ("A", 1), "A2": ("A", 2),
    "B1": ("B", 1), "B2": ("B", 2),
    "C1": ("C", 1), "C2": ("C", 2),
}

# Gene name → locus mapping shared across T1K parsers
_GENE_MAP = {
    "HLA-A": "A", "HLA-B": "B", "HLA-C": "C",
    "HLA-DRB1": "DRB1", "HLA-DQB1": "DQB1", "HLA-DPB1": "DPB1",
    "HLA-DQA1": "DQA1", "HLA-DPA1": "DPA1",
}

MISSING_VALUES = {"", ".", "NA", "na", "N/A", "n/a", "missing", "-"}


def _is_missing(val: str) -> bool:
    return val.strip() in MISSING_VALUES


def _cell(row: dict, col: str) -> str:
    """
    Safely read a cell from a csv.DictReader row.

    DictReader fills missing trailing fields with `restval`, which defaults to
    None, so a row with fewer fields than the header yields None rather than "".
    Short rows are common in spreadsheet exports (trailing blank lines, rows
    where empty trailing columns were dropped), so every read goes through here.
    """
    if not col:
        return ""
    val = row.get(col)
    return val.strip() if isinstance(val, str) else ""


def _clean_text(text: str) -> str:
    """
    Normalise raw file text before parsing.

    Strips a UTF-8 BOM if present. Files written by Excel, or by pandas with
    encoding='utf-8-sig', begin with \ufeff, which would otherwise become part of
    the first header field ('\ufeffSample_ID') and break header matching.
    """
    return text.lstrip("\ufeff").strip()


def _detect_separator(text: str) -> str:
    """
    Detect the field separator from the header line.

    Tab and semicolon are checked alongside comma because spreadsheet
    applications (Excel, OnlyOffice, LibreOffice) export semicolon-separated
    CSV under many European locales, where the comma is the decimal mark.
    The separator that occurs most often in the header wins.
    """
    first_line = text.split("\n")[0]
    counts = {sep: first_line.count(sep) for sep in ("\t", ";", ",")}
    best = max(counts, key=lambda s: counts[s])
    return best if counts[best] > 0 else ","


def _normalise_header(col: str) -> str:
    """Strip whitespace, quotes and any byte-order mark for column matching."""
    return col.lstrip("\ufeff").strip().strip('"').strip("'").strip()


# ── Format detectors ───────────────────────────────────────────────────────

def _looks_like_t1k_single(text: str) -> bool:
    """T1K single-sample: first data line starts with 'HLA-' (no header)."""
    for line in text.split("\n")[:20]:
        line = line.strip()
        if line and not line.startswith("#"):
            return line.startswith("HLA-")
    return False


def _looks_like_t1k_long(text: str) -> bool:
    """
    T1K long (extracted multi-sample) format.
    Header contains both 'Sample_ID' and 'Gene' columns.
    """
    first_line = text.split("\n")[0].strip().lstrip("\ufeff")
    sep = _detect_separator(text)
    cols = [_normalise_header(c).upper() for c in first_line.split(sep)]
    return "SAMPLE_ID" in cols and "GENE" in cols


# ── Parsers ────────────────────────────────────────────────────────────────

def _parse_tabular(text: str) -> list[dict]:
    """
    Parse a CSV or TSV file with flexible column names (cHED / HLA-HED style).
    Returns a list of sample dicts.
    """
    sep = _detect_separator(text)
    reader = csv.DictReader(io.StringIO(text), delimiter=sep)

    raw_fields = reader.fieldnames or []
    col_lookup = {_normalise_header(f).upper(): f for f in raw_fields}

    # Identify ID column
    id_col = None
    for candidate in ("ID", "SAMPLE", "INDIVIDUAL", "PATIENT", "IDS", "SAMPLE_ID"):
        if candidate in col_lookup:
            id_col = col_lookup[candidate]
            break
    if id_col is None and raw_fields:
        id_col = raw_fields[0]

    # Map known locus columns (case-insensitive)
    locus_cols = {}
    for normalised_key, orig_col in col_lookup.items():
        for pattern, (locus, slot) in LOCUS_COLUMN_MAPS.items():
            if normalised_key == pattern.upper():
                locus_cols[(locus, slot)] = orig_col

    samples = []
    sample_num = 0
    for row in reader:
        sample_num += 1
        sample_id = _cell(row, id_col) or f"sample_{sample_num}"

        alleles = {}
        for locus in ("A", "B", "C", "DPA1", "DPB1", "DQA1", "DQB1", "DRB1"):
            a1_col = locus_cols.get((locus, 1))
            a2_col = locus_cols.get((locus, 2))
            if a1_col and a2_col:
                a1 = _cell(row, a1_col)
                a2 = _cell(row, a2_col)
                a1_ok = not _is_missing(a1)
                a2_ok = not _is_missing(a2)
                if a1_ok and a2_ok:
                    alleles[locus] = (a1, a2)
                elif a1_ok and not a2_ok:
                    alleles[locus] = (a1, a1)

        if alleles:
            samples.append({"id": sample_id, "alleles": alleles})

    return samples


def _parse_t1k_single(text: str, sample_id: str = "sample_1") -> list[dict]:
    """
    Parse a T1K *_hla_genotype.tsv file (single sample, no header).
    Columns: gene, qual, allele_1, ..., allele_2 (col 5).
    Returns a single-element list.
    """
    alleles = {}
    for line in text.split("\n"):
        if not line.strip() or line.startswith("#"):
            continue
        cols = line.strip().split("\t")
        if len(cols) < 6:
            continue
        gene = cols[0].strip()
        locus = _GENE_MAP.get(gene)
        if locus is None:
            continue

        a1_raw = cols[2].strip().split(",")[0].strip()
        a2_raw = cols[5].strip().split(",")[0].strip()

        a1_present = not _is_missing(a1_raw)
        a2_present = not _is_missing(a2_raw)

        if a1_present and a2_present:
            alleles[locus] = (a1_raw, a2_raw)
        elif a1_present and not a2_present:
            alleles[locus] = (a1_raw, a1_raw)

    if alleles:
        return [{"id": sample_id, "alleles": alleles}]
    return []


def _parse_t1k_long(text: str) -> list[dict]:
    """
    Parse the T1K extracted multi-sample long-format CSV.

    Expected columns (order may vary):
        Sample_ID, Gene, Allele_1, Allele_2
        (Allele_1_2field and Allele_2_2field used if present, otherwise Allele_1/2)

    One row per locus per sample. Rows are grouped by Sample_ID.
    """
    sep = _detect_separator(text)
    reader = csv.DictReader(io.StringIO(text), delimiter=sep)
    raw_fields = reader.fieldnames or []
    col_upper = {_normalise_header(f).upper(): f for f in raw_fields}

    # Prefer pre-truncated 2-field columns if available
    a1_col = col_upper.get("ALLELE_1_2FIELD") or col_upper.get("ALLELE_1")
    a2_col = col_upper.get("ALLELE_2_2FIELD") or col_upper.get("ALLELE_2")
    gene_col  = col_upper.get("GENE")
    sid_col   = col_upper.get("SAMPLE_ID")

    if not all([a1_col, a2_col, gene_col, sid_col]):
        return []  # can't parse — missing required columns

    # Group rows by sample ID, preserving insertion order
    sample_alleles: dict[str, dict] = {}

    for row in reader:
        sid   = _cell(row, sid_col)
        gene  = _cell(row, gene_col)
        a1    = _cell(row, a1_col).split(",")[0].strip()
        a2    = _cell(row, a2_col).split(",")[0].strip()

        if not sid:
            continue
        locus = _GENE_MAP.get(gene)
        if locus is None:
            continue

        if sid not in sample_alleles:
            sample_alleles[sid] = {}

        a1_ok = not _is_missing(a1)
        a2_ok = not _is_missing(a2)

        if a1_ok and a2_ok:
            sample_alleles[sid][locus] = (a1, a2)
        elif a1_ok and not a2_ok:
            sample_alleles[sid][locus] = (a1, a1)

    return [
        {"id": sid, "alleles": alleles}
        for sid, alleles in sample_alleles.items()
        if alleles
    ]


# ── Public API ─────────────────────────────────────────────────────────────

def parse(text: str, filename: str = "sample_1") -> list[dict]:
    """
    Auto-detect format and parse HLA genotype input from a single file's text.

    Parameters
    ----------
    text : str
        File contents as a string (UTF-8).
    filename : str
        Used as the sample ID when parsing T1K single-sample files.
        The extension and common suffixes are stripped automatically.

    Returns
    -------
    list of sample dicts:
        [{"id": str, "alleles": {locus: (allele1, allele2)}}, ...]
    """
    text = _clean_text(text)
    if not text:
        return []

    # Derive a clean sample ID from the filename
    sample_id = re.sub(r"(_hla_genotype)?\.tsv$|\.txt$|\.csv$", "", filename, flags=re.I)
    sample_id = sample_id or "sample_1"

    if _looks_like_t1k_long(text):
        return _parse_t1k_long(text)

    if _looks_like_t1k_single(text):
        return _parse_t1k_single(text, sample_id=sample_id)

    return _parse_tabular(text)


def parse_files(file_objects) -> list[dict]:
    """
    Parse one or more uploaded file objects (Werkzeug FileStorage).

    Multiple T1K single-sample files are each parsed separately and
    concatenated, with the sample ID derived from each filename.

    A single file is parsed with the normal auto-detection logic.

    Parameters
    ----------
    file_objects : iterable of Werkzeug FileStorage

    Returns
    -------
    list of sample dicts (all files combined)
    """
    results = []
    for f in file_objects:
        if not f or not f.filename:
            continue
        text = f.stream.read().decode("utf-8-sig", errors="replace")
        samples = parse(text, filename=f.filename)
        results.extend(samples)
    return results


def parse_single(alleles_raw: dict) -> dict:
    """
    Build a sample dict from a manually entered single-sample allele dict.
    """
    alleles = {}
    for locus, (a1, a2) in alleles_raw.items():
        if not _is_missing(a1) and not _is_missing(a2):
            alleles[locus] = (a1, a2)
    return {"id": "manual", "alleles": alleles}
