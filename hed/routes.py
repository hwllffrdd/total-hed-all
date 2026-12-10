"""
Flask routes for the Total-HED-all blueprint.

GET  /          → index page (mode selector + manual entry + file upload)
POST /calculate → process input, display results
GET  /about     → methodology and citations
GET  /download  → download results as CSV (from server-side result store)
"""

import csv
import io
import json
import tempfile
import time
import uuid
from pathlib import Path
from flask import render_template, request, redirect, url_for, flash, session, Response

from . import hed_bp, SEQUENCES, SEQUENCES_OK, _load_errors
from .parser import MODES, DEFAULT_MODE
from .reader import parse, parse_files, parse_single
from .calculator import calculate_sample, format_result, ALL_LOCI, HETERODIMER_KEYS

# ── Result storage (server-side, not in session cookie) ───────────────────────────
# Large batches produce results far too big for a signed-cookie session
# (oversized Set-Cookie headers cause browser/proxy failures). Results are
# written to a temp JSON file keyed by a UUID; only the UUID + mode go in
# the session.

RESULTS_DIR = Path(tempfile.gettempdir()) / "hed_results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)
RESULTS_TTL_SECONDS = 6 * 3600  # purge stored results older than 6 hours

# Above this many samples, skip the inline HTML table and show a summary +
# CSV download instead. A full table for 1000s of rows produces multi-MB
# HTML responses that can break proxies (e.g. 502s on large batches).
BATCH_DISPLAY_LIMIT = 50


def _store_results(results: list) -> str:
    """Write results to a temp file, return its token (UUID)."""
    _purge_old_results()
    token = uuid.uuid4().hex
    path = RESULTS_DIR / f"{token}.json"
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(_results_to_session(results), fh)
    return token


def _load_results(token: str):
    """Read results back from the temp file for the given token."""
    if not token or any(c not in "0123456789abcdef" for c in token):
        return None
    path = RESULTS_DIR / f"{token}.json"
    if not path.exists():
        return None
    try:
        with open(path, "r", encoding="utf-8") as fh:
            return json.load(fh)
    except (OSError, json.JSONDecodeError):
        return None


def _purge_old_results():
    """Best-effort cleanup of stale result files."""
    cutoff = time.time() - RESULTS_TTL_SECONDS
    try:
        for f in RESULTS_DIR.glob("*.json"):
            try:
                if f.stat().st_mtime < cutoff:
                    f.unlink()
            except OSError:
                pass
    except OSError:
        pass

LOCI_DISPLAY = [
    ("A",    "HLA-A",    "Class I"),
    ("B",    "HLA-B",    "Class I"),
    ("C",    "HLA-C",    "Class I"),
    ("DPA1", "HLA-DPA1", "Class II α"),
    ("DPB1", "HLA-DPB1", "Class II β"),
    ("DQA1", "HLA-DQA1", "Class II α"),
    ("DQB1", "HLA-DQB1", "Class II β"),
    ("DRB1", "HLA-DRB1", "Class II β"),
]


def _seq_len(mode, locus, sequences):
    """Return the sequence length for a given locus and mode (for display)."""
    locus_seqs = sequences.get(mode, {}).get(locus, {})
    if not locus_seqs:
        return "?"
    sample_seq = next(iter(locus_seqs.values()))
    return len(sample_seq)


@hed_bp.route("/", methods=["GET"])
def index():
    load_errs = {m: e for m, e in _load_errors.items() if e}

    # Coverage info per locus — what we actually store and search
    # For class I: full mode has IMGT fallback so counts differ.
    # For class II IMGT loci (DPB1/DQA1/DPA1): same in both modes.
    coverage_info = []
    for locus, display_name, cls in LOCI_DISPLAY:
        full_n    = len(SEQUENCES.get("full",    {}).get(locus, {}))
        absonly_n = len(SEQUENCES.get("absonly", {}).get(locus, {}))
        coverage_info.append({
            "locus":        locus,
            "display_name": display_name,
            "cls":          cls,
            "full_n":       full_n,
            "absonly_n":    absonly_n,
        })

    # Allele lists for datalist autocomplete.
    # Use absonly alleles for class I (228/345/129 — manageable) and
    # full alleles for class II (already small enough).
    # Lists are sorted for predictable display.
    allele_lists = {}
    for locus, _, _ in LOCI_DISPLAY:
        if locus in ("A", "B", "C"):
            # Use absonly (Lenz CWD) as the datalist — keeps HTML small
            src = SEQUENCES.get("absonly", {}).get(locus, {})
        else:
            # Class II: use full mode (authoritative, covers all IMGT alleles)
            src = SEQUENCES.get("full", {}).get(locus, {})
        allele_lists[locus] = sorted(src.keys())

    return render_template(
        "hed/index.html",
        loci_display=LOCI_DISPLAY,
        coverage_info=coverage_info,
        allele_lists=allele_lists,
        modes=MODES,
        default_mode=DEFAULT_MODE,
        load_errors=load_errs,
    )


@hed_bp.route("/calculate", methods=["POST"])
def calculate():
    mode = request.form.get("mode", DEFAULT_MODE)
    if mode not in MODES:
        mode = DEFAULT_MODE

    seqs = SEQUENCES.get(mode, {})
    if not seqs:
        err = _load_errors.get(mode, "Unknown error")
        flash(f"Sequences for mode '{mode}' could not be loaded: {err}", "error")
        return redirect(url_for("hed.index"))

    # Refuse to compute if the startup integrity check failed for this mode.
    # Returning silently incorrect HED values would be far worse than an error.
    if not SEQUENCES_OK.get(mode, False):
        flash(
            f"Calculations are disabled for '{MODES[mode]['label']}' because the "
            f"sequence integrity check failed at startup. This usually means the "
            f"IMGT alignment files were updated without recalibrating the parser. "
            f"Please contact the maintainer rather than relying on any earlier "
            f"results from this mode.",
            "error",
        )
        return redirect(url_for("hed.index"))

    # ── Collect input ──────────────────────────────────────────────────────
    samples = []

    uploaded_files = request.files.getlist("file")
    uploaded_files = [f for f in uploaded_files if f and f.filename]
    if uploaded_files:
        try:
            samples = parse_files(uploaded_files)
        except Exception as e:
            flash(f"Error reading file(s): {e}", "error")
            return redirect(url_for("hed.index"))

    if not samples:
        manual_alleles = {}
        for locus in ("A", "B", "C", "DPA1", "DPB1", "DQA1", "DQB1", "DRB1"):
            a1 = request.form.get(f"{locus}_1", "").strip()
            a2 = request.form.get(f"{locus}_2", "").strip()
            if a1 and a2:
                manual_alleles[locus] = (a1, a2)
        if manual_alleles:
            samples = [parse_single(manual_alleles)]

    if not samples:
        flash("No valid input provided. Please upload a file or enter alleles manually.", "warning")
        return redirect(url_for("hed.index"))

    # ── Calculate ──────────────────────────────────────────────────────────
    results = []
    for sample in samples:
        raw = calculate_sample(seqs, sample["alleles"])
        fmt = format_result(raw)
        fmt["id"] = sample["id"]
        fmt["alleles"] = sample["alleles"]
        results.append(fmt)

    session["hed_token"] = _store_results(results)
    session["hed_mode"] = mode

    batch_mode = len(results) > BATCH_DISPLAY_LIMIT

    # Summary stats for batch view
    summary = None
    if batch_mode:
        n_total = len(results)
        n_with_errors = sum(1 for r in results if r.get("errors"))
        summary = {
            "n_total": n_total,
            "n_with_errors": n_with_errors,
            "n_ok": n_total - n_with_errors,
        }

    return render_template(
        "hed/results.html",
        results=results if not batch_mode else results[:BATCH_DISPLAY_LIMIT],
        loci=ALL_LOCI,
        heterodimers=HETERODIMER_KEYS,
        loci_display=LOCI_DISPLAY,
        mode=mode,
        mode_info=MODES[mode],
        batch_mode=batch_mode,
        summary=summary,
        batch_display_limit=BATCH_DISPLAY_LIMIT,
    )


@hed_bp.route("/download", methods=["GET"])
def download():
    token  = session.get("hed_token")
    mode   = session.get("hed_mode", DEFAULT_MODE)
    stored = _load_results(token)
    if not stored:
        flash("No results to download. Please calculate HED first.", "warning")
        return redirect(url_for("hed.index"))

    output = io.StringIO()
    writer = csv.writer(output)
    writer.writerow(
        ["ID", "mode"] +
        [f"HED_{l}" for l in ALL_LOCI] +
        [f"HED_{h}" for h in HETERODIMER_KEYS] +
        ["mean_class_I", "mean_class_II"]
    )
    for row in stored:
        writer.writerow(
            [row["id"], mode] +
            [row.get(f"HED_{l}", "") for l in ALL_LOCI] +
            [row.get(f"HED_{h}", "") for h in HETERODIMER_KEYS] +
            [row.get("mean_class_I", ""), row.get("mean_class_II", "")]
        )
    output.seek(0)
    return Response(
        output.getvalue(),
        mimetype="text/csv",
        headers={"Content-Disposition": "attachment; filename=hed_results.csv"},
    )


@hed_bp.route("/about", methods=["GET"])
def about():
    allele_counts = {
        mode: {locus: len(seqs) for locus, seqs in locus_dict.items()}
        for mode, locus_dict in SEQUENCES.items()
    }
    return render_template(
        "hed/about.html",
        loci_display=LOCI_DISPLAY,
        allele_counts=allele_counts,
        modes=MODES,
    )


# ── Helpers ────────────────────────────────────────────────────────────────

def _results_to_session(results: list) -> list:
    out = []
    for r in results:
        row = {k: v for k, v in r.items() if k != "alleles"}
        out.append(row)
    return out
