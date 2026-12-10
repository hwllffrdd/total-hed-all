"""
Total HED-all: Flask routes and HLA sequences.

Sequences for both modes are loaded once, when the app starts, and each mode is
then validated against a small set of independently known-correct reference
sequences (see parser.verify_sequences).

If a check fails the app still starts, so the problem is visible and the
unaffected mode stays usable. The problem is recorded in _load_errors, which the
index page shows as a red banner, and SEQUENCES_OK[mode] is set to False.
routes.calculate refuses to compute for a mode that failed validation, so the
tool reports an error rather than returning silently wrong numbers.

Problems are also printed to the terminal (stderr).
"""

import sys

from flask import Blueprint
from .parser import load_all_sequences, verify_sequences, MODES, DEFAULT_MODE

hed_bp = Blueprint("hed", __name__)

# Load both modes at startup (both are small files — negligible memory)
SEQUENCES = {}
_load_errors = {}
SEQUENCES_OK = {}

for _mode in MODES:
    try:
        SEQUENCES[_mode] = load_all_sequences(_mode)
        _problems = verify_sequences(_mode, SEQUENCES[_mode])
        if _problems:
            SEQUENCES_OK[_mode] = False
            _load_errors[_mode] = (
                "Sequence integrity check FAILED — results for this mode are "
                "disabled to avoid reporting incorrect values. "
                + " | ".join(_problems)
            )
            print(
                f"[hed] INTEGRITY CHECK FAILED for mode {_mode!r}:",
                file=sys.stderr,
            )
            for _p in _problems:
                print(f"[hed]   - {_p}", file=sys.stderr)
        else:
            SEQUENCES_OK[_mode] = True
            _load_errors[_mode] = None
    except Exception as _e:
        SEQUENCES[_mode] = {}
        SEQUENCES_OK[_mode] = False
        _load_errors[_mode] = str(_e)
        print(f"[hed] FAILED TO LOAD mode {_mode!r}: {_e}", file=sys.stderr)

# Import routes after blueprint and SEQUENCES are defined
from . import routes  # noqa: E402, F401
