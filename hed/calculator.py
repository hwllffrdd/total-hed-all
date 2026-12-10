"""
HED calculator: computes per-locus and summary HED scores for one sample.

Uses sequences loaded by parser.py and Grantham distances from grantham.py.
"""

from .grantham import hed
from .parser import get_sequence, normalise

import re

# Null alleles
# ------------
# HLA allele names may carry a single trailing expression suffix:
#   N  null            - no protein product at all
#   L  low             } these ARE expressed, just atypically, so they are
#   S  secreted        } treated as ordinary alleles and keep their computed HED
#   C  cytoplasmic     }
#   A  aberrant        }
#   Q  questionable    }
#
# Only N matters here. A null allele produces no molecule, so an individual
# carrying one expresses a single chain at that locus and is functionally
# hemizygous. There is then no pair of molecules to diverge, and the correct
# value is HED = 0 - the same answer as for a homozygote - rather than "could
# not be computed". This also matches the fact that IMGT's protein alignments
# omit null alleles entirely (there is no protein sequence to align), which is
# why they previously produced an empty cell in BOTH modes.
#
# NOTE: this is a deliberate methodological choice with no published precedent.
# Pierini & Lenz and Chowell et al. do not address null alleles. It should be
# stated explicitly in any write-up using these values.
#
# The suffix is matched on the RAW allele name, before normalise() truncates to
# two fields: a 4-field null such as DQB1*03:276:01:02N would otherwise lose its
# suffix during normalisation.
_NULL_ALLELE = re.compile(r"\d[Nn]\s*$")


def is_null_allele(allele_raw: str) -> bool:
    """True if the allele name carries the N (null) expression suffix."""
    return bool(_NULL_ALLELE.search((allele_raw or "").strip()))

# Loci and their class groupings.
# Class II order groups each alpha/beta pair together (DP, then DQ, then DR),
# so the per-locus columns sit next to the combined heterodimer scores.
CLASS_I  = ("A", "B", "C")
CLASS_II = ("DPA1", "DPB1", "DQA1", "DQB1", "DRB1")
ALL_LOCI = CLASS_I + CLASS_II

# Combined class II heterodimer scores (exploratory, see notes below).
#
# The class II peptide-binding groove is formed jointly by an alpha and a beta
# chain, so the biologically meaningful unit is the heterodimer rather than the
# individual gene. HED_DQ and HED_DP are computed by concatenating the alpha and
# beta sequences of each of the individual's two molecules and taking the
# Grantham mean across the combined string.
#
# PHASING IS NOT REQUIRED. A heterodimer comparison always pits alpha1 against
# alpha2 at the alpha positions and beta1 against beta2 at the beta positions,
# whichever way the alleles are actually phased, and Grantham distance is
# symmetric. Both phasings therefore give an identical result. (What WOULD need
# phasing is the diversity of the full four-molecule repertoire including
# trans-paired heterodimers - a different quantity that HED does not measure.)
#
# Because the sequences are concatenated directly, each chain is weighted by its
# own length automatically. In absonly mode that means DQ is weighted 10:24 and
# DP 9:15 (alpha:beta ABS positions), reflecting the beta chain's larger share of
# the groove. In full mode the chains are the exon 2 domains, 82:89 (DQ) and
# 81:87 (DP), so the combined value is close to, but not exactly, a plain
# average of the two loci.
#
# HLA-DR is deliberately absent: DRA is essentially monomorphic, so a combined DR
# score would be DRB1 rescaled by a constant - no extra information, and not
# comparable with published DRB1 HED values.
#
# These scores are EXPLORATORY and deliberately excluded from mean_class_II to
# avoid double-counting each chain. The closest published use is Van Den Broek
# et al. 2026 (Nat Commun 17:9918), who computed HED between whole DQ
# heterodimers of donor and recipient; the within-individual score here is
# computed the same way (alpha + beta concatenated, gaps skipped) and reproduces
# the summed Grantham distances behind their heterodimer values, but no published
# study uses it as a per-individual score, so it is not comparable with any
# literature value.
HETERODIMERS = {
    "DQ": ("DQA1", "DQB1"),
    "DP": ("DPA1", "DPB1"),
}
HETERODIMER_KEYS = tuple(HETERODIMERS)


def calculate_sample(sequences: dict, alleles: dict) -> dict:
    """
    Calculate HED for one sample.

    Parameters
    ----------
    sequences : dict
        Output of parser.load_all_sequences().
    alleles : dict
        {locus: (allele1_raw, allele2_raw)} for each locus present.
        Missing loci are simply omitted; they will appear as None in output.

    Returns
    -------
    dict with keys:
        HED_A, HED_B, HED_C, HED_DRB1, HED_DQB1, HED_DPB1,
        HED_DQA1, HED_DPA1                                  — float or None
        HED_DQ, HED_DP  — combined heterodimer scores (exploratory), float or None
        mean_class_I    — mean of non-None class I HEDs, or None
        mean_class_II   — mean of non-None class II HEDs, or None
                          (per-locus values only; heterodimer scores excluded).
                          None if any locus of the class has an allele that
                          was not found in the catalogue.
        errors          — list of warning strings (missing alleles, null alleles)

    Null alleles (N suffix) are treated as hemizygous: HED = 0 for that locus,
    with a note in `errors`. See is_null_allele() for the reasoning.
    """
    result = {f"HED_{locus}": None for locus in ALL_LOCI}
    for _hd in HETERODIMER_KEYS:
        result[f"HED_{_hd}"] = None
    result["mean_class_I"]  = None
    result["mean_class_II"] = None
    result["errors"] = []

    # Keep the resolved sequences so the heterodimer scores can be built from
    # them directly rather than re-deriving them from the per-locus HED values.
    resolved: dict = {}
    # Loci with an allele absent from the sequence catalogue; any such locus
    # makes its class mean undefined.
    unresolved: set = set()

    for locus in ALL_LOCI:
        pair = alleles.get(locus)
        if pair is None:
            continue
        a1_raw, a2_raw = pair

        a1_norm = normalise(a1_raw) or a1_raw
        a2_norm = normalise(a2_raw) or a2_raw

        # Null alleles: the locus is functionally hemizygous, so HED = 0.
        null1, null2 = is_null_allele(a1_raw), is_null_allele(a2_raw)
        if null1 or null2:
            if null1 and null2:
                # Neither allele is expressed - there is no molecule at this
                # locus at all, so HED is undefined rather than zero.
                result["errors"].append(
                    f"{locus}: both alleles are null ({a1_norm}, {a2_norm}) — "
                    f"locus not expressed, HED undefined"
                )
                continue

            expressed_raw  = a2_raw  if null1 else a1_raw
            expressed_norm = a2_norm if null1 else a1_norm
            null_norm      = a1_norm if null1 else a2_norm

            result[f"HED_{locus}"] = 0.0
            result["errors"].append(
                f"{locus}: {null_norm} is a null allele (not expressed) — "
                f"treated as hemizygous for {expressed_norm}, HED = 0"
            )

            # For the combined heterodimer scores, a hemizygous chain behaves
            # exactly like a homozygous one: both molecules carry the same
            # sequence for this chain, so its contribution to the concatenated
            # comparison is zero while still occupying its positions.
            seq = get_sequence(sequences, locus, expressed_raw)
            if seq is not None:
                resolved[locus] = (seq, seq)
            continue

        seq1 = get_sequence(sequences, locus, a1_raw)
        seq2 = get_sequence(sequences, locus, a2_raw)

        if seq1 is None:
            result["errors"].append(f"{locus}: allele {a1_norm} not found")
        if seq2 is None:
            result["errors"].append(f"{locus}: allele {a2_norm} not found")
        if seq1 is None or seq2 is None:
            unresolved.add(locus)

        if seq1 is not None and seq2 is not None:
            h = hed(seq1, seq2)
            result[f"HED_{locus}"] = h
            resolved[locus] = (seq1, seq2)

    # Combined heterodimer scores. Concatenating the chains weights each by its
    # own length automatically and lets hed() skip alignment gaps as usual.
    # Only computed when BOTH chains resolved for that heterodimer.
    for hd_name, (alpha, beta) in HETERODIMERS.items():
        if alpha in resolved and beta in resolved:
            a1, a2 = resolved[alpha]
            b1, b2 = resolved[beta]
            result[f"HED_{hd_name}"] = hed(a1 + b1, a2 + b2)

    # Compute class means over non-None HED values. If any typed locus of a
    # class has an allele missing from the catalogue (typically a rare allele
    # in absonly mode), the class mean is left undefined (NA) rather than being
    # silently averaged over the remaining loci.
    ci_vals = [result[f"HED_{l}"] for l in CLASS_I  if result[f"HED_{l}"] is not None]
    cii_vals= [result[f"HED_{l}"] for l in CLASS_II if result[f"HED_{l}"] is not None]

    if ci_vals and not (unresolved & set(CLASS_I)):
        result["mean_class_I"]  = sum(ci_vals)  / len(ci_vals)
    if cii_vals and not (unresolved & set(CLASS_II)):
        result["mean_class_II"] = sum(cii_vals) / len(cii_vals)

    return result


def format_result(result: dict, decimals: int = 4) -> dict:
    """
    Round float values in a result dict for display.
    None values are passed through unchanged.
    """
    out = {}
    for k, v in result.items():
        if isinstance(v, float):
            out[k] = round(v, decimals)
        else:
            out[k] = v
    return out
