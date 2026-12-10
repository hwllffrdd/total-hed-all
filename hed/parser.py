"""
Sequence loading for all eight HLA loci.

For A, B, C, DRB1, DQB1:
    Sequences are read from the Lenz CWDonly FASTAs (primary source).
    Full mode also uses IMGT 3.64.0 as a fallback for alleles absent from
    the Lenz CWD catalogue (including all rare DRB1/DQB1 alleles beyond CWD).

For DPB1, DQA1, DPA1:
    Sequences are parsed from the IMGT _prot.txt alignment files into a
    numbering frame that starts at mature residue 1. Full mode keeps the codons
    encoded entirely by exon 2 (DPB1 6-92, DQA1 6-87, DPA1 4-84 in mature
    numbering), the same exon 2 definition as the Lenz DRB1/DQB1 sequences
    (6-94); see _EXON2_MATURE.
    No published Lenz ABSonly FASTAs exist for these loci, so in absonly mode
    each is reduced to antigen-binding site positions derived from published
    crystal structures:
        DPB1 (15 residues) and DPA1 (9 residues) — Dai 2010 (PDB 3LQZ) and
            Klobuch 2022 (PDB 7T6I).
        DQA1 (10 residues) — Kim 2004 (PDB 1S9V) and Nguyen 2017 (PDB 5KSU/5KSV).
    DQA1 and DPA1 are stored in gapped alignment coordinates because both carry
    polymorphic indels; see the preserve_gaps note below.

Allele name normalisation:
    Input names are normalised to 2-field format (e.g. "DPB1*01:01") before lookup.
    Lenz FASTA names (e.g. "DRB10101") are also resolved to 2-field for consistency.
"""

from pathlib import Path
import re

# ── Paths ──────────────────────────────────────────────────────────────────

HERE = Path(__file__).parent
DATA_DIR = HERE / "data"
LENZ_DIR = HERE.parent / "total_hed-all" / "GranthamDist"
IMGT_DIR = HERE.parent / "total_hed-all"


def _lenz_path(filename: str) -> Path:
    p = DATA_DIR / filename
    if p.exists():
        return p
    p2 = LENZ_DIR / filename
    if p2.exists():
        return p2
    raise FileNotFoundError(f"{filename} not found in hed/data/ or GranthamDist/")


def _imgt_path(filename: str) -> Path:
    p = DATA_DIR / filename
    if p.exists():
        return p
    p2 = IMGT_DIR / filename
    if p2.exists():
        return p2
    raise FileNotFoundError(f"{filename} not found in hed/data/ or total_hed-all/")


# ── Allele name normalisation ──────────────────────────────────────────────

def normalise(raw: str) -> str | None:
    """
    Normalise an allele name to 2-field format, e.g.:
        "HLA-DPB1*01:01:01:01"  → "DPB1*01:01"
        "DRB10101"              → "DRB1*01:01"
        "A*02:01:01"            → "A*02:01"
        "A0201"                 → "A*02:01"
        "."                     → None  (T1K missing allele marker)
    Returns None if the name cannot be parsed.
    """
    if not raw or raw.strip() in (".", "", "NA", "na"):
        return None

    s = raw.strip()

    # Strip HLA- prefix
    s = re.sub(r"^HLA-", "", s)

    # Already has asterisk — strip to 2-field
    if "*" in s:
        parts = s.split("*", 1)
        locus = parts[0]
        fields = parts[1].split(":")
        if len(fields) >= 2:
            return f"{locus}*{fields[0]}:{fields[1]}"
        return None

    # Compact Lenz-style name (e.g. DRB10101, DQB10301, A0201).
    # We match known multi-char loci explicitly (longest first) to avoid
    # the lazy-regex pitfall where "DRB10101" parses as locus="D" not "DRB1".
    for locus in ["DRB1", "DQB1", "DPB1", "DPA1", "DQA1",
                  "DRB3", "DRB4", "DRB5", "MICA", "MICB"]:
        if s.upper().startswith(locus) and len(s) == len(locus) + 4:
            rest = s[len(locus):]
            if rest.isdigit():
                return f"{locus}*{rest[:2]}:{rest[2:]}"
    for locus in ["A", "B", "C", "E", "F", "G"]:
        if s.upper().startswith(locus) and len(s) == len(locus) + 4:
            rest = s[len(locus):]
            if rest.isdigit():
                return f"{locus}*{rest[:2]}:{rest[2:]}"

    return None


def _lenz_name_to_2field(lenz_name: str) -> str | None:
    """
    Convert a Lenz FASTA sequence ID (e.g. 'DRB10101', 'DQB10201', 'A0201')
    to 2-field format ('DRB1*01:01', 'DQB1*02:01', 'A*02:01').
    """
    # Try to split by known locus prefixes (longest first)
    for locus in ["DRB1", "DQB1", "DPB1", "DPA1", "DQA1"]:
        if lenz_name.upper().startswith(locus.upper()):
            rest = lenz_name[len(locus):]
            if len(rest) == 4:
                return f"{locus}*{rest[:2]}:{rest[2:]}"
    # Single-letter loci A, B, C
    for locus in ["A", "B", "C"]:
        if lenz_name.upper().startswith(locus) and not lenz_name[1:2].isalpha():
            rest = lenz_name[len(locus):]
            if len(rest) == 4:
                return f"{locus}*{rest[:2]}:{rest[2:]}"
    return None


# ── Lenz FASTA parser ──────────────────────────────────────────────────────

def _parse_lenz_fasta(filepath: Path) -> dict:
    """
    Parse a Lenz-style multi-locus FASTA file.
    Returns {two_field_allele_name: sequence_string}.
    Handles multi-line sequences and duplicate entries (first occurrence wins).
    """
    sequences = {}
    current_id = None
    current_seq = []

    with open(filepath, encoding="utf-8") as f:
        for line in f:
            line = line.rstrip("\r\n")
            if not line:
                continue
            if line.startswith(">"):
                # Save previous
                if current_id is not None:
                    seq = "".join(current_seq)
                    if current_id not in sequences:
                        sequences[current_id] = seq
                raw_name = line[1:].strip()
                two_field = _lenz_name_to_2field(raw_name)
                current_id = two_field  # may be None if unparseable
                current_seq = []
            else:
                current_seq.append(line.strip())

    # Save last entry
    if current_id is not None:
        seq = "".join(current_seq)
        if current_id not in sequences:
            sequences[current_id] = seq

    return sequences


# ── Shared IMGT helpers ────────────────────────────────────────────────────

def _parse_imgt_line(line: str):
    """Return (allele_name, gapped_seq) or (None, None) for one IMGT data line.

    The trailing newline MUST be stripped before spaces are removed. Lines come
    from readlines(), so the terminating "\n" survives .replace(" ", "") and
    would otherwise be retained as an extra character at the end of every parsed
    block. Concatenating blocks then inserts a stray character at each junction,
    shifting every downstream position by one and silently corrupting both the
    sequences and any position-indexed ABS extraction.
    """
    s = line.strip()
    if not s or s.startswith("#"):
        return None, None
    parts = s.split()
    if not parts:
        return None, None
    name = parts[0]
    idx  = line.index(name)
    seq  = line[idx + len(name):].rstrip("\r\n").replace(" ", "")
    return name, seq


def _apply_diff(ref: str, diff: str) -> str:
    """Apply a per-allele diff sequence to the block reference gapped sequence."""
    result = []
    for i in range(max(len(ref), len(diff))):
        r = ref[i]  if i < len(ref)  else "-"
        d = diff[i] if i < len(diff) else "-"
        result.append(r if d in "-*" else d)
    return "".join(result)


# ── IMGT class I parser (A, B, C) ─────────────────────────────────────────

# Per-locus parameters, verified from IMGT 3.64.0 against the Lenz CWD FASTA:
#   sig_pep_real : real AA of signal peptide to strip
#   skip_real    : additional real AA to skip after signal pep (the TXTWAG leader
#                  present in all alleles but excluded from Lenz full FASTAs)
#   target_len   : real AA to keep (exon 2+3, the peptide-binding groove)
#   overlaps     : gapped-char overlap between consecutive blocks
#
# IMGT class I alignment blocks are CONTIGUOUS - consecutive blocks share no
# characters, so every overlap is 0. Earlier values ([14, 6, 15, 0, 0] for A,
# [15, 19, 3, 1, 0] for B, [12, 17, 5, 0, 0] for C) were never verified and
# silently discarded real residues at each junction: A*01:01 lost the 14-residue
# stretch DQETRNMKAHSQTD immediately after position 58, and the sequence from
# there on was garbage. Because Lenz CWD is the primary source, this only
# affected the fallback path (alleles absent from CWD), where it produced
# biologically impossible values - e.g. C*04:101 vs C*04:01 scored 64.3 when two
# alleles of the same allele group should differ by ~0.
#
# Verified with overlaps=0: the reconstructed A*01:01, B*07:02 and C*01:02
# sequences reproduce the Lenz CWD entries exactly. See verify_sequences(),
# which now pins one class I allele per locus so this cannot regress silently.
_CLASS1_IMGT_PARAMS = {
    "A": {"sig_pep_real": 19, "skip_real": 6, "target_len": 181, "overlaps": [0, 0, 0, 0, 0]},
    "B": {"sig_pep_real": 19, "skip_real": 6, "target_len": 181, "overlaps": [0, 0, 0, 0, 0]},
    "C": {"sig_pep_real": 19, "skip_real": 6, "target_len": 181, "overlaps": [0, 0, 0, 0, 0]},
}


def _parse_class1_imgt(locus: str, filepath: Path) -> dict:
    """
    Parse an IMGT class I _prot.txt alignment file (A, B, or C).

    Returns {two_field_allele: 181AA_sequence} for every allele in IMGT.
    Used as a fallback for alleles not present in the Lenz CWD FASTA.

    The 181 AA corresponds to exons 2+3 (the α1+α2 peptide-binding groove),
    matching the Lenz CWDonly.fas full sequences.

    Signal peptide (19 AA) and a 6-AA N-terminal leader (TXTWAG, present in all
    class I alleles but excluded from Lenz sequences) are stripped before extraction.
    """
    params = _CLASS1_IMGT_PARAMS[locus]
    sig_pep  = params["sig_pep_real"]
    skip_aa  = params["skip_real"]
    target   = params["target_len"]
    overlaps = params["overlaps"]

    with open(filepath, encoding="utf-8", errors="replace") as f:
        lines = f.readlines()

    block_starts = [i for i, l in enumerate(lines) if l.strip().startswith("Prot")]

    # Reference gapped sequence per block
    refs = []
    for bs in block_starts:
        _, seq = _parse_imgt_line(lines[bs + 2])
        refs.append(seq)

    # Collect resolved gapped sequences per allele per block
    block_data: list[dict] = [{} for _ in block_starts]
    for bi, bs in enumerate(block_starts):
        ref = refs[bi]
        end = block_starts[bi + 1] if bi + 1 < len(block_starts) else len(lines)
        for i in range(bs + 2, end):
            name, seq = _parse_imgt_line(lines[i])
            if name is None or not seq:
                continue
            if name not in block_data[bi]:
                block_data[bi][name] = _apply_diff(ref, seq)

    all_alleles = set()
    for bd in block_data:
        all_alleles.update(bd.keys())

    # Alignment columns in which the REFERENCE allele carries a real residue.
    #
    # Sequences MUST be degapped against this fixed column set, not against each
    # allele's own gap pattern. Class I alleles differ in their indels: e.g.
    # B*44:02 carries a six-residue deletion in block 0 that B*51:329Q does not.
    # Degapping each allele independently puts such pairs out of register - the
    # signal-peptide and TXTWAG offsets land at different points, so B*51:329Q
    # retained its TETWAG leader and every position shifted by six, scoring 96.6
    # against B*44:02 where the true value is 9.0.
    #
    # Masking by the reference instead yields one character per reference residue
    # for every allele, keeping all alleles mutually aligned and matching the
    # ungapped Lenz CWD sequences. An allele carrying a deletion gets '.' at that
    # column, which hed() skips in both numerator and denominator.
    ref_combined = "".join(refs)
    ref_cols = [i for i, c in enumerate(ref_combined) if c not in ".-"]

    result: dict = {}
    # Choose the representative 4-field allele for each 2-field key.
    #
    # Sort by field count DESCENDING (prefer fully-qualified 4-field names over
    # 3-field ones), then lexicographically ASCENDING so the canonical allele
    # wins - A*01:01:01:01, not A*01:01:01:102.
    #
    # Sorting by raw string length instead would pick the LONGEST NAME, which
    # selects an arbitrary high-numbered subtype and, worse, prefers expression
    # variants: A*01:01:01:02N (a null allele, one character longer) beat
    # A*01:01:01:01 and silently supplied a non-expressed sequence for the
    # A*01:01 key.
    for allele in sorted(all_alleles, key=lambda a: (-len(a.split(":")), a)):
        # Concatenate blocks. IMGT class I blocks are contiguous (overlaps are 0).
        combined = block_data[0].get(allele, refs[0])
        for bi, overlap in enumerate(overlaps, 1):
            if bi >= len(block_data):
                break
            bseq = block_data[bi].get(allele, refs[bi])
            combined += bseq[overlap:]

        # Project onto the reference column set, then take the exon 2+3 window.
        projected = "".join(
            combined[i] if i < len(combined) else "." for i in ref_cols
        )
        exon23 = projected[sig_pep + skip_aa: sig_pep + skip_aa + target]

        if len(exon23) < target:
            continue  # incomplete sequence (pseudogene, partial), skip
        if sum(1 for c in exon23 if c not in ".-") < target // 2:
            continue  # mostly unsequenced, skip

        two_field = ":".join(allele.split(":")[:2])
        if two_field not in result:
            result[two_field] = exon23

    return result


# ── IMGT class II parser (DRB1, DQB1, DPB1, DQA1, DPA1) ──────────────────

# Per-locus parameters, verified from IMGT 3.64.0 against Lenz CWD sequences.
#
# sig_pep   : real AA to strip (IMGT signal peptide, standard for class II beta/alpha)
# skip_real : additional real AA to skip after signal peptide (exon-1-encoded N-terminal
#             leader of the mature chain that is NOT included in the Lenz exon 2 sequences)
# overlap   : gapped chars shared between the end of block 1 and the start of block 2
#             (block 2 is read starting from position [overlap:] to avoid duplication)
# target    : real AA to keep as exon 2 sequence
# b1_chars  : limit block 2 contribution to this many gapped chars before degapping.
#             Use None to take all of block 2 up to target.
#
# DRB1 notes:
#   sig_pep=30 (IMGT -30 header); skip_real=4 (GDTRP → DTRP = 4 exon-1 leader AAs);
#   block 1 covers exon2 positions 1-63 (63 real AA); block 2 starts immediately
#   at position 64 with no overlap (overlap=0); target=89 (Lenz full exon2 length).
#   Verified: DRB1*01:01 reconstructed sequence matches Lenz CWDonly FASTA exactly.
#
# DQB1 notes:
#   sig_pep=30 (IMGT -30 header); skip_real=7 (EGRDSPE = 7 exon-1 leader AAs);
#   block 1 covers exon2 positions 1-55 (55 real AA; ends mid-sequence at Y);
#   block 2 starts at WNSQK with no overlap (overlap=0); target=89.
#   Verified: DQB1*02:01 reconstructed sequence matches Lenz CWDonly FASTA exactly.
#
# DPB1 notes:
#   The alignment carries a 7-column structural gap after mature residue 18, so it
#   is wider than the number of real residues. IMGT numbers only real residues and
#   leaves those gap columns unnumbered, so IMGT position == mature position
#   throughout exon 2 (block 1 is headed "64" and mature residue 64 is its first
#   residue, D; block 2 is headed "157" and block 1 holds exactly 93 real residues).
#   overlap=0 (CORRECTED; was 10). IMGT DPB1 alignment blocks are CONTIGUOUS:
#   block 1 is headed "64" and its first residues (DILEEKRAVP...) directly continue
#   the last residues of block 0 (...YWNSQK). The former overlap=10 silently
#   discarded IMGT positions 64-73, including the highly polymorphic E69K, so
#   alleles differing only there (e.g. DPB1*02:01 vs *04:02, which differ at 69 and
#   nowhere else in exon 2) scored HED = 0 in both modes. b1_chars=29 takes block 1
#   up to mature residue 92 (...DEAVTLQRR), the last codon encoded entirely by
#   exon 2 (it was 27, ending at residue 90, before the exon 2 correction of 11/2026).
#   sig_pep=29 (CORRECTED; was 25). The IMGT header gives 29
#   signal-peptide residues (MMVLQVSAAPRTVALTALLMVLLTSVVQG, UniProt P04440
#   signal 1-29), so the frame starts at mature residue 1 (RATPENYVYQ...)
#   and spans mature residues 1-92 (target=92). With sig_pep=25 it began 4
#   residues early (VVQG), which shifted every DPB1 ABS position by 4.
#   Full mode keeps only exon 2, mature 6-92 (see _EXON2_MATURE).
#   Both corrections are confirmed against the crystal structures: the beta-chain
#   residue numbering of 3LQZ and 7T6I equals this window's numbering (88/90 and
#   89/89 residues identical), which is only true if the window starts at mature
#   residue 1 and keeps IMGT positions 64-73.
#
# DQA1 notes:
#   sig_pep=23, overlap=0 (CORRECTED, same class of error as DPA1 below).
#   The previous values (sig_pep=21, overlap=2) prepended two signal-peptide
#   residues (GG) and dropped two residues (K, H) at the block 0 / block 1
#   junction. Verified: block 0 ends ...ALRNMAVA and block 1 begins KHNLNI...,
#   with no repeated characters between them, so the true overlap is 0.
#   With sig_pep=23 the mature sequence begins EDIVADHVAS..., matching the
#   canonical DQ-alpha 1 chain (UniProt P01909, signal peptide 1-23).
#   Effect on HED was small because the error shifted all alleles identically,
#   preserving inter-allele alignment; allele coverage was unchanged.
#   preserve_gaps=True is REQUIRED for this locus: DQA1 carries a POLYMORPHIC
#   single-residue deletion at alpha-53 (Kim et al. 2004 PNAS, supporting Fig. 4),
#   present in 43.1% of IMGT alleles and absent in the rest. Degapping before
#   comparison therefore puts allele pairs with differing indel state out of
#   register from ~position 54 onwards, massively inflating HED
#   (e.g. DQA1*03:01 vs *02:01 read 33.91 degapped vs 2.43 correctly aligned).
#
# DPA1 notes:
#   sig_pep=31, overlap=0 (CORRECTED). The IMGT DPA1_prot.txt header baseline
#   is -40, not the -30 used by the other class II loci, which caused an earlier
#   mis-calibration (sig_pep=28, overlap=2). Those values prepended three
#   signal-peptide residues (AGA) and mis-joined the block 0 / block 1 boundary.
#   Verified: with sig_pep=31, overlap=0 the reconstructed DPA1*01:03 window
#   begins at UniProt P20036 residue 32 and matches it verbatim:
#     IKADHVSTYAAFVQTHRPTGEFMFEFDEDEMFYVDLDKKETVWHLEEFGQAFSFEAQGGLANIAILNNN...
#   and all nine alpha-chain contact residues named in Dai 2010 / Klobuch 2022
#   are reproduced at their published positions (9/9).
#   NUMBERING CAVEAT: UniProt annotates the DPA1 signal peptide as 1-28, so by
#   UniProt's reckoning the window starts at mature residue 4, not 1. IMGT
#   numbers this chain from a 31-residue signal peptide (block 0 holds 91
#   residues and block 1 is headed 61, which fixes it at 31), and the crystal
#   structures follow IMGT: 3LQZ and 7T6I both map their chain A residue 1 to
#   UniProt 32 (see their DBREF records). The ABS positions are in that same
#   numbering, so sig_pep=31 is the value that keeps them aligned. Do not
#   "correct" it to 28 on the strength of the UniProt annotation alone.
#   preserve_gaps=True: DPA1 has polymorphic gap columns at 79 (1.3% of alleles)
#   and 85 (98.5%), which would misalign the minority alleles if degapped.
#   All nine ABS positions lie at or below column 76, a region with no gap
#   columns in any allele, so DPA1_ABS_POSITIONS are valid as column indices.
#
# preserve_gaps:
#   When True, sequences are stored in GAPPED alignment coordinates (dots kept)
#   truncated to the number of columns spanning `target` real AA in the block-0
#   reference allele. hed() skips any position where either sequence has a
#   non-standard character, so gap columns are excluded from both the numerator
#   and the denominator automatically. This keeps alleles mutually aligned even
#   when they differ by indels. Required for DQA1 and DPA1, whose indels are
#   POLYMORPHIC (alpha-53 in DQA1; columns 79 and 85 in DPA1).
#
#   When False the window is still taken COLUMN-WISE, by projecting onto the
#   columns in which the block-0 reference carries a real residue, exactly as
#   the class I parser does. The alleles of DRB1/DQB1/DPB1 share one uniform gap
#   pattern, so for almost all of them this is identical to degapping - but not
#   for partial records, which carry '.' where they were not sequenced.
#   Degapping those allele by allele pulled in residues from beyond the window
#   end and left the whole tail out of register (DQB1*03:99Q scored 66.2 against
#   DQB1*03:01 where the true value is 2.2). Projection gives them '.' at the
#   missing columns instead, which hed() skips.
#
_CLASSII_IMGT_PARAMS: dict = {
    "DRB1": {"sig_pep": 30, "skip_real": 4, "overlap": 0, "target": 89, "b1_chars": None, "preserve_gaps": False},
    "DQB1": {"sig_pep": 30, "skip_real": 7, "overlap": 0, "target": 89, "b1_chars": None, "preserve_gaps": False},
    "DPB1": {"sig_pep": 29, "skip_real": 0, "overlap":  0, "target": 92, "b1_chars": 29,   "preserve_gaps": False},
    "DQA1": {"sig_pep": 23, "skip_real": 0, "overlap":  0, "target": 90, "b1_chars": None, "preserve_gaps": True},
    "DPA1": {"sig_pep": 31, "skip_real": 0, "overlap":  0, "target": 90, "b1_chars": None, "preserve_gaps": True},
}

# ── Exon 2 windows for full mode (DPB1, DQA1, DPA1) ───────────────────────
#
# For these three loci the parser reads a FRAME that starts at mature residue 1,
# because the ABS position lists (DPB1, DPA1) and the gapped-column indices
# (DQA1) are defined in that frame. Full mode, however, must compare the
# exon-2-encoded domain, exactly as the Lenz CWD FASTAs do for DRB1/DQB1
# (mature 6-94 = the 89 codons encoded entirely by exon 2) and as Pierini &
# Lenz 2018 define class II divergence ("exon 2 for class II alleles").
#
# The ranges are the codons encoded ENTIRELY by exon 2, in mature numbering,
# read from the exon boundary markers of the IPD-IMGT/HLA 3.64.0 nucleotide
# alignments (*_nuc.txt) for the block-0 reference alleles. The split codons at
# the exon 1/2 and exon 2/3 junctions are excluded, as in the Lenz sequences:
#   DPB1  exon 1 = 100 nt (29 signal codons + mature 1-4 + 1 nt) -> 6-92  (87)
#   DQA1  exon 1 =  82 nt (23 signal codons + mature 1-4 + 1 nt) -> 6-87  (82)
#   DPA1  exon 1 = 100 nt (31 signal codons + mature 1-2 + 1 nt) -> 4-84  (81)
#   (DRB1 and DQB1 give 6-94 the same way, matching the Lenz sequences.)
#
# Until 11/2026 full mode used mature 1-90 for all three loci, labelled
# "exon 2 (90 AA)". That added 3-5 N-terminal residues encoded wholly or partly
# by exon 1 and, for the alpha chains, 3-6 residues encoded wholly or partly by
# exon 3, and left out DPB1 91-92. Only one of those positions is commonly
# polymorphic: DQA1 residue 2 (D/G, G in ~4% of alleles, e.g. *01:01 vs *01:04
# scored 94/90 = 1.04 instead of 0). With the exon 2
# window, HED_DQ reproduces the summed Grantham distances behind the DQ
# heterodimer HED matrix of Van Den Broek et al. 2026 (Nat Commun 17:9918,
# Fig. 1A source data) exactly for every pair not involving DQB1*03:19.
_EXON2_MATURE: dict = {"DPB1": (6, 92), "DQA1": (6, 87), "DPA1": (4, 84)}

# Slice of the stored frame that holds exon 2, per locus. Filled in by
# _parse_classii_imgt from the block-0 reference allele; applied to full-mode
# sequences in load_all_sequences.
_EXON2_SLICE: dict = {}

# ── DPB1 antigen-binding site positions (absonly mode) ─────────────────────
#
# 15 DPB1 positions corresponding to peptide-binding-pocket β1 residues,
# derived from two crystal structures:
#
#   Dai et al. (2010) PNAS 107:7425 — HLA-DP2 (DPB1*02:01), PDB: 3LQZ
#     Identifies residues lining the p1, p4, p6, and p9 peptide-binding pockets,
#     in the text and as labels on the four panels of Fig. 2A.
#
#   Klobuch et al. (2022) PNAS 119:e2214331119 — HLA-DP1 (DPB1*01:01), PDB: 7T6I
#     High-resolution structure of a reverse-binding peptide; P1, P6 and P9
#     pocket contacts labelled in Fig. 5 B-E.
#
# Numbering: mature protein, 1 = first residue after the 29-AA signal peptide.
# IMGT numbers only real residues, so IMGT position == mature position here.
#
# BOTH FIGURES LABEL α- AND β-CHAIN RESIDUES IN THE SAME PANELS, distinguished
# only by colour (Klobuch: α pale green, β blue; Dai: α cyan, β magenta). Three
# α-chain residues were previously listed here as if they were β — 31 (Gln31α),
# 52 (Phe52α) and 66 (Leu66α) — all three of which are already, correctly, in
# DPA1_ABS_POSITIONS. They were removed after checking every figure label against
# both structures: a label belongs to the chain that actually carries that residue
# type at that number. β31 is Asn and sits 12.2 Å from the peptide, β52 is Gly at
# 6.2 Å and β66 is Leu at 7.6 Å, so none of them lines the groove.
#
# Position 84 is INCLUDED (it was previously excluded on the grounds that it is
# an invariant Arg lying beyond the exon 2 boundary; that is true of mature
# position 91, not 84). It is the P1 anchor partner named in both papers — the
# salt bridge to P1-Lys in DP1 (Klobuch text and Fig. 5C: Asp84) and the small
# residue that makes DP2's p1 pocket hydrophobic (Dai text and Fig. 2A: 84G) —
# it lies inside exon 2 (mature 6-92), and it is one of the most polymorphic positions
# in the locus (G in 47.8% of IMGT alleles, 11 distinct residues).
#
# Each position below is annotated with the pocket and the published label it
# comes from; every one was verified to read the named residue in the structure
# allele(s). Residues named in the papers but NOT included: β11 (Dai text, p6
# floor) and β35/β36 (Dai Fig. 2A p9 panel) — deliberately left out as the
# weaker, figure-only cases; revisit together with DPA1 if the DP lists are ever
# widened to the full set of pocket-lining residues.

DPB1_ABS_POSITIONS: list[int] = [
     9,  # p9 pocket  — Dai Fig 2A panel 4 (β9F)
    13,  # p6 pocket  — Dai Fig 2A panel 3 (β13Q); Klobuch Fig 5D (Gln13)
    24,  # p4 pocket  — Dai text (βPhe24) and Fig 2A panel 2
    26,  # p4 + p6    — Dai text (βGlu26); Klobuch Fig 5D (Glu26)
    28,  # p6 + p9    — Dai Fig 2A panels 3 and 4 (β28Y); Klobuch Fig 5D (Tyr28)
    55,  # p9 pocket  — Dai text (βAsp55); Klobuch Fig 5E (Ala55)
    59,  # p9 pocket  — Dai Fig 2A panel 4 (β59W); Klobuch Fig 5E (Trp59)
    68,  # p4 pocket  — Dai text (βGlu68); Klobuch Fig 5B (Glu68)
    69,  # p4 + p6    — Dai text (βGlu69); Klobuch Fig 5D (Lys69)
    72,  # p4 pocket  — Dai text (βVal72) and Fig 2A panel 2
    76,  # p4 pocket  — Dai text (βMet76) and Fig 2A panel 2
    79,  # p1 pocket  — Klobuch Fig 5C (His79)
    80,  # p1 pocket  — Dai Fig 2A panel 1 (β80N); Klobuch Fig 5C (Asn80)
    83,  # p1 pocket  — Dai Fig 2A panel 1 (β83L); Klobuch Fig 5C (Leu83)
    84,  # p1 anchor  — Dai text + Fig 2A panel 1 (β84G); Klobuch text + Fig 5C (Asp84)
]  # 15 positions


# ── DPA1 antigen-binding site positions (absonly mode) ─────────────────────
#
# 9 sequential DPA1 positions corresponding to peptide-contacting α1 residues,
# taken from the same two HLA-DP crystal structures used for DPB1:
#
#   Dai et al. (2010) PNAS 107:7425 — HLA-DP2 (DPA1*01:03 / DPB1*02:01), PDB: 3LQZ
#   Klobuch et al. (2022) PNAS 119:e2214331119 — HLA-DP1 (DPA1*02:01 / DPB1*01:01),
#     PDB: 7T6I, α-chain contacts listed in Fig. 5C/5D/5E.
#
# Validation: all nine residues are reproduced at their published positions in
# the two alleles the structures were solved with (9/9), using the corrected
# DPA1 parser parameters (sig_pep=31, overlap=0).
#
# Numbering: mature protein, 1 = first residue after the 31-AA signal peptide
# (matches UniProt P20036 chain numbering; no structural gaps in DPA1 exon 2).
#
# Five of the nine positions are >97% conserved across IMGT DPA1 alleles.
# They are retained deliberately: the Lenz 24-position DRB1/DQB1 list likewise
# contains many invariant positions, so filtering by polymorphism would break
# consistency with the methodology being reproduced. Low DPA1 polymorphism
# means many genotypes will legitimately score HED = 0 at this locus.

DPA1_ABS_POSITIONS: list[int] = [
    11,  # p6 pocket floor  — Dai 2010 (αAla11)
    31,  # P1 pocket        — Klobuch 2022 (Q31α)
    52,  # P1 pocket        — Klobuch 2022 Fig 5C (Phe52)
    53,  # P1 pocket        — Klobuch 2022 Fig 5C (Ser53)
    54,  # P1 pocket        — Klobuch 2022 Fig 5C (Phe54)
    62,  # P6 pocket        — Klobuch 2022 (N62α)
    65,  # P6 pocket        — Klobuch 2022 (I65α)
    66,  # P6 pocket        — Klobuch 2022 (L66α)
    76,  # P9 salt bridge   — Dai 2010 (αArg76); Klobuch 2022 Fig 5E
]  # 9 positions


# ── DQA1 antigen-binding site positions (absonly mode) ─────────────────────
#
# 10 peptide-contacting α1 residues of the DQ α-chain, from:
#
#   Kim CY, Quarsten H, Bergseng E, Khosla C, Sollid LM (2004) PNAS 101:4175
#     HLA-DQ2 (DQA1*05:01/DQB1*02:01), PDB: 1S9V. Lists the hydrogen bonds
#     between the αI-gliadin epitope and DQ2: Arg-α52, Asn-α62, Asn-α11,
#     Asn-α69, Tyr-α9, Tyr-α22, plus Arg-α76 and the α53 backbone carbonyl.
#
#   Nguyen T-B, Jayaraman P, Bergseng E, Madhusudhan MS, Kim C-Y, Sollid LM
#     (2017) J Biol Chem 292:9218, PDB: 5KSU/5KSV. Describes the
#     α9-α22-α24-α31-β86-β90 hydrogen bond network spanning the P1 to P4
#     pockets, adding α24 and α31.
#
# NUMBERING — IMPORTANT:
#   Both papers number DQ2 residues by sequence homology with HLA-DR1
#   (Kim 2004, supporting Fig. 4), which uses insertion codes (1a, 1b, 9a) and
#   marks the α53 deletion. The values below are NOT that numbering and are NOT
#   sequential residue positions: they are 1-based indices into the stored
#   GAPPED alignment column string produced by _parse_classii_imgt with
#   preserve_gaps=True. The conversion used was
#       SI position = n + 2  (n <= 9)  or  n + 3  (n >= 10)
#       column      = SI position, +1 once SI position >= 44
#   (the extra column accounts for IMGT alignment column 44, a gap in 99.5%
#   of DQA1 alleles that the pairwise SI alignment does not contain).
#   All eleven candidate residues were verified to read exactly as published in
#   DQA1*05:01, the allele both structures were solved with — including α53
#   landing on column 57, independently identified as the polymorphic gap column.
#
# α53 (column 57) is retained even though it is deleted in 43% of alleles:
#   in gapped coordinates hed() skips any column where either allele carries a
#   gap, so the position contributes only for pairs where both alleles have a
#   residue there — which is the biologically correct behaviour.
#
# α51 (column 55) is deliberately EXCLUDED: Nguyen et al. describe it as a
#   DM-contacting residue that translocates into the P1 pocket only upon HLA-DM
#   binding, so it is not a peptide contact in the peptide-loaded molecule.
#
# α11 and α62 are fully invariant, and α24/α69/α76 are ~99% conserved. They are
#   retained for the same reason as in DPA1: the Lenz DRB1/DQB1 reference list
#   also contains many invariant positions.

DQA1_ABS_POSITIONS: list[int] = [
    11,  # α9  Tyr — P4/P6 H-bond; α9-α22-α24-α31 network  (Kim 2004; Nguyen 2017)
    14,  # α11 Asn — water-mediated bond to P4 carbonyl     (Kim 2004)
    25,  # α22 Tyr — water-mediated to P4; network          (Kim 2004; Nguyen 2017)
    27,  # α24 His — P1-P4 floor H-bond network             (Nguyen 2017)
    34,  # α31 Gln — P1-P4 floor H-bond network             (Nguyen 2017)
    56,  # α52 Arg — P-2 carbonyl; P1 main-chain nitrogen    (Kim 2004; Nguyen 2017)
    57,  # α53     — backbone CO to P1 NH; deleted in 43%    (Kim 2004)
    66,  # α62 Asn — P4 via water; P6 amide                  (Kim 2004)
    73,  # α69 Asn — P7 carbonyl; P8 ridge; P9 amide         (Kim 2004)
    80,  # α76 Arg — P9 region (β57 salt-bridge partner)     (Kim 2004)
]  # 10 positions, in GAPPED alignment column coordinates


# Loci whose absonly sequences are reduced to an explicit ABS position list
# (as opposed to being read directly from a Lenz ABSonly FASTA).
#
# Coordinate system differs by locus and follows the storage mode:
#   DPB1 (preserve_gaps=False) — sequential residue positions (mature numbering)
#                                in the degapped frame.
#   DPA1, DQA1 (preserve_gaps=True) — 1-based indices into the stored gapped
#                                alignment column string of the frame.
# For DPA1 the two coincide, because no allele has a gap at or below column 76.
# ABS positions always index the frame that starts at mature residue 1, never
# the exon 2 slice used by full mode (see _EXON2_MATURE).
_IMGT_ABS_POSITIONS: dict = {
    "DPB1": DPB1_ABS_POSITIONS,
    "DPA1": DPA1_ABS_POSITIONS,
    "DQA1": DQA1_ABS_POSITIONS,
}


def _parse_classii_imgt(locus: str, filepath: Path) -> dict:
    """
    Parse an IMGT class II _prot.txt alignment file.

    Supports DRB1, DQB1, DPB1, DQA1, and DPA1.
    Returns {two_field_allele: sequence} for every allele in IMGT. For DRB1
    and DQB1 the sequence is exon 2 itself. For DPB1, DQA1 and DPA1 it is the
    frame that starts at mature residue 1 (the ABS positions index this frame);
    load_all_sequences cuts full-mode sequences down to exon 2 with the slice
    recorded here in _EXON2_SLICE.
    Only the first 4-field allele mapping to a given 2-field prefix is kept.

    All loci use only blocks 0 and 1 to reconstruct exon 2.

    For DRB1 and DQB1 the IMGT mature protein includes a short N-terminal
    leader (exon-1-encoded) before the exon 2 sequence starts; this is stripped
    via the skip_real parameter (4 AA for DRB1, 7 AA for DQB1).
    """
    params   = _CLASSII_IMGT_PARAMS[locus]
    sig_pep  = params["sig_pep"]
    skip_real= params["skip_real"]
    overlap  = params["overlap"]
    target   = params["target"]
    b1_chars = params["b1_chars"]  # None → take all of block 2 up to target
    keep_gaps= params.get("preserve_gaps", False)

    with open(filepath, encoding="utf-8", errors="replace") as f:
        lines = f.readlines()

    block_starts = [i for i, l in enumerate(lines) if l.strip().startswith("Prot")]

    # Reference sequences for blocks 0 and 1 only
    refs = []
    for bs in block_starts[:2]:
        _, seq = _parse_imgt_line(lines[bs + 2])
        refs.append(seq)

    # Collect resolved gapped sequences for each allele, blocks 0 and 1
    block_data: list[dict] = [{}, {}]
    for bi in range(2):
        bs  = block_starts[bi]
        ref = refs[bi]
        end = block_starts[bi + 1] if bi + 1 < len(block_starts) else len(lines)
        for i in range(bs + 2, end):
            name, seq = _parse_imgt_line(lines[i])
            if name is None or not seq:
                continue
            if name not in block_data[bi]:
                block_data[bi][name] = _apply_diff(ref, seq)

    all_alleles = set(block_data[0]) | set(block_data[1])

    def _signal_cut_column(ref_row: str) -> int:
        """
        Alignment COLUMN at which exon 2 begins, counted on the block-0 reference.

        This must be computed once, on the reference, and then applied unchanged
        to every allele. Counting each allele's own real residues instead shifts
        the window for any allele carrying a gap or an unsequenced stretch inside
        the signal peptide: those alleles have fewer real residues before exon 2,
        so the count runs past the true start and the whole window slides along
        the protein. DPA1*03:05, for example, has six leading '.' columns and its
        window began at mature residue 7 (STYAMF... instead of IKADHV...), scoring
        HED 90.4 against DPA1*01:03 where the true value is ~2 - the same failure
        the class I parser avoids by projecting onto a fixed reference column set.
        """
        need = sig_pep + skip_real
        seen = 0
        for i, c in enumerate(ref_row):
            if c not in ".-":
                seen += 1
                if seen == need:
                    return i + 1
        return len(ref_row)

    cut = _signal_cut_column(refs[0])

    # In gap-preserving mode, work out how many alignment COLUMNS span `target`
    # real amino acids in the block-0 reference allele. Every allele is then
    # truncated to that same column count, so all alleles stay mutually aligned
    # regardless of their individual indel state.
    ref_b2 = refs[1][overlap:]
    if b1_chars is not None:
        ref_b2 = ref_b2[:b1_chars]
    ref_concat = refs[0][cut:] + ref_b2

    n_cols = None
    if keep_gaps:
        real = 0
        for i, c in enumerate(ref_concat):
            if c not in ".-":
                real += 1
                if real == target:
                    n_cols = i + 1
                    break
        if n_cols is None:
            n_cols = len(ref_concat)

    # Columns in which the block-0 REFERENCE carries a real residue, limited to
    # the `target` columns of the window. Degapped loci are projected onto this
    # fixed set rather than degapped allele by allele, for the same reason the
    # cut column is fixed: an allele with its own gap would otherwise pull in
    # residues from beyond the window end and sit out of register from that point
    # on. An allele that genuinely lacks a residue at one of these columns gets
    # '.', which hed() skips in both numerator and denominator.
    ref_cols = [i for i, c in enumerate(ref_concat) if c not in ".-"][:target]

    # Record where exon 2 sits in the stored frame (see _EXON2_MATURE). The frame
    # starts at mature residue 1 for these loci (skip_real must be 0), so the
    # k-th real residue of the reference frame is mature residue k. For a
    # gap-preserving locus the slice is taken in alignment columns, so every
    # allele is cut at the same columns whatever its own indel state.
    if locus in _EXON2_MATURE:
        if skip_real:
            raise ValueError(f"{locus}: the exon 2 slice assumes a frame starting "
                             f"at mature residue 1 (skip_real must be 0)")
        first, last = _EXON2_MATURE[locus]
        if keep_gaps:
            ref_frame = ref_concat[:n_cols]
            real_idx = [i for i, c in enumerate(ref_frame) if c not in ".-"]
        else:
            real_idx = list(range(len(ref_cols)))   # projected: index k-1 = mature k
        if last > len(real_idx):
            raise ValueError(f"{locus}: exon 2 ends at mature {last} but the frame "
                             f"holds only {len(real_idx)} residues (raise `target`)")
        _EXON2_SLICE[locus] = slice(real_idx[first - 1], real_idx[last - 1] + 1)

    result: dict = {}
    # Choose the representative allele for each 2-field key.
    #
    # Sort by field count DESCENDING then lexicographically ASCENDING. Preferring
    # more fields ensures e.g. DQA1*03:01:01:01 is stored rather than
    # DQA1*03:01:03: the 4-field allele has a full record across both blocks,
    # whereas some 3-field entries appear only in block 1 and would otherwise
    # inherit the reference sequence for block 0.
    #
    # The ascending secondary sort picks the canonical allele within a field
    # count. Sorting by raw string length instead selects the longest NAME, which
    # prefers arbitrary high-numbered subtypes and expression variants such as
    # null (N) alleles.
    for allele in sorted(all_alleles, key=lambda a: (-len(a.split(":")), a)):
        b1 = block_data[0].get(allele, refs[0])
        b2 = block_data[1].get(allele, refs[1])

        # Block 2 contribution (skip overlap, optionally limit to b1_chars gapped)
        b2_nonover = b2[overlap:]
        if b1_chars is not None:
            b2_nonover = b2_nonover[:b1_chars]

        combined = b1[cut:] + b2_nonover

        if keep_gaps:
            # Store in alignment-column coordinates; hed() ignores '.' columns.
            exon2 = combined[:n_cols]
            if len(exon2) < n_cols:
                continue
            if sum(1 for c in exon2 if c not in ".-") < target // 2:
                continue  # mostly gaps → partial/incomplete allele, skip
        else:
            # Project onto the reference column set (see ref_cols above).
            if len(ref_cols) < target:
                continue
            exon2 = "".join(
                combined[i] if i < len(combined) else "." for i in ref_cols
            )
            if sum(1 for c in exon2 if c not in ".-") < target // 2:
                continue  # mostly unsequenced → partial allele, skip

        two_field = ":".join(allele.split(":")[:2])
        if two_field not in result:
            result[two_field] = exon2

    return result


# ── Public API ─────────────────────────────────────────────────────────────

MODES = {
    "full": {
        "label": "Full peptide-binding domain (standard HED)",
        "short": "Exons 2+3 (class I, 181 AA) · Exon 2 (class II: DRB1/DQB1 89, DPB1 87, DQA1 82, DPA1 81 AA) · As in Pierini & Lenz 2018 and Chowell et al. 2019; matches HLA-HED and cHED",
        "class1_file": "HLA_ClassI_CWDonly.fas",
        "class2_file": "HLA_ClassII_CWDonly.fas",
    },
    "absonly": {
        "label": "Antigen-binding site (ABS) residues only",
        "short": "Class I: 32 AA (Bjorkman 1987) · DRB1/DQB1: 24 AA (Brown 1988), both from the ABS FASTAs of the Lenz granthamdist package · DPB1: 15 / DPA1: 9 AA (Dai 2010, Klobuch 2022) · DQA1: 10 AA (Kim 2004, Nguyen 2017)",
        "class1_file": "HLA_ClassI_CWDonly_ABSonly.fas",
        "class2_file": "HLA_ClassII_CWDonly_ABSonly.fas",
    },
}
DEFAULT_MODE = "full"


# Cross-check results recorded during load_all_sequences().
#
# Lenz CWD and IMGT must reconstruct the SAME sequence for any allele present in
# both catalogues. Lenz is the primary source, so the IMGT copy of a shared
# allele is normally discarded and never exercised - which is exactly how the
# class I overlap error stayed hidden: it only affected alleles absent from CWD,
# where there was nothing to compare against. Comparing the two reconstructions
# on their shared alleles tests the IMGT parser directly, and does so without
# pinning any release-specific sequence.
_CROSSCHECK: dict = {}


def _crosscheck_imgt_vs_lenz(mode: str, locus: str, lenz_seqs: dict, imgt_seqs: dict) -> None:
    """Record how well the IMGT reconstruction agrees with Lenz CWD."""
    shared = set(lenz_seqs) & set(imgt_seqs)
    if not shared:
        return
    mismatched = [a for a in shared if lenz_seqs[a] != imgt_seqs[a]]
    _CROSSCHECK.setdefault(mode, []).append(
        (locus, len(shared), len(mismatched), sorted(mismatched)[:3])
    )


def load_all_sequences(mode: str = DEFAULT_MODE) -> dict:
    """
    Load sequences for all eight HLA loci (A, B, C, DRB1, DQB1, DPB1, DQA1, DPA1).

    Parameters
    ----------
    mode : str
        'full'    — the full peptide-binding domain: the standard HED of
                    Pierini & Lenz 2018 and Chowell et al. 2019 (matches
                    HLA-HED and cHED).
                    Class I: 181 AA (exons 2+3). Class II: exon 2, i.e. the
                    codons encoded entirely by exon 2 — DRB1/DQB1 89 AA
                    (mature 6-94), DPB1 87 AA (6-92), DQA1 82 AA (6-87),
                    DPA1 81 AA (4-84).
                    Coverage: Lenz CWD FASTA as primary for all loci;
                    IMGT 3.64.0 as fallback for alleles absent from Lenz CWD
                    (class I rare alleles AND all non-CWD DRB1/DQB1 alleles).
        'absonly' — antigen-binding site (ABS) residues only.
                    Class I: 32 AA (Bjorkman 1987). Class II DRB1/DQB1: 24 AA
                    (Brown 1988). Both are read from the ABSonly FASTAs that the
                    Lenz granthamdist package supplies as an optional variant.
                    DPB1: 15 AA and DPA1: 9 AA, derived from the HLA-DP crystal
                    structures (Dai 2010, Klobuch 2022).
                    DQA1: 10 AA, derived from the HLA-DQ2 crystal structures
                    (Kim 2004, Nguyen 2017), since no Lenz ABSonly FASTA exists
                    for any of these three loci.
                    NOTE: this is NOT the method of Pierini & Lenz 2018 or
                    Chowell et al. 2019; both computed HED over the full
                    peptide-binding domain, i.e. full mode.
                    IMGT fallback is NOT applied in absonly mode for A, B, C,
                    DRB1 and DQB1: the Lenz ABSonly FASTAs cover only the CWD
                    catalogue, so other alleles of these loci return NA.

    Returns a nested dict: {locus: {two_field_allele: sequence_string}}
    """
    if mode not in MODES:
        raise ValueError(f"Unknown mode {mode!r}. Choose 'full' or 'absonly'.")

    cfg = MODES[mode]
    class1_seqs = _parse_lenz_fasta(_lenz_path(cfg["class1_file"]))
    class2_seqs = _parse_lenz_fasta(_lenz_path(cfg["class2_file"]))

    # DPB1, DQA1, DPA1 — parsed from IMGT into the frame that starts at mature
    # residue 1 (same parse in both modes); reduced below to the ABS positions
    # in absonly mode, or to exon 2 in full mode
    imgt_class2 = {}
    for locus in ("DPB1", "DQA1", "DPA1"):
        try:
            imgt_class2[locus] = _parse_classii_imgt(
                locus, _imgt_path(f"{locus}_prot.txt")
            )
        except FileNotFoundError:
            imgt_class2[locus] = {}

    # In absonly mode, reduce the IMGT-parsed loci that have a derived ABS
    # position list to just those residues. DPB1 (15) and DPA1 (9) come from
    # the HLA-DP structures (Dai 2010 PDB 3LQZ; Klobuch 2022 PDB 7T6I);
    # DQA1 (10) from the HLA-DQ2 structures (Kim 2004 PDB 1S9V;
    # Nguyen 2017 PDB 5KSU/5KSV). Each stored sequence becomes a short string
    # of contact residues, analogous to the Lenz 24-AA strings for DRB1/DQB1.
    # For gap-preserving loci the extracted string may itself contain a gap
    # character (e.g. DQA1 alpha-53, absent in 43% of alleles); hed() skips
    # those columns, so such pairs are simply compared over fewer positions.
    if mode == "absonly":
        for locus, positions in _IMGT_ABS_POSITIONS.items():
            idx = [p - 1 for p in positions]
            reduced = {}
            for two_field, seq in imgt_class2.get(locus, {}).items():
                abs_seq = "".join(seq[i] for i in idx if i < len(seq))
                if len(abs_seq) == len(positions):
                    reduced[two_field] = abs_seq
            imgt_class2[locus] = reduced

    # In full mode, cut DPB1, DQA1 and DPA1 from the frame down to the codons
    # encoded entirely by exon 2 (see _EXON2_MATURE). The ABS reduction above
    # works on the frame, so the ABS position lists are unaffected.
    if mode == "full":
        for locus in ("DPB1", "DQA1", "DPA1"):
            window = _EXON2_SLICE.get(locus)
            if window is not None:
                imgt_class2[locus] = {
                    two_field: seq[window]
                    for two_field, seq in imgt_class2[locus].items()
                }

    loci: dict = {
        "A": {}, "B": {}, "C": {},
        "DRB1": {}, "DQB1": {},
        "DPB1": imgt_class2["DPB1"],
        "DQA1": imgt_class2["DQA1"],
        "DPA1": imgt_class2["DPA1"],
    }

    # Class I: Lenz CWD as primary source
    for two_field, seq in class1_seqs.items():
        if two_field is None:
            continue
        locus = two_field.split("*")[0]
        if locus in ("A", "B", "C"):
            loci[locus][two_field] = seq

    # Class I full mode: IMGT fallback for rare alleles not in Lenz CWD
    if mode == "full":
        _CROSSCHECK[mode] = []
        for locus in ("A", "B", "C"):
            try:
                imgt_seqs = _parse_class1_imgt(locus, _imgt_path(f"{locus}_prot.txt"))
                _crosscheck_imgt_vs_lenz(mode, locus, loci[locus], imgt_seqs)
                for two_field, seq in imgt_seqs.items():
                    if two_field not in loci[locus]:   # never overwrite Lenz sequences
                        loci[locus][two_field] = seq
            except FileNotFoundError:
                pass

    # Class II DRB1 / DQB1: Lenz CWD as primary source (both modes)
    for two_field, seq in class2_seqs.items():
        if two_field is None:
            continue
        locus = two_field.split("*")[0]
        if locus in ("DRB1", "DQB1"):
            loci[locus][two_field] = seq

    # Class II DRB1 / DQB1 full mode: IMGT fallback for alleles absent from
    # the Lenz CWD catalogue (rare alleles, novel alleles post-CWD-v2).
    # Lenz CWD sequences are never overwritten — IMGT is additive only.
    # This is NOT applied in absonly mode: the Lenz ABSonly FASTAs supply ABS
    # strings only for CWD alleles, so other alleles return NA there.
    if mode == "full":
        for locus in ("DRB1", "DQB1"):
            try:
                imgt_seqs = _parse_classii_imgt(
                    locus, _imgt_path(f"{locus}_prot.txt")
                )
                _crosscheck_imgt_vs_lenz(mode, locus, loci[locus], imgt_seqs)
                for two_field, seq in imgt_seqs.items():
                    if two_field not in loci[locus]:   # never overwrite Lenz sequences
                        loci[locus][two_field] = seq
            except FileNotFoundError:
                pass

    return loci


# ── Startup integrity check ────────────────────────────────────────────────
#
# Reference sequences with independently known correct values, used to detect
# silent corruption of the IMGT parsing path (wrong signal-peptide length,
# wrong block overlap, stray characters at a block junction, or an IMGT release
# that changes the alignment layout).
#
# These are deliberately chosen to cover BOTH sources:
#   - Lenz CWD FASTA entries (DRB1, DQB1) — catch FASTA-side regressions.
#   - IMGT-parsed entries (DPB1, DQA1, DPA1) — catch parser-side regressions.
#     The IMGT ones are ABS strings from the alleles the crystal structures were
#     solved with, so they are checkable against the published papers.
#
# History: a trailing newline retained by _parse_imgt_line silently shifted every
# IMGT-derived sequence by one position from the first block junction onward.
# It went unnoticed because the only exact-match assertions covered Lenz-derived
# sequences, while IMGT-derived ones were merely length-checked. Hence this check.

_EXPECTED_SEQUENCES = {
    "full": {
        # Lenz CWD FASTA (primary source; must never be overwritten by IMGT)
        ("DRB1", "DRB1*01:01"): "RFLWQLKFECHFFNGTERVRLLERCIYNQEESVRFDSDVGEYRAVTELGRPDAEYWNSQKDLLEQRRAAVDTYCRHNYGVGESFTVQRR",
        ("DQB1", "DQB1*02:01"): "DFVYQFKGMCYFTNGTERVRLVSRSIYNREEIVRFDSDVGEFRAVTLLGLPAAEYWNSQKDILERKRAAVDRVCRHNYQLELRTTLQRR",
        # IMGT 3.64.0, parsed exon 2 (mature 6-92; translation of the codons
        # encoded entirely by exon 2 in DPB1_nuc.txt)
        ("DPB1", "DPB1*01:01"): "NYVYQGRQECYAFNGTQRFLERYIYNREEYARFDSDVGEFRAVTELGRPAAEYWNSQKDILEEKRAVPDRVCRHNYELDEAVTLQRR",
    },
    "absonly": {
        # Lenz CWD ABSonly FASTA
        ("DRB1", "DRB1*01:01"): "WLFECYSVYPYWKLQRAYHNVGSF",
        ("DQB1", "DQB1*03:01"): "YFATYYYAYPYWKLRTEVHNLERT",
        # ABS strings for the alleles the crystal structures were solved with.
        # DPB1*02:01 / DPA1*01:03  -> Dai et al. 2010, PDB 3LQZ
        # DPB1*01:01 / DPA1*02:01  -> Klobuch et al. 2022, PDB 7T6I
        # DQA1*05:01               -> Kim et al. 2004 (1S9V); Nguyen et al. 2017 (5KSU/5KSV)
        #
        # The two DPB1 strings are NOT circular: they were read off the deposited
        # coordinates (chain B of 3LQZ and 7T6I) at the 15 ABS positions, and the
        # residue at 14/15 positions for *02:01 and 11/15 for *01:01 is additionally
        # named in the published figures, with no disagreement. So this check pins
        # the ABS extraction to the structures rather than to the app's own output.
        ("DPB1", "DPB1*01:01"): "YQFEYAWEKVVHNLD",
        ("DPB1", "DPB1*02:01"): "FQFEYDWEEVMHNLG",
        ("DPA1", "DPA1*02:01"): "AQFSFNILR",
        ("DPA1", "DPA1*01:03"): "AMFSFNILR",
        ("DQA1", "DQA1*05:01"): "YNYHQR.NNR",   # '.' = the polymorphic alpha-53 deletion
    },
}


def verify_sequences(mode: str, loci: dict) -> list[str]:
    """
    Check a freshly loaded sequence set against known-correct reference values.

    Returns a list of human-readable problem descriptions; an empty list means
    everything matched. Never raises — the caller decides how to react.

    This is cheap (a handful of dict lookups) and runs once per process at
    import time, so it costs nothing per request.
    """
    problems: list[str] = []

    for (locus, allele), expected in _EXPECTED_SEQUENCES.get(mode, {}).items():
        got = loci.get(locus, {}).get(allele)
        if got is None:
            problems.append(
                f"{mode}/{locus}: reference allele {allele} is missing from the "
                f"loaded catalogue"
            )
        elif got != expected:
            problems.append(
                f"{mode}/{locus}: {allele} does not match its known sequence "
                f"(expected {expected!r}, got {got!r}) — the IMGT alignment layout "
                f"or parser parameters may have changed"
            )

    # Sanity: every locus should have loaded something.
    for locus in ("A", "B", "C", "DRB1", "DQB1", "DPB1", "DQA1", "DPA1"):
        if not loci.get(locus):
            problems.append(f"{mode}/{locus}: no sequences loaded at all")

    # Every sequence within a locus MUST be the same length.
    #
    # hed() compares position-by-position with zip(), which silently truncates to
    # the shorter of the two inputs. That is harmless for a single locus, but the
    # combined heterodimer scores concatenate an alpha and a beta sequence: if
    # lengths varied within a locus, the beta portion of one molecule would be
    # compared against the alpha portion of the other, with no error raised.
    # Uniform length is true by construction (every parser truncates to a fixed
    # target), but it is not otherwise enforced, so assert it here.
    for locus, seqs in loci.items():
        if not seqs:
            continue
        lengths = {len(s) for s in seqs.values()}
        if len(lengths) > 1:
            sample = sorted(lengths)[:5]
            problems.append(
                f"{mode}/{locus}: sequences have inconsistent lengths {sample} — "
                f"position alignment cannot be guaranteed, and the combined "
                f"heterodimer scores would be computed on misaligned sequences"
            )

    # IMGT vs Lenz cross-check for every locus that has both sources.
    # A mismatch means the IMGT parser is mis-assembling sequences, which would
    # corrupt exactly the fallback alleles that have nothing else to compare to.
    for locus, n_shared, n_bad, examples in _CROSSCHECK.get(mode, []):
        if n_bad:
            problems.append(
                f"{mode}/{locus}: IMGT reconstruction disagrees with Lenz CWD for "
                f"{n_bad}/{n_shared} shared alleles (e.g. {', '.join(examples)}) - "
                f"the IMGT block assembly parameters are wrong, so fallback "
                f"alleles will have corrupted sequences"
            )

    return problems


def get_sequence(sequences: dict, locus: str, allele_raw: str) -> str | None:
    """
    Look up the sequence for a given allele in a loaded sequences dict.

    Normalises the allele name, then looks it up.
    Returns None if the allele is missing or the name cannot be parsed.
    """
    two_field = normalise(allele_raw)
    if two_field is None:
        return None
    locus_seqs = sequences.get(locus, {})
    return locus_seqs.get(two_field)
