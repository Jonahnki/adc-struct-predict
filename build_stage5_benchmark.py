#!/usr/bin/env python3
"""
Stage 5 — AF3/OpenFold3 validation benchmark (query builder half).

Purpose
-------
Before trusting OpenFold3 predictions for the ADCs that have NO solved
structure (Stage 4's truly-unsolved set), check how well OpenFold3
reproduces structures we ALREADY know, by its own means: a known PDB
entry's deposited coordinates vs. what OpenFold3 predicts from the
same chains' sequences, folded from scratch. This is the standard
structure-prediction-benchmark logic (cf. CASP/AF2/AF3's own validation
practice) applied narrowly to this dataset's own class of complex
(antibody Fab : receptor antigen).

Sequence source for this stage, and why it's different from Stage 4
---------------------------------------------------------------------
Stage 4 (true prediction targets, no solved structure) had to source
antibody VH/VL sequences from ADCdb/patents, because there is no
ground-truth structure to pull them from.

Stage 5 is different: every benchmark target already has a solved PDB
structure (from Stage 3). So this script pulls each chain's sequence
DIRECTLY FROM THAT PDB FILE's own SEQRES records — not ADCdb, not
UniProt. This is strictly more correct for a validation benchmark:
it guarantees the exact construct/isoform/mutations actually present
in the crystal are what gets folded, so a mismatch between prediction
and ground truth can only be attributed to OpenFold3's folding, never
to a sequence discrepancy between two different sources. It also has
zero dependency on the ADCdb-ID-hunting work still in progress for
Stage 4's remaining antibodies.

What this script does
----------------------
1. Reads stage3_acquisition_log.csv (produced by run_stage3_fetch.py)
   to get, for every downloaded structure, its PDB ID and category
   (CONFIRMED = this ADC's own antibody; VALIDATION_PRIOR = same
   target, a different antibody — still useful for benchmarking
   OpenFold3's fold accuracy, just not this specific ADC's own Fab).
2. Parses each structure's local .pdb file's SEQRES records to get
   the exact amino-acid sequence of every chain, with NO external
   API call at all for this step (PDB SEQRES is part of the file).
3. Classifies each chain as HEAVY, LIGHT, or ANTIGEN by sequence
   length bands cross-checked against known Ig constant-domain
   C-terminal motifs (the same signal used in Stage 4's
   stage4_fetch_sequences.py, run in reverse: confirming a chain IS
   an Ig chain, not stripping a leader from one) -- never purely by
   chain-letter guesswork, since PDB chain IDs are assigned
   inconsistently across depositions.
4. Builds one OpenFold3 query JSON per structure (same schema as
   Stage 4), using the REAL sequences straight from the deposited
   structure.
5. Writes a benchmark manifest recording, per structure: PDB ID,
   chains used + role classification, sequence lengths, and the
   deposited resolution (already logged in Stage 3) as context for
   interpreting how "hard" a benchmark case it is (lower-resolution
   depositions have more coordinate uncertainty themselves).

What this script does NOT do
-----------------------------
It does not run OpenFold3, and it does not compute RMSD. Those
require the prediction output, which doesn't exist until you've run
`run_openfold predict` on a provisioned GPU. The comparison step
(superposing a predicted structure onto the deposited one and
computing RMSD/TM-score) is in compare_stage5_predictions.py, a
separate script meant to be run after predictions are back.

Input
-----
    stage3_acquisition_log.csv     from Stage 3
    stage3_structures/<PDB_ID>.pdb the actual downloaded files

Output
------
    stage5_queries/<pdb_id>.json        one OpenFold3 query per structure
    stage5_benchmark_manifest.csv       pdb_id, adc_name, target, category,
                                          chain roles, lengths, resolution,
                                          status
    stage5_chain_extraction_log/<pdb_id>.txt   raw SEQRES-derived sequences
                                          per chain, for manual spot-check

Usage
-----
    python3 build_stage5_benchmark.py
    python3 build_stage5_benchmark.py --in-dir /path --out-dir /path
"""

import argparse
import csv
import json
import re
import sys
from pathlib import Path

REQUIRED_FILES = ["stage3_acquisition_log.csv"]

# Three-letter -> one-letter amino acid code table, needed to decode
# PDB SEQRES records (which are written as 3-letter codes).
AA3TO1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M",  # selenomethionine, common crystallographic substitution
    "SEC": "C",  # selenocysteine
}

# Ig constant-domain C-terminal motifs. Two distinct, both-real
# families: a FULL-LENGTH heavy/light chain ends at the CH3/CL domain
# (e.g. "...QKSLSLSLGK"), while a Fab-FRAGMENT construct (the majority
# of what gets deposited in antibody:antigen co-crystal structures,
# including most of this pipeline's Stage 3 structures) is truncated
# after CH1/CL and ends differently (e.g. "...VDKKV" for CH1). Used
# only to RAISE classification confidence, never to gate it -- the
# N-terminal motif match (below) is the reliable signal; a chain that
# matches an N-terminal motif but no C-terminal motif is still a real
# antibody chain (MEDIUM confidence), just of unrecognized/truncated
# construct length, and is still used.
HEAVY_CTERM_MOTIFS = [
    "QKSLSLSLGK", "QKSLSLSPGK", "QKSLSLSPG", "SRWQEGNVFSCSVMHEALHNHYTQKSLSLS",  # full-length CH3
    "VDKKV", "VDKRV", "VDKTV", "AKTTPPSVY",  # Fab-fragment CH1 (hinge-proximal end)
]
LIGHT_CTERM_MOTIFS = [
    "VTKSFNRGEC", "SFNRGEC", "VEKTVAPTECS",  # full-length CL
    "EIKRTVAAPSVFIFPP", "EVKRTVAAPSVFIFPP", "RTVAAPSVFIF",  # Fab-fragment CL (kappa, C-terminal end before Cys)
]
# VH: human IGHV1-7 subgroup FR1 starts, PLUS common murine FR1
# starts -- several of this dataset's own benchmark structures (e.g.
# RCSB 7URX) are murine or chimeric Fabs, which this check must not
# miss just because it was built human-centrically at first. "EVKL"
# (confirmed in 7URX's real heavy chain) is a common murine start
# that the original human-only list didn't cover.
VH_NTERM_MOTIFS = ["EVQL", "QVQL", "QVTL", "QITL", "QMQL", "QLQL", "EVTL", "EVML", "QAQL", "QEQL",
                   "EVKL", "DVQL", "QIQL", "EVLL"]  # murine/chimeric FR1 starts
# VK (kappa): one 3-letter motif per human IGKV1-7 subgroup FR1 start.
# This list kept growing reactively as real data surfaced gaps (DVQ,
# then DIE) -- confirms enumerating exact strings is fragile, so this
# is deliberately the FULL documented set of human kappa subgroup
# starts, not just the ones seen in this dataset so far, to stop
# finding gaps one real structure at a time.
VK_NTERM_MOTIFS = ["DIQ", "DIE", "DIV", "DVV", "DVQ", "DVL", "EIV", "ETT", "AIQ", "AIR"]
# VL (lambda): human IGLV1-11 subgroup FR1 starts.
VL_LAMBDA_NTERM_MOTIFS = ["QSVLTQ", "QSALTQ", "QAVVTQ", "QPVLTQ", "SYELTQ", "QTVVTQ",
                          "NFMLTQ", "SSELTQ", "QAGLTQ", "SYVLTQ", "QLTQPP"]
VL_NTERM_MOTIFS = VK_NTERM_MOTIFS + VL_LAMBDA_NTERM_MOTIFS

MIN_FAB_VARIABLE_LEN = 95   # a bare VH/VL domain is usually >=100 aa
MAX_FAB_CHAIN_LEN = 260     # a Fab (VH+CH1, or VL+CL) heavy/light chain fragment is usually <=230 aa
MAX_FULL_IGG_HEAVY_LEN = 460  # a full-length IgG heavy chain is ~440-450 aa
MAX_FULL_IGG_LIGHT_LEN = 230  # a full-length kappa/lambda light chain is ~211-220 aa


def find_input_dir(explicit_dir):
    candidates = []
    if explicit_dir:
        candidates.append(Path(explicit_dir))
    candidates.append(Path.cwd())
    candidates.append(Path(__file__).parent)
    for d in candidates:
        if all((d / f).exists() for f in REQUIRED_FILES):
            return d
    print("ERROR: could not find Stage 3 output files.\n", file=sys.stderr)
    print("Required:", REQUIRED_FILES, file=sys.stderr)
    print("Checked:", [str(d) for d in candidates], file=sys.stderr)
    sys.exit(1)


def slugify(name):
    return re.sub(r"[^a-zA-Z0-9]+", "_", name).strip("_").lower()


def parse_seqres(pdb_path):
    """Parse SEQRES records from a PDB file. Returns {chain_id: sequence}.

    SEQRES format (fixed-width, PDB spec):
      Columns 1-6:  "SEQRES"
      Columns 8-10: serial number
      Column 12:    chain ID
      Columns 14-17: number of residues in chain
      Columns 20-70: residue names (3-letter codes, up to 13 per line)

    This parses the file directly -- no external tool, no network
    call. Works for the standard PDB-format files Stage 3 downloaded
    from files.rcsb.org.
    """
    chains = {}  # chain_id -> list of 3-letter codes, in file order
    chain_order = []
    with open(pdb_path) as f:
        for line in f:
            if not line.startswith("SEQRES"):
                continue
            chain_id = line[11].strip()
            residues = line[19:70].split()
            if chain_id not in chains:
                chains[chain_id] = []
                chain_order.append(chain_id)
            chains[chain_id].extend(residues)

    sequences = {}
    unknown_codes = set()
    for chain_id in chain_order:
        letters = []
        for code in chains[chain_id]:
            aa = AA3TO1.get(code)
            if aa is None:
                letters.append("X")
                unknown_codes.add(code)
            else:
                letters.append(aa)
        sequences[chain_id] = "".join(letters)
    return sequences, unknown_codes


# Two DISTINCT real N-terminal artifacts observed in this pipeline's
# own deposited structures, confirmed by inspecting actual SEQRES
# output (not guessed), which is why they get two different windows
# rather than one knob stretched to cover both:
#
# 1. Short cloning/cleavage-site artifacts (1-2 extra residues), e.g.
#    RCSB 9VL2's light chain "TDIQMTQSPSS..." and RCSB 7O52's heavy
#    chain "TGQVQLQQSGPG...". NTERM_SEARCH_WINDOW=5 is generous for
#    this but still tight enough that a 3-4 letter motif can't
#    plausibly turn up there by chance in an unrelated chain.
#
# 2. Genuine, uncleaved signal (leader) peptides (~18-22 residues,
#    hydrophobic-rich), e.g. RCSB 7URX's light chain
#    "MGWSCIILFLVATATGVHS|DIELTQSPKF..." and 7XQ8's heavy chain
#    "MEFGLSWLFLVAILKGVQC|QVQLVQSGGQ..." -- the exact same phenomenon
#    already handled for Stage 4's ADCdb sequences. Searching a wide
#    window for this WITHOUT a safeguard would risk a false match
#    (e.g. 'DIQ' turning up by chance within 25 residues of an
#    unrelated chain's start), so a motif found beyond
#    NTERM_SEARCH_WINDOW is only accepted if the skipped leading
#    residues look like a real signal peptide: short, and enriched in
#    the hydrophobic/small residues (L,V,I,F,M,A,G,W,C) that
#    characterize Ig leader sequences, rather than just text that
#    happens to contain the motif string.
# 3. A COMPOUND construct artifact: signal peptide + epitope tag +
#    linker, all before the real Ig motif. Confirmed in RCSB 7XQ8's
#    light chain: "MVLQTQVFISLLLWISGAYGGS|DYKDDDDK|GSPGDEVDAG|EIVLTQSPGT..."
#    -- a 22aa signal peptide, then the FLAG epitope tag DYKDDDDK (a
#    fixed, unambiguous 8-residue sequence used specifically as a
#    purification/detection tag in recombinant constructs -- never
#    occurs by chance), then a short GS-rich linker, for 40 residues
#    total before the real motif -- beyond SIGNAL_PEPTIDE_MAX_LEN.
#    Rather than stretch that cap for everyone (which would weaken
#    the false-positive guard generic hydrophobic-leader matching
#    relies on), a recognized tag is detected and stripped as its
#    own, separate, high-confidence step FIRST: finding the literal
#    FLAG sequence is unambiguous regardless of how long the total
#    leader is, so it doesn't need the generic heuristic's length cap.
KNOWN_EPITOPE_TAGS = {
    "DYKDDDDK": "FLAG",
    "YPYDVPDYA": "HA",
    "EQKLISEEDL": "Myc",
}
# After stripping a recognized tag, allow a short linker (commonly
# Gly/Ser-rich, or just a few residues) before the real Ig motif.
POST_TAG_LINKER_MAX_LEN = 15

NTERM_SEARCH_WINDOW = 5
SIGNAL_PEPTIDE_MAX_LEN = 30
SIGNAL_PEPTIDE_HYDROPHOBIC = set("LVIFMAGWC")
SIGNAL_PEPTIDE_MIN_HYDROPHOBIC_FRACTION = 0.5


def _looks_like_signal_peptide(leader, strict=False):
    """strict=True (used when the motif that follows is only 3
    characters, and so needs a more convincing leader before being
    trusted) requires a leader in the classic Ig signal-peptide
    length range (18-26 aa) and a higher hydrophobic fraction, rather
    than accepting any short hydrophobic-ish stretch."""
    if not leader:
        return False
    if strict:
        if not (18 <= len(leader) <= 26):
            return False
        min_frac = 0.65
    else:
        if len(leader) > SIGNAL_PEPTIDE_MAX_LEN:
            return False
        min_frac = SIGNAL_PEPTIDE_MIN_HYDROPHOBIC_FRACTION
    hydrophobic_frac = sum(1 for c in leader if c in SIGNAL_PEPTIDE_HYDROPHOBIC) / len(leader)
    return hydrophobic_frac >= min_frac


def _strip_known_tag_prefix(seq):
    """If a known epitope tag (FLAG, HA, Myc, ...) is found within a
    plausible leading region (allowing for a signal peptide before
    it), return (seq_with_tag_and_short_linker_removed, description).
    Otherwise returns (seq, None) unchanged. Searching for the exact
    tag sequence is safe regardless of how far into the chain it
    sits, since these are fixed, unambiguous 8-10 residue sequences
    that don't occur in real antibody/antigen sequences by chance --
    unlike the generic signal-peptide heuristic, this needs no
    hydrophobicity/length gate of its own."""
    search_region = seq[:SIGNAL_PEPTIDE_MAX_LEN + 15]  # signal peptide + tag itself
    for tag_seq, tag_name in KNOWN_EPITOPE_TAGS.items():
        idx = search_region.find(tag_seq)
        if idx == -1:
            continue
        after_tag = idx + len(tag_seq)
        # Allow a short linker after the tag before the real sequence
        # resumes; don't assume where exactly the motif starts here,
        # just mark where the tag+linker region ENDS so the normal
        # motif search (which still applies afterward) has a cleaner
        # starting point.
        return seq[after_tag:], f"{tag_name} tag at offset {idx} (+{len(tag_seq)} aa)", after_tag
    return seq, None, 0


def classify_chain(chain_id, seq, ab_synonyms_lower):
    """Classify a chain as HEAVY, LIGHT, or ANTIGEN/OTHER.

    Returns (role, confidence_note, clean_sequence) -- clean_sequence
    has any detected leading artifact/signal-peptide/epitope-tag
    ALREADY stripped, so callers should use it (not the original seq)
    for anything downstream (the OpenFold3 query, length reporting, etc.).
    """
    n = len(seq)

    # Pre-pass: strip a recognized epitope tag (+ short linker) FIRST,
    # before the normal motif search, so a compound signal-peptide +
    # tag + linker construct (confirmed in RCSB 7XQ8's light chain)
    # doesn't need the generic signal-peptide heuristic to cover a
    # longer total leader than it safely should.
    after_tag_seq, tag_desc, _tag_strip_len = _strip_known_tag_prefix(seq)
    search_seq = after_tag_seq if tag_desc else seq

    wide_window = search_seq[:SIGNAL_PEPTIDE_MAX_LEN + 10]

    def find_nterm(motifs):
        # Pass 0: if a known tag was already confidently matched
        # (an unambiguous fixed sequence, not a heuristic), the
        # residues between the tag and the real motif are a LINKER,
        # not a signal peptide -- accept it on length alone
        # (POST_TAG_LINKER_MAX_LEN), without re-justifying it through
        # the hydrophobicity heuristic that exists for the different,
        # untagged signal-peptide case. The tag match is already the
        # confidence signal here.
        if tag_desc:
            for m in motifs:
                idx = wide_window.find(m)
                if idx != -1 and idx <= POST_TAG_LINKER_MAX_LEN:
                    return m, idx, False
        # Pass 1: short-artifact window (always accepted, no extra
        # check) -- safe even for short 3-letter motifs, since so
        # little sequence precedes position <=5 that a chance match
        # is very unlikely.
        for m in motifs:
            idx = wide_window.find(m)
            if idx != -1 and idx <= NTERM_SEARCH_WINDOW:
                return m, idx, False
        # Pass 2: wider window (real signal-peptide range). A bare
        # 3-letter motif (DIQ, DIE, DIV, ...) is common enough by
        # chance that accepting it this deep needs a correspondingly
        # STRICTER signal-peptide check than pass 1 needs -- see
        # _looks_like_signal_peptide()'s min_len/hydrophobic-fraction
        # arguments below: short motifs demand a tighter, more
        # classically "textbook" signal peptide (18-26 aa, strongly
        # hydrophobic) before being trusted this far from position 0.
        for m in motifs:
            idx = wide_window.find(m)
            if idx != -1 and NTERM_SEARCH_WINDOW < idx <= SIGNAL_PEPTIDE_MAX_LEN:
                strict = len(m) < 4
                if _looks_like_signal_peptide(wide_window[:idx], strict=strict):
                    return m, idx, True
        return None, None, False

    heavy_motif, heavy_offset, heavy_is_signal = find_nterm(VH_NTERM_MOTIFS)
    light_motif, light_offset, light_is_signal = find_nterm(VL_NTERM_MOTIFS)
    has_heavy_cterm = any(seq.endswith(m) or m in seq[-40:] for m in HEAVY_CTERM_MOTIFS)
    has_light_cterm = any(seq.endswith(m) or m in seq[-30:] for m in LIGHT_CTERM_MOTIFS)

    def offset_note(off, is_signal):
        notes = []
        if tag_desc:
            notes.append(f"stripped {tag_desc}")
        if off:
            kind = "signal peptide" if is_signal else "leading residue(s)"
            notes.append(f"stripped {off} aa {kind} (post-tag) before motif")
        return (", " + "; ".join(notes)) if notes else ""

    # IMPORTANT: clean_seq accounts for BOTH strips -- the tag/linker
    # prefix removed up front, plus whatever the normal motif search
    # additionally found in what's left -- since classification and
    # the sequence actually used downstream (the OpenFold3 query) must
    # agree, or a chain could be correctly LABELED heavy/light while
    # still being FOLDED with construct artifacts still attached,
    # silently reintroducing exactly the corruption this exists to prevent.
    if heavy_motif and n >= MIN_FAB_VARIABLE_LEN:
        confidence = "HIGH (N-term Ig heavy motif + constant-domain C-term)" if has_heavy_cterm \
            else "MEDIUM (N-term Ig heavy motif only, likely Fab/VH-only fragment)"
        clean_seq = search_seq[heavy_offset:] if heavy_offset else search_seq
        return "HEAVY", confidence + offset_note(heavy_offset, heavy_is_signal), clean_seq

    if light_motif and n >= MIN_FAB_VARIABLE_LEN:
        confidence = "HIGH (N-term Ig light motif + constant-domain C-term)" if has_light_cterm \
            else "MEDIUM (N-term Ig light motif only, likely Fab/VL-only fragment)"
        clean_seq = search_seq[light_offset:] if light_offset else search_seq
        return "LIGHT", confidence + offset_note(light_offset, light_is_signal), clean_seq

    # No motif matched even after a tag strip attempt -- return the
    # ORIGINAL seq unchanged (never the partially-stripped search_seq),
    # since this chain is being classified as non-Ig and any "stripping"
    # attempted on it was speculative, not confirmed by a real match.
    return "ANTIGEN_OR_OTHER", f"no Ig heavy/light N-terminal motif matched ({n} aa)", seq


def build_query_json(pdb_id, heavy_seq, light_seq, antigen_chains, label):
    # Schema corrected against the actually-installed OpenFold3's real
    # Pydantic model (openfold3/projects/of3_all_atom/config/
    # inference_query_format.py) and its own example
    # (examples/example_inference_inputs/query_multimer.json), discovered
    # ONLY after a live --query-json dry run on the GPU instance rejected
    # the original schema with 9 pydantic "extra_forbidden" errors. Two
    # real bugs, not stylistic: (1) chain_ids must be a LIST (e.g. ["H"]),
    # a bare string silently was NOT what the schema wants even though it
    # didn't error at write time; (2) use_msas/use_main_msas/
    # use_paired_msas do not exist on the per-chain Chain model AT ALL --
    # they are Query-level fields (openfold3/.../inference_query_format.py
    # class Query) that already default to True, so they're simply
    # dropped here rather than moved, since the defaults already give the
    # behavior these were trying to request.
    chains = []
    if heavy_seq:
        chains.append({
            "molecule_type": "protein", "chain_ids": ["H"], "sequence": heavy_seq,
            "description": f"{pdb_id} - heavy chain (from deposited SEQRES)",
        })
    if light_seq:
        chains.append({
            "molecule_type": "protein", "chain_ids": ["L"], "sequence": light_seq,
            "description": f"{pdb_id} - light chain (from deposited SEQRES)",
        })
    for i, (chain_id, seq) in enumerate(antigen_chains):
        tag = "T" if i == 0 else f"T{i+1}"
        chains.append({
            "molecule_type": "protein", "chain_ids": [tag], "sequence": seq,
            "description": f"{pdb_id} chain {chain_id} - antigen/other (from deposited SEQRES): {label}",
        })
    query_name = slugify(pdb_id)
    return query_name, {"queries": {query_name: {"chains": chains}}}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in-dir", default=None)
    ap.add_argument("--out-dir", default=None)
    args = ap.parse_args()

    in_dir = find_input_dir(args.in_dir)
    out_dir = Path(args.out_dir) if args.out_dir else in_dir
    queries_dir = out_dir / "stage5_queries"
    queries_dir.mkdir(exist_ok=True, parents=True)
    extraction_log_dir = out_dir / "stage5_chain_extraction_log"
    extraction_log_dir.mkdir(exist_ok=True, parents=True)

    with open(in_dir / "stage3_acquisition_log.csv") as f:
        rows = list(csv.DictReader(f))

    # De-duplicate by PDB ID: several ADCs can share the same solved
    # structure (e.g. Kadcyla and Enhertu both point to 8PWH). One
    # benchmark query per unique structure is enough.
    seen_pdb_ids = {}
    for row in rows:
        pdb_id = row.get("pdb_id", "").strip()
        if not pdb_id:
            continue  # e.g. the SGN-B6A row with HTTP 404 download_error
        seen_pdb_ids.setdefault(pdb_id, []).append(row)

    manifest_rows = []

    for pdb_id, rows_for_pdb in sorted(seen_pdb_ids.items()):
        first_row = rows_for_pdb[0]
        adc_names = "; ".join(sorted(set(r["adc_name"] for r in rows_for_pdb)))
        categories = "; ".join(sorted(set(r["category"] for r in rows_for_pdb)))
        pdb_path_str = first_row.get("download_path", "").strip()

        if not pdb_path_str:
            manifest_rows.append({
                "pdb_id": pdb_id, "adc_names": adc_names, "category": categories,
                "resolution_A": first_row.get("resolution_A", ""), "chains_used": "",
                "status": "SKIPPED — no local download_path recorded (download failed in Stage 3)",
            })
            continue

        pdb_path = Path(pdb_path_str)
        if not pdb_path.exists():
            # Fall back to looking for it relative to in_dir, in case
            # this is being run on a different machine/path than Stage 3.
            fallback = in_dir / "stage3_structures" / f"{pdb_id}.pdb"
            pdb_path = fallback if fallback.exists() else pdb_path

        if not pdb_path.exists():
            manifest_rows.append({
                "pdb_id": pdb_id, "adc_names": adc_names, "category": categories,
                "resolution_A": first_row.get("resolution_A", ""), "chains_used": "",
                "status": f"SKIPPED — PDB file not found at {pdb_path_str} "
                          f"or {in_dir / 'stage3_structures' / (pdb_id + '.pdb')}",
            })
            continue

        try:
            chain_seqs, unknown_codes = parse_seqres(pdb_path)
        except Exception as exc:
            manifest_rows.append({
                "pdb_id": pdb_id, "adc_names": adc_names, "category": categories,
                "resolution_A": first_row.get("resolution_A", ""), "chains_used": "",
                "status": f"SKIPPED — SEQRES parse error: {exc}",
            })
            continue

        if not chain_seqs:
            manifest_rows.append({
                "pdb_id": pdb_id, "adc_names": adc_names, "category": categories,
                "resolution_A": first_row.get("resolution_A", ""), "chains_used": "",
                "status": "SKIPPED — no SEQRES records found in file (unusual for an X-ray/cryo-EM deposition; "
                          "check whether this is actually a valid PDB-format file)",
            })
            continue

        log_lines = [f"PDB {pdb_id} — chains extracted from SEQRES:\n"]
        heavy_seq, light_seq = None, None
        heavy_chain_id, light_chain_id = None, None
        antigen_chains = []
        role_notes = []

        for chain_id, raw_seq in chain_seqs.items():
            role, note, clean_seq = classify_chain(chain_id, raw_seq, [])
            stripped_n = len(raw_seq) - len(clean_seq)
            role_notes.append(
                f"  chain {chain_id}: {role} ({len(clean_seq)} aa"
                f"{f', {stripped_n} aa stripped from {len(raw_seq)} aa raw' if stripped_n else ''}) — {note}"
            )
            log_lines.append(f">{pdb_id}_{chain_id} [{role}, {len(clean_seq)} aa, {note}]\n{clean_seq}\n")

            # IMPORTANT: use clean_seq (leader/artifact already
            # stripped) for everything downstream, never raw_seq --
            # see classify_chain()'s docstring for why this matters.
            if role == "HEAVY" and heavy_seq is None:
                heavy_seq, heavy_chain_id = clean_seq, chain_id
            elif role == "LIGHT" and light_seq is None:
                light_seq, light_chain_id = clean_seq, chain_id
            elif role == "ANTIGEN_OR_OTHER":
                # Skip obvious non-protein/very short junk (e.g. a
                # crystallographic peptide tag) below MIN threshold.
                if len(clean_seq) >= 15:
                    antigen_chains.append((chain_id, clean_seq))

        (extraction_log_dir / f"{pdb_id}.txt").write_text("\n".join(log_lines))

        if unknown_codes:
            role_notes.append(f"  NOTE: unrecognized residue codes mapped to 'X': {sorted(unknown_codes)}")

        if not heavy_seq and not light_seq:
            manifest_rows.append({
                "pdb_id": pdb_id, "adc_names": adc_names, "category": categories,
                "resolution_A": first_row.get("resolution_A", ""), "chains_used": "",
                "status": "NO_AB_CHAIN_CLASSIFIED — no chain matched an Ig heavy/light N-terminal motif; "
                          f"see {pdb_id}.txt and classify by hand. Chain roles found: "
                          + " | ".join(role_notes),
            })
            print(f"[{pdb_id}] NO ANTIBODY CHAIN CLASSIFIED — see {extraction_log_dir / (pdb_id + '.txt')}",
                  file=sys.stderr)
            continue

        label = f"target for {adc_names}"
        query_name, query_json = build_query_json(pdb_id, heavy_seq, light_seq, antigen_chains, label)
        out_path = queries_dir / f"{query_name}.json"
        out_path.write_text(json.dumps(query_json, indent=2))

        chains_used = []
        if heavy_seq:
            chains_used.append(f"H=chain_{heavy_chain_id}({len(heavy_seq)}aa)")
        if light_seq:
            chains_used.append(f"L=chain_{light_chain_id}({len(light_seq)}aa)")
        for i, (cid, seq) in enumerate(antigen_chains):
            chains_used.append(f"antigen_chain_{cid}({len(seq)}aa)")

        manifest_rows.append({
            "pdb_id": pdb_id, "adc_names": adc_names, "category": categories,
            "resolution_A": first_row.get("resolution_A", ""),
            "chains_used": "; ".join(chains_used),
            "status": f"READY — wrote {out_path.name}. Role detail: " + " | ".join(role_notes),
        })
        print(f"[{pdb_id}] -> {out_path} ({'; '.join(chains_used)})")

    manifest_path = out_dir / "stage5_benchmark_manifest.csv"
    with open(manifest_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=["pdb_id", "adc_names", "category", "resolution_A", "chains_used", "status"])
        writer.writeheader()
        writer.writerows(manifest_rows)

    n_ready = sum(1 for r in manifest_rows if r["status"].startswith("READY"))
    print(f"\nWrote {manifest_path}")
    print(f"Query files in: {queries_dir}")
    print(f"Chain-extraction logs in: {extraction_log_dir}")
    print(f"\nSummary: {n_ready} of {len(manifest_rows)} unique structures ready for OpenFold3 benchmarking")
    print("\nNEXT: run OpenFold3 on each stage5_queries/*.json, then use "
          "compare_stage5_predictions.py to superpose predictions onto the "
          "original deposited coordinates and compute RMSD.")


if __name__ == "__main__":
    main()
