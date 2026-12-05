#!/usr/bin/env python3
"""
Stage 5 — AF3/OpenFold3 validation benchmark (comparison half).

Run this AFTER you have OpenFold3 predictions back for the
stage5_queries/*.json files build_stage5_benchmark.py produced.

What it does
------------
For each benchmarked structure, superposes the predicted heavy-chain
coordinates onto the deposited (ground-truth) heavy-chain coordinates
using a Kabsch alignment on C-alpha atoms, then reports:
  - heavy-chain C-alpha RMSD after superposition
  - light-chain C-alpha RMSD using THE SAME transform (i.e. without
    re-fitting on the light chain) -- this is the number that actually
    matters for your manuscript's claim: it tells you whether
    OpenFold3 gets the Fab's relative VH:VL orientation right, not
    just whether it can fold each chain well in isolation.
  - antigen-chain C-alpha RMSD using the same transform, if an antigen
    chain was present -- tells you whether the predicted epitope
    position/orientation is usable for your descriptor-extraction
    steps (SASA, interface area, etc. in Stage 7), which is the
    actual thing this benchmark needs to validate for your purposes.

This uses only Biopython (a standard, widely-used, citable
structural-bioinformatics package) for PDB parsing and Kabsch
superposition -- no network calls, nothing to extract from a web
page, nothing an LLM has to transcribe. Install if needed:
    pip install biopython

Why light/antigen RMSD under the HEAVY-chain transform specifically
---------------------------------------------------------------------
Aligning each chain independently (fit heavy to heavy, separately fit
light to light) would tell you only "can it fold a VH domain" and
"can it fold a VL domain" -- useful, but not what you actually need.
Your manuscript's descriptors (Stage 7) depend on the PREDICTED
COMPLEX's relative geometry: how VH sits against VL, and how the Fab
sits against the antigen. Re-fitting separately would hide a
real failure mode (correct individual domains, wrong packing/
orientation between them) that would corrupt every downstream
descriptor. Superposing once on the heavy chain and then measuring
everything else under that SAME rigid-body transform is the
correct test of whether the whole predicted complex is usable, not
just whether each piece folds.

Usage
-----
    python3 compare_stage5_predictions.py \\
        --deposited-pdb stage3_structures/8PWH.pdb \\
        --predicted-pdb path/to/openfold3_output/8pwh/predicted.pdb \\
        --heavy-chain-id H --light-chain-id L

    Or run over everything in stage5_benchmark_manifest.csv at once:
    python3 compare_stage5_predictions.py --batch \\
        --predictions-dir path/to/openfold3_outputs/ \\
        --manifest stage5_benchmark_manifest.csv

Output
------
    stage5_rmsd_report.csv   pdb_id, heavy_rmsd_A, light_rmsd_A,
                               antigen_rmsd_A, n_heavy_ca, n_light_ca,
                               n_antigen_ca, notes
"""

import argparse
import csv
import json
import re
import sys
from pathlib import Path

try:
    import numpy as np
except ImportError:
    print("ERROR: this script requires numpy. Install with: pip install numpy", file=sys.stderr)
    sys.exit(1)

try:
    from Bio.PDB import MMCIFParser, PDBParser
except ImportError:
    print("ERROR: this script requires biopython. Install with: pip install biopython", file=sys.stderr)
    sys.exit(1)

# Format auto-detection by extension, added after a real OpenFold3 run
# on the GPU instance confirmed its default output is .cif, not .pdb --
# Bio.PDB.PDBParser alone cannot read mmCIF at all (it would error or
# silently mis-parse, not gracefully degrade), so a predicted/*.cif
# path from a real prediction run would have failed here even though
# the docstring previously (incorrectly) claimed this was already
# "PDB/mmCIF-like". Deposited Stage 3 structures stay .pdb (downloaded
# that way in Stage 3); predicted OpenFold3 output is .cif by default
# (or .pdb if the run used structure_format: pdb in runner.yml) -- this
# function now handles either, picked by the file's own suffix, so no
# format needs to be guessed or hardcoded by the caller.
CIF_SUFFIXES = {".cif", ".mmcif"}


def get_ca_coords(pdb_path, chain_id):
    """Returns (ordered list of residue numbers, Nx3 numpy array of
    C-alpha coordinates) for one chain of a PDB or mmCIF structure
    file (format auto-detected from the file extension -- see
    CIF_SUFFIXES comment above), using Biopython so this handles
    real-world structure-file quirks (altlocs, insertion codes, HETATM
    waters mixed in, etc.) rather than a hand-rolled fixed-width parser
    like Stage 5's SEQRES-only reader -- here we need actual 3D
    coordinates, not just sequence, so the fuller parser is the right
    tool."""
    parser = MMCIFParser(QUIET=True) if pdb_path.suffix.lower() in CIF_SUFFIXES else PDBParser(QUIET=True)
    structure = parser.get_structure(pdb_path.stem, str(pdb_path))
    model = next(iter(structure))  # first model (asymmetric unit / first NMR model)

    if chain_id not in model:
        available = [c.id for c in model]
        raise KeyError(f"chain '{chain_id}' not found in {pdb_path.name}; available chains: {available}")

    chain = model[chain_id]
    res_numbers, coords = [], []
    for residue in chain:
        if "CA" in residue and residue.id[0] == " ":  # standard residue, not a HETATM/water
            res_numbers.append(residue.id[1])
            coords.append(residue["CA"].get_coord())
    return res_numbers, np.array(coords)


def kabsch_superpose(mobile, reference):
    """Standard Kabsch algorithm: returns (R, t, rmsd) such that
    mobile @ R + t best superposes onto reference (both Nx3, same N,
    same point correspondence/order assumed)."""
    assert mobile.shape == reference.shape, (
        f"coordinate count mismatch: {mobile.shape[0]} vs {reference.shape[0]} "
        f"-- predicted and deposited chains must have the same number of "
        f"matched C-alpha atoms for a valid superposition; see --min-overlap "
        f"handling in align_chains()"
    )
    mobile_centroid = mobile.mean(axis=0)
    ref_centroid = reference.mean(axis=0)
    mobile_c = mobile - mobile_centroid
    ref_c = reference - ref_centroid

    H = mobile_c.T @ ref_c
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1, 1, d])
    R = Vt.T @ D @ U.T

    mobile_aligned = (R @ mobile_c.T).T + ref_centroid
    rmsd = float(np.sqrt(np.mean(np.sum((mobile_aligned - reference) ** 2, axis=1))))
    return R, mobile_centroid, ref_centroid, rmsd


def apply_transform(coords, R, mobile_centroid, ref_centroid):
    return (R @ (coords - mobile_centroid).T).T + ref_centroid


def align_chains(deposited_pdb, predicted_pdb, heavy_chain_id, light_chain_id=None, antigen_chain_id=None,
                  predicted_heavy_id="H", predicted_light_id="L", predicted_antigen_id="T"):
    """Fits on the heavy chain, then reports RMSD for light/antigen
    chains under that SAME transform (see module docstring for why).
    Returns a dict of results."""
    results = {"pdb_id": deposited_pdb.stem}

    dep_nums_h, dep_h = get_ca_coords(deposited_pdb, heavy_chain_id)
    pred_nums_h, pred_h = get_ca_coords(predicted_pdb, predicted_heavy_id)

    n = min(len(dep_h), len(pred_h))
    if n < 20:
        results["notes"] = f"TOO_FEW_CA_ATOMS_TO_ALIGN (deposited={len(dep_h)}, predicted={len(pred_h)})"
        return results
    if len(dep_h) != len(pred_h):
        results.setdefault("notes", "")
        results["notes"] += (f" WARNING: heavy chain length mismatch "
                              f"(deposited={len(dep_h)} CA, predicted={len(pred_h)} CA) "
                              f"-- truncated both to first {n} residues for alignment; "
                              f"a real length mismatch usually means a different construct "
                              f"boundary (full-length vs Fab) was used for prediction than "
                              f"was deposited -- VERIFY the query sequence matches the "
                              f"deposited construct before trusting this RMSD.")

    R, mobile_c, ref_c, heavy_rmsd = kabsch_superpose(pred_h[:n], dep_h[:n])
    results["heavy_rmsd_A"] = round(heavy_rmsd, 3)
    results["n_heavy_ca"] = n

    if light_chain_id:
        try:
            dep_nums_l, dep_l = get_ca_coords(deposited_pdb, light_chain_id)
            _, pred_l = get_ca_coords(predicted_pdb, predicted_light_id)
            nl = min(len(dep_l), len(pred_l))
            pred_l_aligned = apply_transform(pred_l[:nl], R, mobile_c, ref_c)
            light_rmsd = float(np.sqrt(np.mean(np.sum((pred_l_aligned - dep_l[:nl]) ** 2, axis=1))))
            results["light_rmsd_A"] = round(light_rmsd, 3)
            results["n_light_ca"] = nl
        except KeyError as exc:
            results.setdefault("notes", "")
            results["notes"] += f" LIGHT_CHAIN_LOOKUP_FAILED: {exc}"

    if antigen_chain_id:
        try:
            dep_nums_a, dep_a = get_ca_coords(deposited_pdb, antigen_chain_id)
            _, pred_a = get_ca_coords(predicted_pdb, predicted_antigen_id)
            na = min(len(dep_a), len(pred_a))
            pred_a_aligned = apply_transform(pred_a[:na], R, mobile_c, ref_c)
            antigen_rmsd = float(np.sqrt(np.mean(np.sum((pred_a_aligned - dep_a[:na]) ** 2, axis=1))))
            results["antigen_rmsd_A"] = round(antigen_rmsd, 3)
            results["n_antigen_ca"] = na
        except KeyError as exc:
            results.setdefault("notes", "")
            results["notes"] += f" ANTIGEN_CHAIN_LOOKUP_FAILED: {exc}"

    return results


def find_best_sample_cif(prediction_dir):
    """Given a query's OpenFold3 output directory (e.g.
    openfold3_output/13ha/), find the single best-ranked *_model.cif
    across all seed_*/*_sample_N_model.cif files, using each sample's
    own sample_ranking_score (confirmed real field, from an actual
    OpenFold3 run's *_confidences_aggregated.json -- NOT guessed) --
    higher score = better, same convention ptm/iptm already use.

    Returns (path_to_best_cif, sample_ranking_score). Raises
    FileNotFoundError if no model.cif / confidences_aggregated.json
    pairs are found, since silently returning nothing would hide a
    structure that OpenFold3 failed to produce usable output for.
    """
    prediction_dir = Path(prediction_dir)
    candidates = []
    for model_path in prediction_dir.glob("seed_*/*_model.cif"):
        conf_path = model_path.parent / model_path.name.replace("_model.cif", "_confidences_aggregated.json")
        if not conf_path.exists():
            continue
        with open(conf_path) as f:
            score = json.load(f).get("sample_ranking_score")
        if score is not None:
            candidates.append((score, model_path))
    if not candidates:
        raise FileNotFoundError(
            f"no *_model.cif + *_confidences_aggregated.json pairs found under {prediction_dir} "
            f"(expected seed_*/<name>_seed_*_sample_N_model.cif)"
        )
    candidates.sort(key=lambda pair: pair[0], reverse=True)
    best_score, best_path = candidates[0]
    return best_path, best_score


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--deposited-pdb", help="path to the original Stage 3 .pdb file")
    ap.add_argument("--predicted-pdb", help="path to OpenFold3's predicted structure for the same target "
                                             "(a specific *_model.cif/.pdb file)")
    ap.add_argument("--prediction-dir", help="alternative to --predicted-pdb: a query's OpenFold3 output "
                                              "directory (e.g. openfold3_output/13ha/); the single best-ranked "
                                              "sample across all seeds (by sample_ranking_score) is used "
                                              "automatically")
    ap.add_argument("--heavy-chain-id", default="H", help="chain ID of the heavy chain in the DEPOSITED file")
    ap.add_argument("--light-chain-id", default=None, help="chain ID of the light chain in the DEPOSITED file, if any")
    ap.add_argument("--antigen-chain-id", default=None, help="chain ID of the antigen chain in the DEPOSITED file, if any")
    ap.add_argument("--out", default="stage5_rmsd_report.csv")
    args = ap.parse_args()

    if not args.deposited_pdb or not (args.predicted_pdb or args.prediction_dir):
        print("Provide --deposited-pdb and either --predicted-pdb (one specific structure "
              "file) or --prediction-dir (a query's output folder; the best-ranked sample "
              "across all seeds is picked automatically by sample_ranking_score). Batch mode "
              "over the full manifest is still not wired up -- run one comparison at a time.",
              file=sys.stderr)
        sys.exit(1)

    if args.prediction_dir:
        predicted_path, ranking_score = find_best_sample_cif(args.prediction_dir)
        print(f"Using best-ranked sample: {predicted_path} (sample_ranking_score={ranking_score:.4f})")
    else:
        predicted_path = Path(args.predicted_pdb)

    result = align_chains(
        Path(args.deposited_pdb), predicted_path,
        args.heavy_chain_id, args.light_chain_id, args.antigen_chain_id,
    )

    print(result)

    out_path = Path(args.out)
    write_header = not out_path.exists()
    fieldnames = ["pdb_id", "heavy_rmsd_A", "n_heavy_ca", "light_rmsd_A", "n_light_ca",
                  "antigen_rmsd_A", "n_antigen_ca", "notes"]
    with open(out_path, "a", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        if write_header:
            writer.writeheader()
        writer.writerow({k: result.get(k, "") for k in fieldnames})
    print(f"\nAppended to {out_path}")


if __name__ == "__main__":
    main()
