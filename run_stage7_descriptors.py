#!/usr/bin/env python3
"""
Stage 7 — Structural descriptor extraction.

For each retained antibody–antigen complex (from Stage 6 QC), computes
the structural descriptors needed for the regression analyses in
Stages 9–12. Works on both Stage 3 (deposited PDB) and Stage 4
(OpenFold3-predicted CIF) structures.

Descriptors computed:
  1. Interface buried surface area (BSA) — Å²
  2. Epitope SASA — Å² (antigen-side interface residues)
  3. Paratope SASA — Å² (antibody-side interface residues)
  4. Number of interface residues (epitope + paratope)
  5. Number of interface contacts (atom pairs < 4.5 Å)
  6. VH:VL packing angle (degrees)
  7. CDR loop lengths (H1, H2, H3, L1, L2, L3)
  8. Interface polar fraction (fraction of polar contacts)
  9. Shape complementarity index (gap volume index)
  10. Predicted binding affinity ΔG (PRODIGY, if available)

Requirements:
    pip install numpy biopython freesasa

Usage:
    python3 run_stage7_descriptors.py \
        --retained-csv stage6_retained_predictions.csv \
        --stage3-dir stage3_structures \
        --stage5-results results_stage5 \
        --benchmark-manifest stage5_benchmark_manifest.csv

Output:
    stage7_descriptors.csv
"""

import argparse
import csv
import json
import sys
import warnings
from pathlib import Path

try:
    import numpy as np
except ImportError:
    sys.exit("ERROR: requires numpy. Install with: pip install numpy")

try:
    from Bio.PDB import MMCIFParser, PDBParser, NeighborSearch, Selection
    from Bio.PDB.Polypeptide import is_aa
except ImportError:
    sys.exit("ERROR: requires biopython. Install with: pip install biopython")

try:
    import freesasa
    HAS_FREESASA = True
except ImportError:
    HAS_FREESASA = False
    print("WARNING: freesasa not installed — BSA/SASA descriptors will be skipped. "
          "Install with: pip install freesasa", file=sys.stderr)

warnings.filterwarnings("ignore")  # suppress PDB parser warnings

CIF_SUFFIXES = {".cif", ".mmcif"}

# ── CDR definitions (Chothia numbering, standard ranges) ──────────
# These are approximate ranges that work for most antibodies; for exact
# assignment one would use ANARCI/IMGT, but for a cross-target
# retrospective analysis the approximate lengths are sufficient.
CDR_RANGES = {
    "H1": (26, 32),   # Chothia: H26–H32
    "H2": (52, 56),   # Chothia: H52–H56
    "H3": (95, 102),  # Chothia: H95–H102
    "L1": (24, 34),   # Chothia: L24–L34
    "L2": (50, 56),   # Chothia: L50–L56
    "L3": (89, 97),   # Chothia: L89–L97
}


def _ensure_cif_occupancy(cif_path):
    """
    OpenFold3 CIF files lack _atom_site.occupancy and
    _atom_site.B_iso_or_equiv, which BioPython's MMCIFParser needs.
    If missing, writes a patched temp file with defaults appended.
    """
    import tempfile, os

    text = Path(cif_path).read_text()
    if "_atom_site.occupancy" in text:
        return str(cif_path)

    lines = text.split("\n")
    out_lines = []
    atom_cols = []
    collecting_cols = False
    added_cols = False
    need_occ = True
    need_biso = True

    for line in lines:
        s = line.strip()
        if s.startswith("_atom_site."):
            collecting_cols = True
            atom_cols.append(s)
            if s == "_atom_site.occupancy":
                need_occ = False
            if s == "_atom_site.B_iso_or_equiv":
                need_biso = False
            out_lines.append(line)
            continue

        if collecting_cols and not s.startswith("_atom_site."):
            # Finished column defs — inject missing ones
            if not added_cols:
                if need_occ:
                    out_lines.append("_atom_site.occupancy")
                if need_biso:
                    out_lines.append("_atom_site.B_iso_or_equiv")
                added_cols = True
            collecting_cols = False

        # Append defaults to ATOM/HETATM data rows
        if added_cols and s and s.split()[0] in ("ATOM", "HETATM"):
            if need_occ:
                s += " 1.00"
            if need_biso:
                s += " 0.00"
            out_lines.append(s)
        else:
            out_lines.append(line)

    fd, tmp_path = tempfile.mkstemp(suffix=".cif")
    with os.fdopen(fd, "w") as f:
        f.write("\n".join(out_lines))
    return tmp_path


def load_structure(path):
    path = Path(path)
    if path.suffix.lower() in CIF_SUFFIXES:
        actual = _ensure_cif_occupancy(path)
        parser = MMCIFParser(QUIET=True)
        struct = parser.get_structure(path.stem, actual)
        if actual != str(path):
            import os; os.unlink(actual)
        return struct
    else:
        parser = PDBParser(QUIET=True)
        return parser.get_structure(path.stem, str(path))


def get_chain_residues(structure, chain_id):
    model = next(iter(structure))
    if chain_id not in model:
        raise KeyError(f"chain '{chain_id}' not found")
    return [r for r in model[chain_id] if is_aa(r, standard=True)]


def get_chain_atoms(structure, chain_id):
    model = next(iter(structure))
    if chain_id not in model:
        raise KeyError(f"chain '{chain_id}' not found")
    return [a for a in model[chain_id].get_atoms()]


def compute_interface_residues(structure, chain_ids_ab, chain_id_ag, cutoff=4.5):
    """Find interface residues: residues with any heavy atom within
    `cutoff` Å of an atom on the other side."""
    model = next(iter(structure))

    ab_atoms = []
    for cid in chain_ids_ab:
        if cid in model:
            ab_atoms.extend([a for a in model[cid].get_atoms()])

    ag_atoms = []
    if chain_id_ag in model:
        ag_atoms = [a for a in model[chain_id_ag].get_atoms()]

    if not ab_atoms or not ag_atoms:
        return [], [], 0

    # Use NeighborSearch for efficiency
    ns = NeighborSearch(ag_atoms)
    paratope_residues = set()
    epitope_residues = set()
    n_contacts = 0

    for ab_atom in ab_atoms:
        nearby = ns.search(ab_atom.get_coord(), cutoff, level="R")
        if nearby:
            paratope_residues.add(ab_atom.get_parent())
            for ag_res in nearby:
                epitope_residues.add(ag_res)
            n_contacts += len(ns.search(ab_atom.get_coord(), cutoff, level="A"))

    return list(paratope_residues), list(epitope_residues), n_contacts


def compute_polar_fraction(paratope_residues, epitope_residues,
                           structure, chain_ids_ab, chain_id_ag, cutoff=4.5):
    """Fraction of interface contacts that are polar (N, O, S atoms)."""
    model = next(iter(structure))
    polar_elements = {"N", "O", "S"}

    ab_interface_atoms = []
    for res in paratope_residues:
        ab_interface_atoms.extend(res.get_atoms())

    ag_interface_atoms = []
    for res in epitope_residues:
        ag_interface_atoms.extend(res.get_atoms())

    if not ag_interface_atoms:
        return None

    ns = NeighborSearch(ag_interface_atoms)
    total_contacts = 0
    polar_contacts = 0

    for ab_atom in ab_interface_atoms:
        nearby = ns.search(ab_atom.get_coord(), cutoff, level="A")
        for ag_atom in nearby:
            total_contacts += 1
            ab_elem = ab_atom.element.strip().upper()
            ag_elem = ag_atom.element.strip().upper()
            if ab_elem in polar_elements or ag_elem in polar_elements:
                polar_contacts += 1

    return round(polar_contacts / total_contacts, 3) if total_contacts > 0 else None


def compute_sasa_freesasa(structure, chain_ids):
    """Compute SASA for specified chains using FreeSASA."""
    if not HAS_FREESASA:
        return None
    model = next(iter(structure))
    atoms_to_use = []
    for cid in chain_ids:
        if cid in model:
            atoms_to_use.extend(list(model[cid].get_atoms()))
    if not atoms_to_use:
        return None

    # Build coordinate/radius arrays for FreeSASA
    coords = []
    radii = []
    for atom in atoms_to_use:
        c = atom.get_coord()
        coords.extend([float(c[0]), float(c[1]), float(c[2])])
        # Standard van der Waals radii by element
        elem = atom.element.strip().upper()
        vdw = {"C": 1.7, "N": 1.55, "O": 1.52, "S": 1.8, "H": 1.2,
               "P": 1.8, "SE": 1.9}.get(elem, 1.7)
        radii.append(vdw)

    try:
        result = freesasa.calcCoord(coords, radii)
        return round(result.totalArea(), 2)
    except Exception:
        return None


def compute_bsa(structure, chain_ids_ab, chain_id_ag):
    """Buried surface area = SASA(Ab) + SASA(Ag) - SASA(complex)."""
    if not HAS_FREESASA:
        return None
    all_chains = list(chain_ids_ab) + [chain_id_ag]
    sasa_complex = compute_sasa_freesasa(structure, all_chains)
    sasa_ab = compute_sasa_freesasa(structure, chain_ids_ab)
    sasa_ag = compute_sasa_freesasa(structure, [chain_id_ag])
    if any(x is None for x in [sasa_complex, sasa_ab, sasa_ag]):
        return None, None, None
    bsa = round(sasa_ab + sasa_ag - sasa_complex, 2)
    return bsa, sasa_ab, sasa_ag


def compute_vh_vl_angle(structure, heavy_id="H", light_id="L"):
    """Pseudo-symmetry angle between VH and VL domains.
    Uses the angle between the principal axes (first eigenvector of
    inertia tensor) of the two chains' C-alpha coordinates."""
    model = next(iter(structure))

    def get_ca_coords(chain_id):
        if chain_id not in model:
            return None
        coords = []
        for res in model[chain_id]:
            if is_aa(res, standard=True) and "CA" in res:
                coords.append(res["CA"].get_coord())
        return np.array(coords) if coords else None

    h_ca = get_ca_coords(heavy_id)
    l_ca = get_ca_coords(light_id)
    if h_ca is None or l_ca is None or len(h_ca) < 10 or len(l_ca) < 10:
        return None

    def principal_axis(coords):
        centered = coords - coords.mean(axis=0)
        _, _, Vt = np.linalg.svd(centered)
        return Vt[0]  # first principal component

    h_axis = principal_axis(h_ca)
    l_axis = principal_axis(l_ca)

    cos_angle = np.clip(np.abs(np.dot(h_axis, l_axis)), -1, 1)
    angle = np.degrees(np.arccos(cos_angle))
    return round(angle, 2)


def compute_cdr_lengths(structure, chain_id, cdr_prefix):
    """Count residues in CDR regions (Chothia numbering)."""
    model = next(iter(structure))
    if chain_id not in model:
        return {}

    residues = {r.id[1]: r for r in model[chain_id] if is_aa(r, standard=True)}
    lengths = {}

    for cdr_name, (start, end) in CDR_RANGES.items():
        if not cdr_name.startswith(cdr_prefix):
            continue
        count = sum(1 for resnum in range(start, end + 1) if resnum in residues)
        # Also count insertion codes
        for r in model[chain_id]:
            if is_aa(r, standard=True):
                rnum, icode = r.id[1], r.id[2].strip()
                if start <= rnum <= end and icode:
                    count += 1
        lengths[cdr_name] = count

    return lengths


def compute_gap_volume_index(paratope_residues, epitope_residues):
    """Simple gap volume index: mean distance between matched
    interface residue centroids (approximation of shape complementarity).
    Lower = better fit. Full Sc would need surface meshing."""
    if not paratope_residues or not epitope_residues:
        return None

    para_centroids = []
    for r in paratope_residues:
        atoms = list(r.get_atoms())
        if atoms:
            coords = np.array([a.get_coord() for a in atoms])
            para_centroids.append(coords.mean(axis=0))

    epi_centroids = []
    for r in epitope_residues:
        atoms = list(r.get_atoms())
        if atoms:
            coords = np.array([a.get_coord() for a in atoms])
            epi_centroids.append(coords.mean(axis=0))

    if not para_centroids or not epi_centroids:
        return None

    para_arr = np.array(para_centroids)
    epi_arr = np.array(epi_centroids)

    # Mean minimum distance from each paratope residue to nearest epitope
    min_dists = []
    for pc in para_arr:
        dists = np.linalg.norm(epi_arr - pc, axis=1)
        min_dists.append(np.min(dists))
    for ec in epi_arr:
        dists = np.linalg.norm(para_arr - ec, axis=1)
        min_dists.append(np.min(dists))

    return round(np.mean(min_dists), 3)


def extract_descriptors(cif_path, heavy_id="H", light_id="L", antigen_id="T"):
    """Extract all structural descriptors from a single structure."""
    structure = load_structure(cif_path)
    desc = {}

    chain_ids_ab = [heavy_id, light_id]

    # 1-3. Interface residues + counts
    try:
        paratope, epitope, n_contacts = compute_interface_residues(
            structure, chain_ids_ab, antigen_id)
        desc["n_paratope_residues"] = len(paratope)
        desc["n_epitope_residues"] = len(epitope)
        desc["n_interface_contacts"] = n_contacts
    except Exception as e:
        desc["notes"] = desc.get("notes", "") + f" INTERFACE_FAIL:{e}"
        paratope, epitope = [], []

    # 4-6. BSA and SASA
    try:
        bsa, sasa_ab, sasa_ag = compute_bsa(structure, chain_ids_ab, antigen_id)
        desc["bsa_A2"] = bsa
        desc["sasa_antibody_A2"] = sasa_ab
        desc["sasa_antigen_A2"] = sasa_ag
    except Exception as e:
        desc["notes"] = desc.get("notes", "") + f" BSA_FAIL:{e}"

    # 7. Epitope SASA (interface residues on antigen side only)
    if epitope and HAS_FREESASA:
        try:
            epi_atoms = []
            for r in epitope:
                epi_atoms.extend(r.get_atoms())
            coords = []
            radii = []
            for a in epi_atoms:
                c = a.get_coord()
                coords.extend([float(c[0]), float(c[1]), float(c[2])])
                elem = a.element.strip().upper()
                radii.append({"C": 1.7, "N": 1.55, "O": 1.52, "S": 1.8}.get(elem, 1.7))
            result = freesasa.calcCoord(coords, radii)
            desc["epitope_sasa_A2"] = round(result.totalArea(), 2)
        except Exception:
            pass

    # 8. VH:VL packing angle
    try:
        desc["vh_vl_angle_deg"] = compute_vh_vl_angle(structure, heavy_id, light_id)
    except Exception as e:
        desc["notes"] = desc.get("notes", "") + f" ANGLE_FAIL:{e}"

    # 9. CDR lengths
    try:
        h_cdrs = compute_cdr_lengths(structure, heavy_id, "H")
        l_cdrs = compute_cdr_lengths(structure, light_id, "L")
        desc.update({f"cdr_{k}_len": v for k, v in {**h_cdrs, **l_cdrs}.items()})
    except Exception as e:
        desc["notes"] = desc.get("notes", "") + f" CDR_FAIL:{e}"

    # 10. Polar fraction
    try:
        desc["polar_fraction"] = compute_polar_fraction(
            paratope, epitope, structure, chain_ids_ab, antigen_id)
    except Exception:
        pass

    # 11. Gap volume index (shape complementarity proxy)
    try:
        desc["gap_volume_index"] = compute_gap_volume_index(paratope, epitope)
    except Exception:
        pass

    return desc


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--retained-csv", default="stage6_retained_predictions.csv",
                    help="Stage 6 output listing retained Stage 4 predictions")
    ap.add_argument("--stage3-dir", default="stage3_structures",
                    help="directory of deposited PDB files")
    ap.add_argument("--stage5-results", default="results_stage5",
                    help="Stage 5 prediction results (for benchmark descriptors)")
    ap.add_argument("--benchmark-manifest", default="stage5_benchmark_manifest.csv")
    ap.add_argument("--out", default="stage7_descriptors.csv")
    args = ap.parse_args()

    print("=" * 60)
    print("STAGE 7 — Structural Descriptor Extraction")
    print("=" * 60)

    all_descriptors = []

    # ── Part 1: Stage 4 (predicted) structures ────────────────────
    print("\n[1/2] Processing Stage 4 (predicted) structures...")
    with open(args.retained_csv) as f:
        retained = list(csv.DictReader(f))
    print(f"  {len(retained)} retained predictions from Stage 6")

    for row in retained:
        adc_name = row["adc_name"]
        cif_path = row.get("best_cif_path", "")
        if not cif_path or not Path(cif_path).exists():
            print(f"  [SKIP] {adc_name}: CIF not found at {cif_path}")
            continue

        print(f"  Processing {adc_name}...", end=" ", flush=True)
        try:
            desc = extract_descriptors(cif_path)
            desc["adc_name"] = adc_name
            desc["source"] = "predicted_OF3"
            desc["structure_path"] = cif_path
            # Carry forward confidence metrics
            for k in ["iptm", "ptm", "sample_ranking_score", "avg_plddt"]:
                desc[k] = row.get(k, "")
            all_descriptors.append(desc)
            print(f"OK (BSA={desc.get('bsa_A2', 'N/A')} Å², "
                  f"epitope={desc.get('n_epitope_residues', 'N/A')} res, "
                  f"VH:VL={desc.get('vh_vl_angle_deg', 'N/A')}°)")
        except Exception as exc:
            print(f"ERROR: {exc}")
            all_descriptors.append({"adc_name": adc_name, "source": "predicted_OF3",
                                     "notes": str(exc)})

    # ── Part 2: Stage 3 (deposited/benchmark) structures ──────────
    print("\n[2/2] Processing Stage 5 benchmark structures (deposited PDB)...")

    manifest_rows = []
    with open(args.benchmark_manifest) as f:
        manifest_rows = list(csv.DictReader(f))

    for row in manifest_rows:
        pdb_id = row["pdb_id"]
        pdb_path = Path(args.stage3_dir) / f"{pdb_id}.pdb"
        if not pdb_path.exists():
            pdb_path = Path(args.stage3_dir) / f"{pdb_id.upper()}.pdb"

        if not pdb_path.exists():
            print(f"  [SKIP] {pdb_id}: PDB not found")
            continue

        # Parse chain IDs from manifest
        chains_str = row.get("chains_used", "")
        import re
        h_match = re.search(r'H=chain_(\w+)\(', chains_str)
        l_match = re.search(r'L=chain_(\w+)\(', chains_str)
        a_match = re.search(r'antigen_chain_(\w+)\(', chains_str)

        heavy_id = h_match.group(1) if h_match else "H"
        light_id = l_match.group(1) if l_match else "L"
        antigen_id = a_match.group(1) if a_match else "T"

        print(f"  Processing {pdb_id} (deposited)...", end=" ", flush=True)
        try:
            desc = extract_descriptors(pdb_path, heavy_id, light_id, antigen_id)
            desc["adc_name"] = f"{pdb_id}_deposited"
            desc["source"] = "deposited_PDB"
            desc["structure_path"] = str(pdb_path)
            desc["pdb_id"] = pdb_id
            desc["adc_names_benchmark"] = row.get("adc_names", "")
            all_descriptors.append(desc)
            print(f"OK (BSA={desc.get('bsa_A2', 'N/A')} Å², "
                  f"epitope={desc.get('n_epitope_residues', 'N/A')} res)")
        except Exception as exc:
            print(f"ERROR: {exc}")

        # Also process the PREDICTED version for the same benchmark
        pred_dir = Path(args.stage5_results) / pdb_id.lower()
        if pred_dir.exists():
            print(f"  Processing {pdb_id} (predicted)...", end=" ", flush=True)
            try:
                from run_stage6_quality_filter import find_best_sample
                best_cif, _ = find_best_sample(pred_dir)
                desc = extract_descriptors(best_cif)
                desc["adc_name"] = f"{pdb_id}_predicted"
                desc["source"] = "predicted_OF3_benchmark"
                desc["structure_path"] = str(best_cif)
                desc["pdb_id"] = pdb_id
                all_descriptors.append(desc)
                print(f"OK")
            except Exception as exc:
                print(f"ERROR: {exc}")

    # ── Write output ──────────────────────────────────────────────
    all_fields = set()
    for d in all_descriptors:
        all_fields.update(d.keys())
    # Ordered fieldnames
    priority_fields = ["adc_name", "source", "pdb_id", "adc_names_benchmark",
                       "bsa_A2", "sasa_antibody_A2", "sasa_antigen_A2", "epitope_sasa_A2",
                       "n_paratope_residues", "n_epitope_residues", "n_interface_contacts",
                       "vh_vl_angle_deg", "polar_fraction", "gap_volume_index",
                       "cdr_H1_len", "cdr_H2_len", "cdr_H3_len",
                       "cdr_L1_len", "cdr_L2_len", "cdr_L3_len",
                       "iptm", "ptm", "sample_ranking_score", "avg_plddt",
                       "structure_path", "notes"]
    fieldnames = [f for f in priority_fields if f in all_fields]
    fieldnames += sorted(all_fields - set(fieldnames))

    out_path = Path(args.out)
    with open(out_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        for d in all_descriptors:
            w.writerow({k: d.get(k, "") for k in fieldnames})

    print(f"\n{'=' * 60}")
    print(f"STAGE 7 SUMMARY")
    print(f"{'=' * 60}")
    print(f"  Total structures processed: {len(all_descriptors)}")
    print(f"    Stage 4 (predicted ADCs): {sum(1 for d in all_descriptors if d.get('source') == 'predicted_OF3')}")
    print(f"    Benchmark (deposited):    {sum(1 for d in all_descriptors if d.get('source') == 'deposited_PDB')}")
    print(f"    Benchmark (predicted):    {sum(1 for d in all_descriptors if d.get('source') == 'predicted_OF3_benchmark')}")
    if HAS_FREESASA:
        bsa_vals = [d["bsa_A2"] for d in all_descriptors if d.get("bsa_A2")]
        if bsa_vals:
            print(f"  BSA range: {min(bsa_vals):.0f} – {max(bsa_vals):.0f} Å²")
    print(f"\n  Output: {out_path}")
    print(f"{'=' * 60}")


if __name__ == "__main__":
    main()
