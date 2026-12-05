#!/usr/bin/env python3
"""
Stage 6 — AF3/OpenFold3 quality filtering.

Batch-runs the Stage 5 benchmark comparison (RMSD of predicted vs
deposited structures), collects confidence metrics from ALL predictions
(Stage 4 + Stage 5), then applies quality thresholds derived from the
benchmark to decide which Stage 4 predictions are reliable enough for
downstream descriptor extraction (Stage 7).

Requirements:
    pip install numpy biopython

Usage:
    python3 run_stage6_quality_filter.py \
        --stage3-dir stage3_structures \
        --stage5-results results_stage5 \
        --stage4-results results_stage4 \
        --benchmark-manifest stage5_benchmark_manifest.csv

Outputs:
    stage6_benchmark_rmsd.csv      — per-benchmark RMSD + confidence metrics
    stage6_stage4_confidence.csv   — per-ADC confidence metrics for Stage 4
    stage6_quality_report.csv      — combined quality assessment (all predictions)
    stage6_retained_predictions.csv — Stage 4 predictions passing QC filters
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
    sys.exit("ERROR: requires numpy. Install with: pip install numpy")

try:
    from Bio.PDB import MMCIFParser, PDBParser
except ImportError:
    sys.exit("ERROR: requires biopython. Install with: pip install biopython")

CIF_SUFFIXES = {".cif", ".mmcif"}


# ── Structure comparison (from compare_stage5_predictions.py) ──────

def _parse_cif_ca_coords(cif_path, chain_id):
    """
    Directly parse mmCIF _atom_site loop for CA atoms, bypassing
    BioPython's MMCIFParser which chokes on OpenFold3 files that
    lack _atom_site.occupancy.

    Returns (res_numbers, coords_array).
    """
    cif_path = Path(cif_path)
    text = cif_path.read_text()

    # Find the _atom_site column names
    col_names = []
    in_atom_site = False
    data_lines = []
    for line in text.split("\n"):
        stripped = line.strip()
        if stripped.startswith("_atom_site."):
            in_atom_site = True
            col_names.append(stripped)
        elif in_atom_site:
            if stripped.startswith("_") or stripped.startswith("loop_") or stripped.startswith("#") or stripped == "":
                if data_lines:  # we already collected data, stop
                    break
                if stripped.startswith("_atom_site."):
                    col_names.append(stripped)
                else:
                    in_atom_site = False
            else:
                data_lines.append(stripped)

    if not col_names:
        raise ValueError(f"No _atom_site columns found in {cif_path}")

    # Build column index map
    col_map = {}
    for i, name in enumerate(col_names):
        col_map[name] = i

    # Required columns
    idx_group = col_map.get("_atom_site.group_PDB")
    idx_atom = col_map.get("_atom_site.label_atom_id") or col_map.get("_atom_site.auth_atom_id")
    idx_chain = col_map.get("_atom_site.auth_asym_id") or col_map.get("_atom_site.label_asym_id")
    idx_resseq = col_map.get("_atom_site.auth_seq_id") or col_map.get("_atom_site.label_seq_id")
    idx_x = col_map.get("_atom_site.Cartn_x")
    idx_y = col_map.get("_atom_site.Cartn_y")
    idx_z = col_map.get("_atom_site.Cartn_z")

    if idx_x is None or idx_y is None or idx_z is None:
        raise ValueError(f"Missing coordinate columns in {cif_path}")

    res_numbers = []
    coords = []
    seen_res = set()

    for line in data_lines:
        tokens = line.split()
        if len(tokens) < len(col_names):
            continue

        # Filter: ATOM records, CA atoms, matching chain
        if idx_group is not None and tokens[idx_group] != "ATOM":
            continue
        if idx_atom is not None and tokens[idx_atom] != "CA":
            continue
        if idx_chain is not None and tokens[idx_chain] != chain_id:
            continue

        resseq = int(tokens[idx_resseq]) if idx_resseq is not None else 0
        # Skip duplicate residues (alt conformations)
        if resseq in seen_res:
            continue
        seen_res.add(resseq)

        x = float(tokens[idx_x])
        y = float(tokens[idx_y])
        z = float(tokens[idx_z])
        res_numbers.append(resseq)
        coords.append([x, y, z])

    if not coords:
        # List available chains for error message
        all_chains = set()
        for line in data_lines:
            tokens = line.split()
            if len(tokens) >= len(col_names) and idx_chain is not None:
                all_chains.add(tokens[idx_chain])
        raise KeyError(f"chain '{chain_id}' not in {cif_path.name}; available: {sorted(all_chains)}")

    return res_numbers, np.array(coords)


def get_ca_coords(pdb_path, chain_id):
    pdb_path = Path(pdb_path)
    if pdb_path.suffix.lower() in CIF_SUFFIXES:
        return _parse_cif_ca_coords(pdb_path, chain_id)
    else:
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure(pdb_path.stem, str(pdb_path))
        model = next(iter(structure))
        if chain_id not in model:
            available = [c.id for c in model]
            raise KeyError(f"chain '{chain_id}' not in {pdb_path.name}; available: {available}")
        chain = model[chain_id]
        res_numbers, coords = [], []
        for residue in chain:
            if "CA" in residue and residue.id[0] == " ":
                res_numbers.append(residue.id[1])
                coords.append(residue["CA"].get_coord())
        return res_numbers, np.array(coords)


def kabsch_superpose(mobile, reference):
    assert mobile.shape == reference.shape
    mc, rc = mobile.mean(0), reference.mean(0)
    mobile_c, ref_c = mobile - mc, reference - rc
    H = mobile_c.T @ ref_c
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    aligned = (R @ mobile_c.T).T + rc
    rmsd = float(np.sqrt(np.mean(np.sum((aligned - reference) ** 2, axis=1))))
    return R, mc, rc, rmsd


def apply_transform(coords, R, mc, rc):
    return (R @ (coords - mc).T).T + rc


def find_best_sample(prediction_dir):
    """Find best-ranked model CIF by sample_ranking_score."""
    prediction_dir = Path(prediction_dir)
    candidates = []
    for model_path in prediction_dir.glob("**/seed_*/*_model.cif"):
        conf_path = model_path.parent / model_path.name.replace(
            "_model.cif", "_confidences_aggregated.json")
        if not conf_path.exists():
            continue
        with open(conf_path) as f:
            data = json.load(f)
        score = data.get("sample_ranking_score")
        if score is not None:
            candidates.append((score, model_path, data))
    if not candidates:
        raise FileNotFoundError(f"no model.cif + aggregated.json pairs under {prediction_dir}")
    candidates.sort(key=lambda x: x[0], reverse=True)
    return candidates[0][1], candidates[0][2]  # best_cif_path, confidence_dict


def collect_all_sample_metrics(prediction_dir):
    """Collect confidence metrics from ALL samples (not just best)."""
    prediction_dir = Path(prediction_dir)
    samples = []
    for conf_path in sorted(prediction_dir.glob("**/seed_*/*_confidences_aggregated.json")):
        with open(conf_path) as f:
            data = json.load(f)
        samples.append(data)
    return samples


def compute_rmsd(deposited_pdb, predicted_cif, dep_heavy, dep_light, dep_antigen,
                 pred_heavy="H", pred_light="L", pred_antigen="T"):
    """Superpose on heavy chain, measure light/antigen under same transform."""
    result = {}
    dep_pdb = Path(deposited_pdb)
    pred_cif = Path(predicted_cif)

    _, dep_h = get_ca_coords(dep_pdb, dep_heavy)
    _, pred_h = get_ca_coords(pred_cif, pred_heavy)
    n = min(len(dep_h), len(pred_h))
    if n < 20:
        result["notes"] = f"TOO_FEW_CA ({len(dep_h)} dep, {len(pred_h)} pred)"
        return result

    R, mc, rc, heavy_rmsd = kabsch_superpose(pred_h[:n], dep_h[:n])
    result["heavy_rmsd_A"] = round(heavy_rmsd, 3)
    result["n_heavy_ca"] = n

    if dep_light:
        try:
            _, dep_l = get_ca_coords(dep_pdb, dep_light)
            _, pred_l = get_ca_coords(pred_cif, pred_light)
            nl = min(len(dep_l), len(pred_l))
            aligned = apply_transform(pred_l[:nl], R, mc, rc)
            result["light_rmsd_A"] = round(float(np.sqrt(np.mean(
                np.sum((aligned - dep_l[:nl])**2, axis=1)))), 3)
            result["n_light_ca"] = nl
        except KeyError as e:
            result["notes"] = result.get("notes", "") + f" LIGHT_FAIL:{e}"

    if dep_antigen:
        try:
            _, dep_a = get_ca_coords(dep_pdb, dep_antigen)
            _, pred_a = get_ca_coords(pred_cif, pred_antigen)
            na = min(len(dep_a), len(pred_a))
            aligned = apply_transform(pred_a[:na], R, mc, rc)
            result["antigen_rmsd_A"] = round(float(np.sqrt(np.mean(
                np.sum((aligned - dep_a[:na])**2, axis=1)))), 3)
            result["n_antigen_ca"] = na
        except KeyError as e:
            result["notes"] = result.get("notes", "") + f" ANTIGEN_FAIL:{e}"

    return result


# ── Manifest parsing ──────────────────────────────────────────────

def parse_chains_used(chains_str):
    """Parse 'H=chain_B(227aa); L=chain_C(212aa); antigen_chain_A(101aa)'
    Returns (heavy_chain_id, light_chain_id, antigen_chain_id)."""
    heavy = light = antigen = None
    m = re.search(r'H=chain_(\w+)\(', chains_str)
    if m:
        heavy = m.group(1)
    m = re.search(r'L=chain_(\w+)\(', chains_str)
    if m:
        light = m.group(1)
    m = re.search(r'antigen_chain_(\w+)\(', chains_str)
    if m:
        antigen = m.group(1)
    return heavy, light, antigen


# ── Main pipeline ─────────────────────────────────────────────────

def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage3-dir", default="stage3_structures",
                    help="directory of deposited PDB files")
    ap.add_argument("--stage5-results", default="results_stage5",
                    help="directory of Stage 5 OpenFold3 predictions")
    ap.add_argument("--stage4-results", default="results_stage4",
                    help="directory of Stage 4 OpenFold3 predictions")
    ap.add_argument("--benchmark-manifest", default="stage5_benchmark_manifest.csv")
    ap.add_argument("--iptm-threshold", type=float, default=None,
                    help="ipTM cutoff (auto-derived from benchmark if not set)")
    ap.add_argument("--ranking-threshold", type=float, default=None,
                    help="sample_ranking_score cutoff (auto-derived if not set)")
    ap.add_argument("--outdir", default=".", help="output directory")
    args = ap.parse_args()

    stage3 = Path(args.stage3_dir)
    s5_results = Path(args.stage5_results)
    s4_results = Path(args.stage4_results)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    # ── Part 1: Benchmark RMSD comparison ─────────────────────────
    print("=" * 60)
    print("STAGE 6 — AF3 Quality Filtering")
    print("=" * 60)
    print("\n[1/4] Running Stage 5 benchmark RMSD comparisons...")

    manifest_rows = []
    with open(args.benchmark_manifest) as f:
        for row in csv.DictReader(f):
            manifest_rows.append(row)
    print(f"  Found {len(manifest_rows)} benchmark entries")

    benchmark_results = []
    for row in manifest_rows:
        pdb_id = row["pdb_id"]
        pdb_lower = pdb_id.lower()

        dep_pdb = stage3 / f"{pdb_id}.pdb"
        if not dep_pdb.exists():
            dep_pdb = stage3 / f"{pdb_id.upper()}.pdb"
        if not dep_pdb.exists():
            print(f"  [SKIP] {pdb_id}: deposited PDB not found at {dep_pdb}")
            continue

        pred_dir = s5_results / pdb_lower
        if not pred_dir.exists():
            print(f"  [SKIP] {pdb_id}: prediction dir not found at {pred_dir}")
            continue

        dep_heavy, dep_light, dep_antigen = parse_chains_used(row["chains_used"])
        if not dep_heavy:
            print(f"  [SKIP] {pdb_id}: couldn't parse heavy chain from '{row['chains_used']}'")
            continue

        try:
            best_cif, conf_metrics = find_best_sample(pred_dir)
            rmsd_result = compute_rmsd(dep_pdb, best_cif, dep_heavy, dep_light, dep_antigen)

            entry = {
                "pdb_id": pdb_id,
                "adc_names": row.get("adc_names", ""),
                "resolution_A": row.get("resolution_A", ""),
                "best_sample": best_cif.name,
                "sample_ranking_score": round(conf_metrics.get("sample_ranking_score", 0), 4),
                "iptm": round(conf_metrics.get("iptm", 0), 4),
                "ptm": round(conf_metrics.get("ptm", 0), 4),
                "avg_plddt": round(conf_metrics.get("avg_plddt", 0), 2),
                "has_clash": conf_metrics.get("has_clash", ""),
            }
            entry.update(rmsd_result)

            benchmark_results.append(entry)
            h_rmsd = entry.get("heavy_rmsd_A", "N/A")
            l_rmsd = entry.get("light_rmsd_A", "N/A")
            a_rmsd = entry.get("antigen_rmsd_A", "N/A")
            print(f"  [OK] {pdb_id}: heavy={h_rmsd}Å  light={l_rmsd}Å  antigen={a_rmsd}Å  "
                  f"ipTM={entry['iptm']}  rank={entry['sample_ranking_score']}")

        except Exception as exc:
            print(f"  [ERROR] {pdb_id}: {exc}")
            benchmark_results.append({"pdb_id": pdb_id, "notes": str(exc)})

    # Write benchmark RMSD report
    bmk_fields = ["pdb_id", "adc_names", "resolution_A", "best_sample",
                   "sample_ranking_score", "iptm", "ptm", "avg_plddt", "has_clash",
                   "heavy_rmsd_A", "n_heavy_ca", "light_rmsd_A", "n_light_ca",
                   "antigen_rmsd_A", "n_antigen_ca", "notes"]
    bmk_path = outdir / "stage6_benchmark_rmsd.csv"
    with open(bmk_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=bmk_fields)
        w.writeheader()
        for r in benchmark_results:
            w.writerow({k: r.get(k, "") for k in bmk_fields})
    print(f"\n  Wrote {bmk_path} ({len(benchmark_results)} entries)")

    # ── Part 2: Derive quality thresholds from benchmark ──────────
    print("\n[2/4] Deriving quality thresholds from benchmark...")

    valid_benchmarks = [r for r in benchmark_results
                        if r.get("heavy_rmsd_A") is not None and r.get("iptm") is not None]

    if not valid_benchmarks:
        print("  [FATAL] No valid benchmark comparisons — cannot set thresholds")
        sys.exit(1)

    heavy_rmsds = [r["heavy_rmsd_A"] for r in valid_benchmarks]
    iptms = [r["iptm"] for r in valid_benchmarks]
    rankings = [r["sample_ranking_score"] for r in valid_benchmarks]

    print(f"  Benchmark RMSD (heavy): median={np.median(heavy_rmsds):.2f}Å, "
          f"mean={np.mean(heavy_rmsds):.2f}Å, max={np.max(heavy_rmsds):.2f}Å")
    print(f"  Benchmark ipTM: median={np.median(iptms):.3f}, "
          f"min={np.min(iptms):.3f}, mean={np.mean(iptms):.3f}")
    print(f"  Benchmark ranking: median={np.median(rankings):.3f}, "
          f"min={np.min(rankings):.3f}, mean={np.mean(rankings):.3f}")

    # Thresholds: use the WORST benchmark performer as the floor
    # (since those benchmark structures were known-good, anything
    # scoring worse than the worst benchmark case is suspect)
    iptm_threshold = args.iptm_threshold if args.iptm_threshold else round(np.min(iptms) - 0.05, 3)
    ranking_threshold = args.ranking_threshold if args.ranking_threshold else round(np.min(rankings) - 0.05, 3)

    # Clamp to reasonable minimums
    iptm_threshold = max(iptm_threshold, 0.4)
    ranking_threshold = max(ranking_threshold, 0.4)

    print(f"\n  Applied thresholds:")
    print(f"    ipTM ≥ {iptm_threshold} (worst benchmark: {np.min(iptms):.3f})")
    print(f"    sample_ranking_score ≥ {ranking_threshold} (worst benchmark: {np.min(rankings):.3f})")
    print(f"    has_clash = 0 (no steric clashes)")

    # ── Part 3: Collect Stage 4 confidence metrics ────────────────
    print("\n[3/4] Collecting Stage 4 prediction confidence metrics...")

    stage4_dirs = sorted([d for d in s4_results.iterdir() if d.is_dir()])
    print(f"  Found {len(stage4_dirs)} Stage 4 prediction directories")

    stage4_results = []
    for pred_dir in stage4_dirs:
        adc_name = pred_dir.name
        try:
            best_cif, conf_metrics = find_best_sample(pred_dir)
            all_samples = collect_all_sample_metrics(pred_dir)

            entry = {
                "adc_name": adc_name,
                "n_samples": len(all_samples),
                "best_sample": best_cif.name,
                "sample_ranking_score": round(conf_metrics.get("sample_ranking_score", 0), 4),
                "iptm": round(conf_metrics.get("iptm", 0), 4),
                "ptm": round(conf_metrics.get("ptm", 0), 4),
                "avg_plddt": round(conf_metrics.get("avg_plddt", 0), 2),
                "has_clash": conf_metrics.get("has_clash", ""),
                "gpde": round(conf_metrics.get("gpde", 0), 4),
                "disorder": round(conf_metrics.get("disorder", 0), 4),
                "best_cif_path": str(best_cif),
            }

            # Chain-pair ipTM (H-T interaction is the key one for antibody-antigen)
            chain_pair = conf_metrics.get("chain_pair_iptm", {})
            for pair_key in ["(H, T)", "(H, L)", "(L, T)"]:
                val = chain_pair.get(pair_key)
                if val is not None:
                    clean_key = pair_key.replace("(", "").replace(")", "").replace(", ", "_").lower()
                    entry[f"iptm_{clean_key}"] = round(val, 4)

            # Cross-sample consistency (std of ranking scores)
            if len(all_samples) > 1:
                all_ranks = [s.get("sample_ranking_score", 0) for s in all_samples]
                entry["ranking_std"] = round(np.std(all_ranks), 4)
                entry["ranking_range"] = round(max(all_ranks) - min(all_ranks), 4)

            stage4_results.append(entry)
            print(f"  [OK] {adc_name}: ipTM={entry['iptm']}  "
                  f"rank={entry['sample_ranking_score']}  "
                  f"clash={entry['has_clash']}  "
                  f"H-T_ipTM={entry.get('iptm_h_t', 'N/A')}")

        except Exception as exc:
            print(f"  [ERROR] {adc_name}: {exc}")
            stage4_results.append({"adc_name": adc_name, "notes": str(exc)})

    # Write Stage 4 confidence report
    s4_fields = ["adc_name", "n_samples", "best_sample", "sample_ranking_score",
                 "iptm", "ptm", "avg_plddt", "has_clash", "gpde", "disorder",
                 "iptm_h_t", "iptm_h_l", "iptm_l_t", "ranking_std", "ranking_range",
                 "best_cif_path", "notes"]
    s4_path = outdir / "stage6_stage4_confidence.csv"
    with open(s4_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=s4_fields)
        w.writeheader()
        for r in stage4_results:
            w.writerow({k: r.get(k, "") for k in s4_fields})
    print(f"\n  Wrote {s4_path} ({len(stage4_results)} entries)")

    # ── Part 4: Apply quality filters to Stage 4 ──────────────────
    print("\n[4/4] Applying quality filters to Stage 4 predictions...")

    retained = []
    excluded = []
    for entry in stage4_results:
        if "notes" in entry and entry.get("iptm") is None:
            excluded.append({**entry, "exclusion_reason": entry.get("notes", "ERROR")})
            continue

        reasons = []
        iptm_val = entry.get("iptm", 0)
        rank_val = entry.get("sample_ranking_score", 0)
        clash_val = entry.get("has_clash", 0)

        if iptm_val < iptm_threshold:
            reasons.append(f"ipTM={iptm_val} < {iptm_threshold}")
        if rank_val < ranking_threshold:
            reasons.append(f"ranking={rank_val} < {ranking_threshold}")
        if clash_val > 0:
            reasons.append(f"has_clash={clash_val}")

        if reasons:
            excluded.append({**entry, "exclusion_reason": "; ".join(reasons)})
            print(f"  [EXCLUDED] {entry['adc_name']}: {'; '.join(reasons)}")
        else:
            retained.append(entry)
            print(f"  [RETAINED] {entry['adc_name']}: ipTM={iptm_val}  rank={rank_val}")

    # Write retained predictions
    ret_path = outdir / "stage6_retained_predictions.csv"
    ret_fields = ["adc_name", "sample_ranking_score", "iptm", "ptm", "avg_plddt",
                  "has_clash", "iptm_h_t", "iptm_h_l", "iptm_l_t", "best_cif_path"]
    with open(ret_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=ret_fields)
        w.writeheader()
        for r in retained:
            w.writerow({k: r.get(k, "") for k in ret_fields})

    # Write full quality report (retained + excluded with reasons)
    qr_path = outdir / "stage6_quality_report.csv"
    qr_fields = s4_fields + ["exclusion_reason", "qc_status"]
    with open(qr_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=qr_fields)
        w.writeheader()
        for r in retained:
            row = {k: r.get(k, "") for k in qr_fields}
            row["qc_status"] = "RETAINED"
            w.writerow(row)
        for r in excluded:
            row = {k: r.get(k, "") for k in qr_fields}
            row["qc_status"] = "EXCLUDED"
            w.writerow(row)

    # ── Summary ───────────────────────────────────────────────────
    print("\n" + "=" * 60)
    print("STAGE 6 SUMMARY")
    print("=" * 60)
    print(f"  Benchmark structures compared:  {len(valid_benchmarks)}/{len(manifest_rows)}")
    print(f"  Benchmark heavy RMSD range:     {min(heavy_rmsds):.2f} – {max(heavy_rmsds):.2f} Å")
    print(f"  Quality thresholds applied:")
    print(f"    ipTM ≥ {iptm_threshold}")
    print(f"    sample_ranking_score ≥ {ranking_threshold}")
    print(f"    has_clash = 0")
    print(f"  Stage 4 predictions assessed:   {len(stage4_results)}")
    print(f"  RETAINED for Stage 7:           {len(retained)}")
    print(f"  EXCLUDED:                       {len(excluded)}")
    print(f"\nOutputs:")
    print(f"  {bmk_path}")
    print(f"  {s4_path}")
    print(f"  {ret_path}")
    print(f"  {qr_path}")
    print("=" * 60)


if __name__ == "__main__":
    main()
