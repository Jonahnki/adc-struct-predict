# Quick cost/runtime model, built from real cited figures, to size the
# GPU provisioning decision before any cloud spend.
#
# Residue-count basis: a typical Fab is ~220 (VH+CH1) + ~215 (VL+CL) =
# ~435 residues. Target ECD lengths taken from Stage 1's UniProt output
# (full-length UniProt entries, which OVER-estimates since only the
# extracellular/ectodomain portion is actually used in these complexes —
# flagged below, not hidden).

fab_residues = 435

# From stage1_path1_structures.jsonl (UniProt full-length; real ECD
# input length will be shorter once domain-trimmed per protocol.md's
# descriptor-extraction step)
targets_full_length = {
    "HER2_ERBB2": 1255, "TROP2": 323, "Nectin-4": 510, "CD33": 364,
    "CD30": 595, "CD22": 847, "CD79b": 229, "BCMA": 184, "CD19": 556,
    "Tissue_Factor": 295, "FRalpha_FOLR1": 257, "cMet_MET": 1390,
    "CD123_IL3RA": 378, "HER3_ERBB3": 1342, "B7H3_CD276": 534,
    "Claudin18.2": 261, "DLL3": 618, "ITGB6": 788,
}

# NVIDIA NIM H100-80GB benchmark table (no templates, 1 diffusion
# sample) -- used to interpolate predict_time(residues).
bench = [(186, 2.93), (203, 3.64), (287, 12.63), (384, 9.21), (530, 11.56),
         (616, 9.76), (858, 20.62), (1286, 30.46), (1657, 56.52), (1869, 72.52)]

def interp_time(n):
    bench_sorted = sorted(bench)
    if n <= bench_sorted[0][0]:
        return bench_sorted[0][1]
    if n >= bench_sorted[-1][0]:
        # extrapolate linearly beyond the table rather than silently
        # capping -- flagged in output as extrapolated
        (x0, y0), (x1, y1) = bench_sorted[-2], bench_sorted[-1]
        slope = (y1 - y0) / (x1 - x0)
        return y1 + slope * (n - x1)
    for (x0, y0), (x1, y1) in zip(bench_sorted, bench_sorted[1:]):
        if x0 <= n <= x1:
            slope = (y1 - y0) / (x1 - x0)
            return y0 + slope * (n - x0)

# ADCs needing AF3/OpenFold3 (the 20 "pending" from Stage 2, using full
# UniProt-length target ECD as a conservative upper-bound input size)
pending_targets = ["CD33","CD30","CD22","BCMA","CD19","Tissue_Factor",
                    "FRalpha_FOLR1","cMet_MET","CD123_IL3RA","HER3_ERBB3",
                    "B7H3_CD276","Claudin18.2","DLL3","ITGB6","TROP2","Nectin-4"]
# (TROP2 and Nectin-4 appear because Datroway/DB-1305/9MW2821-vs-Padcev
# still need THEIR OWN antibody even though the target has a solved prior)

total_seconds_single_sample = 0
rows = []
for t in pending_targets:
    n = fab_residues + targets_full_length[t]
    secs = interp_time(n)
    total_seconds_single_sample += secs
    rows.append((t, n, secs))

print(f"{'Target':<16}{'Residues (Fab+ECD)':<22}{'Predicted H100 time (s, 1 sample)'}")
for t, n, secs in rows:
    extrap = " (extrapolated)" if n > 1869 else ""
    print(f"{t:<16}{n:<22}{secs:.1f}{extrap}")

print(f"\nTotal (1 diffusion sample each, {len(rows)} targets): {total_seconds_single_sample:.0f} s "
      f"= {total_seconds_single_sample/60:.1f} min")

# Pipeline default num_diffusion_samples=5, affine scaling per NVIDIA docs
for n_samples in (1, 5):
    total = total_seconds_single_sample * n_samples
    print(f"\nAt {n_samples} diffusion sample(s)/target: {total:.0f}s = {total/60:.1f} min = {total/3600:.2f} GPU-hours")
    for rate_name, rate in [("H100 low-end ($1.49/hr, Vast.ai median)", 1.49),
                              ("H100 mid ($2.49/hr, RunPod)", 2.49),
                              ("H100 high ($3.99/hr, Lambda on-demand)", 3.99),
                              ("A100 80GB low-end ($0.71/hr, Vast.ai median)", 0.71),
                              ("A100 80GB mid ($1.49/hr, RunPod)", 1.49)]:
        cost = (total/3600) * rate
        print(f"    {rate_name}: ${cost:.2f}")
