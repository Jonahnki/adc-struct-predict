#!/usr/bin/env python3
"""Offline unit tests for compare_stage5_predictions.py's math and
file-handling logic. Uses synthetic coordinate data with KNOWN
ground-truth answers (e.g. "rotate this structure by a known angle,
then confirm the Kabsch fit recovers RMSD ~ 0") rather than real PDB
files, since the whole point is to verify the ALGORITHM is correct
before trusting it on real OpenFold3 output we don't have yet."""

import json
import tempfile
import unittest
from pathlib import Path

import numpy as np

from compare_stage5_predictions import (
    kabsch_superpose, apply_transform, get_ca_coords, align_chains, find_best_sample_cif,
)


def random_point_cloud(n, seed=0):
    rng = np.random.default_rng(seed)
    return rng.uniform(-20, 20, size=(n, 3))


def rotation_matrix(axis, theta):
    axis = axis / np.linalg.norm(axis)
    a = np.cos(theta / 2.0)
    b, c, d = -axis * np.sin(theta / 2.0)
    return np.array([
        [a*a+b*b-c*c-d*d, 2*(b*c+a*d), 2*(b*d-a*c)],
        [2*(b*c-a*d), a*a+c*c-b*b-d*d, 2*(c*d+a*b)],
        [2*(b*d+a*c), 2*(c*d-a*b), a*a+d*d-b*b-c*c],
    ])


class TestKabschSuperpose(unittest.TestCase):
    def test_identical_clouds_give_zero_rmsd(self):
        pts = random_point_cloud(50, seed=1)
        R, mc, rc, rmsd = kabsch_superpose(pts.copy(), pts.copy())
        self.assertAlmostEqual(rmsd, 0.0, places=6)

    def test_pure_translation_recovers_zero_rmsd(self):
        pts = random_point_cloud(50, seed=2)
        translated = pts + np.array([5.0, -3.0, 10.0])
        R, mc, rc, rmsd = kabsch_superpose(translated, pts)
        self.assertAlmostEqual(rmsd, 0.0, places=6)

    def test_pure_rotation_recovers_zero_rmsd(self):
        pts = random_point_cloud(50, seed=3)
        R_true = rotation_matrix(np.array([0.3, 0.6, 0.1]), 1.1)
        rotated = pts @ R_true.T
        R, mc, rc, rmsd = kabsch_superpose(rotated, pts)
        self.assertAlmostEqual(rmsd, 0.0, places=5)

    def test_rotation_plus_translation_recovers_zero_rmsd(self):
        pts = random_point_cloud(50, seed=4)
        R_true = rotation_matrix(np.array([1.0, 0.0, 0.2]), 0.7)
        moved = pts @ R_true.T + np.array([2.0, 7.0, -4.0])
        R, mc, rc, rmsd = kabsch_superpose(moved, pts)
        self.assertAlmostEqual(rmsd, 0.0, places=5)

    def test_known_nonzero_displacement_gives_expected_rmsd(self):
        # If every point is displaced by the SAME fixed vector of
        # length d after an otherwise-perfect rigid superposition is
        # impossible to achieve (because displacement isn't rigid for
        # a point SUBSET-independent perturbation), construct instead
        # a cloud with independent per-point noise of known std, and
        # confirm RMSD is in the right ballpark (not exactly equal,
        # since Kabsch will partially absorb correlated noise into
        # the fit, but should not be zero and should scale with noise).
        rng = np.random.default_rng(5)
        pts = random_point_cloud(200, seed=5)
        noise = rng.normal(scale=1.5, size=pts.shape)
        noisy = pts + noise
        R, mc, rc, rmsd = kabsch_superpose(noisy, pts)
        # RMSD should be positive and roughly consistent with the
        # injected noise scale (not exactly 1.5 due to the fit
        # absorbing some of it, but should not collapse to ~0 either).
        self.assertGreater(rmsd, 0.5)
        self.assertLess(rmsd, 3.0)

    def test_mismatched_shapes_raise_assertion(self):
        a = random_point_cloud(10, seed=6)
        b = random_point_cloud(15, seed=7)
        with self.assertRaises(AssertionError):
            kabsch_superpose(a, b)


class TestApplyTransform(unittest.TestCase):
    def test_applying_fitted_transform_to_same_points_matches_reference(self):
        pts = random_point_cloud(30, seed=8)
        R_true = rotation_matrix(np.array([0.2, 0.9, 0.3]), 0.5)
        moved = pts @ R_true.T + np.array([1.0, -2.0, 3.0])
        R, mc, rc, rmsd = kabsch_superpose(moved, pts)
        recovered = apply_transform(moved, R, mc, rc)
        np.testing.assert_allclose(recovered, pts, atol=1e-5)


def write_minimal_pdb(path, chain_id, coords):
    """Writes a minimal valid PDB file with one CA atom per residue
    for the given chain, at the given Nx3 coordinates."""
    lines = []
    for i, (x, y, z) in enumerate(coords):
        serial = i + 1
        resnum = i + 1
        lines.append(
            f"ATOM  {serial:>5}  CA  GLY {chain_id}{resnum:>4}    "
            f"{x:>8.3f}{y:>8.3f}{z:>8.3f}  1.00  0.00           C"
        )
    lines.append("TER")
    lines.append("END")
    path.write_text("\n".join(lines) + "\n")


class TestGetCaCoords(unittest.TestCase):
    def test_reads_back_written_coordinates(self):
        with tempfile.TemporaryDirectory() as td:
            path = Path(td) / "synthetic.pdb"
            coords = random_point_cloud(20, seed=9)
            write_minimal_pdb(path, "H", coords)
            res_nums, read_coords = get_ca_coords(path, "H")
            self.assertEqual(len(read_coords), 20)
            np.testing.assert_allclose(read_coords, coords, atol=1e-2)

    def test_missing_chain_raises_keyerror_with_available_chains_listed(self):
        with tempfile.TemporaryDirectory() as td:
            path = Path(td) / "synthetic.pdb"
            write_minimal_pdb(path, "H", random_point_cloud(10, seed=10))
            with self.assertRaises(KeyError) as ctx:
                get_ca_coords(path, "Z")
            self.assertIn("available chains", str(ctx.exception))

    def test_reads_mmcif_format_not_just_pdb(self):
        # Added after a real OpenFold3 run on a GPU instance confirmed
        # its default prediction output is .cif, not .pdb -- the
        # original get_ca_coords() hardcoded Bio.PDB.PDBParser, which
        # cannot read mmCIF at all. This builds a genuine .cif (via
        # Biopython's own PDBParser -> MMCIFIO round-trip, not a
        # hand-written fake) and confirms the .cif branch actually
        # works, not just that it doesn't crash.
        from Bio.PDB import PDBParser, MMCIFIO
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            pdb_path = td / "synthetic.pdb"
            coords = random_point_cloud(15, seed=14)
            write_minimal_pdb(pdb_path, "H", coords)

            structure = PDBParser(QUIET=True).get_structure("synthetic", str(pdb_path))
            cif_path = td / "synthetic.cif"
            io = MMCIFIO()
            io.set_structure(structure)
            io.save(str(cif_path))

            res_nums, read_coords = get_ca_coords(cif_path, "H")
            self.assertEqual(len(read_coords), 15)
            np.testing.assert_allclose(read_coords, coords, atol=1e-2)


class TestFindBestSampleCif(unittest.TestCase):
    """find_best_sample_cif() mirrors the REAL OpenFold3 output layout
    confirmed on a GPU instance run of 13ha.json: one seed_N/ dir per
    seed, each with up to --num-diffusion-samples (default 5) sibling
    *_sample_M_model.cif + *_sample_M_confidences_aggregated.json
    pairs, the latter carrying a real top-level sample_ranking_score
    float (higher = better, same convention as ptm/iptm)."""

    def _write_sample(self, seed_dir, name, sample_num, score):
        seed_dir.mkdir(parents=True, exist_ok=True)
        stem = f"{name}_sample_{sample_num}"
        (seed_dir / f"{stem}_model.cif").write_text("# placeholder cif content\n")
        (seed_dir / f"{stem}_confidences_aggregated.json").write_text(
            json.dumps({"sample_ranking_score": score, "ptm": 0.5})
        )

    def test_picks_highest_scoring_sample_across_multiple_seeds(self):
        with tempfile.TemporaryDirectory() as td:
            pred_dir = Path(td) / "13ha"
            self._write_sample(pred_dir / "seed_42", "13ha_seed_42", 1, 0.70)
            self._write_sample(pred_dir / "seed_42", "13ha_seed_42", 2, 0.76)  # best
            self._write_sample(pred_dir / "seed_42", "13ha_seed_42", 3, 0.55)
            self._write_sample(pred_dir / "seed_7", "13ha_seed_7", 1, 0.60)

            best_path, best_score = find_best_sample_cif(pred_dir)
            self.assertEqual(best_score, 0.76)
            self.assertIn("sample_2", best_path.name)

    def test_raises_clear_error_when_nothing_found(self):
        with tempfile.TemporaryDirectory() as td:
            empty_dir = Path(td) / "empty"
            empty_dir.mkdir()
            with self.assertRaises(FileNotFoundError) as ctx:
                find_best_sample_cif(empty_dir)
            self.assertIn("no *_model.cif", str(ctx.exception))

    def test_ignores_model_without_matching_confidences_file(self):
        with tempfile.TemporaryDirectory() as td:
            pred_dir = Path(td) / "13ha"
            seed_dir = pred_dir / "seed_42"
            seed_dir.mkdir(parents=True)
            # A model.cif with no matching confidences file should be
            # skipped, not crash the whole lookup.
            (seed_dir / "13ha_seed_42_sample_1_model.cif").write_text("# orphan\n")
            self._write_sample(seed_dir, "13ha_seed_42", 2, 0.80)

            best_path, best_score = find_best_sample_cif(pred_dir)
            self.assertEqual(best_score, 0.80)
            self.assertIn("sample_2", best_path.name)


class TestAlignChainsEndToEnd(unittest.TestCase):
    def test_full_alignment_with_heavy_light_and_antigen(self):
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            heavy = random_point_cloud(100, seed=11)
            light = random_point_cloud(90, seed=12) + np.array([30, 0, 0])  # offset so it's a distinct cluster
            antigen = random_point_cloud(80, seed=13) + np.array([0, 30, 0])

            deposited = td / "deposited.pdb"
            lines = []
            for cid, coords in [("H", heavy), ("L", light), ("A", antigen)]:
                for i, (x, y, z) in enumerate(coords):
                    lines.append(f"ATOM  {i+1:>5}  CA  GLY {cid}{i+1:>4}    {x:>8.3f}{y:>8.3f}{z:>8.3f}  1.00  0.00           C")
            lines.append("END")
            deposited.write_text("\n".join(lines) + "\n")

            # "Predicted" structure: same shapes but globally rotated +
            # translated, as a real prediction with a different global
            # pose (but ideally correct internal geometry) would be.
            R_true = rotation_matrix(np.array([0.1, 0.2, 0.9]), 0.9)
            t_true = np.array([15.0, -8.0, 4.0])
            predicted = td / "predicted.pdb"
            lines = []
            for cid, coords in [("H", heavy), ("L", light), ("A", antigen)]:
                moved = coords @ R_true.T + t_true
                for i, (x, y, z) in enumerate(moved):
                    lines.append(f"ATOM  {i+1:>5}  CA  GLY {cid}{i+1:>4}    {x:>8.3f}{y:>8.3f}{z:>8.3f}  1.00  0.00           C")
            lines.append("END")
            predicted.write_text("\n".join(lines) + "\n")

            result = align_chains(
                deposited, predicted,
                heavy_chain_id="H", light_chain_id="L", antigen_chain_id="A",
                predicted_heavy_id="H", predicted_light_id="L", predicted_antigen_id="A",
            )
            # Since the "predicted" structure is a PERFECT rigid-body
            # copy of the deposited one (just globally moved), ALL
            # three RMSDs should recover to ~0 once we fit on heavy
            # chain alone -- this is the key property the whole
            # single-transform design depends on: correct relative
            # geometry between chains survives a single heavy-chain fit.
            # places=2 (not 3): PDB fixed-width %8.3f coordinate
            # formatting introduces ~0.001 A quantization noise on
            # write/read, which is a file-format artifact, not an
            # alignment error -- real OpenFold3 output will have the
            # same quantization, so this tolerance matches reality.
            self.assertAlmostEqual(result["heavy_rmsd_A"], 0.0, places=2)
            self.assertAlmostEqual(result["light_rmsd_A"], 0.0, places=2)
            self.assertAlmostEqual(result["antigen_rmsd_A"], 0.0, places=2)

    def test_wrong_relative_orientation_shows_up_in_light_rmsd_not_heavy(self):
        # This is the failure mode the design doc calls out: a
        # prediction that folds the heavy chain correctly but gets
        # VH:VL relative packing WRONG must show LOW heavy RMSD (it's
        # the fit chain) but HIGH light RMSD -- proving the
        # single-transform approach actually catches this, instead of
        # hiding it the way independently-fit-each-chain would.
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            heavy = random_point_cloud(100, seed=14)
            light = random_point_cloud(90, seed=15) + np.array([30, 0, 0])

            deposited = td / "deposited.pdb"
            lines = []
            for cid, coords in [("H", heavy), ("L", light)]:
                for i, (x, y, z) in enumerate(coords):
                    lines.append(f"ATOM  {i+1:>5}  CA  GLY {cid}{i+1:>4}    {x:>8.3f}{y:>8.3f}{z:>8.3f}  1.00  0.00           C")
            lines.append("END")
            deposited.write_text("\n".join(lines) + "\n")

            # Predicted: heavy chain is a PERFECT copy (same pose, no
            # transform needed), but the light chain is rotated
            # relative to it by an extra, WRONG local rotation (a bad
            # VH:VL packing prediction) on top of a shared global move.
            predicted = td / "predicted.pdb"
            R_global = rotation_matrix(np.array([0.0, 0.0, 1.0]), 0.3)
            t_global = np.array([5.0, 5.0, 5.0])
            bad_local_rotation = rotation_matrix(np.array([1.0, 1.0, 0.0]), 1.2)  # wrong VH:VL packing
            light_centroid = light.mean(axis=0)
            light_mispacked = (light - light_centroid) @ bad_local_rotation.T + light_centroid

            lines = []
            for cid, coords in [("H", heavy), ("L", light_mispacked)]:
                moved = coords @ R_global.T + t_global
                for i, (x, y, z) in enumerate(moved):
                    lines.append(f"ATOM  {i+1:>5}  CA  GLY {cid}{i+1:>4}    {x:>8.3f}{y:>8.3f}{z:>8.3f}  1.00  0.00           C")
            lines.append("END")
            predicted.write_text("\n".join(lines) + "\n")

            result = align_chains(
                deposited, predicted,
                heavy_chain_id="H", light_chain_id="L",
                predicted_heavy_id="H", predicted_light_id="L",
            )
            self.assertAlmostEqual(result["heavy_rmsd_A"], 0.0, places=2)
            self.assertGreater(result["light_rmsd_A"], 5.0)  # the mispacking must show up here


if __name__ == "__main__":
    unittest.main()
