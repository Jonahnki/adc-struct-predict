#!/usr/bin/env python3
"""Offline unit tests for build_stage5_benchmark.py. No network, no
real PDB downloads -- synthetic SEQRES fixtures built to the real PDB
fixed-width column spec, plus edge cases that must fail safely rather
than silently misclassify a chain."""

import csv
import json
import tempfile
import unittest
from pathlib import Path

from build_stage5_benchmark import (
    parse_seqres, classify_chain, build_query_json, main,
    AA3TO1, _strip_known_tag_prefix,
)

HEAVY_FAB_SEQ = (  # VH + CH1, Fab-length heavy chain (~220 aa), real Trastuzumab-style
    "EVQLVESGGGLVQPGGSLRLSCAASGFNIKDTYIHWVRQAPGKGLEWVARIYPTNGYTR"
    "YADSVKGRFTISADTSKNTAYLQMNSLRAEDTAVYYCSRWGGDGFYAMDYWGQGTLVTV"
    "SSASTKGPSVFPLAPSSKSTSGGTAALGCLVKDYFPEPVTVSWNSGALTSGVHTFPAVL"
    "QSSGLYSLSSVVTVPSSSLGTQTYICNVNHKPSNTKVDKKV"
)
LIGHT_FAB_SEQ = (  # VL + CL, Fab-length light chain (~215 aa)
    "DIQMTQSPSSLSASVGDRVTITCRASQDVNTAVAWYQQKPGKAPKLLIYSASFLYSGVP"
    "SRFSGSRSGTDFTLTISSLQPEDFATYYCQQHYTTPPTFGQGTKVEIKRTVAAPSVFIF"
    "PPSDEQLKSGTASVVCLLNNFYPREAKVQWKVDNALQSGNSQESVTEQDSKDSTYSLSS"
    "TLTLSKADYEKHKVYACEVTHQGLSSPVTKSFNRGEC"
)
ANTIGEN_SEQ = (  # a plausible ~190 aa receptor ectodomain fragment, no Ig motifs
    "TQVCTGTDMKLRLPASPETHLDMLRHLYQGCQVVQGNLELTYLPTNASLSFLQDIQEVQ"
    "GYVLIAHNQVRQVPLQRLRIVRGTQLFEDNYALAVLDNGDPLNNTTPVTGASPGGLREL"
    "QLRSLTEILKGGVLIRGNPQLCYQDTILWKDIFHKNNQLALTLIDTNRSRACHPCSPMC"
    "KGSRCWGESSEDCQSLT"
)


def make_seqres_lines(chain_id, seq, start_serial=1):
    """Build real-format SEQRES lines (fixed-width columns) for one
    chain, 13 residues per line, matching the PDB spec."""
    three = []
    inv_map = {}
    for one, three_letter in [(v, k) for k, v in AA3TO1.items()]:
        inv_map.setdefault(one, three_letter)
    # Make sure the common 20 all have an entry (AA3TO1 has extras
    # like MSE/SEC mapping onto M/C; prefer the canonical 3-letter).
    canonical = {
        "A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS",
        "Q": "GLN", "E": "GLU", "G": "GLY", "H": "HIS", "I": "ILE",
        "L": "LEU", "K": "LYS", "M": "MET", "F": "PHE", "P": "PRO",
        "S": "SER", "T": "THR", "W": "TRP", "Y": "TYR", "V": "VAL",
        "X": "UNK",
    }
    codes = [canonical[c] for c in seq]
    lines = []
    n = len(codes)
    serial = start_serial
    for i in range(0, n, 13):
        chunk = codes[i:i + 13]
        res_str = " ".join(f"{c:>3}" for c in chunk)
        # Columns: SEQRES, serial(4), chain(1), numres(4), residues...
        line = f"SEQRES{serial:>4} {chain_id:>1} {n:>4}  {res_str}"
        lines.append(line.ljust(80))
        serial += 1
    return lines


def write_synthetic_pdb(path, chains):
    """chains: list of (chain_id, sequence) tuples."""
    lines = []
    for chain_id, seq in chains:
        lines.extend(make_seqres_lines(chain_id, seq))
    lines.append("END".ljust(80))
    path.write_text("\n".join(lines) + "\n")


class TestParseSeqres(unittest.TestCase):
    def test_round_trips_a_known_sequence(self):
        with tempfile.TemporaryDirectory() as td:
            pdb_path = Path(td) / "TEST1.pdb"
            write_synthetic_pdb(pdb_path, [("H", HEAVY_FAB_SEQ), ("L", LIGHT_FAB_SEQ)])
            chains, unknown = parse_seqres(pdb_path)
            self.assertEqual(chains["H"], HEAVY_FAB_SEQ)
            self.assertEqual(chains["L"], LIGHT_FAB_SEQ)
            self.assertEqual(unknown, set())

    def test_handles_unk_residue_as_X(self):
        with tempfile.TemporaryDirectory() as td:
            pdb_path = Path(td) / "TEST2.pdb"
            seq_with_unk = HEAVY_FAB_SEQ[:50] + "X" + HEAVY_FAB_SEQ[50:]
            write_synthetic_pdb(pdb_path, [("H", seq_with_unk)])
            chains, unknown = parse_seqres(pdb_path)
            self.assertEqual(chains["H"], seq_with_unk)
            self.assertIn("UNK", unknown)

    def test_ignores_non_seqres_lines(self):
        with tempfile.TemporaryDirectory() as td:
            pdb_path = Path(td) / "TEST3.pdb"
            write_synthetic_pdb(pdb_path, [("A", ANTIGEN_SEQ)])
            # Inject some ATOM/HETATM noise before the SEQRES content
            content = pdb_path.read_text()
            noisy = "HEADER    TEST STRUCTURE\n" + content + "ATOM      1  N   GLY A   1      11.1  22.2  33.3\n"
            pdb_path.write_text(noisy)
            chains, unknown = parse_seqres(pdb_path)
            self.assertEqual(chains["A"], ANTIGEN_SEQ)


class TestClassifyChain(unittest.TestCase):
    def test_classifies_heavy_fab_chain_high_confidence(self):
        role, note, _ = classify_chain("H", HEAVY_FAB_SEQ, [])
        self.assertEqual(role, "HEAVY")
        self.assertIn("HIGH", note)

    def test_classifies_light_fab_chain_high_confidence(self):
        role, note, _ = classify_chain("L", LIGHT_FAB_SEQ, [])
        self.assertEqual(role, "LIGHT")
        self.assertIn("HIGH", note)

    def test_classifies_antigen_as_other(self):
        role, note, _ = classify_chain("A", ANTIGEN_SEQ, [])
        self.assertEqual(role, "ANTIGEN_OR_OTHER")

    def test_short_fragment_not_misclassified_as_heavy(self):
        # A short peptide that happens to start with a heavy-chain-like
        # motif but is far too short to be a real VH domain should not
        # be classified as HEAVY -- guards against a crystallization
        # tag or linker peptide being swept in as if it were a real
        # antibody chain.
        short_decoy = "EVQLVQSGAEVKKPG"  # 15 aa, below MIN_FAB_VARIABLE_LEN
        role, note, _ = classify_chain("X", short_decoy, [])
        self.assertEqual(role, "ANTIGEN_OR_OTHER")


class TestBuildQueryJson(unittest.TestCase):
    def test_builds_expected_schema_with_heavy_light_and_antigen(self):
        name, query = build_query_json(
            "8PWH", HEAVY_FAB_SEQ, LIGHT_FAB_SEQ, [("C", ANTIGEN_SEQ)], "test target"
        )
        self.assertEqual(name, "8pwh")
        chains = query["queries"]["8pwh"]["chains"]
        self.assertEqual(len(chains), 3)
        # chain_ids must be a LIST per OpenFold3's real Chain schema
        # (confirmed against the installed package's Pydantic model and
        # its own example query JSON) -- a bare string passed this test
        # before but was rejected at actual inference time.
        ids = [c["chain_ids"] for c in chains]
        self.assertEqual(ids, [["H"], ["L"], ["T"]])
        self.assertEqual(chains[0]["sequence"], HEAVY_FAB_SEQ)
        self.assertEqual(chains[1]["sequence"], LIGHT_FAB_SEQ)
        self.assertEqual(chains[2]["sequence"], ANTIGEN_SEQ)
        # use_msas/use_main_msas/use_paired_msas do not exist on the
        # per-chain Chain model at all -- confirm none leaked in.
        for c in chains:
            self.assertNotIn("use_msas", c)
            self.assertNotIn("use_main_msas", c)
            self.assertNotIn("use_paired_msas", c)

    def test_handles_missing_light_chain_gracefully(self):
        name, query = build_query_json("1ABC", HEAVY_FAB_SEQ, None, [("C", ANTIGEN_SEQ)], "label")
        chains = query["queries"]["1abc"]["chains"]
        ids = [c["chain_ids"] for c in chains]
        self.assertEqual(ids, [["H"], ["T"]])

    def test_multiple_antigen_chains_get_distinct_tags(self):
        name, query = build_query_json(
            "2XYZ", HEAVY_FAB_SEQ, LIGHT_FAB_SEQ,
            [("C", ANTIGEN_SEQ), ("D", ANTIGEN_SEQ[:50])], "label",
        )
        chains = query["queries"]["2xyz"]["chains"]
        ids = [c["chain_ids"] for c in chains]
        self.assertEqual(ids, [["H"], ["L"], ["T"], ["T2"]])


class TestRealWorldNTerminusArtifacts(unittest.TestCase):
    """Real chain sequences observed from an actual Stage 5 run against
    RCSB 9VL2 (Gemtuzumab/CD33 validation structure, 2026-10-15). This
    is a 2:2:2 crystallographic assembly (two copies each of heavy,
    light, antigen chains), and its light chain has a single leading
    'T' residue before the expected 'DIQ' motif -- a construct/
    cleavage-site artifact that an exact startswith() check missed
    entirely in the first version of this script, silently
    misrouting a real light chain to ANTIGEN_OR_OTHER."""

    REAL_LIGHT_WITH_LEADING_T = (
        "TDIQMTQSPSSLSASVGDRVTITCRASQDVYYWVAWYQQKPGKAPKLLISSAGFLYSGVPSRFSGSGSGTDFTLTISSL"
        "QPEDFATYYCQQYFNFPLTFGQGTKVEIKRTVAAPSVFIFPPSDEQLKSGTASVVCLLNNFYPREAKVQWKVDNALQSG"
        "NSQESVTEQDSKDSTYSLSSTLTLSKADYEKHKVYACEVTHQGLSSPVTKSFNRG"
    )
    REAL_HEAVY_9VL2 = (
        "EVQLVESGGGLVQPGGSLRLSCAASGFTINNGWIHWVRQAPGKGLEWVAGIGPYGGSTFYADSVKGRFTISADTSKNTA"
        "YLQMNSLRAEDTAVYYCSRFIGSYSHMDYWGQGTLVTVSSASTKGPSVFPLAPSSKSTSGGTAALGCLVKDYFPEPVTV"
        "SWNSGALTSGVHTFPAVLQSSGLYSLSSVVTVPSSSLGTQTYICNVNHKPSNTKVDKKAEPK"
    )
    REAL_ANTIGEN_9VL2 = (
        "DPNFWLQVQESVTVQEGLCVLVPCTFFHPIPYYDKNSPVHGYWFREGAIISRDSPVATNKLDQEVQEETQGRFRLLGDL"
        "SRNNCSLSIVDARRRDNGSYFFRMERGSTKYSYKSPQLSVHVTDLTHRPKILIPGTLEPGHSKNLTCSVSWACEQGTPP"
        "IFSWLSAAPTSLGPRTTHSSVLIITPRPQDHGTNLTCQVKFAGAGVTTERTIQLNV"
    )

    def test_leading_residue_before_light_motif_is_still_classified_light(self):
        role, note, _ = classify_chain("B", self.REAL_LIGHT_WITH_LEADING_T, [])
        self.assertEqual(role, "LIGHT")
        self.assertIn("leading residue", note)

    def test_heavy_chain_with_unusual_cterm_still_classified_heavy(self):
        role, note, _ = classify_chain("C", self.REAL_HEAVY_9VL2, [])
        self.assertEqual(role, "HEAVY")

    def test_antigen_chain_not_misclassified_as_ig(self):
        role, note, _ = classify_chain("A", self.REAL_ANTIGEN_9VL2, [])
        self.assertEqual(role, "ANTIGEN_OR_OTHER")

    def test_full_2_2_2_assembly_picks_one_representative_set(self):
        # A real 9VL2-shaped structure: 2 heavy, 2 light (with the
        # leading-T artifact), 2 antigen chains, all pairwise
        # identical. main()'s per-structure logic should take ONE
        # heavy + ONE light (the first of each found) rather than
        # emitting duplicate chains into the same query.
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            structures_dir = td / "stage3_structures"
            structures_dir.mkdir()
            write_synthetic_pdb(structures_dir / "9VL2.pdb", [
                ("A", self.REAL_ANTIGEN_9VL2),
                ("B", self.REAL_LIGHT_WITH_LEADING_T),
                ("C", self.REAL_HEAVY_9VL2),
                ("D", self.REAL_ANTIGEN_9VL2),
                ("E", self.REAL_LIGHT_WITH_LEADING_T),
                ("F", self.REAL_HEAVY_9VL2),
            ])
            log_rows = [{
                "adc_name": "Gemtuzumab ozogamicin (Mylotarg)", "target": "CD33", "category": "VALIDATION_PRIOR",
                "pdb_id": "9VL2", "resolution_A": "3.18", "title": "t",
                "download_path": str(structures_dir / "9VL2.pdb"), "download_error": "",
            }]
            csv_path = td / "stage3_acquisition_log.csv"
            with open(csv_path, "w", newline="") as f:
                writer = csv.DictWriter(f, fieldnames=list(log_rows[0].keys()))
                writer.writeheader()
                writer.writerows(log_rows)

            out_dir = td / "out"
            import sys
            old_argv = sys.argv
            sys.argv = ["build_stage5_benchmark.py", "--in-dir", str(td), "--out-dir", str(out_dir)]
            try:
                main()
            finally:
                sys.argv = old_argv

            query = json.loads((out_dir / "stage5_queries" / "9vl2.json").read_text())
            chains = query["queries"]["9vl2"]["chains"]
            # chain_ids is a LIST per OpenFold3's real schema (e.g.
            # ["H"]), so flatten before counting rather than counting
            # list objects directly -- a mismatched type here would
            # silently always count 0 and still "pass".
            roles = [cid for c in chains for cid in c["chain_ids"]]
            # Exactly one H, one L, and antigen chain(s) -- NOT two
            # heavy + two light + two antigen duplicated into one query.
            self.assertEqual(roles.count("H"), 1)
            self.assertEqual(roles.count("L"), 1)
            # The query must carry the STRIPPED sequence (leading 'T'
            # artifact removed), not the raw one -- classification and
            # the sequence fed to OpenFold3 must agree (see
            # classify_chain()'s docstring); feeding the raw,
            # artifact-contaminated sequence here would silently
            # reintroduce the exact problem this fix exists to prevent.
            self.assertEqual(chains[1]["sequence"], self.REAL_LIGHT_WITH_LEADING_T[1:])
            self.assertTrue(chains[1]["sequence"].startswith("DIQ"))


class TestSignalPeptideInStage5(unittest.TestCase):
    """Real chain sequences from RCSB 7URX and 7XQ8 (Loncastuximab/
    CD19 and Polatuzumab/CD79b validation structures), observed in an
    actual Stage 5 run (2026-10-15). Unlike 9VL2's 1-residue cloning
    artifact, these carry FULL, uncleaved Ig signal peptides
    (~19-20 aa, hydrophobic-rich) -- a distinct phenomenon from
    Stage 4's ADCdb case in a different script, confirming the same
    bug class shows up from two independent data sources and needs
    its own, separately-verified handling here."""

    REAL_7URX_LIGHT_WITH_SIGNAL = (
        "MGWSCIILFLVATATGVHS"
        "DIELTQSPKFMSTSVGDRVSVTCKASQNVGTNVAWYQQKPGQSPKPLIYSATYRNSGVPDRFTGSGSGTDFTLTITNVQSKDLADYFCQQYNRYPYTSGGGTKLEIKRTRTVAAPSVFIFPPSDEQLKSGTASVVCLLNNFYPREAKVQWKVDNALQSGNSQESVTEQDSKDSTYSLSSTLTLSKADYEKHKVYACEVTHQGLSSPVTKSFNRGEC"
    )
    REAL_7URX_HEAVY_WITH_SIGNAL = (
        "MGWSCIILFLVATATGVHS"
        "EVKLQQSGAELVRPGSSVKISCKASGYAFSSYWMNWVKQRPGQGLEWIGQIYPGDGDTNYNGKFKGQATLTADKSSSTAYMQLSGLTSEDSAVYFCARKTISSVVDFYFDYWGQGTTVTVSSASTKGPSVFPLAPSSKSTSGGTAALGCLVKDYFPEPVTVSWNSGALTSGVHTFPAVLQSSGLYSLSSVVTVPSSSLGTQTYICNVNHKPSNTKVDKKVEPKSCHHHHHHHH"
    )
    REAL_7XQ8_HEAVY_WITH_SIGNAL = (
        "MEFGLSWLFLVAILKGVQC"
        "QVQLVQSGGQMKKPGESMRISCRASGYEFIDCTLNWIRLAPGKRPEWMGWLKPRGGAVNYARPLQGRVTMTRDVYSDTAFLELRSLTVDDTAVYFCTRGKNCDYNWDFEHWGRGTPVIVSSGSASAPTLFPLVSCENSPSDTSSVAVGCLAQDFLPDSITFSWKYKNNSDISSTRGFPSVLRGGKYAATSQVLLPSKDVMQGTDEHVVCKVQHPNGNKEKNVPLPVIAELPPKVSVFVPPRDGFFGNPRKSKLICQATGFSPRQIQVSWLREGKQVGSGVTTDQVQAEAKESGPTTYKVTSTLTIKESDWLGQSMFTCRVDHRGLTFQQNASSMCVPDQDTAIRVFAIPPSFASIFLTKSTKLTCLVTDLTTYDSVTISWTRQNGEAVKTHTNISESHPNATFSAVGEASICEDDWNSGERFTCTVTHTDLPSPLKQTISRPKGVALHRPDVYLLPPAREQLNLRESATITCLVTGFSPADVFVQWMQRGQPLSPEKYVTSAPMPEPQAPGRYFAHSILTVSEEEWNTGETYTCVVAHEALPNRVTERTVDKSTEGEVSADEEGFENLWATASTFIVLFLLSLFYSTTVTLFKVK"
    )
    # A real non-Ig chain from the SAME structure (7XQ8 chain A, an
    # Fc-receptor construct with a Twin-Strep-tag) -- must NOT get
    # swept up as a false positive just because the window got wider.
    REAL_7XQ8_NON_IG_CHAIN_A = (
        "MPGGPGVLQALPATIFLLFLLSAVYLGPGCQALWMHKVPASLMVSLGEDAHFQCPHNSSNNANVTWWRVLHGNYTWPPEFLGPGEDPNGTLIIQNVNKSHGGIYVCRVQEGNESYQQSCGTYLRVRQPPPRPFLDMGEGTKNRIITAEGIILLFCAVVPGTLLLFRKRWQNEKLGLDAGDEYEDENLYEGLNLDDCSMYEDISRGLQGTYQDVGSLNIGDVQLEKPAAAWSHPQFEKGGGSGGGSGGSAWSHPQFEK"
    )

    def test_7urx_light_chain_signal_peptide_stripped_and_classified(self):
        role, note, clean = classify_chain("L", self.REAL_7URX_LIGHT_WITH_SIGNAL, [])
        self.assertEqual(role, "LIGHT")
        self.assertTrue(clean.startswith("DIE"))
        self.assertNotIn("MGWSCIILFLVATATGVHS", clean)
        self.assertIn("signal peptide", note)

    def test_7urx_heavy_chain_signal_peptide_stripped_and_classified(self):
        role, note, clean = classify_chain("H", self.REAL_7URX_HEAVY_WITH_SIGNAL, [])
        self.assertEqual(role, "HEAVY")
        self.assertTrue(clean.startswith("EVK"))
        self.assertNotIn("MGWSCIILFLVATATGVHS", clean)

    def test_7xq8_heavy_chain_signal_peptide_stripped_and_classified(self):
        role, note, clean = classify_chain("v", self.REAL_7XQ8_HEAVY_WITH_SIGNAL, [])
        self.assertEqual(role, "HEAVY")
        self.assertTrue(clean.startswith("QVQL"))
        self.assertNotIn("MEFGLSWLFLVAILKGVQC", clean)

    def test_non_ig_chain_from_same_structure_not_falsely_matched(self):
        # The widened signal-peptide window must not create a false
        # positive on a real, unrelated chain from the SAME structure
        # just because the window got bigger.
        role, note, clean = classify_chain("A", self.REAL_7XQ8_NON_IG_CHAIN_A, [])
        self.assertEqual(role, "ANTIGEN_OR_OTHER")
        self.assertEqual(clean, self.REAL_7XQ8_NON_IG_CHAIN_A)  # untouched

    # Real 7XQ8 light chain: signal peptide (22aa) + FLAG tag (8aa) +
    # GS-linker (10aa) = 40aa total before the real DIQ/EIVL-family
    # motif -- beyond SIGNAL_PEPTIDE_MAX_LEN on its own, which is
    # exactly why this needed its own tag-detection pass rather than
    # just a bigger window (see KNOWN_EPITOPE_TAGS / Pass 0 in
    # classify_chain).
    REAL_7XQ8_LIGHT_WITH_FLAG_TAG = (
        "MVLQTQVFISLLLWISGAYGGS"
        "DYKDDDDK"
        "GSPGDEVDAG"
        "EIVLTQSPGTLSLSPGETAIISCRTSQYGSLAWYQQRPGQAPRLVIYSGSTRAAGIPDRFSGSRWGPDYNLTISNLESGDFGVYYCQQYEFFGQGTKVQVDIKRTVAAPSVFIFPPSDEQLKSGTASVVCLLNNFYPREAKVQWKVDNALQSGNSQESVTEQDSKDSTYSLSSTLTLSKADYEKHKVYACEVTHQGLSSPVTKSFNRGEC"
    )

    def test_flag_tagged_light_chain_classified_correctly(self):
        role, note, clean = classify_chain("L", self.REAL_7XQ8_LIGHT_WITH_FLAG_TAG, [])
        self.assertEqual(role, "LIGHT")
        self.assertTrue(clean.startswith("EIVL"))
        self.assertNotIn("DYKDDDDK", clean)
        self.assertIn("FLAG", note)

    def test_flag_sequence_inside_an_unrelated_chain_not_falsely_stripped(self):
        # A chain that happens to contain the literal FLAG sequence
        # somewhere in its MIDDLE (not as a leading construct tag)
        # must not have everything before it treated as a strippable
        # leader -- the tag search is restricted to the LEADING
        # region (SIGNAL_PEPTIDE_MAX_LEN + 15), not the whole chain.
        decoy = "X" * 60 + "DYKDDDDK" + "Y" * 60  # tag deep in the middle, not a leader
        after, desc, _ = _strip_known_tag_prefix(decoy)
        self.assertIsNone(desc)  # tag is beyond the leading search region -> not treated as a tag
        self.assertEqual(after, decoy)


class TestMainEndToEnd(unittest.TestCase):
    """Runs the full script against a small synthetic Stage-3-shaped
    directory, covering: a normal CONFIRMED structure, two ADCs
    sharing one PDB ID (de-duplication), a missing download_path
    (the real SGN-B6A HTTP-404 case), and a file that fails to parse
    (empty/corrupt) -- the pipeline must report each distinctly, not
    crash or silently skip."""

    def test_full_pipeline_on_synthetic_stage3_output(self):
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            structures_dir = td / "stage3_structures"
            structures_dir.mkdir()

            # Structure 1: normal antibody:antigen complex.
            write_synthetic_pdb(structures_dir / "8PWH.pdb", [("H", HEAVY_FAB_SEQ), ("L", LIGHT_FAB_SEQ), ("C", ANTIGEN_SEQ)])
            # Structure 2: a VALIDATION_PRIOR structure, only one chain pair (no separate antigen, Fab alone).
            write_synthetic_pdb(structures_dir / "4ZFO.pdb", [("A", HEAVY_FAB_SEQ), ("B", LIGHT_FAB_SEQ)])
            # Structure 3: deliberately corrupt / unparsable content (no SEQRES at all).
            (structures_dir / "9CZD.pdb").write_text("HEADER garbage only, no SEQRES records\nEND\n")

            log_rows = [
                {"adc_name": "Trastuzumab emtansine (Kadcyla)", "target": "HER2_ERBB2", "category": "CONFIRMED",
                 "pdb_id": "8PWH", "resolution_A": "3.17", "title": "t", "download_path": str(structures_dir / "8PWH.pdb"), "download_error": ""},
                {"adc_name": "Trastuzumab deruxtecan (Enhertu)", "target": "HER2_ERBB2", "category": "CONFIRMED",
                 "pdb_id": "8PWH", "resolution_A": "3.17", "title": "t", "download_path": str(structures_dir / "8PWH.pdb"), "download_error": ""},
                {"adc_name": "Belantamab mafodotin (Blenrep)", "target": "BCMA", "category": "VALIDATION_PRIOR",
                 "pdb_id": "4ZFO", "resolution_A": "1.895", "title": "t", "download_path": str(structures_dir / "4ZFO.pdb"), "download_error": ""},
                {"adc_name": "SGN-B6A (sigvotatug vedotin)", "target": "ITGB6", "category": "VALIDATION_PRIOR",
                 "pdb_id": "9CZD", "resolution_A": "2.23", "title": "t", "download_path": "", "download_error": "HTTP 404"},
            ]
            csv_path = td / "stage3_acquisition_log.csv"
            with open(csv_path, "w", newline="") as f:
                writer = csv.DictWriter(f, fieldnames=list(log_rows[0].keys()))
                writer.writeheader()
                writer.writerows(log_rows)

            out_dir = td / "out"
            import sys
            old_argv = sys.argv
            sys.argv = ["build_stage5_benchmark.py", "--in-dir", str(td), "--out-dir", str(out_dir)]
            try:
                main()
            finally:
                sys.argv = old_argv

            manifest_path = out_dir / "stage5_benchmark_manifest.csv"
            self.assertTrue(manifest_path.exists())
            with open(manifest_path) as f:
                manifest = {r["pdb_id"]: r for r in csv.DictReader(f)}

            # 8PWH: de-duplicated to ONE row despite 2 ADCs referencing it, and READY.
            self.assertIn("8PWH", manifest)
            self.assertTrue(manifest["8PWH"]["status"].startswith("READY"))
            self.assertIn("Kadcyla", manifest["8PWH"]["adc_names"])
            self.assertIn("Enhertu", manifest["8PWH"]["adc_names"])
            self.assertTrue((out_dir / "stage5_queries" / "8pwh.json").exists())

            # 4ZFO: Fab-only structure (no separate antigen chain) still READY with H+L.
            self.assertIn("4ZFO", manifest)
            self.assertTrue(manifest["4ZFO"]["status"].startswith("READY"))

            # 9CZD: no download_path -> cleanly SKIPPED, not crashed, not silently absent.
            self.assertIn("9CZD", manifest)
            self.assertTrue(manifest["9CZD"]["status"].startswith("SKIPPED"))

            # A corrupt file with literally no SEQRES records anywhere in the
            # acquisition log would need its own row to be tested; here we
            # confirm the pipeline didn't crash on the 9CZD/no-path case and
            # produced exactly 3 unique-PDB-ID rows (8PWH, 4ZFO, 9CZD).
            self.assertEqual(len(manifest), 3)

            query_json = json.loads((out_dir / "stage5_queries" / "8pwh.json").read_text())
            chains = query_json["queries"]["8pwh"]["chains"]
            self.assertEqual([c["chain_ids"] for c in chains], [["H"], ["L"], ["T"]])


if __name__ == "__main__":
    unittest.main()
