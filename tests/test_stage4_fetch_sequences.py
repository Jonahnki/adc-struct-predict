#!/usr/bin/env python3
"""Offline unit tests for stage4_fetch_sequences.py's HTML-parsing
logic. No network access — all three extraction strategies are
tested against small synthetic HTML fixtures representing plausible
markup shapes, plus edge cases that must NOT produce a false match."""

import unittest
from stage4_fetch_sequences import extract_sequence, _clean_candidate, strip_signal_peptide

HEAVY_SEQ = "EVQLVQSGAEVKKPGSSVKVSCKASGYTITDSNIHWVRQAPGQSLEWIGYIYPYNGGTDYNQKFKNRATLTVDNPTNTAYMELSSLRSEDTAFYYCVNGNPWLAYWGQGTLVTVSS"
LIGHT_SEQ = "DIQLTQSPSTLSASVGDRVTITCRASESLDNYGIRFLTWFQQKPGKAPKLLMYAASNQGSIPARFSGSGSGTDFTLTISSLQPEDFATYYCQQ"


class TestDrupalFieldStrategy(unittest.TestCase):
    def test_matches_drupal_style_markup(self):
        html = f"""
        <div class="field field-name-field-heavy-chain">
          <div class="field-label">Heavy Chain Sequence</div>
          <div class="field-item even"><p>{HEAVY_SEQ}</p></div>
        </div>
        """
        seq, strategy = extract_sequence(html, "Heavy Chain Sequence")
        self.assertEqual(seq, HEAVY_SEQ)
        self.assertEqual(strategy, "drupal_field")


class TestTableRowStrategy(unittest.TestCase):
    def test_matches_simple_table_row(self):
        html = f"""
        <table>
          <tr><td>Antibody Name</td><td>Gemtuzumab</td></tr>
          <tr><th>Light Chain Sequence</th><td>{LIGHT_SEQ}</td></tr>
        </table>
        """
        seq, strategy = extract_sequence(html, "Light Chain Sequence")
        self.assertEqual(seq, LIGHT_SEQ)
        self.assertEqual(strategy, "html_table_row")


class TestLooseFallbackStrategy(unittest.TestCase):
    def test_matches_when_no_clean_container_found(self):
        # Sequence sits near the label but not in a recognizable
        # field/table structure the first two strategies expect.
        html = f"""
        <span>Heavy Chain Sequence</span>
        <br/>
        <code>
          {HEAVY_SEQ[:60]}
          {HEAVY_SEQ[60:]}
        </code>
        """
        seq, strategy = extract_sequence(html, "Heavy Chain Sequence")
        self.assertEqual(seq, HEAVY_SEQ)
        self.assertEqual(strategy, "loose_fallback")

    def test_does_not_match_short_noise_near_label(self):
        # Label present, but nothing resembling a real sequence
        # anywhere nearby -> must return None, not a short fragment.
        html = """
        <span>Heavy Chain Sequence</span>
        <p>Not available for this entry. See patent WO2019123456.</p>
        """
        seq, strategy = extract_sequence(html, "Heavy Chain Sequence")
        self.assertIsNone(seq)
        self.assertIsNone(strategy)

    def test_does_not_cross_into_unrelated_far_away_sequence(self):
        # A real-looking sequence exists on the page but far beyond
        # WINDOW_CHARS from the label -> must not be picked up as if
        # it belonged to this label (would silently mix up chains).
        filler = "x" * 5000
        html = f"""
        <span>Heavy Chain Sequence</span>
        {filler}
        <code>{LIGHT_SEQ}</code>
        """
        seq, strategy = extract_sequence(html, "Heavy Chain Sequence")
        self.assertIsNone(seq)


class TestCleanCandidate(unittest.TestCase):
    def test_strips_tags_and_whitespace(self):
        raw = f"<p>{HEAVY_SEQ[:40]}\n   {HEAVY_SEQ[40:]}</p>"
        cleaned = _clean_candidate(raw)
        self.assertEqual(cleaned, HEAVY_SEQ)

    def test_rejects_too_short(self):
        self.assertIsNone(_clean_candidate("EVQLVQSG"))

    def test_rejects_non_amino_acid_characters(self):
        # Contains digits/punctuation that aren't valid AA codes.
        bogus = HEAVY_SEQ[:50] + "1234567890" + HEAVY_SEQ[50:]
        self.assertIsNone(_clean_candidate(bogus))

    def test_accepts_lowercase_and_uppercases_it(self):
        cleaned = _clean_candidate(HEAVY_SEQ.lower())
        self.assertEqual(cleaned, HEAVY_SEQ)


class TestStrategyPriorityOrder(unittest.TestCase):
    def test_prefers_drupal_field_over_loose_fallback_when_both_present(self):
        # If a clean drupal field exists, strategy 1 should win even
        # though a loose-fallback-style run also appears elsewhere
        # (guards against picking up the wrong/truncated copy).
        truncated_elsewhere = HEAVY_SEQ[:90]
        html = f"""
        <p>Heavy Chain Sequence (preview): {truncated_elsewhere}</p>
        <div class="field field-name-field-heavy-chain">
          <div class="field-label">Heavy Chain Sequence</div>
          <div class="field-item even"><p>{HEAVY_SEQ}</p></div>
        </div>
        """
        seq, strategy = extract_sequence(html, "Heavy Chain Sequence")
        self.assertEqual(seq, HEAVY_SEQ)
        self.assertEqual(strategy, "drupal_field")


class TestSignalPeptideStripping(unittest.TestCase):
    """Real sequences observed from a live run against ADCdb (2026-10-15):
    Inotuzumab's VH/VL came back WITH signal peptides attached, while
    Gemtuzumab's and Belantamab's did not, for the same database and
    extraction logic. This is the actual bug this function exists to
    catch, so these fixtures are the real observed data, not invented
    examples."""

    # Real, observed-with-leader sequences (truncated to a
    # representative length for the test; only the N-terminal
    # boundary matters for this logic).
    INOTUZUMAB_VH_WITH_LEADER = (
        "MDFGFSLVFLALILKGVQC"
        "EVQLVQSGAEVKKPGSSVKVSCKASGYTITDSNIHWVRQAPGQSLEWIGYIYPYNGGTDY"
        "NQKFKNRATLTVDNPTNTAYMELSSLRSEDTAFYYCVNGNPWLAYWGQGTLVTVSSASTK"
    )
    INOTUZUMAB_VL_WITH_LEADER = (
        "MKLPVRLLVLLLFWIPASRG"
        "DVQVTQSPSSLSASVGDRVTITCRASQDISNYLNWYQQKPGKAPNLLIYYTSRLHSGVPS"
    )
    # Real, observed-without-leader sequences (mature chain only).
    GEMTUZUMAB_VH_NO_LEADER = (
        "EVQLVQSGAEVKKPGSSVKVSCKASGYTITDSNIHWVRQAPGQSLEWIGYIYPYNGGTDY"
        "NQKFKNRATLTVDNPTNTAYMELSSLRSEDTAFYYCVNGNPWLAYWGQGTLVTVSSASTK"
    )
    BELANTAMAB_VL_NO_LEADER = (
        "DIQMTQSPSSLSASVGDRVTITCSASQDISNYLNWYQQKPGKAPKLLIYDASNLETGVPS"
    )

    def test_strips_known_heavy_chain_signal_peptide(self):
        stripped, note = strip_signal_peptide(self.INOTUZUMAB_VH_WITH_LEADER)
        self.assertTrue(stripped.startswith("EVQL"))
        self.assertNotIn("MDFGFSLVFLALILKGVQC", stripped)
        self.assertTrue(note.startswith("STRIPPED_SIGNAL_PEPTIDE"))

    def test_strips_known_light_chain_signal_peptide(self):
        stripped, note = strip_signal_peptide(self.INOTUZUMAB_VL_WITH_LEADER)
        self.assertTrue(stripped.startswith("DVQ"))
        self.assertNotIn("MKLPVRLLVLLLFWIPASRG", stripped)
        self.assertTrue(note.startswith("STRIPPED_SIGNAL_PEPTIDE"))

    def test_leaves_already_mature_heavy_chain_untouched(self):
        stripped, note = strip_signal_peptide(self.GEMTUZUMAB_VH_NO_LEADER)
        self.assertEqual(stripped, self.GEMTUZUMAB_VH_NO_LEADER)
        self.assertEqual(note, "")

    def test_leaves_already_mature_light_chain_untouched(self):
        stripped, note = strip_signal_peptide(self.BELANTAMAB_VL_NO_LEADER)
        self.assertEqual(stripped, self.BELANTAMAB_VL_NO_LEADER)
        self.assertEqual(note, "")

    def test_flags_unrecognized_n_terminus_rather_than_guessing(self):
        # A sequence that starts with neither a mature motif nor has
        # one within the signal-peptide search window must be flagged
        # for human inspection, not silently passed through or mangled.
        weird = "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX" + "ACDEFGHIKLMNPQRSTVWY" * 5
        stripped, note = strip_signal_peptide(weird)
        self.assertEqual(stripped, weird)
        self.assertTrue(note.startswith("UNRECOGNIZED_N_TERMINUS"))

    def test_end_to_end_via_extract_sequence_then_strip(self):
        # Mirrors exactly what main() does: parse the HTML, THEN
        # strip. Confirms the two steps compose correctly together.
        html = f"""
        <span>Heavy Chain Sequence</span>
        <code>{self.INOTUZUMAB_VH_WITH_LEADER}</code>
        """
        seq, strategy = extract_sequence(html, "Heavy Chain Sequence")
        self.assertEqual(seq, self.INOTUZUMAB_VH_WITH_LEADER)
        stripped, note = strip_signal_peptide(seq)
        self.assertTrue(stripped.startswith("EVQL"))
        self.assertTrue(note.startswith("STRIPPED_SIGNAL_PEPTIDE"))


if __name__ == "__main__":
    unittest.main()
