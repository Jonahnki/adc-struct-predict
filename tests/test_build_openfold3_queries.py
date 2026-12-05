#!/usr/bin/env python3
"""Offline unit tests for build_openfold3_queries.py's query-JSON schema.

This script previously had ZERO test coverage, and shipped the same
query-JSON schema bug Stage 5's build_stage5_benchmark.py had: chain_ids
written as a bare string instead of a list, and use_msas/use_main_msas/
use_paired_msas written per-chain even though those fields don't exist
on OpenFold3's real Chain model at all (only at the Query level, where
they already default to True). The bug was only caught by a live
--query-json dry run against the actually-installed OpenFold3 package
on a GPU instance, which rejected it with 9 pydantic "extra_forbidden"
errors. These tests pin the corrected, verified schema so a regression
back to the wrong shape fails offline, immediately, for free."""

import unittest
from build_openfold3_queries import build_query_json

HEAVY_SEQ = "EVQLVQSGAEVKKPGSSVKVSCKASGYTITDSNIHWVRQAPGQSLEWIGYIYPYNGGTDYNQKFKNRATLTVDNPTNTAYMELSSLRSEDTAFYYCVNGNPWLAYWGQGTLVTVSS"
LIGHT_SEQ = "DIQLTQSPSTLSASVGDRVTITCRASESLDNYGIRFLTWFQQKPGKAPKLLMYAASNQGSIPARFSGSGSGTDFTLTISSLQPEDFATYYCQQ"
TARGET_SEQ = "MGPRSWLLLLLLLLLALGCS" + "A" * 150


class TestBuildQueryJsonSchema(unittest.TestCase):
    def test_chain_ids_are_lists_not_bare_strings(self):
        name, query = build_query_json(
            "Test ADC", {"VH": HEAVY_SEQ, "VL": LIGHT_SEQ}, TARGET_SEQ, "Test Target"
        )
        chains = query["queries"][name]["chains"]
        self.assertEqual(len(chains), 3)
        ids = [c["chain_ids"] for c in chains]
        self.assertEqual(ids, [["H"], ["L"], ["T"]])
        for c in chains:
            self.assertIsInstance(c["chain_ids"], list)

    def test_no_per_chain_msa_fields_leak_in(self):
        # use_msas/use_main_msas/use_paired_msas do not exist on the
        # per-chain Chain model in OpenFold3's real schema -- confirmed
        # against the installed package's Pydantic model
        # (inference_query_format.py) and its own example query JSON.
        name, query = build_query_json(
            "Test ADC", {"VH": HEAVY_SEQ, "VL": LIGHT_SEQ}, TARGET_SEQ, "Test Target"
        )
        chains = query["queries"][name]["chains"]
        for c in chains:
            self.assertNotIn("use_msas", c)
            self.assertNotIn("use_main_msas", c)
            self.assertNotIn("use_paired_msas", c)

    def test_handles_missing_light_chain(self):
        name, query = build_query_json(
            "VH Only ADC", {"VH": HEAVY_SEQ}, TARGET_SEQ, "Test Target"
        )
        chains = query["queries"][name]["chains"]
        ids = [c["chain_ids"] for c in chains]
        self.assertEqual(ids, [["H"], ["T"]])

    def test_molecule_type_is_lowercase_protein(self):
        # Confirmed against OpenFold3's own example
        # (examples/example_inference_inputs/query_multimer.json):
        # molecule_type is lowercase "protein", not "PROTEIN" or an enum name.
        name, query = build_query_json(
            "Test ADC", {"VH": HEAVY_SEQ, "VL": LIGHT_SEQ}, TARGET_SEQ, "Test Target"
        )
        chains = query["queries"][name]["chains"]
        for c in chains:
            self.assertEqual(c["molecule_type"], "protein")

    def test_query_name_is_slugified_and_used_as_key(self):
        name, query = build_query_json(
            "Gemtuzumab ozogamicin (Mylotarg)", {"VH": HEAVY_SEQ, "VL": LIGHT_SEQ},
            TARGET_SEQ, "CD33",
        )
        self.assertIn(name, query["queries"])
        self.assertNotIn(" ", name)


if __name__ == "__main__":
    unittest.main()
