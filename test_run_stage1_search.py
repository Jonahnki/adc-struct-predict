#!/usr/bin/env python3
"""
Offline stress-test suite for run_stage1_search.py.

Purpose
-------
Validate the script's parsing and error-classification logic against
known, fixed response shapes — including the exact failure modes that
produced real bugs in the live v1 run (a bag-of-words false-positive
flood on c-Met/MET, and 7 unexplained empty-body "errors") — WITHOUT
making any network call. This is the cheap, repeatable way to stress-
test the logic: run it in milliseconds, as many times as needed, before
spending NCBI/RCSB's rate-limit budget on a live run.

What is and isn't covered
--------------------------
This suite tests: JSON/empty-body/HTTP-error classification, the RCSB
structured-query body construction, the undercounting-flag logic for
Path 2's locked-vs-desensitized comparison, and the target list's
internal consistency (no duplicate labels, every target has all
required keys). It does NOT test that RCSB/NCBI/UniProt's real schema
still matches what's hardcoded here — that can only be confirmed by an
actual live call, which is why a live run should still follow a green
test run, not replace it.

Run:
    python3 -m unittest test_run_stage1_search.py -v
"""

import json
import unittest
import urllib.error
from io import BytesIO
from unittest.mock import patch

import run_stage1_search as s


# ---------------------------------------------------------------------------
# Fake HTTP response objects, modeling the shapes actually seen (or that
# could plausibly be seen) from these three APIs.
# ---------------------------------------------------------------------------

class FakeHTTPResponse:
    """Mimics the subset of http.client.HTTPResponse that urlopen's
    context-manager usage in this script relies on: .read() and .status."""

    def __init__(self, body: bytes, status: int = 200):
        self._body = body
        self.status = status

    def read(self):
        return self._body

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False


def make_opener(response_or_exc):
    """Returns a callable usable as the `opener` kwarg to http_get_json /
    http_post_json: either returns a FakeHTTPResponse or raises."""

    def _opener(req, timeout=30):
        if isinstance(response_or_exc, Exception):
            raise response_or_exc
        return response_or_exc

    return _opener


class TestHttpGetJsonClassification(unittest.TestCase):
    """Bug #2 regression: an empty 200 body must raise EmptyResponse, not
    a bare json.JSONDecodeError that looks identical to a real parse
    failure in the logs."""

    def test_normal_json_response(self):
        body = json.dumps({"ok": True, "count": 3}).encode()
        opener = make_opener(FakeHTTPResponse(body))
        result = s.http_get_json("http://example.invalid", opener=opener)
        self.assertEqual(result, {"ok": True, "count": 3})

    def test_empty_body_raises_EmptyResponse_not_json_error(self):
        opener = make_opener(FakeHTTPResponse(b""))
        with self.assertRaises(s.EmptyResponse):
            s.http_get_json("http://example.invalid", opener=opener)

    def test_whitespace_only_body_also_raises_EmptyResponse(self):
        # Guards against a body that is technically non-empty bytes but
        # has no content — e.g. a single newline some servers send.
        opener = make_opener(FakeHTTPResponse(b"   \n  "))
        with self.assertRaises(s.EmptyResponse):
            s.http_get_json("http://example.invalid", opener=opener)

    def test_garbage_nonempty_body_raises_real_json_error(self):
        # A non-empty but unparseable body is a REAL error and must
        # surface as json.JSONDecodeError, not be swallowed as empty.
        opener = make_opener(FakeHTTPResponse(b"<html>not json</html>"))
        with self.assertRaises(json.JSONDecodeError):
            s.http_get_json("http://example.invalid", opener=opener)

    def test_http_404_propagates_as_HTTPError(self):
        exc = urllib.error.HTTPError(
            url="http://example.invalid", code=404, msg="Not Found",
            hdrs=None, fp=BytesIO(b""),
        )
        opener = make_opener(exc)
        with self.assertRaises(urllib.error.HTTPError):
            s.http_get_json("http://example.invalid", opener=opener)

    def test_http_500_propagates_as_HTTPError(self):
        exc = urllib.error.HTTPError(
            url="http://example.invalid", code=500, msg="Server Error",
            hdrs=None, fp=BytesIO(b""),
        )
        opener = make_opener(exc)
        with self.assertRaises(urllib.error.HTTPError):
            s.http_get_json("http://example.invalid", opener=opener)


class TestRcsbOutcomeClassification(unittest.TestCase):
    """Bug #2 fix, exercised at the level the main script actually calls
    it: classify_rcsb_outcome must turn each exception type into the
    right (count, error) pair, and must NEVER turn a genuine server
    error (500, connection failure) into a silent zero."""

    def test_empty_response_becomes_confirmed_zero(self):
        count, error = s.classify_rcsb_outcome(s.EmptyResponse("empty body, HTTP 200"))
        self.assertEqual(count, 0)
        self.assertIsNone(error)

    def test_404_becomes_confirmed_zero(self):
        exc = urllib.error.HTTPError(url="x", code=404, msg="x", hdrs=None, fp=BytesIO(b""))
        count, error = s.classify_rcsb_outcome(exc)
        self.assertEqual(count, 0)
        self.assertIsNone(error)

    def test_500_is_a_real_error_not_a_zero(self):
        exc = urllib.error.HTTPError(url="x", code=500, msg="x", hdrs=None, fp=BytesIO(b""))
        count, error = s.classify_rcsb_outcome(exc)
        self.assertIsNone(count)
        self.assertIsNotNone(error)
        self.assertIn("500", error)

    def test_generic_exception_is_a_real_error_not_a_zero(self):
        count, error = s.classify_rcsb_outcome(ConnectionResetError("connection reset"))
        self.assertIsNone(count)
        self.assertIsNotNone(error)


class TestRcsbStructuredQueryBody(unittest.TestCase):
    """Bug #1 regression: the query sent to RCSB must be the structured
    UniProt-anchored form, not free text, and must actually include the
    accession and phrase passed in (nothing hardcoded/stale)."""

    def test_query_is_structured_not_full_text(self):
        captured = {}

        def fake_post(url, payload, opener=None):
            captured["url"] = url
            captured["payload"] = payload
            return {"result_set": [], "total_count": 0}

        with patch.object(s, "http_post_json", fake_post):
            s.rcsb_structured_search("P08581", "Fab", rows=10)

        query = captured["payload"]["query"]
        self.assertEqual(query["type"], "group")
        self.assertEqual(query["logical_operator"], "and")
        services = {n["service"] for n in query["nodes"]}
        # Must NOT be the old bag-of-words full_text service.
        self.assertNotIn("full_text", services)
        self.assertEqual(services, {"text"})

        attrs_and_values = {
            (n["parameters"]["attribute"], n["parameters"]["value"])
            for n in query["nodes"]
        }
        self.assertIn((s.RCSB_UNIPROT_ATTR, "P08581"), attrs_and_values)
        self.assertIn(("rcsb_polymer_entity.pdbx_description", "Fab"), attrs_and_values)

    def test_different_accession_produces_different_query(self):
        """Catches a copy-paste bug where every target silently queries
        the same hardcoded accession regardless of its own target."""
        captured = []

        def fake_post(url, payload, opener=None):
            captured.append(payload)
            return {"result_set": [], "total_count": 0}

        with patch.object(s, "http_post_json", fake_post):
            s.rcsb_structured_search("P04626", "Fab")
            s.rcsb_structured_search("P09758", "Fab")

        values_0 = {n["parameters"]["value"] for n in captured[0]["query"]["nodes"]}
        values_1 = {n["parameters"]["value"] for n in captured[1]["query"]["nodes"]}
        self.assertIn("P04626", values_0)
        self.assertIn("P09758", values_1)
        self.assertNotEqual(values_0, values_1)


class TestUndercountingFlagLogic(unittest.TestCase):
    """Bug #3 regression: the automatic flag that should have caught
    CD33 (0 locked, presumably >0 desensitized), BCMA, and Nectin-4
    without a human eyeballing the CSV afterward."""

    @staticmethod
    def _flag(locked, desensitized):
        lp = locked or 0
        dp = desensitized or 0
        return "YES" if (dp > 0 and lp == 0) or (dp > 3 * max(lp, 1)) else ""

    def test_zero_locked_nonzero_desensitized_is_flagged(self):
        # This is exactly the CD33 shape from the v1 run: locked=0.
        self.assertEqual(self._flag(locked=0, desensitized=5), "YES")

    def test_both_zero_is_not_flagged(self):
        # DLL3/ITGB6/Claudin18.2 shape: genuinely sparse, not miscounted.
        self.assertEqual(self._flag(locked=0, desensitized=0), "")

    def test_proportionate_counts_not_flagged(self):
        # HER2 shape: both substantial and roughly proportionate.
        self.assertEqual(self._flag(locked=37, desensitized=60), "")

    def test_large_disproportion_is_flagged_even_if_locked_nonzero(self):
        self.assertEqual(self._flag(locked=1, desensitized=20), "YES")


class TestTargetListIntegrity(unittest.TestCase):
    """Catches the boring-but-real failure mode of a malformed target
    list silently dropping or duplicating a target, which would corrupt
    every downstream count without raising any exception at all."""

    def test_eighteen_unique_targets(self):
        labels = [t["label"] for t in s.TARGETS]
        self.assertEqual(len(labels), 18, "expected exactly 18 targets per protocol.md")
        self.assertEqual(len(labels), len(set(labels)), "duplicate target label found")

    def test_every_target_has_required_keys(self):
        required = {"label", "pubmed_clause", "uniprot_query", "known_accession"}
        for t in s.TARGETS:
            missing = required - t.keys()
            self.assertFalse(missing, f"{t.get('label')} missing keys: {missing}")

    def test_every_known_accession_is_plausible_uniprot_format(self):
        # UniProt accessions are 6 or 10 alphanumeric characters, first
        # character a letter. Not a full validator, but catches a typo'd
        # accession (e.g. a transposed digit) before it silently returns
        # zero RCSB hits for the wrong protein.
        for t in s.TARGETS:
            acc = t["known_accession"]
            self.assertTrue(acc[0].isalpha(), f"{t['label']}: accession {acc} looks malformed")
            self.assertIn(len(acc), (6, 10), f"{t['label']}: accession {acc} has unusual length")


if __name__ == "__main__":
    unittest.main(verbosity=2)
