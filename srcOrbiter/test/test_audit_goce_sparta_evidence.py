#!/usr/bin/env python3
"""Infrastructure failures and scientific status semantics for the evidence audit."""

import hashlib
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
from zipfile import ZipFile

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tool"))
import audit_goce_sparta_evidence as audit


class EvidenceAuditTests(unittest.TestCase):
    def test_bad_hash_rejected(self):
        expected = hashlib.sha256(b"original").hexdigest()
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "receipt"
            path.write_bytes(b"altered")
            with self.assertRaisesRegex(ValueError, "SHA-256 mismatch"):
                audit.checked_bytes(path, expected)

    def test_missing_evidence_rejected(self):
        with TemporaryDirectory() as tmp:
            with self.assertRaises(FileNotFoundError):
                audit.checked_bytes(Path(tmp) / "unavailable", "e" * 64)

    def test_bad_crc_rejected_independently(self):
        # Deliberately damage the raw stored member and pin the modified
        # archive hash, so this test reaches the separate ZIP CRC check.
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "fixture.zip"
            with ZipFile(path, "w") as writer:
                writer.writestr("member", b"original1234")
            changed = path.read_bytes().replace(b"original1234", b"altered01234")
            path.write_bytes(changed)
            with self.assertRaisesRegex(ValueError, "ZIP CRC mismatch"):
                audit.read_zip_member(path, hashlib.sha256(changed).hexdigest(), "member")

    def run_fixture(self, goce=None, slab=None, goce_error=None, slab_error=None):
        # Fixtures in this method exercise only evidence reporting. No
        # simulation or observational record is supplied or scored.
        with TemporaryDirectory() as tmp, patch.object(
            audit, "audit_archive", return_value=goce, side_effect=goce_error,
        ), patch.object(audit, "audit_control", return_value=slab, side_effect=slab_error):
            output = Path(tmp) / "output"
            code = audit.verify(*(Path(tmp),)*6, output)
            return code, json.loads((output / "evidence.json").read_text())

    def test_control_pass_does_not_promote_archive(self):
        code, receipt = self.run_fixture(goce=dict(status="SKIPPED", integrity="PASS"),
                                         slab=dict(status="PASS", integrity="PASS"))
        self.assertEqual(code, 0)
        self.assertEqual(receipt["archived_goce_sparta"]["status"], "SKIPPED")
        self.assertEqual(receipt["controlled_amps_sparta"]["status"], "PASS")

    def test_archive_integrity_error_keeps_control_receipt(self):
        code, receipt = self.run_fixture(goce_error=ValueError("corrupt archive"),
                                         slab=dict(status="PASS", integrity="PASS"))
        self.assertEqual(code, 2)
        self.assertEqual(receipt["status"], "ERROR")
        self.assertEqual(receipt["archived_goce_sparta"]["status"], "SKIPPED")
        self.assertEqual(receipt["archived_goce_sparta"]["integrity"], "ERROR")
        self.assertEqual(receipt["controlled_amps_sparta"]["status"], "PASS")
        self.assertTrue(receipt["archived_goce_sparta"]["blockers"])

    def test_missing_control_retains_archival_blocker(self):
        code, receipt = self.run_fixture(goce=dict(status="SKIPPED", integrity="PASS"),
                                         slab_error=FileNotFoundError("missing force sample"))
        self.assertEqual(code, 2)
        self.assertEqual(receipt["controlled_amps_sparta"]["status"], "ERROR")
        self.assertEqual(receipt["archived_goce_sparta"]["status"], "SKIPPED")

    def test_numerical_gate_failure_distinct_from_integrity_error(self):
        code, receipt = self.run_fixture(goce=dict(status="SKIPPED", integrity="PASS"),
                                         slab=dict(status="FAIL", integrity="PASS"))
        self.assertEqual(code, 1)
        self.assertEqual(receipt["status"], "FAIL")
        self.assertEqual(receipt["controlled_amps_sparta"]["integrity"], "PASS")


if __name__ == "__main__":
    unittest.main()
