"""Exercise the distinction between integration and qualification statuses."""

import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tool"))

from goce_phase3_integration import assemble


class IntegrationStatusTest(unittest.TestCase):
    def setUp(self):
        # These are small status-report fixtures. No force or observation
        # values enter the tests because the technical auditors supply those.
        self.receipts = {
            "configuration": {
                "normal_production_build": {"status": "PASS", "source_revision": "fixture"},
                "independent_native_control": {"status": "PASS"},
                "historical_prefix_replay": {"status": "EXACT"},
                "qualification": {"status": "OPEN", "production_configuration_frozen": False},
            },
            "sparta": {
                "schema": "goce-phase3-sparta-evidence/1",
                "status": "PASS",
                "controlled_amps_sparta": {
                    "status": "PASS", "screens": 20, "screens_passed": 20,
                    "scored_force_windows": 80, "native_amps_force_matches_last_history_window": True,
                },
                "archived_goce_sparta": {
                    "status": "SKIPPED", "integrity": "PASS", "blockers": ["original surface"],
                },
            },
            "slab_readback": {
                "status": "PASS",
                "historical_outcomes": {
                    "v2_original": {"PASS": 18, "FAIL": 6},
                    "v4_mixed": {"PASS": 20, "FAIL": 4},
                    "v6": {"PASS": 2},
                    "v7": {"PASS": 4},
                },
            },
            "slab_replay": {
                "replay_only": True, "independent_realizations": 0,
                "runs": {name: {"status": "PASS"} for name in
                         ("dria-v6-mix", "diffuse-60-r1", "diffuse-60-r1-native")},
            },
            "nightly": {
                "schema": "goce-nightly-integration/1", "source_revision": "fixture",
                "status": "PASS",
                "tests": {
                    "GOCE-flight-epoch-042": {"status": "PASS"},
                    "GOCE-wall-selection": {"status": "PASS"},
                },
            },
        }

    def build(self):
        with tempfile.TemporaryDirectory() as directory:
            paths = {name: Path(directory) / f"{name}.json" for name in self.receipts}
            for name, path in paths.items():
                path.write_text(json.dumps(self.receipts[name]))
            return assemble(paths)

    def test_preserves_open_and_failed_qualification(self):
        result = self.build()
        self.assertEqual(result["integration_status"], "PASS")
        self.assertEqual(result["qualification"]["production_numerical"], "OPEN")
        self.assertEqual(result["qualification"]["archived_goce_sparta"], "SKIPPED")
        self.assertEqual(result["qualification"]["slab_historical_outcomes"]["v2_original"]["FAIL"], 6)

    def test_propagates_nightly_error(self):
        self.receipts["nightly"]["status"] = "ERROR"
        self.receipts["nightly"]["tests"]["GOCE-wall-selection"]["status"] = "ERROR"
        self.assertEqual(self.build()["integration_status"], "ERROR")

    def test_preserves_failed_exact_replay(self):
        self.receipts["configuration"]["historical_prefix_replay"]["status"] = "DIFFERENT"
        result = self.build()
        self.assertEqual(result["historical_prefix_identity"], "DIFFERENT")
        self.assertEqual(result["integration_status"], "FAIL")

    def test_catches_physically_unqualified_archival_pass(self):
        self.receipts["sparta"]["archived_goce_sparta"]["status"] = "PASS"
        with self.assertRaisesRegex(ValueError, "benchmark inputs"):
            self.build()

    def test_rejects_independent_credit_for_replays(self):
        self.receipts["slab_replay"]["independent_realizations"] = 3
        with self.assertRaisesRegex(ValueError, "dependent replays"):
            self.build()


if __name__ == "__main__":
    unittest.main()
