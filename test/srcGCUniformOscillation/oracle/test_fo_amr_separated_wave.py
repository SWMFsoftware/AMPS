"""Decision-only controls for rejected versus incomplete oblique screens."""

from dataclasses import asdict
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

import fo_amr_separated_wave as wave
import fo_amr_separated_wave_score as scorer


class RejectionTest(unittest.TestCase):
    def setUp(self):
        self.temp = TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        (self.root / "card.md").write_text("Scoring control only. Constant upstream signals force rejection.")
        for name in ("A", "B", "C"):
            setup = wave.SETUPS[name]
            if not wave.analytic_screen(self.root, name)["admitted"]:
                continue
            wave.case_dir(self.root, name, "primary").mkdir(parents=True)
            for n in wave.UNIFORM:
                meta = wave.case_path(self.root, name, "primary", "uniform", n)
                wave.write_json(meta, {"setup": asdict(setup), "role": "scorer test only"})
                for steps in wave.STEPS_PER_TIME:
                    t = np.arange(setup.end_time * steps + 1) * (1 / steps)
                    path = wave.case_path(self.root, name, "primary", "uniform", n, steps)
                    np.savez_compressed(path, time=t, fields=np.ones((len(t), 2, 2)))
            self.assertFalse(wave.uniform_screen(self.root, name)["admitted"])

    def test_complete_rejections_skip(self):
        with patch.object(scorer, "compare", return_value={"checks": {}}) as normal:
            result = scorer.score(self.root)
        normal.assert_called_once_with(self.root, "normal")
        self.assertEqual(result["oblique"]["checks"]["reflection"], "SKIPPED")

    def test_missing_rejection_is_error(self):
        (self.root / "C" / "analytic.json").unlink()
        with self.assertRaises(FileNotFoundError):
            scorer.score(self.root)

    def test_changed_uniform_evidence_is_error(self):
        meta = wave.case_path(self.root, "A", "primary", "uniform", 32)
        meta.write_text(meta.read_text() + "\n")
        with self.assertRaisesRegex(ValueError, "Unverified uniform rejection"):
            scorer.score(self.root)

    def test_admission_without_lock_is_error(self):
        path = self.root / "A" / "uniform-screen.json"
        screen = wave.read(path)
        screen["admitted"] = True
        path.unlink()
        wave.write_json(path, screen)
        with self.assertRaisesRegex(ValueError, "admitted candidate without a lock"):
            scorer.score(self.root)


if __name__ == "__main__":
    unittest.main()
