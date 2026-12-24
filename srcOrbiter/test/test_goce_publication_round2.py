"""Check the Round 2 progress reader using only file and process metadata."""

import hashlib
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import time
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tool"))
from goce_publication_round2 import CAMPAIGNS, Job, check_inputs, progress, register_seeds, scheduled, snapshot


def write_plan(folder, **data):
    raw = json.dumps(data).encode()
    (folder / "plan.json").write_bytes(raw)
    (folder / "plan.sha256").write_text(hashlib.sha256(raw).hexdigest() + "  plan.json\n")


class Round2ProgressTests(unittest.TestCase):
    def test_independent_cohort_inventory(self):
        # These are job identifiers only. Never manufacture solver records
        # or sampled values to score a numerical or observational criterion.
        with TemporaryDirectory() as tmp:
            repo = Path(tmp)
            base = repo / "test_output/srcOrbiter"
            for folder in CAMPAIGNS.values():
                (base / folder).mkdir(parents=True)
            root = base / CAMPAIGNS["A"]
            jobs = []
            for epoch, size in (("013", 28), ("025", 12), ("038", 24)):
                for rep in range(1, size + 1):
                    ident = f"{epoch}-r{rep:02d}"
                    first = 1 + 6 * len(jobs)
                    jobs.append(dict(id=ident, case="two-orbits-" + epoch, replicate=rep,
                                     directory=str((root / ident).relative_to(repo)), seed=first,
                                     rank_seeds=list(range(first, first + 6))))
            write_plan(root, jobs=jobs)
            self.assertEqual(snapshot(repo)["streams"]["C"]["status"], "no plan")
            trials = []
            for speed in (2, 5, 10):
                for law in ("cll", "dria"):
                    for angle in (0, 45, 75, 85):
                        for rep in range(1, 9):
                            state = f"{law}-s{speed}-a{angle:02d}-o"
                            trials.append(dict(name=state, replicate=rep, path=f"{rep}/{state}",
                                               spec=dict(seed=500 + len(trials))))
            write_plan(base / CAMPAIGNS["B"], trials=trials)
            pairs = {f"{engine}-{rep:02d}": dict(engine=engine, ranks=1, seed=first + rep)
                     for first, engine in ((700, "amps"), (800, "sparta")) for rep in range(1, 9)}
            write_plan(base / CAMPAIGNS["C"], jobs=pairs)
            rows = snapshot(repo)
            self.assertEqual(rows["distinct_seed_ids"], 592)
            self.assertEqual([s["pending"] for s in rows["streams"].values()], [64, 192, 16])
            for index in (1, 2):
                target = (base / CAMPAIGNS["B"] / trials[0]["path"] /
                          f"attempt-{index:03d}" / trials[0]["name"])
                target.mkdir(parents=True)
                (target / "run.log").write_text(f"Iteration: {index}\n")
            summary = snapshot(repo)["streams"]["B"]
            self.assertEqual(summary["started"], 1)
            self.assertEqual(summary["outstanding_logs"][0]["last_printed_iteration"], 2)
            (root / "plan.sha256").write_text("stale")
            with self.assertRaisesRegex(ValueError, "digest mismatch"):
                snapshot(repo)
            # A duplicate with the same total count is still an incomplete
            # balanced design, even if each working directory is unique.
            trials[1]["replicate"] = 1
            with self.assertRaises(ValueError):
                scheduled("B", dict(trials=trials), base / CAMPAIGNS["B"], repo)
            jobs[0]["directory"] = "unrelated"
            with self.assertRaises(ValueError):
                scheduled("A", dict(jobs=jobs), root, repo)

    def test_seed_collision(self):
        # Even the sixth rank in a six-rank trajectory is reserved.
        used = {}
        register_seeds(used, "A", [Job("a", None, None, None, (1, 2, 3, 4, 5, 6))])
        with self.assertRaises(ValueError):
            register_seeds(used, "C", [Job("c", None, None, None, (6,))])

    def test_registered_deck_must_match_even_when_pending(self):
        # Hash the original local file, then change only the seed. This
        # metadata check must fail even before a native run is started.
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            deck = root / "common.in"
            deck.write_text("seed 100\n")
            inputs = {deck.name: hashlib.sha256(deck.read_bytes()).hexdigest()}
            job = Job("amps-01", root, root / "stdout.log", root / "receipt.json", (100,))
            plan = {"jobs": {job.name: {"input_sha256": inputs}}}
            self.assertEqual(check_inputs("C", plan, [job]), 1)
            deck.write_text("seed 101\n")
            with self.assertRaisesRegex(ValueError, "Registered input mismatch"):
                check_inputs("C", plan, [job])

    def test_progress_keeps_scientific_outcomes_blind(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            job = Job("x", root, root / "run.log", root / "result.json", (1,))
            now = time.time()
            self.assertEqual(progress("B", job, now), ("pending", None))
            job.log.write_text("Iteration: 38\nIteration: 39\n")
            kind, info = progress("B", job, now)
            self.assertEqual(kind, "started")
            self.assertEqual(info["last_printed_iteration"], 39)
            for status in ("PASS", "FAIL"):
                job.receipt.write_text(json.dumps(dict(status=status)))
                self.assertEqual(progress("B", job, now), ("finished", None))
            # A zero MPI exit alone is insufficient for A's native audit.
            job.receipt.write_text(json.dumps(dict(status="ERROR", returncode=0)))
            self.assertEqual(progress("A", job, now), ("error", None))
            job.receipt.write_text(json.dumps(dict(returncode=143)))
            self.assertEqual(progress("C", job, now), ("error", None))
            job.receipt.write_text(json.dumps(dict(returncode=0, plan_sha256="old")))
            (root / "run.status").write_text("0\n")
            self.assertEqual(progress("C", job, now, "new"), ("error", None))
            self.assertEqual(progress("C", job, now, "old"), ("finished", None))
