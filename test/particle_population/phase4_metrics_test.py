#!/usr/bin/env python3
"""Arithmetic and failure controls for Phase 4 complete-history extraction."""
import argparse
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import phase4_metrics as metrics


def geometry(base=16, patch=6792000., body="wind"):
    box = 13584000.
    return dict(base_cells=base, box_width_m=box, patch_width_m=patch, radius_m=1737400.,
                geometry=body, fine_width_m=box / (base * (2 if patch else 1)))


class ArithmeticTests(unittest.TestCase):
    def test_tiling_and_c16_masks(self):
        for base, patch, count in ((16, 6792000., 7680), (32, 6792000., 61440),
                                   (64, 6792000., 491520), (32, 0., 32768)):
            with self.subTest(base=base, patch=patch):
                config = geometry(base, patch)
                grid = metrics.mesh(config)
                self.assertEqual(len(grid), count)
                self.assertEqual(math.fsum(w**3 for _, w in grid.values()), config["box_width_m"]**3)
                for key in (next(iter(grid)), next(reversed(grid))):
                    self.assertEqual(metrics.cell_key(*grid[key], config), key)
                if base == 16:
                    count_by_region = {}
                    for xyz, width in grid.values():
                        for mask in metrics.masks(xyz, width, config):
                            count_by_region[mask] = count_by_region.get(mask, 0) + 1
                    self.assertEqual(count_by_region["downstream"], 512)
                    self.assertEqual(count_by_region["downstream_lateral"], 1632)
                    self.assertEqual(count_by_region["inflow"], count_by_region["x+"])
                if not patch:
                    uniform = [metrics.masks(xyz, w, config) for xyz, w in grid.values()]
                    self.assertEqual(sum("downstream" in labels for labels in uniform), 8 * 512)

    def test_half_open_and_exterior(self):
        config = geometry()
        width = config["fine_width_m"]
        a = config["patch_width_m"] / 2
        b = a + 4 * width
        self.assertIn("inflow", metrics.masks((a - 2 * width, 0., 0.), width, config))
        self.assertNotIn("inflow", metrics.masks((a, 0., 0.), width, config))
        self.assertNotIn("inflow", metrics.masks((a - width, a - 2 * width, 0.), width, config))
        self.assertIn("downstream", metrics.masks((-b - width / 2, 0., 0.), width, config))
        self.assertNotIn("downstream", metrics.masks((-b, 0., 0.), width, config))
        self.assertEqual(metrics.masks((0., 0., 0.), width, geometry(body="sphere")), ())

    def test_pooled_weighted_trace_retains_empty_volume(self):
        # Two individually cold cells in a common large drift. Choose
        # m/(3 kB) = 1 and unequal weights/volumes for an exact scalar oracle.
        cfg = dict(density_m3=2., mass_kg={s: 3 * metrics.KB for s in metrics.SPECIES})
        cloud = [
            (1., 1., 4., *[(1, 2., (1.e12, 0., 0.), 0., 0., 0.)] * 2),
            (4., 4., 1., *[(1, 6., (1.e12 + 8., 0., 0.), 0., 0., 0.)] * 2),
            (5., 0., 0., *[(0, 0., (math.nan,) * 3, math.nan, math.nan, math.nan)] * 2),
        ]
        score = metrics.region_moments(cloud, cfg, equal_weight=False)
        self.assertEqual(score["volume_m3"], 10.)
        self.assertAlmostEqual(score["B_rms_nT"], math.sqrt(1.7))
        for s in metrics.SPECIES:
            result = score[s]
            self.assertEqual(result["markers"], 2)
            self.assertEqual(result["mean_m_s"][0], 1.e12 + 6.)
            self.assertEqual(result["density_over_inlet"], .4)
            self.assertEqual(result["local_temperature_K"], 0.)
            self.assertEqual(result["temperature_K"], 12.)
            self.assertIsNone(result["neff"])
        self.assertEqual(metrics.region_moments([], cfg)["status"], "unavailable")
        self.assertEqual(metrics.region_moments(cloud[-1:], cfg)["electron"]["status"], "empty")

    def test_primary_temporal_contract(self):
        r = dict(inflow={"B_rms_nT": .04},
                 upstream={"proton": {"speed_km_s": 300.}},
                 wake={"proton": {"density_over_inlet": .1}, "electron": {"temperature_K": 10.}})
        regions = {name: r.get(name, {}) for name in metrics.REGIONS}
        history = [dict(step=400, time_s=40.)]
        for idx, step in enumerate(metrics.WINDOW):
            history.append(dict(step=step, time_s=float(step // 10), regions=regions,
                                census={s: dict(collection_increment=100. + idx, macro_hit_increment=2)
                                        for s in metrics.SPECIES}))
        result = dict(history=history, geometry="sphere")
        metrics.add_primary(result)
        self.assertEqual(result["status"], "PASS")
        self.assertEqual(result["times_s"], list(range(41, 61)))
        self.assertEqual(result["primary"]["electron_collection_rate_s"], 109.5)
        self.assertEqual(result["count_series"]["proton_collection_macros"], [2] * 20)

        result["geometry"] = "wind"
        metrics.add_primary(result)
        self.assertIsNone(result["primary"]["electron_collection_rate_s"])
        self.assertEqual(result["primary_series"]["electron_collection_rate_s"], [None] * 20)
        with self.assertRaisesRegex(ValueError, "incomplete scoring window"):
            metrics.add_primary(dict(history=history[:-1], geometry="sphere"))
        with self.assertRaisesRegex(ValueError, "missing 40 s collection anchor"):
            metrics.add_primary(dict(history=history[1:], geometry="sphere"))

    def test_frozen_gate_includes_equality(self):
        gates = metrics.Gates()
        gates.check("residual", metrics.RESIDUAL_LIMIT, metrics.RESIDUAL_LIMIT, 1)
        self.assertEqual(gates.failures, {})
        gates.check("residual", metrics.RESIDUAL_LIMIT * (1 + 2**-52), metrics.RESIDUAL_LIMIT, 2)
        self.assertEqual(gates.failures["residual"], {"count": 1, "first": 2})

    def test_complete_hashes_read_without_observer_tapes(self):
        with TemporaryDirectory() as temporary:
            directory = Path(temporary)
            binary, ordinary = directory / "amps", directory / "science-history.csv"
            binary.write_bytes(b"fixture binary identity")
            ordinary.write_text("fixture ordinary identity\n")
            manifest = dict(command=[str(binary), "-i", "run.in"], executable_sha256=metrics.sha256(binary),
                            source_inventory_sha256="fixture")
            with self.assertRaisesRegex(metrics.Unavailable, "completed ordinary-data seal"):
                metrics.ordinary_hashes(directory, manifest, [ordinary.name], diagnostic=False)
            sums = directory / "SHA256SUMS"
            sums.write_text(f"{metrics.sha256(ordinary)}  {ordinary.name}\n")
            (directory / "complete.json").write_text(json.dumps({
                "status": "PASS", "ordinary_sha256": metrics.sha256(sums), "count": 1,
                "observed_files": 600,
            }))
            identity = metrics.ordinary_hashes(directory, manifest, [ordinary.name], diagnostic=False)
            self.assertEqual(identity["ordinary_hashes_verified"], 1)
            ordinary.write_text("changed ordinary identity\n")
            with self.assertRaisesRegex(ValueError, "ordinary output hash mismatch"):
                metrics.ordinary_hashes(directory, manifest, [ordinary.name], diagnostic=False)


class ArchiveTests(unittest.TestCase):
    archive = None
    controls_dir = None

    def variant(self, name, change=None):
        directory = self.controls_dir / name
        directory.mkdir()
        for source in self.archive.iterdir():
            if source.is_file():
                (directory / source.name).symlink_to(source.resolve())
        if change is not None:
            change(directory)
        diagnostic = metrics.extract(directory, diagnostic=True)
        (self.controls_dir / (name + ".json")).write_text(json.dumps(diagnostic, indent=2, allow_nan=False))
        return directory, diagnostic

    @staticmethod
    def replace(directory, filename, transform):
        target = directory / filename
        replacement = transform(target.read_text())
        target.unlink()
        target.write_text(replacement)

    def test_archived_linked_controls(self):
        if self.archive is None:
            self.skipTest("supply a short, completed C16 sphere archive with --archive")
        _, intact = self.variant("intact")
        self.assertEqual(intact["status"], "SKIPPED")
        self.assertEqual(intact["gate_failures"], {})
        self.assertTrue(intact["history"])
        self.assertNotIn("primary", intact)
        self.assertEqual(metrics.extract(self.archive)["status"], "SKIPPED")

        _, pending = self.variant("missing-exit", lambda d: (d / "exit.json").unlink())
        self.assertEqual(pending["status"], "SKIPPED")
        self.assertNotIn("history", pending)

        last = intact["history"][-1]["step"]
        _, missing = self.variant("missing-rank", lambda d: (d / f"plasma-{last}-r3.csv").unlink())
        self.assertEqual(missing["status"], "ERROR")
        self.assertIn("missing plasma", missing["reason"])

        _, duplicate = self.variant("duplicate-leaf", lambda d: self.replace(
            d, f"plasma-{last}-r0.csv", lambda s: s + s.splitlines()[1] + "\n"))
        self.assertEqual(duplicate["status"], "ERROR")
        self.assertIn("multiply owned", duplicate["reason"])

        _, truncated = self.variant("truncated-flux", lambda d: self.replace(
            d, "boundary-flux.tsv", lambda s: "\n".join(s.splitlines()[:-1]) + "\n"))
        self.assertEqual(truncated["status"], "ERROR")
        self.assertIn("incomplete boundary flux", truncated["reason"])

        def bad_residual(log):
            expected = "WIND_NODAL_SOLVE" if intact["solver"] == "nodal" else "WIND_NATIVE_AMR_SOLVE"
            rows = log.splitlines()
            index = next(k for k, row in enumerate(rows) if row.startswith(expected + " "))
            values = rows[index].split()
            values[2] = "1.01e-10"
            rows[index] = " ".join(values)
            return "\n".join(rows) + "\n"

        _, residual = self.variant("excess-residual", lambda d: self.replace(d, "stdout.log", bad_residual))
        self.assertEqual(residual["status"], "FAIL")
        self.assertEqual(residual["gate_failures"]["scaled_true_solve_residual"]["count"], 1)

        def bad_fluence(surface):
            rows = surface.splitlines()
            # Introduce represented mass while keeping bin geometry and
            # its charge/fluence identity coherent.
            fields = rows[1].split(",")
            fields[4] = str(float(fields[4]) + 1e8)
            fields[5] = str(-metrics.CHARGE_C * float(fields[4]))
            rows[1] = ",".join(fields)
            return "\n".join(rows) + "\n"

        _, fluence = self.variant("extra-fluence", lambda d: self.replace(
            d, f"surface-{last}.csv", bad_fluence))
        self.assertEqual(fluence["status"], "FAIL")
        self.assertIn("surface_fluence_total", fluence["gate_failures"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--controls-dir", type=Path)
    args, unittest_args = parser.parse_known_args()
    ArchiveTests.archive = args.archive
    with TemporaryDirectory() as temporary:
        ArchiveTests.controls_dir = args.controls_dir or Path(temporary)
        ArchiveTests.controls_dir.mkdir(parents=True, exist_ok=True)
        unittest.main(argv=[__file__, *unittest_args])
