"""Regression tests for geometry export and independent native readback checks."""

from decimal import Decimal
from pathlib import Path
import json
import struct
import sys
from tempfile import TemporaryDirectory
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tool"))

from prepare_goce_common_geometry import (
    AMPS_BDF, REPO, SOURCE, SPARTA_DECK, SPARTA_SURFACE, Surface, canonical_source,
    check_amps_normals, check_sparta_grid, compare_facets, measure_surface, prepare,
    read_bdf, read_sparta,
)


def tetrahedron():
    points = tuple(tuple(map(Decimal, point))
                   for point in ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)))
    return Surface(points, ((0, 2, 1), (0, 1, 3), (0, 3, 2), (1, 2, 3)))


class CommonGeometryTest(unittest.TestCase):
    def test_prepare_preserves_the_canonical_mesh(self):
        original = (REPO / SOURCE).read_bytes()
        with TemporaryDirectory() as staging:
            first, second = (Path(staging) / name for name in ("first", "second"))
            prepare(REPO / SOURCE, first)
            prepare(REPO / SOURCE, second)
            for name in (AMPS_BDF, SPARTA_SURFACE, SPARTA_DECK, "geometry.json"):
                self.assertEqual((first / name).read_bytes(), (second / name).read_bytes())
            self.assertEqual((first / AMPS_BDF).read_bytes(), original)
            surface, properties = canonical_source(original)
            self.assertEqual(read_sparta((first / SPARTA_SURFACE).read_bytes()), surface)
            self.assertEqual(set(properties), {1})
            receipt = json.loads((first / "geometry.json").read_text())
            for audit in receipt["exact_predicates"].values():
                self.assertEqual(audit["topology"]["edge_incidence"], {"2": 450})
                self.assertEqual(audit["intersections"]["invalid_intersection_pairs_1_based"], [])
            self.assertGreater(receipt["max_vertex_distance_outside_outward_facet_plane_m"], 0.1)

    def test_sparse_bdf_ids_are_keys_and_pid_is_separate(self):
        bdf = b"""$ sparse indexing test
GRID* 50 0 0 0
* 0
GRID* 30 0 1 0
* 0
GRID* 10 0 0 1
* 0
CTRIA3 90 17 10 30 50
ENDDATA
"""
        surface, properties = read_bdf(bdf)
        self.assertEqual(surface.faces, ((2, 1, 0),))
        self.assertEqual(properties, (17,))
        with self.assertRaisesRegex(ValueError, "Invalid BDF CTRIA3"):
            read_bdf(bdf.replace(b"10 30 50", b"10 30 19"))
        with self.assertRaisesRegex(ValueError, "pinned"):
            canonical_source(bdf)

    def test_geometry_gates_distinguish_outward_inward_and_open(self):
        source = tetrahedron()
        measure = measure_surface(source)
        self.assertAlmostEqual(
            measure["exact_predicates"]["decimal"]["topology"]["component_signed_volume_m3"][0],
            1 / 6,
        )
        self.assertAlmostEqual(measure["silhouette_m2"]["z"], 0.5)
        for rejected in (tuple(f[::-1] for f in source.faces), source.faces[:-1]):
            with self.assertRaisesRegex(ValueError, "closed outward embedded shell"):
                measure_surface(Surface(source.points, rejected))

    def test_native_triangle_compare_rejects_any_reversal_or_rescaling(self):
        source = tetrahedron()
        with self.assertRaisesRegex(ValueError, "winding of triangle 1"):
            compare_facets(source, Surface(source.points, ((0, 1, 2), *source.faces[1:])), "reverse")
        points = tuple(tuple(value / 1000 for value in p) for p in source.points)
        with self.assertRaisesRegex(ValueError, "coordinates"):
            compare_facets(source, Surface(points, source.faces), "rescale")

    def test_sparta_stats_are_checked_against_independent_solid_volume(self):
        output = (
            "  3 0 = cells overlapping surfs, overlap cells with unmarked corner pts\n"
            "  1373 1 3 = cells outside/inside/overlapping surfs\n"
            "  161.833333333333 161.833333333333 = cell-wise and global flow volume\n"
        )
        self.assertEqual(check_sparta_grid(tetrahedron(), output)["inside_cells"], 1)
        with self.assertRaisesRegex(ValueError, "Incomplete SPARTA smoke grid"):
            check_sparta_grid(tetrahedron(), output.replace("3 0 =", "3 1 ="))
        with self.assertRaisesRegex(ValueError, "flow volumes disagree"):
            check_sparta_grid(tetrahedron(), output.replace("161.833333333333", "162"))

    def test_native_normal_check_requires_each_outward_normal(self):
        q = 1 / (3 ** 0.5)
        normals = (0, 0, -1, 0, -1, 0, -1, 0, 0, q, q, q)
        surface = tetrahedron()
        self.assertEqual(check_amps_normals(surface, struct.pack("=12d", *normals))[
            "outward_normals_compared"], 4)
        with self.assertRaisesRegex(ValueError, "Initialized AMPS normals disagree"):
            check_amps_normals(surface, struct.pack("=12d", 0, 0, 1, *normals[3:]))


if __name__ == "__main__":
    unittest.main()
