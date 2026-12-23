#!/usr/bin/env python3
"""Independent geometry fixtures for the GOCE STL and AMPS BDF audit."""

from fractions import Fraction
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tool"))
from convert_goce_sparta_mesh import bdf_text, intersections, read_bdf, topology, transform_points


def bad_pair(points, faces):
    return intersections(points, faces)["invalid_intersection_pairs_1_based"]


class GeometryAudit(unittest.TestCase):
    def test_bdf_transform_exact_and_winding(self):
        # A right-handed signed permutation preserves orientation. The
        # chosen translated coordinates have both signs and decimal exponents.
        points = ((Fraction("12.125"), Fraction("-2.75"), Fraction("0.000001")),)
        result = transform_points(points, Fraction(1, 1000), ["-x", "z", "y"], (12, 0, 0))
        self.assertEqual(result, ((Fraction("-0.000125"), Fraction("0.000000001"),
                                   Fraction("-0.00275")),))
        triangular = (*result, (Fraction(1), Fraction(0), Fraction(0)),
                      (Fraction(0), Fraction(1), Fraction(0)))
        with TemporaryDirectory() as directory:
            path = Path(directory) / "geometry.bdf"
            path.write_text(bdf_text(triangular, ((2, 1, 0),)), encoding="ascii")
            self.assertEqual(read_bdf(path), (triangular, ((2, 1, 0),)))
        with self.assertRaisesRegex(ValueError, "right-handed"):
            transform_points(points, Fraction(1), ["x", "z", "y"], (0, 0, 0))

    def test_closed_tetrahedron(self):
        points = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
        faces = [(0, 2, 1), (0, 1, 3), (0, 3, 2), (1, 2, 3)]
        report = topology(points, faces)
        self.assertEqual(report["edge_incidence"], {2: 6})
        self.assertEqual(report["two_face_winding_conflicts"], 0)
        self.assertEqual(report["nonmanifold_vertices_1_based"], [])
        self.assertEqual(report["component_signed_volume_native_cubed"], [1/6])
        self.assertEqual(bad_pair(points, faces), [])

    def test_pinched_vertex_while_edge_closed(self):
        points = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1),
                  (-1, 0, 0), (0, -1, 0), (0, 0, -1)]
        faces = [(0, 2, 1), (0, 1, 3), (0, 3, 2), (1, 2, 3),
                 (0, 4, 5), (0, 6, 4), (0, 5, 6), (4, 6, 5)]
        self.assertEqual(topology(points, faces)["edge_incidence"], {2: 12})
        self.assertEqual(topology(points, faces)["nonmanifold_vertices_1_based"], [1])
        self.assertEqual(bad_pair(points, faces), [])

    def test_triangle_crossings_with_negative_and_positive_z(self):
        a = [(0, 0, 0), (2, 0, 0), (0, 2, 0)]
        # First compare a proper crossing, then a pair with overlapping
        # bounding boxes and no common line interval inside both facets.
        self.assertEqual(bad_pair(a+[(1, 0, -1), (1, 0, 1), (1, 2, 0)],
                                  [(0, 1, 2), (3, 4, 5)]), [(1, 2)])
        self.assertEqual(bad_pair(a+[(2, 1, -1), (2, 1, 1), (2, 2, 0)],
                                  [(0, 1, 2), (3, 4, 5)]), [])

    def test_nonconforming_t_junction_and_coplanar_edge(self):
        a = [(0, 0, 0), (2, 0, 0), (0, 2, 0)]
        self.assertEqual(bad_pair(a+[(1, 0, 0), (1, -1, 0), (2, -2, 0)],
                                  [(0, 1, 2), (3, 4, 5)]), [(1, 2)])
        self.assertEqual(bad_pair(a+[(1, -1, 0)], [(0, 1, 2), (1, 0, 3)]), [])
        self.assertEqual(bad_pair(a+[(1, 1, 0)], [(0, 1, 2), (1, 0, 3)]), [(1, 2)])

    def test_contained_coplanar_triangle_and_parallel_planes(self):
        a = [(0, 0, 0), (6, 0, 0), (0, 6, 0)]
        self.assertEqual(bad_pair(a+[(1, 1, 0), (2, 1, 0), (2, 2, 0)],
                                  [(0, 1, 2), (3, 4, 5)]), [(1, 2)])
        self.assertEqual(bad_pair(a+[(1, 1, 1), (2, 1, 1), (2, 2, 1)],
                                  [(0, 1, 2), (3, 4, 5)]), [])


if __name__ == "__main__":
    unittest.main()
