#!/usr/bin/env python3
"""Check control exposure, fixed-cell comparison and planar subdivision."""

from itertools import accumulate,product
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"tool"))
from goce_numerical_invariance import HALF_SCHEDULE, MESH, SCHEDULE, canonical_volume_cells, stale_cut_face_topology
from goce_planar_subdivision import subdivide


class NumericalControlsTest(unittest.TestCase):
    def test_half_step_physical_exposure(self):
        original=[count-1 for count in accumulate(SCHEDULE)]
        changed=[count-1 for count in accumulate(HALF_SCHEDULE)]
        self.assertEqual(changed,[2*count for count in original])

    def test_volume_mesh_comparison_distinguishes_coordinates_from_numbering(self):
        def mesh(path,points,order):
            body="".join(" ".join(map(str,point))+"\n" for point in points)
            path.write_text('VARIABLES="X", "Y", "Z"\n'
                            'ZONE N=8, E=1, DATAPACKING=POINT, ZONETYPE=FEBRICK\n'
                            +body+" ".join(map(str,order))+"\n")
        cube=list(product((0,1),repeat=3))
        with TemporaryDirectory() as directory:
            old,new=Path(directory)/"a.dat",Path(directory)/"b.dat"
            mesh(old,cube,range(1,9))
            mesh(new,cube[::-1],range(8,0,-1))
            self.assertEqual(canonical_volume_cells(old),canonical_volume_cells(new))
            mesh(new,[(x*2,y,z) for x,y,z in cube],range(1,9))
            self.assertNotEqual(canonical_volume_cells(old),canonical_volume_cells(new))
            mesh(new,cube,[1,2,3,4,5,6,7,7])
            with self.assertRaisesRegex(ValueError,"Repeated"):
                canonical_volume_cells(new)

    def test_subdivision_preserves_physical_surface(self):
        with TemporaryDirectory() as directory:
            receipt=subdivide(MESH,Path(directory)/"split.bdf")
        a,b=receipt["original"],receipt["subdivision"]
        self.assertEqual((a["facets"],b["facets"]),(300,1200))
        self.assertAlmostEqual(a["area_m2"],b["area_m2"],places=12)
        self.assertAlmostEqual(a["signed_volume_m3"],b["signed_volume_m3"],places=12)
        self.assertEqual(b["pid_counts"],{1:1200})
        self.assertLess(receipt["max_coordinate_rounding_m"],5e-14)

    def test_topology_copy_invalidates_only_cut_face_version(self):
        ending=b"AMR-MESH-FILE-MARKER:END".ljust(200,b"\0")
        marker=b"AMR-MESH-FILE-MARKER:CUT-FACES-V2".ljust(200,b"\0")
        topology=b"uninterpreted mesh payload"+ending
        with TemporaryDirectory() as directory:
            source,target=Path(directory)/"archive.mesh",Path(directory)/"private.mesh"
            source.write_bytes(topology+marker)
            stale_cut_face_topology(source,target)
            self.assertEqual(target.read_bytes(),topology)
            self.assertEqual(source.read_bytes(),topology+marker)
            with self.assertRaisesRegex(ValueError,"mesh markers"):
                stale_cut_face_topology(target,Path(directory)/"wrong-input.mesh")


if __name__=="__main__":
    unittest.main()
