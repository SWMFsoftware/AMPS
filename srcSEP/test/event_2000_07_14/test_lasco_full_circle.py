"""Independent mask, wrap and displacement controls for the C3 annulus."""

import unittest

import numpy as np

from lasco_full_circle import PA, WINDOW_WIDTHS, angular_groups, masked_match


class LascoFullCircle(unittest.TestCase):
    def test_wrap_and_disjoint_angular_sectors(self):
        # One triplet crosses north. Adjacent triplets sharing sectors give
        # only one independent arc footprint. Widely separated triplets can
        # qualify as a paired footprint at the same apex radius.
        support = np.zeros((3,len(PA)), dtype=bool)
        support[0,[35,0,1]] = True
        support[1,[24,25,26,27,28]] = True
        support[2,[24,25,26,31,32,33]] = True
        centres, two, bridge = angular_groups(support)
        self.assertTrue(centres[0,0])
        self.assertEqual(centres[0].sum(),1)
        # Five consecutive sectors contain overlapping triples only.
        self.assertFalse(two[1])
        self.assertListEqual(two.tolist(),[False,False,True])
        self.assertListEqual(bridge.tolist(),[False,False,True])

    def test_displacement_and_stencil_masks(self):
        # A shifted track must pass the same support and edge criteria. A
        # masked prediction sample is invalid even if a nearby pick is present.
        radial = np.array([10.,11.,12.,13.,14.])
        projected = np.array([[12.,12.],[np.nan,13.]])
        edges = {w: [[12.,13.],[12.,13.]] for w in WINDOW_WIDTHS}
        mask = np.ones((2,5),dtype=bool)
        mask[0,2] = False
        visible,match = masked_match(projected, edges, radial, mask, .25)
        np.testing.assert_array_equal(visible, [[False,True],[False,True]])
        np.testing.assert_array_equal(match, [[False,True],[False,True]])
        _,shifted = masked_match(projected+2., edges, radial, mask, .25)
        self.assertFalse(shifted.any())
        edges[8][1] = [14.]
        _,unstable = masked_match(projected, edges, radial, mask, .25)
        self.assertFalse(unstable.any())


if __name__ == "__main__":
    unittest.main()
