"""Closed-form controls for midpoint work on source-cell populations."""
import unittest

import numpy as np

from fo_push_current import attribute
from fo_wind_spectral_work import certified


def records(v0, de, db, old_ids, new_ids):
    """Unit mass markers. Construct particle records independently of the scorer.

    All vectors here are already in the fixed field-aligned basis. A deposited
    work uses the mean of the two endpoint velocities. Cell relabelling changes
    neither those velocities nor the applied force.
    """
    v0, de, db = map(lambda x: np.asarray(x,dtype=float),(v0,de,db))
    v1 = v0+de+db
    src = np.zeros((2,22))
    dest = np.zeros((2,7))
    for i in range(2):
        take = np.asarray(old_ids)==i
        if take.any():
            a,b = v0[take],v1[take]
            src[i,0:2] = len(a)
            src[i,2:5],src[i,7:10] = a.mean(axis=0),b.mean(axis=0)
            for force,offset in ((de,12),(db,17)):
                dp = force[take]
                src[i,offset:offset+3] = dp.sum(axis=0)
                w = (.5*(a+b)*dp).sum(axis=0)
                src[i,offset+3:offset+5] = [w[0],w[1:].sum()]
        take = np.asarray(new_ids)==i
        if take.any():
            dest[i,:2] = take.sum()
            dest[i,2:5] = v1[take].mean(axis=0)
    return src,dest


class PushWorkTests(unittest.TestCase):
    def test_uniform_electric_impulse(self):
        raw = records([[3,-1,0],[-2,4,0]],[[2,3,0]]*2,[[0,0,0]]*2,[0,0],[0,0])
        np.testing.assert_allclose(attribute(*raw),0.,atol=1e-15)

    def test_magnetic_rotation_and_swapped_sign(self):
        # +/- unit parallel velocities rotate exactly by 90 degrees. Magnetic
        # work transfers one unit of centered energy into the transverse plane.
        raw = records([[1,0,0],[-1,0,0]],[[0,0,0]]*2,[[-1,1,0],[1,-1,0]],[0,0],[0,0])
        expected = np.array([[0,0],[-1,1],[0,0]])
        np.testing.assert_array_equal(attribute(*raw), expected)
        raw[0][:,20:22] *= -1
        with self.assertRaises(ValueError):
            certified('corrupted magnetic work',attribute(*raw)-expected,1.,1e-10)

    def test_regrouping_alone(self):
        # Two individually cold groups enter the same cell at fixed velocity.
        raw = records([[2,0,0],[-2,0,0]],[[0,0,0]]*2,[[0,0,0]]*2,[0,1],[0,0])
        np.testing.assert_array_equal(attribute(*raw),[[0,0],[0,0],[4,0]])
