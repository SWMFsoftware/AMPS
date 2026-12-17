"""Check that the acceleration experiment changes only its declared forcing."""

import math
import unittest

from run_piston_prehistory import contact_knots, load_design


class AccelerationSensitivity(unittest.TestCase):
    def setUp(self):
        self.design, self.extension = load_design(verify=True)

    def test_trial_keeps_prefix_and_position_knots(self):
        for path in self.extension["hypotheses"].values():
            nominal = contact_knots(self.design["archived_optical_prefix"], self.extension, path)
            for multiplier in (.75, 1.25):
                trial = contact_knots(self.design["archived_optical_prefix"], self.extension,
                                      path, multiplier)
                # Radius and epoch knots, all pre-join derivatives, and
                # the final derivative are independently unchanged. The
                # rate being changed belongs only to intervals after join.
                self.assertEqual([row[:2] for row in trial], [row[:2] for row in nominal])
                self.assertEqual(trial[:3], nominal[:3])
                self.assertEqual(trial[-1], nominal[-1])
                self.assertEqual(trial[3][2], multiplier * nominal[3][2])

                # A unit Hermite segment's endpoint slope basis is
                # x^3-x^2 on the segment to the left of the changed
                # knot and x^3-2x^2+x to the right. The exact midpoint
                # displacements are therefore ±h*delta_rate/8 in metres.
                for i, sign in ((2, -1), (3, 1)):
                    def midpoint(knots):
                        left, right = knots[i:i+2]
                        return ((left[1]+right[1])/2 +
                                (right[0]-left[0])*(left[2]-right[2])/8)
                    dt = nominal[i+1][0]-nominal[i][0]
                    expected = sign*dt*(trial[3][2]-nominal[3][2])/8
                    self.assertTrue(math.isclose(midpoint(trial)-midpoint(nominal),
                                                 expected, rel_tol=1e-12))

    def test_invalid_or_reversing_rate_is_refused(self):
        path = self.extension["hypotheses"]["lower-contact"]
        for scale in (0, -1, float("nan"), 10):
            with self.subTest(scale=scale), self.assertRaises(ValueError):
                contact_knots(self.design["archived_optical_prefix"], self.extension, path, scale)


if __name__ == "__main__":
    unittest.main()
