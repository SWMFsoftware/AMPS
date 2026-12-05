"""Independent small controls for the full-orbit wind partition and row attribution."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from fo_wind_heating import field_energy_change, orbit_channels, snapshot_channels, work_rows


class WarmWindAttribution(unittest.TestCase):
    def test_counterstreaming_energy(self):
        # Two equal-weight particles (2,+1,0), (4,-1,0), mass 2.
        # Bulk kinetic energy 18, residual kinetic energy 4 about u=(3,0,0).
        # The two correlated deviations have variances (1,1,0); a diagonal
        # projection would miss their exact cancellation along (1,1,0).
        axis = np.array([1.,1.,0.])/np.sqrt(2.)
        row = np.array([2,2,2,6,0,0,20,2,0,9,0,22,-2,0,0.])
        bulk, spread, u, temperature = orbit_channels([row], 2., axis)
        np.testing.assert_allclose(bulk, [18.])
        np.testing.assert_allclose(spread, [4.])
        np.testing.assert_allclose(u, [[3.,0.,0.]])
        np.testing.assert_allclose(temperature, [[0.,2.]], atol=2e-15)

    def test_field_background_cross_work(self):
        # A perturbation opposing a background field can lower its energy.
        # Merely summing positive perturbation powers would fail this test.
        f = [[-1.,0.,0., 0.,1.,0.]]
        background = np.array([[2.,0.,0.],[0.,3.,0.]])
        np.testing.assert_allclose(field_energy_change(f,background,1.)*8*np.pi,[-3.,7.])

    def test_repeated_owner(self):
        with TemporaryDirectory() as d:
            folder = Path(d)
            row = "0 0 0 0 0 0 0 0 0 0\n"
            (folder / "application-fields-0.dat").write_text(row + row)
            with self.assertRaisesRegex(ValueError,"owner"):
                snapshot_channels(folder,(1,1,1),0,1,1,np.zeros((2,3)),1.)

    def test_reversed_cumulative_source_work(self):
        with TemporaryDirectory() as d:
            path = Path(d)/"stdout.log"
            path.write_text("SW1_ORBIT 0 2 3 0\nSW1_ORBIT 1 2 3 1\nECSIM_COMOVING_WORK 1 0.125 -0.125\n")
            with self.assertRaisesRegex(ValueError,"Maxwell source work"):
                work_rows(path,1,"advective")


if __name__ == "__main__":
    unittest.main()
