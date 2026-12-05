"""Independent analytic controls for the common-state SW-1 reconstruction."""
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np

from fo_warm_comparison import check_load
from fo_wind_count import slope
from fo_wind_source import cic, gather, owned, rotate, scatter, short_mode_mask, smooth, spectrum


class CommonState(unittest.TestCase):
    def test_cold_motional_cancellation(self):
        # With E=-U cross B/c the midpoint update preserves a cold drift U,
        # separately for either charge sign. This fixes the sign of M E_m.
        v = np.array([[.125, .5, -.25], [.125, .5, -.25]])
        t = np.array([[.25, -.125, .5], [-.5, .25, -1.]])
        shift = rotate(v, t)
        mass = rotate(-np.cross(v, t), t)
        np.testing.assert_allclose(shift+mass, v, atol=1e-15)
        self.assertGreater(abs(shift-mass-v).max(), .1)

    def test_periodic_gather_scatter_and_filter(self):
        dims = np.array([8, 4, 2])
        pos = np.array([[-.125, .5, 1.25], [7.875, 3.5, .25]])
        taps = list(cic(pos, dims))
        nodes = np.arange(np.prod(dims)*3.).reshape(-1,3)
        vectors = np.array([[1.,2.,3.], [-3.,2.,1.]])
        deposited = np.zeros_like(nodes)
        scatter(deposited, taps, vectors)
        self.assertEqual(np.sum(nodes*deposited), np.sum(gather(taps,nodes)*vectors))
        x = np.arange(8)*np.pi/2
        field = np.cos(x).reshape(1,1,8,1)
        np.testing.assert_allclose(smooth(field,(1,)), .5*field, atol=5e-16)

    def test_fourier_work_counts_self_conjugate_once(self):
        x = np.arange(8)
        e = np.zeros((8,3))
        e[:,0] = 1+np.cos(2*np.pi*x/8)+(-1.)**x
        result = spectrum(e,e,(1,1,8),-.25)
        self.assertAlmostEqual(result["work"], -5)
        self.assertAlmostEqual(result["mean_mode"], -2)
        pairs = {tuple(p["mode"]):p["work"] for p in result["peak_pairs"]}
        self.assertAlmostEqual(pairs[1,0,0], -1)
        self.assertAlmostEqual(pairs[-4,0,0], -2)

    def test_duplicate_owner_is_rejected(self):
        with self.assertRaises(ValueError):
            owned([np.array([[0.,1.],[0.,2.]])],2)

    def test_count_scan_band_and_amplitude_law(self):
        # In eight cells cos(2πx/8) falls outside the band. The k=±2
        # pair is on its inclusive boundary and has mean-square amplitude 1/2.
        x = np.arange(8)
        charge = np.cos(2*np.pi*x/8) + np.cos(4*np.pi*x/8)
        coefficients = np.fft.fftn(charge.reshape(1,1,8),norm="forward")
        high = short_mode_mask(coefficients.shape)
        self.assertAlmostEqual(np.sum(abs(coefficients[high])**2), .5)
        self.assertAlmostEqual(slope(2.,1.), .5)
        self.assertIsNone(slope(0.,1.))
        self.assertIsNone(slope(-1.,1.))

    def test_nonnested_legacy_stream_refused_in_count_scan(self):
        # At 16 markers the archived runner can omit the RNG stride in its
        # manifest. Only the receipt from the running driver resolves it.
        with TemporaryDirectory() as tmp:
            path = Path(tmp)
            (path/"stdout.log").write_text("APP_LOAD 16 512\n")
            with self.assertRaises(ValueError):
                check_load(path, {}, 16, {"counter_stride":8192})
            (path/"stdout.log").write_text("APP_LOAD 16 8192\n")
            check_load(path, {}, 16, {"counter_stride":8192})


if __name__=="__main__":
    unittest.main()
