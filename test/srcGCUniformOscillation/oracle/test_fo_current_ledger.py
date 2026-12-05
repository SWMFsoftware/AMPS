"""Independent controls for the staggered operators and the cold-sheet scorer."""
import unittest

import numpy as np

from fo_current_ledger import CIC, SHAPE, curl
from fo_ledger_sheet_reference import compare, evolve
from sw1_continuity import div


class LedgerControls(unittest.TestCase):
    def test_curl_transpose_and_divergence(self):
        # Use non-axial fields so missing transverse plane averages matter.
        rng = np.random.default_rng(411)
        e, b = rng.normal(size=(2, 5, 7, 9, 3))
        ce, cb = curl(e, True), curl(b, False)
        self.assertAlmostEqual(np.vdot(ce, b), np.vdot(e, cb), places=12)
        self.assertLess(np.abs(div(cb, 1)).max(), 2e-15)

    def test_cic_work_including_periodic_wrap(self):
        # Adjoint gather/scatter must exchange the same work even when
        # the cloud overlaps three periodic boundaries simultaneously.
        rng = np.random.default_rng(93)
        x = np.array([[31.9, 31.6, 15.75], [.13, .37, .21]])
        weights = rng.normal(size=(2,3))
        grid = rng.normal(size=(*SHAPE,3))
        for offset in (0., .5):
            op = CIC(x, offset)
            self.assertAlmostEqual(np.vdot(weights, op.gather(grid)),
                                   np.vdot(op.deposit(weights), grid), places=14)

    def test_neutral_taper_has_zero_continuum_current(self):
        # Co-located opposite charges with v=U and E=-UxB/c form a
        # translating neutral equilibrium even though the taper is nonuniform.
        j = evolve('taper', 'moving', 0, 8, 2)
        self.assertLess(abs(j).max(), 1e-15)

    def test_charged_sheet_initial_current_acceleration(self):
        # Independent real-space Gauss solution for the positive seed at
        # rest. Between two sheet centres the net density is linear, so
        # E(f)=E_j+4*pi*(rho_j*f+(rho_{j+1}-rho_j)*f^2/2), 0<=f<=1.
        # Integrate this quadratic against the two adjacent linear cloud
        # weights. Two-point Gauss quadrature is exact for their product.
        x = np.arange(32)+.5
        modulation = np.cos(2*np.pi*x/32)/64
        ion_weight = (1+modulation)/16
        electron_weight = (1-modulation)/16
        rho = ion_weight-electron_weight
        change = np.roll(rho,-1)-rho
        rise = 4*np.pi*(rho+change/2)
        start = np.r_[0.,np.cumsum(rise[:-1])]
        start -= np.mean(start+4*np.pi*(rho/2+change/6))
        gathered = np.zeros(32)
        for f in (.5-.5/np.sqrt(3), .5+.5/np.sqrt(3)):
            e = start+4*np.pi*(rho*f+change*f*f/2)
            gathered += ((1-f)*e+f*np.roll(e,1))/2
        # Initially v=0, so dJ/dt is the corner deposition of
        # sum_s(w_s q_s^2/m_s) E_sheet; displacement contributes zero.
        drive = (ion_weight/25+electron_weight)*gathered
        slope = (drive+np.roll(drive,1))/2
        dt = 1e-4
        initial = evolve('full','rest',2,256,2,dt=dt)[0,:,0]*2/dt
        self.assertLess(np.max(abs(initial-slope))/np.max(abs(slope)), 1e-7)

    def test_local_edge_error_survives_transverse_average(self):
        ref = np.zeros((2,32,3))
        ref[:,:,0] = np.cos(2*np.pi*np.arange(32)/32)
        plane = np.broadcast_to(ref[:,None,None], (2,16,32,32,3)).copy()
        target = dict(profile=ref, uncertainty=np.zeros((2,2)), resolved=True)
        self.assertTrue(all(v['status']=='PASS' for v in compare(target,plane,-plane)))
        # Add opposite corner errors so every Fourier coefficient of the
        # transversely averaged profile still agrees with the reference.
        plane[:,0,0,15,0] += .02
        plane[:,0,1,15,0] -= .02
        rows = compare(target,plane,-plane)
        self.assertEqual([m['status'] for m in rows], ['FAIL','PASS','FAIL','PASS'])
        target['resolved'] = False
        self.assertTrue(all(v['status']=='SKIPPED' for v in compare(target,plane,-plane)))

    def test_zero_reference_has_no_relative_verdict(self):
        zeros = np.zeros((2,16,32,32,3))
        with self.assertRaisesRegex(ValueError,'undefined physical transport scale'):
            compare(dict(profile=zeros[:,0,0], uncertainty=np.zeros((2,2)), resolved=True), zeros, zeros)


if __name__=='__main__':
    unittest.main()
