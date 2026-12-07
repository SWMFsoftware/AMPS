"""Independent sign, support, field-flux and history-format controls."""
import tempfile
import unittest
from pathlib import Path

import numpy as np

from fo_gauss_source_history import (CELLS, COMPONENTS, CORNER, H, HISTORY, N, VOLUME,
                                     flux_balance, read_frames, stacked, transition)


class TestGaussSourceHistory(unittest.TestCase):
    def test_support_moves_at_fixed_request(self):
        # Integrals are signed: entering b=5 and leaving b=-2 increases the
        # active total by 7 cell-volumes even though no field changes.
        a = np.zeros((4, 3))
        a[0] = a[3] = [-2., 0., 5.]
        m, n = np.array([1, 1, 0], bool), np.array([0, 1, 1], bool)
        d = transition(a, a, m, n)
        self.assertEqual(d['mask_enter'], 5*VOLUME)
        self.assertEqual(d['mask_leave'], 2*VOLUME)
        self.assertEqual(d['measured_delta'], 7*VOLUME)
        self.assertEqual(d['field'], 0.)
        self.assertEqual(d['closure_error'], 0.)

    def test_current_mask_for_storage_change(self):
        # The field grows on both entering and leaving rows. The storage
        # contribution takes only the value on the CURRENT support.
        a = np.zeros((4,2))
        b = a.copy()
        b[0] = b[3] = [40.,5.]
        m, n = np.array([1,0],bool), np.array([0,1],bool)
        result = transition(a,b,m,n)
        self.assertEqual(result['field'], 5*VOLUME)
        self.assertEqual(result['closure_error'], 0.)

    def test_plane_flux_and_periodic_wrap(self):
        ex = np.broadcast_to(np.arange(N), (N, N, N)).copy()
        # Add transverse variation with identically zero integral over each
        # y-z plane. Face differences must also work at the periodic seam.
        transverse = np.reshape(np.arange(N)-(N-1)/2., (1,N,1))
        div = (np.roll(ex,-1,axis=2)-ex)/H + transverse
        _, plane, err = flux_balance(div, ex)
        self.assertEqual(err, 0.)
        self.assertTrue(np.all(plane[:-1] > 0.))
        self.assertLess(plane[-1], 0.)
        self.assertGreater(flux_balance(div, -ex)[2], 0.)

    def test_missing_or_incorrect_order_and_field_sign(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'ex.bin'
            with path.open('wb') as stream:
                stream.write(b'truncated')
            with self.assertRaisesRegex(ValueError, 'stream'):
                read_frames(path, CORNER, 0)
            data = np.zeros(129, CORNER)
            data.tofile(path)
            with self.assertRaisesRegex(ValueError, 'misordered'):
                read_frames(path, CORNER, 0)
        frame = np.zeros(1, HISTORY)[0]
        frame['divE'] = 4*np.pi
        frame['rho_old'] = .25
        frame['rho_new'] = -.25
        frame['b'] = .5/.51 * (1-(1-.51)*.25+.51*.25)
        self.assertEqual(stacked(frame,.5,.51).shape, (len(COMPONENTS),CELLS))
        frame['divE'] *= -1
        with self.assertRaisesRegex(ValueError, 'reconstruction'):
            stacked(frame,.5,.51)


if __name__ == '__main__':
    unittest.main(verbosity=2)
