"""Independent controls for temporal centring, field staggering and coefficient order."""
import unittest

import numpy as np
from scipy import sparse

from fo_front_wave import K0, front_reference, wave_reference
from fo_selective_midpoint import midpoint_system, run, sensor


class SelectiveMidpointTest(unittest.TestCase):
    def test_sensor_translation_rotation_and_constant_magnitude(self):
        x = np.arange(32)
        b = np.exp(1j*K0*(x+.5))
        target = np.sin(K0/2)**2
        for angle in (0., .37, 1.31):
            np.testing.assert_allclose(sensor(b*np.exp(1j*angle)+2+1j),target,atol=2e-14,rtol=0)
        np.testing.assert_array_equal(sensor(np.ones(32)),np.zeros(32))
        np.testing.assert_array_equal(sensor(x.astype(complex))[2:-1],np.zeros(29))
        rotation = np.exp(.5j*np.pi*(x>=16))
        self.assertGreaterEqual(sensor(rotation).max(),1-1e-15)

    def test_noncommuting_corner_coefficient(self):
        # An exact discrete sign test. C and K act on different lattices.
        # Premultiplying CC† by K instead gives a non-Hermitian operator;
        # a specific field then gains energy with all coefficients >=0.
        _, curl = midpoint_system(8,False)
        k = sparse.diags([1.,0,0,0,0,0,0,0])
        b = np.array([1.,4.,0,0,0,0,0,0])
        correct = np.vdot(b,-curl@k@curl.getH()@b).real
        target = -np.vdot(curl.getH()@b,k@curl.getH()@b).real
        self.assertEqual(correct,target)
        self.assertLess(correct,0)
        self.assertGreater(np.vdot(b,-k@curl@curl.getH()@b).real,0.)

    def test_vacuum_and_cold_plasma_native_limit(self):
        for kind in ("front","wave"):
            trace, d, dt = run(kind,1,1,speed=0.)
            self.assertEqual(d["net_work"],0)
            self.assertLess(d["energy_ledger"],1e-12)
            if kind=="front":
                fields = np.stack((trace[:,0].imag,trace[:,1].real),axis=2)
                np.testing.assert_allclose(fields,front_reference(32,dt,len(trace)-1,0),rtol=0,atol=2e-14)
            else:
                coords = np.arange(32)[None,:]+np.array([0,.5,.5,.5])[:,None]
                modes = (trace*np.exp(-1j*K0*coords)).mean(axis=2)
                ref = wave_reference(1.,dt,len(trace)-1,0.)
                self.assertLess(np.max(abs(modes-ref)/abs(ref[0])),1e-11)
