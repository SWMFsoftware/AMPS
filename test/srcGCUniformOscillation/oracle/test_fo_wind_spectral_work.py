"""Exact periodic-mode and malformed-frame controls for full-orbit work."""
import struct
from pathlib import Path
import tempfile
import unittest

import numpy as np

from fo_wind_source import short_mode_mask
from fo_wind_spectral_work import project_work, read_frames


class SpectralWorkTests(unittest.TestCase):
    def test_signed_bands_and_native_maxwell_split(self):
        # Uniform and Nyquist modes are self-conjugate (no factor of two).
        # Ordinary sine and cosine each carry half the squared amplitude.
        # Include an exactly four-cell mode on y, a long sine varying in x,
        # and a two-cell alternating mode along z. A magnitude or a mistaken
        # conjugate changes the negative electron work in the long band.
        shape = (8,8,16)
        z,y,x = np.indices(shape)
        sine = np.sin(2*np.pi*x/16)
        four = np.cos(2*np.pi*y/4)
        nyquist = (-1.)**z
        a = np.zeros((*shape,16))
        a[...,0] = 1+sine+four+nyquist
        a[...,9] = 2-4*sine+6*four-nyquist
        a[...,12] = -1+2*sine+2*nyquist
        a[...,3] = a[...,9]+a[...,12]
        a[...,6] = -5*four
        modes, bands, direct, _, _ = project_work(a,1.,1.,short_mode_mask(shape))
        expected = np.array([[2,-1,1,1,0],[-2,1,-1,-1,0],[2,2,4,1.5,-2.5]])
        np.testing.assert_allclose(bands,expected,atol=2e-14)
        np.testing.assert_allclose(direct,expected.sum(axis=0),atol=2e-14)
        self.assertAlmostEqual(modes[0,0,-1,0],-1.)
        self.assertAlmostEqual(modes[0,0,1,0],-1.)
        self.assertAlmostEqual(modes[4,0,0,0],-1.)

    def test_out_of_phase_and_seam_translation(self):
        # A quadrature current does zero net work on a cosine electric
        # field. Translating the electric and particle records together
        # changes their phases but leaves all signed work unchanged.
        rng = np.random.default_rng(701)
        frame = rng.normal(size=(4,8,16,16))
        frame[...,0:3] = 0.
        x = 2*np.pi*np.arange(16)/16
        frame[...,0] = np.cos(x)
        frame[...,9] = np.sin(x)
        modes, _, _, _, _ = project_work(frame,3.,2.,short_mode_mask(frame.shape[:3]))
        self.assertLess(abs(modes[...,0]).max(),1e-15)
        shifted = np.roll(frame,(2,1,3),axis=(0,1,2))
        translated = project_work(shifted,3.,2.,short_mode_mask(frame.shape[:3]))[0]
        np.testing.assert_allclose(modes,translated,atol=2e-15)

    def test_binary_frame_guards_and_endian(self):
        shape = (2,1,3)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'records'
            for order in ('<','>'):
                a = np.zeros((*shape,16), dtype=order+'f8')
                a[...,15] = 1
                header = struct.pack(order+'7I',0x01020304,1,16,*shape[::-1],2)
                first = struct.pack(order+'I',1)+a.tobytes()
                second = struct.pack(order+'I',2)+a.tobytes()
                path.write_bytes(header+first+second)
                self.assertEqual(len(list(read_frames(path,shape,2))),2)
                a[0,0,0,15] = 2.
                bad_owner = struct.pack(order+'I',1)+a.tobytes()
                for invalid in (header+first, header+second+first, header+first+second[:-8],
                                header+bad_owner+second, header+first+second+b'!'):
                    path.write_bytes(invalid)
                    with self.assertRaises(ValueError):
                        list(read_frames(path,shape,2))
