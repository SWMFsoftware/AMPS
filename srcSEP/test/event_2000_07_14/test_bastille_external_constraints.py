"""Offline parser and forward-operator checks for Stream C."""

import gzip
import math
from datetime import timedelta
from io import BytesIO
from pathlib import Path
import struct
import tarfile
from tempfile import TemporaryDirectory
import unittest

import numpy as np
from scipy.integrate import quad

import audit_bastille_archive_coverage as archive
import compare_piston_lasco_brightness as piston
import lasco_thomson_fit as optical


class BastilleExternalConstraints(unittest.TestCase):
    def test_pds_channel_receive_times(self):
        # Manufactured binary uses the released signed-value and 32-bit
        # quality encoding. Three spectral rows simulate a valid electric
        # sweep, a flagged sweep, and a negative (flagged) channel.
        records, width = 6, 24
        raw = bytearray(width*records)
        raw[:8] = b"CORPWS01"
        struct.pack_into(">II",raw,8,width,records)
        struct.pack_into(">2f",raw,width+16,2.,3.5)
        struct.pack_into(">2f",raw,2*width+16,2.e6,4.e6)
        day=15000
        for row, flag, powers in ((3,3,(4.,5.)),(4,0x80000001,(6.,7.)),(5,1,(-8.,9.))):
            struct.pack_into(">HII",raw,row*width+6,day,500,flag)
            struct.pack_into(">2f",raw,row*width+16,*powers)
        label=('RECORD_BYTES = 24\nFILE_RECORDS = 6\n'
               '^SPECTRAL_DENSITY_TABLE = ("HFR.DAT",4)\n')
        base=archive.SCET_EPOCH+timedelta(days=day)
        got=archive.read_samples(bytes(raw),label,"HFR.DAT",base)
        self.assertEqual(got,[(2.5,2.e6,3,4.),(4.,4.e6,3,5.),(4.,4.e6,1,9.)])
        with self.assertRaises(ValueError):
            archive.read_samples(bytes(raw[:-1]),label,"HFR.DAT",base)

    def test_receive_envelope_and_missing_samples(self):
        # A stationary receiver at 40 light-seconds and a 5-light-second
        # source envelope admit exactly t_e + 35 to t_e + 45. The initial
        # emitter precedes the ephemeris while both arrival bounds fit.
        unit=archive.C_KM_S
        lo,hi=archive.receive_window(0.,5*unit/archive.RS_KM,
                                       np.array([20.,90.]),np.array([40.,40.])*unit)
        self.assertAlmostEqual(lo,35.)
        self.assertAlmostEqual(hi,45.)
        data=np.array([[34.,2.e6],[36.,2.e6],[36.,4.e6],[42.,2.e6],[45.,4.e6]])
        counts=archive.window_coverage(data,lo,hi)
        self.assertEqual((counts["samples"],counts["unique_channels"]), (3,2))
        self.assertAlmostEqual(counts["max_missing_interval_s"],6.)

    def test_prefix_inventory_truncation(self):
        # A deterministic pseudo-random member defeats gzip compression,
        # so the byte prefix contains a header and a partial payload.
        tar=BytesIO()
        with tarfile.open(fileobj=tar,mode="w") as stream:
            payload=np.random.RandomState(77).bytes(5120)
            item=tarfile.TarInfo("test/member.dat")
            item.size=len(payload)
            stream.addfile(item,BytesIO(payload))
        complete=gzip.compress(tar.getvalue(),mtime=0)
        with TemporaryDirectory() as tmp:
            f=Path(tmp)/"prefix.tgz"
            f.write_bytes(complete[:1024])
            got=archive.prefix_members(f)
            self.assertFalse(got["complete"])
            self.assertEqual(got["reachable_headers"],[{"name":"test/member.dat","bytes":5120}])

    def test_signed_layer_electron_conservation(self):
        # Choose two constant-density cells and deliberately split
        # one volume across the target face. The independently known
        # shell electron sum includes an underdense background deficit.
        bounds=np.array([2., 3.5, 5.])*optical.RSUN_M
        left=np.array([2., 4.])*optical.RSUN_M
        right=np.array([4., 5.])*optical.RSUN_M
        ne=np.array([7.,13.])*1.e10
        ambient=2.e12*optical.RSUN_M**2
        weights=piston.layer_weights(left,right,ne,bounds,ambient)
        scale=optical.REFERENCE_DENSITY_M3*(optical.REFERENCE_RADIUS_RSUN*optical.RSUN_M)**2
        oracle=sum(n*(b**3-a**3)/3. for a,b,n in zip(left,right,ne))-ambient*(bounds[-1]-bounds[0])
        self.assertLess(weights[0],0.)
        self.assertAlmostEqual(sum(weights*np.diff(bounds))*scale/oracle,1.,places=13)
        with self.assertRaises(ValueError):
            piston.layer_weights(left,right,ne,np.array([1., 5.])*optical.RSUN_M,ambient)

    def test_thomson_linear_profile(self):
        # On-axis near-side scattering from two signed radial shells.
        # For uniform solar radiance and backscattering the disk-weight
        # is (1-c0)+(1-c0³)/3 with c0=sqrt(1-r⁻²). Independently integrate
        # that analytic formula in units of mean solar brightness.
        edges=np.array([4.,6.,10.])
        amplitudes=np.array([1.7,-0.4])
        frame=optical.Frame("test",np.array([100.,0.,0.])*optical.RSUN_M,
                             np.array([[-1.,0.,0.]]),np.array([0]),np.array([1.]),True,0.)
        got=piston.trace_profile(frame,np.array([1.,0.,0.]),35.,edges*optical.RSUN_M,
                                 amplitudes,0.,20)
        def integrand(r):
            c=math.sqrt(1.-r**-2)
            return (3.*optical.SIGMA_THOMSON_M2/8.)*((1-c)+(1-c**3)/3.)*(
                optical.REFERENCE_DENSITY_M3*(optical.REFERENCE_RADIUS_RSUN/r)**2)*optical.RSUN_M
        expected=sum(w*quad(integrand,a,b,epsabs=1.e-25)[0]
                     for a,b,w in zip(edges,edges[1:],amplitudes))
        self.assertAlmostEqual(float(got)/expected,1.,places=12)


if __name__ == "__main__":
    unittest.main()
