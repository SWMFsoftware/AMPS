"""Independent Stage-0 reference and scorer controls."""
import math
from pathlib import Path
import tempfile
import unittest

import numpy as np

import application_reference as reference
import application_screen as screen


class TestReference(unittest.TestCase):
    def test_landau_function_against_quadrature(self):
        # Z(z) = integral exp(-t^2)/(t-z) dt / sqrt(pi), Im(z)>0.
        points,weights=np.polynomial.legendre.leggauss(48)
        # Integrate each unit interval separately, resolving the nearby pole.
        x=np.arange(-12,12)[:,None]+(1+points)/2
        for z in (0.3+0.21j,1+0.5j,-3.7+0.4j,5.8+0.27j,10+2j):
            independent=.5*np.sum(weights*np.exp(-x*x)/(x-z))/math.sqrt(math.pi)
            self.assertLess(abs(reference.plasma_z(z)-independent),1e-12)
            other=-z
            continued=2j*math.sqrt(math.pi)*np.exp(-other*other)-independent
            self.assertLess(abs(reference.plasma_z(other)-continued),1e-12)
        for y in (-2.,-.5,0.,.25,2.):
            # Imaginary-axis closed form checks the continuation without
            # reusing coefficients or the reflection branch of the oracle.
            exact=1j*math.sqrt(math.pi)*math.exp(y*y)*math.erfc(y)
            self.assertLess(abs(reference.plasma_z(1j*y)-exact),1e-11)

    def test_derivative_and_cold_parallel_limit(self):
        for z in (0.2+0.4j,4-.05j):
            eps=1e-5
            derivative=(reference.plasma_z(z+eps)-reference.plasma_z(z-eps))/(2*eps)
            self.assertLess(abs(derivative+2*(1+z*reference.plasma_z(z))),1e-9)
        # For cold full-orbit ions plus Hall electrons, dropping the
        # small displacement and polarization terms gives w^2=k^2(1+w).
        k=.25
        omega=(k*k+math.sqrt(k**4+4*k*k))/2
        self.assertAlmostEqual(omega+reference.ion_transverse(omega,k,0)-k*k,0.,places=14)
        self.assertLess(abs(reference.ion_transverse(omega,k,1e-7)
                            -reference.ion_transverse(omega,k,0)),1e-9)
        r=reference.parallel_reference()
        w=complex(*r["stable_rest_omega_over_omega_i"])
        self.assertGreater(w.real, r["k_di"])
        self.assertLess(w.imag,0)
        self.assertLess(abs(reference.transverse(w,r["k_di"],ion_vt=reference.sw1()["ion_vt_over_c"])),1e-12)

    def test_periodic_alias_geometry(self):
        # At k_x*h=pi the transverse averages kill the y/z derivatives
        # while the x derivative itself is nonzero.
        d=reference.discrete_curl([np.pi,0.,np.pi/2],.5)
        np.testing.assert_allclose(d,[2*math.sqrt(2),0,0],atol=1e-14)
        a=reference.alias_candidates([14,1,1],[32,32,16],.5,2.5,np.array([.05,0,0]),3)
        b=reference.alias_candidates([14,1,1],[32,32,16],.5,2.5,np.array([.05,0,0]),7)
        self.assertTrue(0<a["cic_alias_weight_sum"]<b["cic_alias_weight_sum"]<1)


class TestScorer(unittest.TestCase):
    def test_intrinsic_parallel_variance(self):
        from sw1_intrinsic import cell_variances

        # Two cells contain (v,w) = (1,1),(3,1) and (8,2); a third is empty.
        # Global u=5. Within and between variances are 1/2 and 9 respectively.
        # Supplying raw moments shifted by vref=2 also checks that the
        # reference shift is restored before comparing the two reductions.
        rows=np.array([[2,0,0,0,0],[0,2,2,2,2],[1,1,2,8,0]],float)
        raw=[4,12,74]
        result=cell_variances(rows,3,3,2,raw,2,1)
        self.assertEqual(result,dict(mean_v_parallel=5,intrinsic=19,within=1,between=18))
        with self.assertRaisesRegex(ValueError,"intrinsic variance"):
            cell_variances(rows,3,3,2,[4,12,72],2,1)
        rows[2,0]=0
        with self.assertRaisesRegex(ValueError,"cell coverage"):
            cell_variances(rows,3,3,2,raw,2,1)

    def test_parallel_work_tracks_change_in_mean(self):
        from sw1_intrinsic import temperature_work
        # Equal-weight particles start at (+1,-1). Only the first feels a
        # force and ends at +3. The launch-frame work is 2*(2-1/4)=3.5.
        # Removing the mean drift gives a temperature increase of 4-1=3.
        old=dict(mean_v_parallel=0.,intrinsic=1.)
        new=dict(mean_v_parallel=1.,intrinsic=4.)
        values=[0,2,0,0,0,0,3.5,0,0,0]
        self.assertEqual(temperature_work(values,old,new,.25,2,1,1)["fluctuating_parallel_electric"],3.)
        values[6]=3.
        with self.assertRaisesRegex(ValueError,"parallel temperature work"):
            temperature_work(values,old,new,.25,2,1,1)

    def test_absolute_spectrum_detects_growth_at_fixed_fraction(self):
        # A pure Nyquist bin has constant band fraction as it grows.
        # The absolute high-pass observable must still see the change.
        e=np.zeros((4,4,8,3))
        e[...,1]=(-1.)**np.arange(8)
        first=screen.grid_spectrum(e,1.)
        last=screen.grid_spectrum(10*e,1.)
        self.assertEqual(first["largest_near_nyquist_mode"],[-4,0,0])
        self.assertAlmostEqual(first["highpass_fraction"],last["highpass_fraction"])
        self.assertAlmostEqual(last["highpass_rms_over_reference"],10*first["highpass_rms_over_reference"])

    def test_sign_frequency_growth_and_multiple_poles(self):
        # An exact complex exponential exercises the signed frequency
        # convention and keeps the growing and damped poles independent.
        dt=.1
        times=dt*np.arange(80)
        gamma=.03
        omega=.8
        wave=np.exp((gamma-1j*omega)*times)
        fit=screen.poles(wave,dt,1)
        self.assertAlmostEqual(fit["modes"][0]["frequency"],omega,places=12)
        self.assertAlmostEqual(fit["modes"][0]["growth"],gamma,places=12)
        two=screen.poles(wave+.4*np.exp((-.15+1.3j)*times),dt,2)
        np.testing.assert_allclose(sorted(d["frequency"] for d in two["modes"]),[-1.3,omega],atol=1e-12)

    def test_half_seed_detects_cubic_contamination(self):
        # A cubic term survives odd differencing and has zero even part.
        # Comparing two amplitudes is what makes this fault observable.
        wave=np.array([1.,2.,3.],dtype=complex)
        zero=.25*wave
        amplitude=.1
        response=lambda x:zero+x*wave+2*x**3*wave
        signal,metrics=screen.signed_response(response(amplitude),response(-amplitude),zero,
                                              response(amplitude/2),response(-amplitude/2),amplitude)
        self.assertLess(metrics["even_over_odd"],1e-14)
        self.assertGreater(metrics["half_amplitude_difference"],.01)
        self.assertTrue(np.all(signal>0))

    def test_freeze_preserves_frame_and_grid_contract(self):
        # Keep random draws and timestep fixed between matched frames.
        # On the fine mesh only the grid changes in this comparison.
        with tempfile.TemporaryDirectory() as temporary:
            packet=Path(temporary)/"frozen"
            screen.freeze(packet,32,101,2000)
            _,m=screen.read_packet(packet/"predictions.json","smoke-moving")
            _,r=screen.read_packet(packet/"predictions.json","smoke-rest")
            for name in ("steps","seed","dt_omega_i","modes","angle_deg","grid_factor"):
                self.assertEqual(m[name],r[name])
            _,f=screen.read_packet(packet/"predictions.json","pilot-moving-fine")
            self.assertEqual(f["dt_omega_i"],m["dt_omega_i"])
            self.assertEqual(f["grid_factor"],2)
            # The selector is a separate frozen input. Changing it must
            # stop a filtered launch before mpiexec starts, even if the
            # unchanged particle parameters still match the packet.
            frozen,_=screen.read_packet(packet/"predictions.json","smoke-moving")
            selector=packet/"full-periodic.in"
            self.assertEqual(frozen["full_periodic_selector_sha256"],screen.sha(selector))
            selector.chmod(0o644)
            selector.write_text("#begin field_solver: ecsim\n  filter = off\n#end field_solver\n")
            with self.assertRaisesRegex(ValueError,"differs from the frozen packet"):
                screen.run_case(Path(__file__),packet/"predictions.json","smoke-moving",
                                Path(temporary)/"wrong-selector",4,"unused","test",full_periodic=True)
            with self.assertRaises(FileExistsError):
                screen.freeze(packet,32,101,2000)


if __name__=="__main__":
    unittest.main()
