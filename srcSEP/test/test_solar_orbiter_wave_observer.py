"""Analytic checks of masked spectral power and its uncertainty generator."""
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"validation/physics"))
from solar_orbiter_wave_observer import MaskedWaveBands, excess, gaussian_realizations


def check():
    # A complete cosine of amplitude 3 T has variance 4.5 T². This
    # controlled waveform has no observational role. The upper-sideband
    # cosine has variance 0.5, hence ln 9 excess against a flat continuum.
    n,dt=1024,1.
    t=np.arange(n)
    bands={"resonant": (.05,.15), "upper": (.25,.35)}
    good=np.ones(n,dtype=bool)
    wave=np.stack([3*np.cos(2*np.pi*t*100/n),np.cos(2*np.pi*t*300/n)],axis=1)
    full=MaskedWaveBands(good,dt,bands,3.,3).measure(wave)
    np.testing.assert_allclose([full["resonant"],full["upper"]],[4.5,.5],rtol=3e-5)
    np.testing.assert_allclose(excess(full,dict(resonant=1.,upper=1.)),np.log(9),rtol=3e-5)

    # With white time noise of unit variance per transverse component,
    # the exact interior PSD is 2 dt per component. The off-diagonal
    # terms test complex polarization, which cannot be simulated by
    # drawing two independent instrument channels. Average over independent
    # fields, applying the identical gaps, tapers and demeaning to every draw.
    good[210:242]=False
    masked=MaskedWaveBands(good,dt,bands,3.,3)
    s=np.tile(np.array([[2.,1j],[-1j,2.]]),(n//2+1,1,1))
    s[[0,-1]]=np.eye(2)
    draws=[]
    cross=[]
    for series in gaussian_realizations(s,n,dt,256,np.random.default_rng(20220831)):
        a=np.fft.rfft(series,axis=0)[1:-1]
        cross.append(np.mean(2*dt/n*a[:,0]*a[:,1].conj()))
        series[~good]=np.nan
        values=masked.measure(series)
        draws.append([values["resonant"],values["upper"]])
    draws=np.asarray(draws)
    assert np.all(abs(draws.mean(axis=0)-.4)<5*draws.std(axis=0,ddof=1)/16)
    np.testing.assert_allclose(np.mean(cross),1j,atol=.03)
    with np.testing.assert_raises(ValueError):
        excess(dict(resonant=0.,upper=1.),dict(resonant=1.,upper=1.))
    print("PASS SolarOrbiter masked-wave-observer")


if __name__ == "__main__":
    check()
