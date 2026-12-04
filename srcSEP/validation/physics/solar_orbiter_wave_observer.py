"""Masked MAG band estimator and frequency-domain calibration for a single run.

Inputs are already qualified, regularly indexed transverse field components
in tesla and a separate boolean exposure mask. A rejected sample never
contributes to a Fourier coefficient. No replacement observation is made.
"""
import math

import numpy as np
from scipy.signal.windows import dpss


class MaskedWaveBands:
    """Prepare tapers and frequency masks once, shared by data and calibration."""

    def __init__(self, good, dt, bands, time_bandwidth, taper_count):
        self.good = np.array(good,copy=True)
        self.good.setflags(write=False)
        if self.good.ndim != 1 or self.good.dtype != bool or self.good.sum() < 2:
            raise ValueError("invalid boolean MAG mask")
        self.n = self.good.size
        if (not math.isfinite(dt) or dt<=0 or not 0 < time_bandwidth < self.n/2 or
                not 1 <= taper_count <= min(2*time_bandwidth, self.n)):
            raise ValueError("invalid sampling or taper configuration")
        self.dt = dt
        self.freq = np.fft.rfftfreq(self.n,dt)
        self.df = 1/(self.n*dt)
        self.tapers = dpss(self.n,time_bandwidth,Kmax=taper_count,sym=True)[:,self.good]
        self.norm = np.sum(self.tapers**2,axis=1)
        if np.any(self.norm<=0):
            raise ValueError("a taper has no qualified exposure")
        # Integrate each interior Fourier cell over its exact overlap with
        # the predeclared physical band. Stay clear of DC and Nyquist; the
        # one-sided interior periodogram has a factor of two at each bin.
        self.overlap = {}
        for key, (low,high) in bands.items():
            if not self.df/2<=low<high<=self.freq[-1]-self.df/2:
                raise ValueError("band extends beyond retained interior frequencies")
            self.overlap[key] = np.maximum(0.,np.minimum(high,self.freq+self.df/2)-
                                             np.maximum(low,self.freq-self.df/2))
        if not self.overlap:
            raise ValueError("no bands requested")

    def measure(self, transverse):
        """Average dt |FFT(w x)|²/Σ_good w² over tapers, summing the components."""
        field=np.asarray(transverse,dtype=float)
        if field.ndim!=2 or field.shape[0]!=self.n:
            raise ValueError("expected time by component MAG array")
        live=field[self.good]
        if live.shape[1] < 1 or not np.all(np.isfinite(live)):
            raise ValueError("nonfinite MAG field during retained exposure")
        # Removing the observed constant offset uses only qualified data.
        # Padding a product w mask deltaB with zero is Fourier summation
        # over existing samples, not interpolation or a measured zero field.
        centered=live-live.mean(axis=0)
        tapered=np.zeros((len(self.norm),self.n,live.shape[1]))
        tapered[:,self.good,:]=self.tapers[:,:,None]*centered
        amplitude=np.fft.rfft(tapered,axis=1)
        trace=np.sum(abs(amplitude)**2,axis=2)
        density=np.mean(trace*(2*self.dt/self.norm[:,None]),axis=0)
        return {key: float(density@width) for key,width in self.overlap.items()}


def gaussian_realizations(spectrum, n, dt, count, rng):
    """Draw real stationary Gaussian fields from a specified one-sided PSD matrix.

    S[k] is the complete transverse cross-spectrum in T²/Hz, including its
    polarization covariance. Interior independent circular complex normals
    have E[zz*]=I. With numpy's 1/n inverse FFT, X_k has covariance
    n S_k/(2 dt), giving E[2 dt X_k X_k*/n]=S_k. DC and the even-length
    Nyquist coefficient are real and use n S_k/dt. The input fixes the
    entire pilot spectrum including the low-frequency roll-off.
    """
    s=np.asarray(spectrum,dtype=complex)
    if (type(n) is not int or n<3 or not dt>0 or not math.isfinite(dt) or type(count) is not int or count<1 or
            s.ndim!=3 or s.shape[0]!=n//2+1 or s.shape[1]!=s.shape[2] or
            s.shape[1]<1 or not np.all(np.isfinite(s))):
        raise ValueError("invalid Gaussian spectral calibration input")
    if not np.array_equal(s, s.conj().swapaxes(1,2)):
        raise ValueError("cross-spectrum is not Hermitian")
    endpoints=[0,-1] if n%2==0 else [0]
    if np.any(s[endpoints].imag):
        raise ValueError("real Fourier endpoints require a real covariance")
    eig,vectors=np.linalg.eigh(s)
    if np.any(eig<0):
        raise ValueError("cross-spectrum implies negative variance")
    root=vectors*np.sqrt(eig[:,None,:])
    for _ in range(count):
        z=(rng.normal(size=eig.shape)+1j*rng.normal(size=eig.shape))/math.sqrt(2)
        z[endpoints]=math.sqrt(2)*rng.normal(size=z[endpoints].shape)
        coeff=np.sqrt(n/(2*dt))*np.einsum("kij,kj->ki",root,z)
        yield np.fft.irfft(coeff,n=n,axis=0)


def excess(variance, continuum):
    """X_B = ln[V_res C_side/(V_side C_res)] using a shared continuum shape.

    C values are integrated, Doppler-mapped block continuum band variances.
    The upper sideband sets a single continuum level. A zero gives a limit,
    never a finite log manufactured by adding a numerical floor.
    """
    operands=[variance["resonant"],variance["upper"],continuum["resonant"],continuum["upper"]]
    if not all(math.isfinite(x) and x>0 for x in operands):
        raise ValueError("log wave excess is unresolved")
    res,side,cres,cside=map(math.log,operands)
    return res-side-cres+cside
