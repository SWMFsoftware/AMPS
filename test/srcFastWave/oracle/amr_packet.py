"""Nodal packet observer preflight with a uniform numerical impedance.

The field pair is collocated at each probe by the application. In a uniform
segment the discrete +x fast branch has B_z/E_y=Z(omega); the -x branch
gives its negative. The diagnostic uses this same relation when the two
packets pass the downstream probe simultaneously. Runtime qualification
still requires a measured extraction uncertainty on the final windows.
"""

from types import SimpleNamespace

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq
from scipy.signal.windows import tukey

from fw_bloch import generator, physical_mode, lattice
from score_analytic_wave import continuum


def calibration(meta, h):
    """Return frequency, wavenumber and point-sampled B_z/E_y."""
    k = 2*np.pi*np.arange(16,49)/1024
    frequency, impedance = [], []
    for wave in k:
        if meta["vacuum"]:
            semidiscrete = 2/h*np.sin(wave*h/2)
            z = np.cos(wave*h/2)
        else:
            model = SimpleNamespace(h=h,k=wave,sites=lattice("gauss"))
            operator, _ = generator(model,native=True)
            omega = continuum(wave)[1]
            roots, fitted, vectors = physical_mode(operator,omega)
            semidiscrete = roots[fitted].real
            mode = vectors[:,fitted]
            # The raw B DOF at x=h/2 is averaged with x=-h/2
            # when sampling the electric node at x=0.
            ratio = mode[5]*(1+np.exp(-1j*wave*h))/(2*mode[1])
            if abs(ratio.imag)>1e-12:
                raise ValueError("uniform nodal impedance phase is inconsistent")
            z = ratio.real
        frequency.append(2/meta["dt"]*np.arctan(meta["dt"]*semidiscrete/2))
        impedance.append(z)
    return np.array(frequency),k,np.array(impedance)


def project(signal, dt, frequency, z):
    """Filter the packet band and separate +/- directions by E and B."""
    if signal.shape[1]!=2:
        raise ValueError("packet observer expects the E_y and B_z samples")
    # Zero padding keeps the artificial FFT seam away from the recorded
    # flight. The wider numerical impedance band permits a smooth taper
    # about the seeded k=22..42 modes. Reject an unordered calibration.
    if np.any(np.diff(frequency)<=0):
        raise ValueError("nonmonotone numerical dispersion in packet band")
    samples = len(signal)
    padded = 1 << (4*samples-1).bit_length()
    grid = 2*np.pi*np.fft.rfftfreq(padded,dt)
    transform = np.fft.rfft(signal,n=padded,axis=0)
    edges = frequency[[0,5,-6,-1]]
    weight = np.minimum(np.clip((grid-edges[0])/(edges[1]-edges[0]),0,1),
                        np.clip((edges[-1]-grid)/(edges[-1]-edges[-2]),0,1))
    weight = .5-.5*np.cos(np.pi*weight)
    impedance = PchipInterpolator(frequency,z)(np.clip(grid,frequency[0],frequency[-1]))
    signed = transform[:,0]*impedance
    return np.column_stack([np.fft.irfft(weight*(transform[:,1]+sign*signed)/2,n=padded)[:samples]
                            for sign in (1,-1)])


def packet_observations(meta, history):
    """Uncertainty-free development estimates from a complete slab record."""
    if meta["method"]!="composite-nodal" or not meta["packet"]:
        raise ValueError("the packet observer is calibrated for composite nodal")
    if [row[0] for row in meta["probes"]]!=[128.,384.,768.]:
        raise ValueError("packet observer expects the three frozen probe planes")
    coarse = calibration(meta,meta["h"])
    fine = calibration(meta,meta["h"]/2 if meta["fine_cells"] else meta["h"])
    wc = coarse[0][16]
    kcoarse = coarse[1][16]
    kfine = float(PchipInterpolator(fine[0],fine[1])(wc))
    speed = 1. if meta["vacuum"] else .152978
    t = meta["dt"]*np.arange(len(history))
    distances = ((256,512),(512,768),(896,896))
    figures = []
    for p, (arrivals,operator) in enumerate(zip(distances,(coarse,fine,coarse))):
        direction = project(history[:,p,[1,5]],meta["dt"],operator[0],operator[2])
        values = []
        for d,centre in enumerate(arrivals):
            if t[-1]*speed<centre+160:
                raise ValueError("packet trace ends before the observation window")
            mask = abs(t*speed-centre)<=160
            w = tukey(np.count_nonzero(mask),alpha=.25)
            samples = direction[mask,d]
            values.append((np.sqrt(np.dot(w,samples**2)),np.dot(w*samples,np.exp(1j*wc*t[mask]))))
        figures.append(values)
    upstream,inside,downstream = figures
    for magnitude, carrier in (upstream[0],inside[0]):
        if magnitude<=np.finfo(float).tiny or abs(carrier)<=np.finfo(float).eps*magnitude:
            raise ValueError("incident packet amplitude is unresolved")
    entrance = upstream[1][1]/upstream[0][1]*np.exp(2j*kcoarse*(128-256))
    exit_wave = inside[1][1]/inside[0][1]*np.exp(2j*kfine*(384-512))
    transmission = downstream[0][1]/upstream[0][1]
    # Compare at the incident discrete carrier frequency. The continuum
    # transfer uses the continuum k(omega), without the launch->probe leg.
    continuum_k = wc if meta["vacuum"] else brentq(lambda k: continuum(k)[1]-wc,.14,.25)
    continuum_phase_error = np.angle(transmission*np.exp(-1j*continuum_k*(768-128)))
    return dict(entrance_amplitude=upstream[1][0]/upstream[0][0],
                exit_amplitude=inside[1][0]/inside[0][0],
                reflected_carriers=[[z.real,z.imag] for z in (entrance,exit_wave)],
                transmission_carrier=[transmission.real,transmission.imag],
                continuum_transmission_phase_error=float(continuum_phase_error),
                downstream_backward=downstream[1][0]/upstream[0][0])


def planted_control():
    """Check amplitude recovery before using the physical packet observer."""
    period = 2*np.pi/continuum()[1]
    dt = period/256
    meta = dict(method="composite-nodal",h=1.,packet=1,vacuum=0,fine_cells=1,
                dt=dt,probes=[[128,0,0],[384,0,0],[768,0,0]])
    speed = .152978
    t = dt*np.arange(9298)
    from math import comb
    weights = np.array([comb(20,m)/2**20 for m in range(21)])
    h = np.zeros((len(t),3,6))
    for probe, (spacing,s0,s1,forward,backward) in enumerate((
        (1.,256,512,1.,-.0099),(.5,512,768,.9901,.00980199),
        (1.,896,896,.9999,-.0099),
    )):
        frequency, _, impedance = calibration(meta,spacing)
        frequency,impedance = frequency[6:-6],impedance[6:-6]
        for start, amplitude, sign in ((s0,forward,1),(s1,backward,-1)):
            ph = np.exp(-1j*(t-start/speed)[:,None]*frequency)
            h[:,probe,1] += (ph @ (amplitude*weights*sign/impedance)).real
            h[:,probe,5] += (ph @ (amplitude*weights)).real
    result = packet_observations(meta,h)
    # Bounds on planted relative amplitudes, in incident-amplitude units.
    # These use the spectral taper and time windows of the actual observer.
    errors = [abs(result[name]-.0099) for name in
              ("entrance_amplitude","exit_amplitude","downstream_backward")]
    result["max_recovery_error"] = max(errors)
    result["status"] = "PASS" if max(errors)<=.0002 else "FAIL"
    return result
