#!/usr/bin/env python3
"""Calibrate the vacuum characteristic detector for WK boundary probes.

Use E and B perturbations in Gaussian NORM with c=1. The signed normal
Poynting flux follows from the difference of the two characteristic
powers. An application in loaded plasma needs its own calibrated wave
impedance, sampling planes and resolved arrival windows.
"""
import json

import numpy as np


def separate(electric, magnetic, normal):
    """Return outward and inward transverse amplitudes and signed flux."""
    n = np.asarray(normal)
    if n.shape != (3,) or n@n != 1.:
        raise ValueError("expected a unit face normal")
    if (electric.shape != magnetic.shape or electric.shape[-1] != 3 or
            not np.isfinite(electric).all() or not np.isfinite(magnetic).all()):
        raise ValueError("incompatible electric or magnetic samples")
    electric_t = electric-(electric@n)[...,None]*n
    rotated = np.cross(n,magnetic)
    outward = (electric_t-rotated)/2
    inward = (electric_t+rotated)/2
    flux = (np.sum(outward**2,axis=-1)-np.sum(inward**2,axis=-1))/(4*np.pi)
    return outward,inward,flux


def test():
    t = np.arange(256)/64
    envelope = lambda centre: np.exp(-64*(t-centre)**2)*np.cos(16*np.pi*(t-centre))
    outgoing = envelope(1.)
    returning = envelope(1.5)
    report=[]
    for axis in range(3):
        for sign in (-1,1):
            n=np.eye(3)[axis]*sign
            p=np.eye(3)[(axis+1)%3]
            rot=np.cross(n,p)
            # Add independent, time-varying normal components. They
            # carry zero signed normal electromagnetic energy flux.
            for reflected in (0.,.005,.015,1.):
                # The last control has simultaneous opposite waves
                # with zero net flux and unit reflection.
                witness = outgoing if reflected==1. else returning
                e = (outgoing+reflected*witness)[:,None]*p + .13*np.sin(t)[:,None]*n
                b = (outgoing-reflected*witness)[:,None]*rot + .07*np.cos(t)[:,None]*n
                a,c,f=separate(e,b,n)
                measured = np.linalg.norm(c)/np.linalg.norm(a)
                power_error=float(np.max(abs(f-(np.cross(e,b)@n)/(4*np.pi))))
                error=max(abs(measured-reflected),power_error)
                assert error<=64*np.finfo(float).eps
                # The comparison uses a resolved amplitude threshold.
                # Derive interior probes and time windows separately
                # for each future propagation run.
                assert (measured>.01)==(reflected>.01)
                if reflected==1.:
                    assert np.max(abs(f))<64*np.finfo(float).eps
                report.append({"axis":axis,"normal_sign":sign,"planted_amplitude":reflected,
                               "recovered_amplitude":float(measured),"power_error":power_error})
    return {"status":"PASS","controls":report,
            "scope":"manufactured vacuum detector and Poynting sign only"}


if __name__=="__main__":
    print(json.dumps(test(),indent=2,allow_nan=False))
