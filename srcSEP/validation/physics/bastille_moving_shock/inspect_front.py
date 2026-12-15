"""Size the moving-shock proposal from two AMPS ray sweeps.

This diagnostic only reads the proposed hydrogen plasma and equatorial geometry.
It neither advances particle transport nor provides replacement jump data.
Use the first hour for an independent weak-shock root calculation and the
whole trajectory for local scale estimates. Times are seconds from the
first model knot, not from the start of the GOES reporting interval.
"""
import csv
import json
import math
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq


def read(path, epochs):
    """Refuse a truncated or reordered time axis. Blanks remain missing."""
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if [float(r["elapsed_s"]) for r in rows] != epochs or any(None in r for r in rows):
        raise ValueError(f"wrong sampling grid or malformed CSV in {path}")
    return {k: np.array([float(r[k] or "nan") for r in rows])
            for k in rows[0] if k != "status"}


def oblique_root(samples, i):
    """Independent de Hoffmann–Teller energy equation for early oblique samples.

    Work in SI with a hydrogen plasma, gamma=5/3 and finite obliquity.
    In the frame where flow is parallel to B the Poynting flux vanishes.
    The normalized energy per unit mass is then kinetic plus enthalpy.
    Eliminate the downstream tangential field and pressure using flux
    conservation. The pole m is the squared normal Alfven Mach number.
    The nominal first-hour oblique states have 1 < m < 2. The two-hour
    and weaker-field examples can have a larger m. Only seek the fast
    root on the positive-pressure side before the pole. No continuation
    through the singularity, no angular floor, no exactly parallel case.
    """
    density = samples["np_cm3"][i]*1e6*1.67262192369e-27
    dynamic = density*(samples["u1_km_s"][i]*1e3)**2
    normal = samples["abs_Bn_nT"][i]*1e-9
    m = 1.25663706212e-6*dynamic/normal**2
    z = (samples["B_nT"][i]*1e-9/normal)**2-1
    p = samples["P_Pa"][i]/dynamic
    if not (samples["fast_Mach"][i] > 1 and m > 1 and z > 0 and p > 0):
        raise ValueError("outside superfast oblique sizing domain")

    def amplification(r):
        return r*(m-1)/(m-r)

    def pressure(r):
        return p + (r-1)/r + z*(1-amplification(r)**2)/(2*m)

    def residual(r):
        # With u2/u1=1/r, subtract the upstream Bernoulli constant.
        return (1+z*amplification(r)**2)/(2*r*r)+2.5*pressure(r)/r-(1+z)/2-2.5*p

    # P2'(r) = 1/r^2 - z*r*(m-1)^2/(m-r)^3 decreases strictly on
    # [1,m). Its only possible interior stationary point is the maximum.
    # Positive P2(1) excludes a zero on the increasing part. Bracket
    # the unique first zero on the decreasing part without crossing m.
    peak = m/(1+(z*(m-1)**2)**(1/3))
    left, right = max(1., peak), np.nextafter(m, 1.)
    if not (1 <= left < right < m and pressure(1) > 0 and
            pressure(left) > 0 > pressure(right)):
        raise ArithmeticError("first pressure zero cannot be isolated")
    edge = brentq(pressure, left, right, xtol=1e-14)
    if not (left < edge < m and (m-edge)**3 < z*edge**3*(m-1)**2):
        raise ArithmeticError("pressure zero outside descending branch")
    # Keep away from the trivial r=1 solution. The lower bracket is
    # specific to these finite samples and must not become a solver cutoff.
    r = brentq(residual, 1+1e-7, min(edge, 4.), xtol=1e-14)
    # Verify characteristic ordering independently in units of u1^2.
    b = (1+z*amplification(r)**2)/(m*r)
    sound = (5/3)*pressure(r)/r
    fast = (b+sound+math.sqrt((b+sound)**2-4*sound/(m*r)))/2
    if not (1 < r < min(edge, 4.) and pressure(r) > p*r**(5/3) and 1/(m*r) < 1/r**2 < fast):
        raise ArithmeticError("ambiguous root or insufficient entropy precision")
    return r


def summarize(data):
    """Count gaps separately from roots on the wrong characteristic branch."""
    fast = data["fast_Mach"] > 1
    missing = fast & ~np.isfinite(data["compression"])
    wrong = fast & (data["downstream_MAn"] <= 1)
    return {"queries": len(fast), "subfast": int((~fast).sum()),
            "missing_jump": int(missing.sum()), "downstream_subalfvenic": int(wrong.sum())}


def run(folder):
    minute = read(folder/"minute.csv", [*range(0, 100272, 60), 100272])
    onset = read(folder/"onset.csv", list(range(3601)))
    fast = onset["fast_Mach"] > 1
    reference = np.full(len(fast), np.nan)
    for i in np.flatnonzero(fast):
        reference[i] = oblique_root(onset, i)
    wrong = onset["downstream_MAn"] <= 1
    missing = fast & ~np.isfinite(onset["compression"])
    accepted = fast & ~wrong & ~missing
    summary = {"scope": "conditional front sizing only", "minute": summarize(minute),
               "first_hour": summarize(onset),
               "first_superfast_sample_s": int(np.flatnonzero(fast)[0]),
               "reference_compression": {str(i): reference[i] for i in (1680, 1980)},
               "largest_remaining_absolute_compression_difference":
                   float(np.max(np.abs(reference[accepted]-onset["compression"][accepted])))}

    # Keep all the observed solver failures visible. The upper row depicts
    # prescribed kinematics and instantaneous confinement, not an SEP flux.
    fig, axes = plt.subplots(3, 2, figsize=(12.6, 11.6))
    fig.subplots_adjust(left=.085, right=.975, top=.875, bottom=.105, hspace=.58, wspace=.26)
    navy, teal, red, amber = "#183859", "#008075", "#b33030", "#bd6012"
    fig.text(.085,.939,"Bastille Day  /  Moving-shock pilot design",fontsize=20,
             weight="bold",color=navy)
    fig.text(.085,.896,"Conditional spherical front  ·  Analytic magnetic field  ·  "
             "Time from 14 July 2000, 10:45:48 UTC",fontsize=11,color=navy)
    hours = minute["elapsed_s"]/3600
    a,b,c,d,mach,angles = axes.flat
    a.plot(hours, minute["Vn_km_s"], color=navy, label="Front speed")
    a.plot(hours, minute["u1_km_s"], color=teal, label="Upstream inflow")
    a.set(title="Front motion", ylabel="Speed (km/s)", xlabel="Elapsed hours")
    a.legend(frameon=False)
    b.semilogy(hours, minute["bohm_scale_MeV"],color=teal,lw=2)
    for e in (10,100):
        b.axhline(e,color=navy,ls=":",lw=1)
        b.text(23,e*1.15,f"{e} MeV",fontsize=9,color=navy)
    b.set(title="Local Bohm scale at 100,000 km", ylabel="Kinetic energy (MeV)",
          xlabel="Elapsed hours")
    valid = minute["downstream_MAn"]>1
    c.plot(hours, np.where(valid,minute["compression"],np.nan),color=teal,lw=2)
    c.set(title="Compression on the regular branch", ylabel="Density ratio",
          xlabel="Elapsed hours")
    seconds=onset["elapsed_s"]
    d.plot(seconds,reference,color=navy,label="Independent fast root")
    d.scatter(seconds[wrong],onset["compression"][wrong],color=red,s=16,
              label="Wrong branch",zorder=3)
    d.scatter(seconds[missing],reference[missing],color=amber,s=22,marker="x",
              label="Missing jump at reference value",zorder=3)
    d.set(xlim=(1480,2230),ylim=(.8,4.2),title="Onset audit at one-second cadence",
          ylabel="Density ratio", xlabel="Elapsed seconds")
    d.legend(frameon=False,loc="center right",fontsize=9)
    # Onset can be controlled by a small change in the magnetic field.
    # Compare m with its nearby fast root over the first hours, keeping
    # the unsolved and wrong-branch downstream angles out of the curves.
    early = hours <= 3
    mach.plot(hours[early],minute["m"][early],color=navy,label="Normal Mach squared (m)")
    mach.plot(hours[early],np.where(valid,minute["compression"],np.nan)[early],
              color=teal,label="Compression (r)")
    mach.axhline(1,ls=":",color=navy,lw=1)
    mach.set(title="Early normal Alfvén Mach number and compression",
             ylabel="Dimensionless",xlabel="Elapsed hours")
    mach.legend(frameon=False,fontsize=9)
    angles.plot(hours[early],minute["theta1_deg"][early],color=navy,label="Upstream")
    angles.plot(hours[early],np.where(valid,minute["theta2_deg"],np.nan)[early],
                color=teal,label="Downstream")
    angles.set(title="Field inclination to the shock normal",
               ylabel="Acute angle (degrees)",xlabel="Elapsed hours")
    angles.legend(frameon=False,fontsize=9)
    for ax in axes.flat:
        ax.grid(alpha=.18)
        ax.spines["right"].set_visible(False)
        ax.spines["top"].set_visible(False)
        ax.title.set_color(navy)
    fig.text(.085,.049,"Each query is independent. Gaps in the AMPS solution stay unfilled. "
             "The Bohm scale measures confinement. The proton population still needs a transport solve.",
             color=navy,fontsize=10)
    for ext in ["pdf","png"]:
        fig.savefig(folder/("front-sizing."+ext),dpi=155)
    plt.close(fig)
    return summary


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1])), indent=2, allow_nan=False))
