#!/usr/bin/env python3
"""Plot the two angular interpretations and the linked AMPS three-reflection test.

The paper gives no detector solid angle. Plot differential probabilities per
physical steradian for the two cuts of Figs. 1 and 2. No detector aperture,
multiplicative count factor or published histogram has been reconstructed.
"""
import argparse
import csv
import json
import math
from pathlib import Path
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad


def profile(cosine, phi, mi, e):
    """Return densities per sr for the folded and SPARTA-conditioned kernels.

    mu = cos(theta)^2 on the auxiliary hemisphere. Taking the Jacobian from
    dmu dphi to the physical solid angle gives 2 cos(theta). The normalizers
    below are integrals over the mapped sphere and hemisphere respectively.
    """
    mu = cosine**2
    tangent = np.sqrt((1-mi**2)*(1-mu**2))*np.cos(phi)
    upper = 1/(1-e*(tangent+mi*mu))
    lower = 1/(1-e*(tangent-mi*mu))
    total = 4*np.pi*math.atanh(e)/e
    # Integrate the azimuth first and quadrature the resulting smooth
    # function in mapped cosine. This is independent of the AMPS sampler.
    half = 2*np.pi*quad(lambda u: 1/math.sqrt((1-e*mi*u)**2-e**2*(1-mi**2)*(1-u**2)), 0, 1)[0]
    return 2*cosine*(upper+lower)/total, 2*cosine*upper/half


def draw(report, benchmark, output):
    data = json.loads(benchmark.read_text())
    e = data["eccentricity"]
    mi = math.cos(math.radians(data["incident_polar_deg_from_normal"]))**2
    # The linked experiment fixes the paper's input. Refuse mismatched
    # labels, missing collisions or a failed/incomplete unit report.
    text = report.read_text()
    if (e, data["incident_polar_deg_from_normal"], data["incident_azimuth_deg"]) != (0.75, 60, 0):
        raise ValueError("The benchmark differs from the linked experiment")
    if not text.rstrip().endswith("checks passed, 0 failed") or f'{data["histories"]} three-collision histories' not in text:
        raise ValueError("Incomplete linked experiment")
    matches = re.findall(r"PASS cll-folded-lord\[collision=(\d)\] mapped (.*?): sampled (\S+), theory (\S+), deviation (\S+)", text)
    modes = ["tangent dipole", "P2", "P4"]
    if [(int(j), name) for j, name, *_ in matches] != [(j, name) for j in (1, 2, 3) for name in modes]:
        raise ValueError("Expected all nine angular moment checks")

    output.mkdir(parents=True, exist_ok=False)
    fig = plt.figure(figsize=(10.1, 6.8))
    grid = fig.add_gridspec(2, 2, height_ratios=[2.15, 1], hspace=0.72, wspace=0.27,
                           left=0.09, right=0.97, bottom=0.11, top=0.81)
    polar, azimuth = [fig.add_subplot(grid[0, i]) for i in range(2)]
    errors = fig.add_subplot(grid[1, :])
    fig.suptitle("Partially diffuse scattering at 60° incidence", y=0.97, weight="bold", size=16)
    fig.text(0.5, 0.902, "Lord (1995), Section II    /    eccentricity 0.75    /    analytical first reflection",
             ha="center", color="#405065", fontsize=10)
    colors = ["#006967", "#B44C18", "#455672"]
    labels = ["Folded", "SPARTA conditional", "Cosine equilibrium"]
    # Use the two physical directions in the plane of incidence, followed
    # by the azimuthal cut through the specular polar angle.
    with (output/"angular-density.csv").open("x", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["cos_theta", "azimuth_deg", "folded_per_sr", "conditioned_per_sr", "cosine_per_sr"])
        c = np.linspace(0, 1, 501)
        phi = np.linspace(-180, 180, 361)
        for axis, x, u, angle in [(polar, c, c, np.zeros_like(c)), (polar, c, c, np.full_like(c, 180)),
                                  (azimuth, phi, np.full_like(phi, math.sqrt(mi)), phi)]:
            folded, conditional = profile(u, np.radians(angle), mi, e)
            writer.writerows(zip(u, angle, folded, conditional, u/np.pi))
            for y, color, label, style in zip((folded, conditional, u/np.pi), colors, labels, ("-", "--", ":")):
                axis.plot(x, y, style, color=color, lw=1.9, label=label)
    polar.set(xlabel=r"Outgoing $\cos\theta$", ylabel=r"Probability density (sr$^{-1}$)", xlim=(0, 1), ylim=(0, 0.61))
    polar.set_title("A    In the incidence plane", loc="left", size=11, weight="bold")
    polar.text(0.23, 0.46, "Forward  0°", fontsize=9)
    polar.text(0.56, 0.032, "Backward  180°", fontsize=9)
    azimuth.set(xlabel="Outgoing azimuth (degrees)", ylabel=r"Probability density (sr$^{-1}$)",
                xlim=(-180, 180), ylim=(0, 0.5), xticks=[-180, -90, 0, 90, 180])
    azimuth.set_title("B    At a polar angle of 60°", loc="left", size=11, weight="bold")
    fig.legend(*azimuth.get_legend_handles_labels(), ncol=3, loc="upper center",
               bbox_to_anchor=(0.5, 0.894), frameon=False, fontsize=9)

    # Use the reported standardized differences directly. Their precision
    # is two decimals. The modes are correlated across bounces of a history.
    with (output/"linked-moments.csv").open("x", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["collision", "mapped_mode", "sampled", "analytical", "difference_in_standard_errors"])
        writer.writerows(matches)
    for i, name in enumerate(modes):
        errors.plot(np.arange(1, 4)+(i-1)*0.12, [float(row[-1]) for row in matches if row[1]==name],
                    ["o", "s", "^"][i], color=colors[i], label=name.capitalize(), ms=6)
    errors.axhline(0, color="#748196", lw=0.9)
    errors.set(xlim=(0.5, 3.5), ylim=(-1.35, 1.35), xticks=[1, 2, 3], yticks=[-1, 0, 1],
               xlabel="Reflection number", ylabel="Difference (SE)")
    errors.set_title("C    Folded AMPS minus theory   /   10 million histories", loc="left", size=11, weight="bold")
    errors.legend(ncol=3, loc="lower right", bbox_to_anchor=(1.01, 1), frameon=False, fontsize=9)
    for axis in (polar, azimuth, errors):
        for side in ("top", "right"):
            axis.spines[side].set_visible(False)
        axis.set_axisbelow(True)
        axis.grid(axis="y", color="#E1E6EC")
    for ext in ("png", "eps", "pdf"):
        fig.savefig(output/("partial-cll."+ext), dpi=320)
    plt.close(fig)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("report", type=Path)
    cli.add_argument("benchmark", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    draw(args.report, args.benchmark, args.output)
