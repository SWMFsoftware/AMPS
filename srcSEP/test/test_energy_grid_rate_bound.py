"""Source design check for sparse, on-demand evaluation of the stationary B grid.

For each signed B6 wave bin j write I_j = integral_j S dk, with the positive
decreasing S(k)=(1+ell² k²)^(-5/6), and u_j=k_hi S(k_lo)/(delta_k S(k_hi)).
The core uses a positive Gauss rule for I_j, so I_j >= delta_k S(k_hi) and
k S/I_j <= u_j anywhere in that bin. This argument covers the implemented
quadrature as well as the continuous integral, including clipped end bins.

Let h=.65/N, s=(v0/c)^2, D=2 gamma_A² v_A/v0, L=.20, H=.85. On every
translated lattice, span <= D sqrt(H(2+sH)) and J_pl >= (1+sL)/gamma_A.
One directed neighbour contributes at most

    [pi Omega span_max²/(2 rho v_A² gamma_A² V J_min h³)]
       * (3h) * max_j(W_sigma,j u_j)

to the exit rate in inverse seconds: 0 <= 1-x² <= 1, and the per-bin
Gauss weights sum to the lengths of disjoint clipped pieces within the
link. A length-h edge has at most two terminal extensions of length <h
each. There are at most two neighbours per branch. The resulting *exact
arithmetic* rate ceiling grows as h^-2, uniformly in the lattice offset.
The numerical screening bound below uses 4h per directed link. This
separate outward slack is for this signed box, N<=8192, and these precisely
resolved SI parameters. Do not generalize it to an arbitrary input plasma
or a degenerate interval without outward-rounded interval arithmetic.

This file evaluates the analytical bound against the actual C++ exported
rates. It neither implements another jump law nor advances particle clocks.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from score_solar_orbiter_common_grid import export_graph
from b11_legacy_benchmark_reference import read_contract, grid


def envelope(deck, n):
    h = .65/n
    lo, hi = .20, .85
    v0 = 2.e6
    s = (v0/deck.c)**2
    span = 2*deck.gamma_a**2*deck.alfven/v0*math.sqrt(hi*(2+s*hi))
    measure = (1+s*lo)/deck.gamma_a
    scale = math.pi*deck.omega*span**2/(2*deck.rho*deck.alfven**2*
                                        deck.gamma_a**2*deck.volume*measure*h**2)
    edges = np.clip(1.e-8*np.exp((np.arange(129)-.5)*math.log(1.e6)/127), *deck.band)
    active = np.diff(edges)>0
    low, high = edges[:-1][active], edges[1:][active]
    # u is dimensionless. W*u supplies joules, and the product with scale
    # gives a branch exit rate. Exactly empty support contributes zero.
    u = np.zeros(128)
    def shape(k):
        return (1 + (k*deck.bend)**2)**(-5/6)
    u[active] = high*shape(low)/((high-low)*shape(high))
    return scale, u


def rate_by_node(states, links, waves):
    left, right, sigma, bin_id, conductance = links[:, :5].T
    rates = conductance*waves[(sigma<0).astype(int),bin_id.astype(int)]
    count = len(states)
    return ((np.bincount(left.astype(int),rates,minlength=count) +
             np.bincount(right.astype(int),rates,minlength=count))/states[:,5])


def run(probe, packet_file, output):
    output.mkdir(parents=True, exist_ok=False)
    packet = packet_file.read_text()
    _, deck = read_contract()
    # The script proves the cap for its declared constants. Reject a probe
    # packet for a different plasma even when its exported rates happen to
    # fall below the cap by accident.
    fields = list(map(float,packet.split()[:6]))
    expected = [deck.field,deck.rho,deck.mass,deck.charge,
                json.loads((Path(__file__).resolve().parents[1]/"validation/physics/b6_legacy_fixture.json")
                           .read_text())["constants_si"]["mu0_h_per_m"],deck.c]
    if not np.allclose(fields, np.array(expected,dtype=float), rtol=2e-15, atol=0):
        raise ValueError("rate certificate is limited to the signed B6 packet")
    _, weights = grid(deck,128,48)
    weights /= weights.sum()
    rows = []
    for n in (96,256,512):
        scale, u = envelope(deck,n)
        supported = u>0
        # W*=1/u saturates max_j W_j u_j=1 *on every bin*. Monotonicity
        # gives Q_sigma(W) <= max_j(W_j u_j) Q_sigma(W*) for every other
        # nonnegative snapshot, including isolated zero bins. The separate
        # barrier admission rule still controls which snapshots may advance.
        star = np.zeros(128)
        star[supported] = 1/u[supported]
        for anchor in ((.50054321,.53445678),(.50914067115527,.559),
                       (.20735,.20877),(.84432,.84207)):
            dest = output/f"{n}-{anchor[0]}"
            dest.mkdir()
            header, states, links = export_graph(probe,packet,n,dest,anchor)
            worst = []
            for side in (0,1):
                waves = np.zeros((2,128))
                waves[side] = star
                max_rate = float(rate_by_node(states,links,waves).max())
                # The 6 follows from 2 directed links of length <=3h. Check
                # the sharper ideal formula directly as well as reporting
                # the floating-point screening limit (8*scale).
                if not 0 < max_rate < 6*scale:
                    raise ArithmeticError("dense incident rates exceed support envelope")
                worst.append(max_rate)
            standard = np.stack((.75*weights,.25*weights))
            total = float(rate_by_node(states,links,standard).max())
            ceiling = float(8*scale*np.max(standard*u,axis=1).sum())
            if not 0 < total < ceiling:
                raise ArithmeticError("nominal branch energies exceed analytical rate envelope")
            incidence = np.bincount(links[:,:2].astype(int).ravel(),minlength=len(states))
            rows.append(dict(n=n,anchor=anchor,nodes=header["states"],marks=header["links"],
                max_incident_marks=int(incidence.max()),operands_sha256=header["operands_sha256"],
                branch_normalized_max_rate_per_s=worst,branch_normalized_analytic_per_s=6*scale,
                nominal_max_rate_per_s=total,nominal_safe_bound_per_s=ceiling))
    receipt = dict(scope="analytic stationary signed B6 box envelope, dense source comparison",
                   executable_sha256=hashlib.sha256(probe.read_bytes()).hexdigest(),
                   source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                   packet_sha256=hashlib.sha256(packet.encode()).hexdigest(),results=rows)
    (output/"bound.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    print("PASS SO translated energy-grid rate envelope")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("probe",type=Path)
    parser.add_argument("packet",type=Path)
    parser.add_argument("output_dir",type=Path)
    args = parser.parse_args()
    run(args.probe.resolve(strict=True),args.packet,args.output_dir)
