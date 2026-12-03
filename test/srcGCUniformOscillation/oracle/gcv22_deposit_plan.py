#!/usr/bin/env python3
"""Independent GCV-22(b1) deposit reconstruction and Fourier sizing.

The inputs are the sealed marker records of the first transition, which
must have uniform B and zero E. The summation term covers reordering of
already formed contributions. Production formation and reduction trees
need their own support before a qualification threshold can be frozen.
"""

import argparse
from itertools import product
import json
from pathlib import Path

import numpy as np

from gcv05_oracle import build_model, read_params
from gcv10_replay import Grid, gc_response, ion_response
from gcv22_first_step import first_step


LD = np.longdouble


def tally(addresses, contributions, size):
    """Accumulate the signed ledger and its cancellation scale."""
    total = np.zeros(size, dtype=LD)
    magnitude = np.zeros(size, dtype=LD)
    ids = addresses.ravel()
    values = contributions.ravel()
    np.add.at(total, ids, values)
    np.add.at(magnitude, ids, abs(values))
    return total, magnitude, np.bincount(ids, minlength=size)


def report(observed, expected, magnitude, count, scale=None):
    # Standard n-term binary64 summation bound, conditional on each
    # term's already formed value. A per-entry count also handles exact
    # and near cancellation without a per-entry division by zero.
    gamma = np.maximum(count-1, 0)*LD(2)**-53
    reordering = 2*gamma/(1-gamma)*magnitude
    error = np.max(abs(observed-expected))
    bound = np.max(reordering)
    normalizer = np.max(abs(expected)) if scale is None else scale
    return {
        "maximum_contribution_count": int(np.max(count)),
        "maximum_absolute_contribution_sum": float(np.max(magnitude)),
        "maximum_absolute_oracle_difference": float(error),
        "maximum_conditional_absolute_reordering_term": float(bound),
        "normalizer": float(normalizer),
        "oracle_difference_over_normalizer": float(error/normalizer) if normalizer else None,
        "conditional_reordering_term_over_normalizer": float(bound/normalizer) if normalizer else None,
    }


def fourier_condition(params, n, h_gaussian, c, dt, density, matrices):
    """Compute all 3x3 symbols of the mathematical uniform quiet lattice."""
    lattice = np.array(list(product(range(2), repeat=3)))
    sites = [(lattice+np.array(params[f"lattice_offset_{name}"], dtype=LD))/2
             for name in ("electron", "ion")]
    angles = 2*np.pi*np.array(list(product(range(n), repeat=3)))/n
    theta_dt = LD(0.5)*dt
    sigma_min = float("inf")
    sigma_max = 0.0
    for angle in angles:
        # Fourier corner-centre derivative has symbol i*d_j. The two
        # curls give |d|^2 I-dd^T. CIC gather/scatter of a marker gives
        # |g_p|^2 = product_j |(1-xi_j)+xi_j exp(i*k_j*h)|^2.
        d = np.array([2*np.sin(angle[j]/2)*np.cos(angle[(j+1)%3]/2)*
                      np.cos(angle[(j+2)%3]/2)/h_gaussian for j in range(3)])
        symbol = np.eye(3) + (theta_dt*c)**2 * (np.dot(d,d)*np.eye(3) - np.outer(d,d))
        for positions, susceptibility in zip(sites, matrices):
            factors = 1-4*positions*(1-positions)*np.sin(angle/2)**2
            consistent_mass = np.mean(np.prod(factors, axis=1))
            symbol += 4*np.pi*theta_dt*density*consistent_mass*susceptibility
        singular_values = np.linalg.svd(np.asarray(symbol, dtype=float), compute_uv=False)
        sigma_min = min(sigma_min, singular_values[-1])
        sigma_max = max(sigma_max, singular_values[0])
    # The Hermitian part of the ideal uniform operator is at least I:
    # GC parallel and polarization blocks are positive semidefinite,
    # E×B is skew, and the ion midpoint rotation has a positive
    # symmetric part. Each response uses adjoint CIC gather/scatter.
    #
    # Also |d|^2 <= (2/h)^2: sum_j sin^2(k_j*h/2) prod_l!=j cos^2(...)
    # is the probability of exactly one success in three independent
    # Bernoulli trials. The consistent-mass shape factors are <= 1.
    # These give a conservative analytic upper bound without optimizing
    # over Fourier modes. A production operator enclosure of absolute
    # size δ would change this bound to (upper+δ)/(1-δ), for δ<1.
    maxwell_bound = (2*theta_dt*c/h_gaussian)**2
    response_bound = sum(np.sqrt(np.sum(matrix*matrix)) for matrix in matrices)
    upper = 1+maxwell_bound+4*np.arccos(LD(-1))*theta_dt*density*response_bound
    return {"mathematical_symbol_sigma_min": sigma_min, "mathematical_symbol_sigma_max": sigma_max,
            "condition_estimate": sigma_max/sigma_min,
            "ideal_sigma_min_lower": 1.0, "ideal_analytic_upper_expression": float(upper)}


def evaluate(directory, entries=None):
    params = read_params(directory/"gcv05.params")
    model = build_model(params)
    if params["case"][0] not in {"C2", "U"} or model["ncell"] != 8 or model["nl"] != 2:
        raise ValueError("expected the declared periodic 8^3 C2 or U quiet lattice")
    observed = first_step(directory)
    params_to_ld = lambda vector: np.asarray([LD(str(x)) for x in vector])
    q, m, b0 = (params_to_ld(model[name]) for name in ("q", "m", "B0"))
    if not np.all(observed["F0"][:,3:6] == np.asarray(b0, dtype=float)):
        raise ValueError("first-step planner requires the declared uniform magnetic field")
    h, dt, density, e_conv = (LD(str(model[name])) for name in ("h", "dt", "n", "E_to_gauss"))
    si = model["mode"] == "SI"
    length, mass_conv, b_conv = (LD(100), LD(1000), LD(10000)) if si else (LD(1), LD(1), LD(1))
    c = LD(str(model["c_unit"]))*length
    charge_conv = c/10 if si else LD(1)
    mu_conv = mass_conv*length**2/b_conv
    grid = Grid(model["ncell"], LD(params["xmin"][0]), h)
    n = grid.n**3
    volume = (h*length)**3
    markers = np.array([row for key, row in sorted(observed["initial"].items())], dtype=LD)
    electron = np.array([key[0] == observed["electron"] for key in sorted(observed["initial"])])
    weight, x, v, vp, mu = markers[:,0], markers[:,1:4], markers[:,4:7], markers[:,7], markers[:,8]
    b_magnitude = np.sqrt(np.dot(b0,b0))
    direction = b0/b_magnitude

    # GC B*=B and ∇|B|=0 in exact arithmetic. The ion response is the
    # Lapenta2017 midpoint rotation at this same uniform B^n. Both
    # affine responses were derived independently for the U replay.
    ne, ni = np.count_nonzero(electron), np.count_nonzero(~electron)
    geo = (np.tile(b0,(ne,1)), np.full(ne,b_magnitude), np.tile(direction,(ne,1)),
           np.zeros((ne,3),dtype=LD), np.zeros((ne,3),dtype=LD))
    _, _, ve, response_e, _, _ = gc_response(geo,q[0],m[0],dt,model["pol"],vp[electron],
                                            mu[electron],np.zeros((ne,3),dtype=LD))
    vi, response_i = ion_response(np.tile(b0,(ni,1)),q[1],m[1],dt,v[~electron])
    vhat = np.empty_like(v)
    vhat[electron], vhat[~electron] = ve, vi
    response = np.empty((ne+ni,3,3), dtype=LD)
    response[electron], response[~electron] = response_e, response_i
    particle_q = np.where(electron, q[0], q[1])
    charge_density = particle_q*charge_conv*weight/volume
    current = (length*charge_density[:,None])*vhat
    susceptibility = (length/e_conv*charge_density[:,None,None])*response

    # Use raw CIC products for the two taps of the consistent mass
    # matrix. The trace stores offset order (0,-1,+1), x fastest.
    ids, cic = grid.cic(x)
    tap_address = 27*ids[:,:,None]+grid.deposit_taps
    mass_shape = (n,27,3,3)
    mass, mass_abs, mass_count = (np.empty(mass_shape, dtype=LD) for _ in range(3))
    two_weights = cic[:,:,None]*cic[:,None,:]
    for i,j in product(range(3), repeat=2):
        parts = tally(tap_address, two_weights*susceptibility[:,None,None,i,j], n*27)
        for target, part in zip((mass,mass_abs,mass_count),parts):
            target[:,:,i,j] = part.reshape(n,27)
    production_taps = [x+3*y+9*z for z,y,x in product((1,0,2), repeat=3)]
    mass_ledger = [a[:,production_taps,:,:].reshape(n,-1) for a in (mass,mass_abs,mass_count)]

    ids_mu, s2, _ = grid.s2(x[electron])
    dipoles = (-weight[electron]*mu[electron]*mu_conv/volume)[:,None]*direction
    moment = [tally(ids_mu,s2*dipoles[:,None,j],n) for j in range(3)]
    moment, moment_abs, moment_count = (np.column_stack(a) for a in zip(*moment))
    velocity = [tally(ids,cic*current[:,None,j],n) for j in range(3)]
    velocity, velocity_abs, velocity_count = (np.column_stack(a) for a in zip(*velocity))
    curl = grid.curl(length).T
    jm = c*(curl @ moment.ravel()).reshape(n,3)
    # Use a nonzero physical scale for a uniform moment whose curl
    # vanishes. Cancellation in J_M does not justify a relative scale of
    # tiny residual digits from one particular reduction.
    current_scale = c*np.max(abs(moment))/(h*length)
    factor = 4*np.arccos(LD(-1))*LD(0.5)*dt
    jhat = velocity+jm
    rhs = -factor*jhat  # curl(B^0)=0 and E^0=0 in the declared fixtures.
    if entries is not None:
        # Corner and centre arrays use the canonical grid index with x
        # fastest. Mass columns follow the production (0,-1,+1)^3 order.
        with entries.open("wb") as stream:
            np.savez_compressed(
                stream, velocity=velocity, velocity_abs=velocity_abs, velocity_count=velocity_count,
                centre_moment=moment, centre_moment_abs=moment_abs, centre_moment_count=moment_count,
                mass=mass_ledger[0], mass_abs=mass_ledger[1], mass_count=mass_ledger[2].astype(int),
                magnetization_current=jm, total_current=jhat, rhs=rhs,
            )
    return {
        "scope":"first-step independent development comparison",
        "conditional_bound_excludes":"production term formation, hierarchy, replicas and field/push propagation",
        "accumulator_unit_roundoff":float(np.finfo(LD).eps/2),
        "deposit":{
            "velocity_current":report(observed["K"][:,6:9]-observed["K"][:,9:12],
                                      velocity,velocity_abs,velocity_count),
            "mass":report(observed["K"][:,12:],*mass_ledger),
            "centre_moment":report(observed["Q"][:,:3],moment,moment_abs,moment_count),
            "magnetization_current_absolute_difference":float(np.max(abs(observed["K"][:,9:12]-jm))),
            "magnetization_current_physical_scale":float(current_scale),
            "stored_Jhat_absolute_difference":float(np.max(abs(observed["K"][:,6:9]-jhat))),
            "rhs_absolute_difference":float(np.max(abs(observed["A"][:,0]-rhs.ravel()))),
            "rhs_scale":float(np.max(abs(rhs))),
        },
        # The symbol is in Gaussian solver units. In SI the input density
        # is per m^3 and the mass response uses particles per cm^3.
        "fourier_size_estimate":fourier_condition(params,grid.n,h*length,c,dt,density/length**3,
                            (q[0]*charge_conv*length/e_conv*response_e[0],
                             q[1]*charge_conv*length/e_conv*response_i[0])),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--entries",type=Path,help="optional per-physical-key contribution archive (.npz)")
    args = parser.parse_args()
    args.out.write_text(json.dumps(evaluate(args.run,args.entries), indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
