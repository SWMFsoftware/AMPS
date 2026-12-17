#!/usr/bin/env python3
"""Compare the AMPS partial CLL plate with SPARTA and analytical probability integrals.

This experiment exercises a specified numerical law. Equilibrium preservation
is reported separately so agreement between two codes cannot certify reciprocity.
See srcOrbiter/STATUS.md for the test protocol, build commands and source version.
"""
import argparse
import csv
import json
import math
from pathlib import Path
import subprocess
import time

import numpy as np
from scipy.special import hyp1f1
from scipy.stats import ncx2

import goce_plate_controls as plate
from plot_plate_scattering import FRAME, metric

# Keep these controlled experiments separate from M1 and the flight comparisons.
# Four consecutive AMPS rank seeds per case fit inside the existing 10-degree
# seed spacing. SPARTA draws from a separate Knuth RNG on one serial process.
FIRST_SEED = 221_000
N = 1_000_000
LAW = "cll_partial_sparta"
FOLDED = "cll_partial_folded"
ALPHA = 0.76
MODELS = {name: {"translational_energy_accommodation": ALPHA, "eccentricity": e}
          for name, e in (("partial-cosine", 0.0), ("partial-lobe", 0.5))}
SPARTA_KB = 1.380649e-23  # J/K, SI in SPARTA update.cpp
SPARTA_T = plate.WALL_K * plate.KB / SPARTA_KB  # match kT with AMPS exactly


def cases(folded=False):
    """Yield the complete predetermined matrix independent of files on disk."""
    for symbol in plate.SPECIES:
        for case in plate.all_cases(symbol, N, MODELS, first_seed(folded)):
            yield symbol, case


def first_seed(folded):
    """Reserve independent blocks for the two angular implementations."""
    return FIRST_SEED + (20_000 if folded else 0)


def run_program(command, directory, label):
    """Retain the command and exit status even if the numerical run aborts."""
    start = time.monotonic()
    with (directory / (label + ".log")).open("x") as log:
        ret = subprocess.run(command, cwd=directory, stdout=log, stderr=subprocess.STDOUT)
    receipt = dict(command=list(map(str, command)), seconds=time.monotonic()-start,
                   returncode=ret.returncode)
    (directory / (label + ".json")).write_text(json.dumps(receipt, indent=2) + "\n")
    ret.check_returncode()


def run_amps(root, folded=False, resume=False):
    """Use the two single-species builds from the M1 procedure, each with four ranks."""
    for symbol, case in cases(folded):
        directory = root / "runs" / symbol / case["name"]
        gas = symbol.split("_")[0].lower()
        executable = root / (gas + "-tree") / "amps"
        deck = root / "decks" / (plate.name_for(symbol) + ".in")
        # Builds made from the template before the runtime decks were emitted
        # lack the generator's introductory comment. Compare every other line.
        compiled = executable.with_name(deck.stem + ".input").read_bytes()
        expected = deck.with_suffix(".input").read_bytes()
        if compiled not in (expected, expected.split(b"\n", 1)[1]):
            raise ValueError(f"Compile input mismatch for {symbol}")
        # Resume only after checking full events and a successful MPI exit.
        # Leave failed/incomplete attempts for diagnosis outside the runs tree.
        if resume and directory.exists():
            read_events(directory, "amps")
            continue
        directory.mkdir(parents=True, exist_ok=False)
        run_program(["mpiexec", "-n", str(plate.RANKS), executable, "-i", deck,
                     "-case", case["name"]], directory, "amps")
        print(symbol, case["name"], "AMPS complete", flush=True)
        # Only this fresh run's unused projection map is transient. Keep all
        # velocity events, impulse records and logs needed for independent QA.
        (directory / "PT/plots/OrbiterProjectionArea.dat").unlink(missing_ok=True)


def sparta_inputs(symbol, case, equilibrium=False):
    """Match the physical mass and translational energy scale of this AMPS case.

    SPARTA's supplied air.species uses rounded masses. Supply the exact AMPS
    particle mass in kg. No internal modes participate in the translational
    benchmark. The adapter verifies the resolved parameters after parsing.
    """
    mass = plate.SPECIES[symbol]
    gas = symbol.split("_")[0]
    e = MODELS[case["model"]]["eccentricity"]
    seed = case["seed"] + (500_000 if equilibrium else 300_000)
    incidence = "cosine" if equilibrium else str(case["angle_deg"])
    return {
        "beam.species": f"{gas} {mass*1000*6.02214076e23:.15g} {mass!r} 0 0 0 0 0 1 0\n",
        "in.sparta": f"units si\nseed {seed}\nspecies beam.species {gas}\n"
                     f"surf_collide wall cll {SPARTA_T!r} {ALPHA} {ALPHA} 0 0 partial {e}\n",
        "beam.txt": f"{N} {plate.SPEED_M_S} {incidence} {mass!r} {plate.KB*plate.WALL_K!r} {ALPHA} {e}\n",
    }


def run_sparta(root):
    """Run the pinned CPU routine, including two cosine-incidence diagnostics."""
    for symbol, case in cases():
        # Angular scattering does not depend on species or incident speed.
        # One additional incidence ensemble per e therefore tests equilibrium.
        for equilibrium in ([False, True] if symbol == "O_NRLMSIS" and case["angle_deg"] == 0 else [False]):
            directory = root / "sparta" / symbol / (case["model"] + "-eq" if equilibrium else case["name"])
            directory.mkdir(parents=True, exist_ok=False)
            for filename, contents in sparta_inputs(symbol, case, equilibrium).items():
                (directory / filename).write_text(contents)
            run_program([root / "sparta-plate", "-in", "in.sparta", "-log", "none"], directory, "sparta")
            print(symbol, directory.name, "SPARTA complete", flush=True)


def angular_integrals(incidence, e, folded, order):
    """Integrate Lord (1995), Eqs. 8–9, over each physical angular bin.

    The integration coordinate is physical theta. Its mapped area element
    sin(2 theta) dtheta dphi handles the square roots at both endpoints.
    Conditioning retains only the upper image. Folding adds the lower image
    with the SAME tangent and opposite auxiliary normal. All results below
    are normalized with the independently integrated total weight.
    """
    x, w = np.polynomial.legendre.leggauss(order)
    edges = np.arccos(np.sqrt(np.arange(5) / 4))
    theta = edges[1:, None] - np.diff(edges)[:, None] * (1+x) / 2
    phi = np.arange(4)[:, None]*np.pi/2 + np.pi*(1+x)/4
    weights = (-np.diff(edges)[:, None]*w/2*np.sin(2*theta)).ravel()[:, None] * np.tile(w/8, 4)
    theta, phi = theta.reshape(-1, 1), phi.ravel()
    mi = math.cos(math.radians(incidence))**2
    mu = np.cos(theta)**2
    tangent = np.sqrt((1-mi**2)*(1-mu**2))*np.cos(phi)
    density = 1/(1-e*(tangent+mi*mu))
    if folded:
        density += 1/(1-e*(tangent-mi*mu))
    weights *= density
    total = weights.sum()
    weights /= total
    masses = weights.reshape(4, order, 4, order).sum(axis=(1, 3))
    directions = (np.cos(theta), np.sin(theta)*np.cos(phi), np.sin(theta)*np.sin(phi))
    means = np.array([(weights*d).sum() for d in directions])
    return total, masses, means


def reference(symbol, case, folded):
    """Calculate moments in units of beam speed and the joint cell probabilities."""
    e = MODELS[case["model"]]["eccentricity"]
    low, high = [angular_integrals(case["angle_deg"], e, folded, n) for n in (24, 48)]
    if any(np.max(np.abs(a-b)) > 1e-11 for a, b in zip(low, high)):
        raise ArithmeticError("Angular quadrature did not converge")
    total, masses, directions = high
    # The CLL normal Rice variable is the length of two shifted Gaussian
    # coordinates. The other two are tangents. Equal accommodation makes the
    # length independent of incidence with a noncentral chi law of order four.
    variance = ALPHA*plate.KB*plate.WALL_K/(plate.SPECIES[symbol]*plate.SPEED_M_S**2)
    noncentrality = (1-ALPHA)/variance
    mean_speed = math.sqrt(2*variance)*math.gamma(2.5)*hyp1f1(-0.5, 2, -noncentrality/2)
    cuts = variance*ncx2.ppf([0.25, 0.5, 0.75], 4, noncentrality)
    moments = np.r_[mean_speed*directions, (1-ALPHA)+4*variance]
    joint = np.repeat(masses[:, :, None]/4, 4, axis=2)
    if abs(joint.sum()-1)>1e-13 or (folded and abs(total-2*sphere_average(e))>1e-11):
        raise ArithmeticError("Invalid integrated angular normalization")
    return cuts, moments, joint


def sphere_average(e):
    """Solid-angle average of 1/(1-e cos beta) over a full auxiliary sphere."""
    return math.atanh(e)/e if e else 1.0


def read_events(directory, program):
    """Reject partial output even when the launcher produced a velocity file."""
    if json.loads((directory / (program+".json")).read_text())["returncode"] != 0:
        raise ValueError(f"Run failed in {directory}")
    path = directory / "wall-events.f64"
    if path.stat().st_size != N*3*8:
        raise ValueError(f"Incomplete impact list in {path}")
    v = np.fromfile(path, dtype="<f8").reshape(N, 3)
    if not np.isfinite(v).all() or not (v[:, 0] > 0).all():
        raise ValueError(f"Invalid outgoing velocity in {path}")
    return v / plate.SPEED_M_S


def estimates(v, cuts):
    """Collect component means and all joint and marginal bin frequencies."""
    v2 = np.einsum("ij,ij->i", v, v)
    mu = v[:, 0]**2/v2
    azimuth = np.arctan2(v[:, 2], v[:, 1]) % (2*np.pi)
    bins = (np.minimum(3, (4*mu).astype(int)), np.minimum(3, (2*azimuth/np.pi).astype(int)),
            np.searchsorted(cuts, v2))
    index = np.ravel_multi_index(bins, (4, 4, 4))
    joint = np.bincount(index, minlength=64).reshape(4, 4, 4)/N
    data = np.column_stack((v, v2))
    return data.mean(axis=0), data.std(axis=0, ddof=1)/math.sqrt(N), joint


def frequencies(joint):
    """Use explicit ordered indices (mapped cosine, azimuth, energy) in the CSV."""
    for idx in np.ndindex(joint.shape):
        yield "joint_" + "_".join(map(str, idx)), joint[idx]
    for label, axes in zip(("mu", "phi", "energy"), ((1, 2), (0, 2), (0, 1))):
        for i, value in enumerate(joint.sum(axis=axes)):
            yield f"{label}_{i}", value


def compare(case, target, first, second=None):
    """Test one sample against quadrature or compare two independent solvers.

    Use the reference cell probability for both binomial variances. The two
    programs share the input beam only. They use independent random streams.
    """
    _, means, joint = target
    rows = []
    if second is None:
        second = (means, np.zeros(4), joint)
        factor = 1
    else:
        factor = 2
    errors = np.hypot(first[1], second[1])
    for name, a, b, se in zip(("normal", "tangent", "binormal", "speed2"), first[0], second[0], errors):
        metric(rows, case, "mean_"+name, a, b, se)
    for (name, p), (_, a), (_, b) in zip(frequencies(joint), frequencies(first[2]), frequencies(second[2])):
        metric(rows, case, name, a, b, math.sqrt(factor*p*(1-p)/N))
    return rows


def check_amps(root, symbol, case, folded, velocity, target):
    """Audit the actual resolved model, beam and sampled impulse components."""
    folder = root / "runs" / symbol / case["name"]
    summary = json.loads((folder / "wall-summary.json").read_text())
    deck = root / "decks" / (plate.name_for(symbol)+".in")
    params = plate.case_parameters(deck, case["name"], symbol)
    law = FOLDED if folded else LAW
    e = MODELS[case["model"]]["eccentricity"]
    expected = f"species {symbol}: model {law}, a={ALPHA:g}, eccentricity={e:g} ("
    if (expected not in (folder / "amps.log").read_text() or params["model"] != law
            or params["par"] != MODELS[case["model"]] or params["density"] != plate.DENSITY_M3
            or params["velocity"].tolist() != [-plate.SPEED_M_S, 0, 0]
            or params["wall_temperature"] != plate.WALL_K):
        raise ValueError(f"Incorrect resolved wall or beam in {folder}")
    counts = summary["samples_by_rank"]
    if (summary["mpi_ranks"] != plate.RANKS or len(counts) != plate.RANKS or sum(counts) != N
            or not all(type(c) is int and c>=0 for c in counts)
            or any(summary[k] != case[k] for k in ("samples", "seed", "angle_deg"))
            or summary["absorbed"] != 0 or summary["wall_temperature_k"] != plate.WALL_K
            or summary["boltzmann_j_k"] != plate.KB or summary["aperture_m2"] != 1.0
            or not math.isclose(summary["mass_kg"], plate.SPECIES[symbol], rel_tol=2e-15)):
        raise ValueError(f"Incorrect compiled data, seed or hit counts in {folder}")

    rows = []
    theta = math.radians(case["angle_deg"])
    incoming = np.array([-math.cos(theta), math.sin(theta), 0.0])
    flux = plate.DENSITY_M3*plate.SPEED_M_S*math.cos(theta)
    if not np.allclose(summary["incoming_m_s"], incoming*plate.SPEED_M_S, atol=1e-10, rtol=0):
        raise ValueError(f"Unexpected incidence in {folder}")
    # gamma_N bounds sequential floating-point accumulation of the sum of
    # absolute impulses. Use the M1 rotation bound for Cartesian stresses.
    nu = N*np.finfo(float).eps/2
    gamma = nu/(1-nu)
    metric(rows, case, "hit_plane_error_m", summary["max_hit_plane_error_m"], 0)
    metric(rows, case, "incident_flux", summary["impact_flux_m-2_s-1"]/flux, 1)
    metric(rows, case, "counted_flux", summary["measured_impact_flux_m-2_s-1"]/flux, 1, roundoff=gamma)
    stress = np.array(summary["wall_stress_pa"])/(plate.SPECIES[symbol]*flux*plate.SPEED_M_S)
    bound = gamma*(np.abs(FRAME) @ np.abs((incoming-velocity)@FRAME).mean(axis=0))
    for i, component in enumerate(("normal", "shear", "transverse")):
        metric(rows, case, component+"_stress", stress[i], incoming[i]-target[1][i],
               velocity[:, i].std(ddof=1)/math.sqrt(N), bound[i])
        metric(rows, case, component+"_balance", stress[i], incoming[i]-velocity[:, i].mean(),
               roundoff=2*bound[i])
    plate.check_components(folder, case, symbol, rows)
    return rows


def sparta_events(root, symbol, case, equilibrium=False):
    """Require the specified reference input and the exact number of successful draws."""
    name = case["model"]+"-eq" if equilibrium else case["name"]
    folder = root / "sparta" / symbol / name
    for filename, contents in sparta_inputs(symbol, case, equilibrium).items():
        if (folder / filename).read_text() != contents:
            raise ValueError(f"SPARTA fixture changed in {folder}")
    return read_events(folder, "sparta")


def equilibrium_check(root, symbol, case):
    """Report reciprocity independently from statistical code comparisons.

    Integrate the azimuth analytically. For the conditional kernel, the
    normalizer with normal incidence is -log(1-e)/e, versus atanh(e)/e
    at grazing. Their ratio directly measures the reverse/forward mismatch.
    The exact endpoints are understood as limits under cosine flux.
    """
    e = MODELS[case["model"]]["eccentricity"]
    x, w = np.polynomial.legendre.leggauss(96)
    mu, w = (1+x)/2, w/2
    az = 1/np.sqrt((1-e*np.outer(mu, mu))**2-e*e*np.outer(1-mu**2, 1-mu**2))
    reference_mu = w @ ((az @ (mu*w))/(az @ w))
    normal = -math.log1p(-e)/e if e else 1.0
    v = sparta_events(root, symbol, case, True)
    observed = v[:, 0]**2/np.einsum("ij,ij->i", v, v)
    # With stratified incidence the pooled variance includes between-stratum
    # variation and gives a conservative error for the stratified average.
    se = observed.std(ddof=1)/math.sqrt(N)
    result = dict(eccentricity=e, sparta_mean_mu=float(observed.mean()), quadrature_mean_mu=float(reference_mu),
                  standard_error=float(se), sparta_normal_to_grazing_Z_ratio=normal/sphere_average(e),
                  preserves_cosine_flux=bool(abs(reference_mu-0.5)<1e-11))
    if abs(result["sparta_mean_mu"]-reference_mu)>5*se+1e-10:
        raise ArithmeticError(f"SPARTA disagrees with the angular quadrature: {result}")
    return result


def check(root, folded):
    """Keep kernel agreement and the physical equilibrium diagnosis distinct."""
    rows, physical = [], []
    for symbol, case in cases(folded):
        target = reference(symbol, case, folded)
        v = read_events(root / "runs" / symbol / case["name"], "amps")
        amps = estimates(v, target[0])
        groups = {"amps_vs_theory": compare(case, target, amps),
                  "accounting": check_amps(root, symbol, case, folded, v, target)}
        if not folded:
            sparta = estimates(sparta_events(root, symbol, case), target[0])
            groups["sparta_vs_theory"] = compare(case, target, sparta)
            groups["amps_vs_sparta"] = compare(case, target, amps, sparta)
            if symbol == "O_NRLMSIS" and case["angle_deg"] == 0:
                physical.append(equilibrium_check(root, symbol, case))
        for group, checks in groups.items():
            rows.extend(dict(species=symbol, comparison=group, **row) for row in checks)
    if not folded:
        with (root / "sparta-equilibrium.json").open("x") as out:
            json.dump(physical, out, indent=2)
            print(physical)
    with (root / "plate-checks.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    passed = sum(row["pass"] for row in rows)
    print(f"{passed}/{len(rows)} numerical checks passed")
    return passed == len(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("prepare", "amps", "sparta", "check"))
    parser.add_argument("root", type=Path)
    parser.add_argument("--folded", action="store_true", help="Run the separate reciprocal implementation")
    parser.add_argument("--resume", action="store_true", help="Require successful receipts for existing AMPS runs")
    args = parser.parse_args()
    root = args.root.resolve()
    if args.action == "prepare":
        plate.prepare(root / "decks", N, MODELS, first_seed(args.folded), FOLDED if args.folded else LAW)
    elif args.action == "amps":
        run_amps(root, args.folded, args.resume)
    elif args.action == "sparta":
        if args.folded:
            parser.error("SPARTA uses rejection. Only the conditioned branch has a SPARTA reference.")
        run_sparta(root)
    else:
        raise SystemExit(0 if check(root, args.folded) else 1)
