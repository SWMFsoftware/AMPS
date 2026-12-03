#!/usr/bin/env python3
"""Design calculator for the GC application screen, sections 6 and 12.

All input speeds are in m/s. The reference grid length d_i0 uses the main
ion mass and the declared electron density. A mixture changes the total
mass density used for v_A while retaining that fixed comparison grid.
Use --pilot-manifest for the per-execution SW-1 screening estimate.
"""
import argparse
import csv
import math
import sys

E, MP, MU0 = 1.602e-19, 1.673e-27, 4e-7 * math.pi
ME_SIM = MP / 100
CELLS = (32, 32, 16)


def core_hours(steps, particles, nodes, iterations=25):
    """Proposal timing model in core-hours. Calibrate with linked MPI timings."""
    return steps * (9e-6 * particles + iterations * 1e-6 * nodes) / 3600


def case(name, group, n_cm3, b, te, ti, a_main, u, beams=(), minor=0, pickup_fraction=0.0,
         pickup_mass=None, family_beam_speed=0.0, return_core_speed=0.0):
    """Size a singly charged mixture. Beam speeds are body-frame magnitudes.
    pickup_fraction replaces that number fraction of the main ions at fixed n_e.
    minor counts additional marker populations with eight particles per cell.
    """
    n = n_cm3 * 1e6
    mi = a_main * MP
    oi = E * b / mi
    if not 0 <= pickup_fraction < 1 or (pickup_fraction and (pickup_mass is None or pickup_mass <= 0)):
        raise ValueError("a pickup mixture needs a number fraction and positive ion mass")
    mean_mass = (1 - pickup_fraction) * mi + pickup_fraction * (pickup_mass or a_main) * MP
    va = b / math.sqrt(MU0 * n * mean_mass)
    vte = math.sqrt(te * E / ME_SIM)
    vb = max((abs(v) for _, v in beams), default=0.0)
    # CO-3 scans beam fraction at one separation speed. Size both fractions
    # at the fastest beam in that pair so c and dt stay fixed in the scan.
    design_beam = max(vb, family_beam_speed)
    c = max(20 * va, 20 * abs(u), 10 * vte, 3 * design_beam, 2 * math.sqrt(mean_mass / ME_SIM) * va)
    # AMPS NORM invariants at reduced c and fixed permeability:
    # d_e = sqrt(m_e / (mu0 n_e e^2)), omega_pe = c_sim / d_e.
    # Only in a pure main-ion plasma is d_i0 also v_A / Omega_i.
    di = math.sqrt(mi / (MU0 * n * E * E))
    oe = E * b / ME_SIM
    de = di * math.sqrt(ME_SIM / mi)
    wpe = c / de
    h = (0.5 if group == "SW" else 0.2) * di
    vstream = max(abs(u), design_beam, return_core_speed)
    dt = 0.1 / oi
    if vstream > 0:
        dt = min(0.25 * h / vstream, dt)
    steps_app = math.ceil(100 / (oi * dt))
    # Keep the coarse timestep as a stress point. A comparison at the same
    # physical duration must halve dt until the random parallel three-sigma
    # displacement is at most one cell. This does not truncate a Maxwellian.
    thermal_crossing = 3 * vte * dt / h
    thermal_substeps = 1
    while thermal_crossing / thermal_substeps > 1:
        thermal_substeps *= 2
    ppc = 32 + 8 * minor
    particles = CELLS[0] * CELLS[1] * CELLS[2] * ppc
    nodes = CELLS[0] * CELLS[1] * CELLS[2]
    core_h = core_hours(2000, particles, nodes)
    return {
        "case": name, "c/vA": c / va, "wpe/Oe": wpe / oe, "h/di": h / di, "h/de": h / de,
        "rho_e/h": vte / oe / h, "lamD/h": vte / wpe / h, "dt*Oi": dt * oi, "dt*Oe": dt * oe,
        "dt*wpe": dt * wpe, "c dt/h": c * dt / h, "u dt/h": u * dt / h, "vte dt/h": vte * dt / h,
        "vti dt/h": math.sqrt(ti * E / mi) * dt / h,
        "vb grid km/s": vb / 1e3, "vb dt/h": vb * dt / h, "3vte dt/h": thermal_crossing,
        "thermal dt divisor": thermal_substeps,
        "steps(T_app)": steps_app, "box/di": CELLS[0] * h / di,
        "particles": particles, "core-h/2000@25iter": core_h}


def rest_control(parent, name, rest_beam_speed=0.0):
    # Preserve the parent's numerical settings. SW-2 retains both refill
    # streams after subtraction of the shared 400 km/s transverse convection.
    vb = parent["vb grid km/s"] * 1000
    if bool(vb) != bool(rest_beam_speed):
        raise ValueError("specify the matched beams in both frames")
    beam_courant = parent["vb dt/h"] * rest_beam_speed / vb if vb else 0.0
    return {**parent, "case": name, "u dt/h": 0.0, "vb grid km/s": rest_beam_speed / 1000,
            "vb dt/h": beam_courant}


def electron_beam_means(bulk_speed, angle_deg, fraction, core_separation):
    """Return (core, beam) velocities in body-frame (perpendicular, parallel) m/s.

    Let U be the charge-weighted ion mean and D the requested beam-minus-core
    parallel speed. The two equations (1-f) Vc + f Vb = U and Vb - Vc = D b
    fix both electron means. All populations share the transverse drift.
    """
    angle = math.radians(angle_deg)
    perpendicular = bulk_speed * math.sin(angle)
    parallel = bulk_speed * math.cos(angle)
    core = (perpendicular, parallel - fraction * core_separation)
    beam = (perpendicular, parallel + (1 - fraction) * core_separation)
    return core, beam


VTE_CO = math.sqrt(129 * E / ME_SIM)   # coronal electron thermal speed in the simulation
MOON = case("SW-1 Moon wind", "SW", 5, 5e-9, 12, 8, 1, 4.0e5)
CORONA = case("CO-1 corona 2 Rs", "CO", 3e6, 7e-5, 129, 129, 1, 1.2e5)
SW4_CORE, SW4_BEAM = electron_beam_means(4e5, 45, 0.05, 3 * math.sqrt(12 * E / ME_SIM))
WAKE_CASES = []
for density in (0.05, 0.5):
    # B along z, solar wind along x. Both signs have equal speed on the grid.
    moving = case(f"SW-2 Moon frame (n={density})", "SW", density, 5e-9, 12, 8, 1, 4e5,
                  beams=[("refill", math.hypot(4e5, 1e5))])
    WAKE_CASES.extend([moving, rest_control(moving, f"SW-2z plasma frame (n={density})", 1e5)])

CO3_CASES = []
for separation_vte in (6.3, 12.6):
    separation = separation_vte * VTE_CO
    fractions = (0.001, 0.01)
    fastest_beam = 1.2e5 + (1 - min(fractions)) * separation
    for fraction in fractions:
        core, beam = electron_beam_means(1.2e5, 0, fraction, separation)
        CO3_CASES.append(case(f"CO-3 {separation_vte} vte f={fraction}", "CO", 3e6, 7e-5, 129, 129,
                              1, 1.2e5, beams=[("beam", math.hypot(*beam))], minor=1,
                              family_beam_speed=fastest_beam, return_core_speed=math.hypot(*core)))
CASES = [
    MOON, rest_control(MOON, "SW-1z matched rest"),
    *WAKE_CASES,
    case("SW-3 Moon + pickup Na+", "SW", 5, 5e-9, 12, 8, 1, 4.0e5, minor=1, pickup_fraction=0.01, pickup_mass=23),
    case("SW-3 Moon + pickup O+", "SW", 5, 5e-9, 12, 8, 1, 4.0e5, minor=1, pickup_fraction=0.01, pickup_mass=16),
    case("SW-4 Moon + e-strahl", "SW", 5, 5e-9, 12, 8, 1, 4.0e5,
         beams=[("strahl", math.hypot(*SW4_BEAM))], minor=1, return_core_speed=math.hypot(*SW4_CORE)),
    case("SW-5 Mars + reflected ions", "SW", 2, 3e-9, 10, 5, 1, 4.0e5, beams=[("reflected", 4.0e5)], minor=1),
    case("SW-6 Enceladus + pickup", "SW", 70, 325e-9, 2, 30, 17, 2.6e4, minor=1),
    case("SW-6 Europa + pickup", "SW", 100, 450e-9, 20, 100, 20, 1.0e5, minor=1),
    CORONA, rest_control(CORONA, "CO-1z matched rest"),
    case("CO-2 active region", "CO", 1e9, 5e-3, 129, 129, 1, 1.0e4),
    *CO3_CASES,
    case("CO-4 loop counter-streaming e", "CO", 3e6, 7e-5, 129, 129, 1, 0.0, beams=[("pair", 3 * VTE_CO)], minor=2),
    case("CO-5 corona + p-beam 5 vti", "CO", 3e6, 7e-5, 129, 129, 1, 1.2e5,
         beams=[("pbeam", 1.2e5 + 5 * math.sqrt(129 * E / MP))], minor=1),
]

def pilot_manifest():
    """Emit one row per prospective linked pilot execution in section 12."""
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["case", "angle_deg", "frame", "grid", "h_over_h0", "dt_over_dt0",
                     "seed_over_epsilon", "steps", "Omega_i_T", "particles", "c_dt_over_h",
                     "three_vte_dt_over_h", "core_h_50_50", "core_h_50_100", "core_h_100_200"])
    for label, angle, grid_factor, step_factor, frames, seeds in [
        ("smoke", 45, 1, 1, ("moving", "rest"), (0,)),
        ("smoke", 45, 2, 1, ("moving",), (0,)),
        ("stable-wave", 0, 1, 1, ("rest",), (0, 1, -1, 0.5, -0.5)),
        ("grid-time-base", 45, 1, 1, ("moving", "rest"), (0,)),
        ("time", 45, 1, 2, ("moving", "rest"), (0,)),
        ("grid", 45, 2, 1, ("moving", "rest"), (0,)),
    ]:
        steps = 32 if label == "smoke" else 2000 * step_factor
        grid = tuple(n * grid_factor for n in CELLS)
        nodes = math.prod(grid)
        particles = 32 * nodes
        # Scenarios give GMRES iterations per step on (base, refined) meshes.
        costs = [core_hours(steps, particles, nodes, refined if grid_factor == 2 else base)
                 for base, refined in ((50, 50), (50, 100), (100, 200))]
        courant_factor = grid_factor / step_factor
        for frame in frames:
            for seed in seeds:
                writer.writerow([label, angle, frame, "x".join(map(str, grid)), 1 / grid_factor,
                                 1 / step_factor, seed, steps, f"{steps * MOON['dt*Oi'] / step_factor:.8g}",
                                 particles, f"{MOON['c dt/h'] * courant_factor:.5g}",
                                 f"{MOON['3vte dt/h'] * courant_factor:.5g}",
                                 *(f"{cost:.6f}" for cost in costs)])


def print_defaults():
    keys = ["c/vA", "wpe/Oe", "h/di", "h/de", "rho_e/h", "lamD/h", "dt*Oi", "dt*Oe",
            "dt*wpe", "c dt/h", "u dt/h", "vte dt/h", "vti dt/h", "vb grid km/s", "vb dt/h",
            "3vte dt/h", "thermal dt divisor", "steps(T_app)", "particles", "core-h/2000@25iter"]
    print("case | " + " | ".join(keys))
    for r in CASES:
        print(r["case"] + " | " + " | ".join(
            str(r[k]) if k in ("steps(T_app)", "particles") else f"{r[k]:.5g}" for k in keys))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot-manifest", action="store_true")
    if parser.parse_args().pilot_manifest:
        pilot_manifest()
    else:
        print_defaults()
