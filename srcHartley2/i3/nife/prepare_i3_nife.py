#!/usr/bin/env python3
"""Write the build input input/i3_nife.conf and the runtime deck input/i3_nife.in of the
3I/ATLAS Ni/Fe model (case 2 only) from the reviewed tables in srcHartley2/i3/nife/reference/.

The model (README.md in this directory):
  species     H2O (direct source, the collisional background, no photochemistry),
              FECO5, NICO4 (direct sources), FE, NI, CO (photolysis products only);
  chemistry   FECO5 -> FE + 5 CO, NICO4 -> NI + 4 CO, FE -> removed, NI -> removed
              (reference/nife_reactions.csv; HELIOCENTRIC law, rates at 1 AU);
  collisions  hard-sphere/temperature-power laws of reference/nife_collisions.csv, every pair explicit;
  domain      nucleus 2.5 km to 3e5 km;
  brightness  Ni I and Fe I photons in the MAVEN/IUVS windows 227.0-237.0 nm and 245.0-255.5 nm
              (core models NI_I_227_237NM_IUVS_1P66AU, FE_I_227_237NM_IUVS_1P66AU,
              FE_I_245_2555NM_IUVS_1P66AU, NI_I_245_2555NM_IUVS_1P66AU).
Case-2 data (dates, r_h, rdot, observation geometry, F10.7P receipt) come from
srcHartley2/i3/reference/i3_cases.csv, as in the I3 deck.

Source rates of the carbonyls: reference/nife_case2_sources.csv.  Until the outflow-speed rescaling
(proposal eq. 4) has been measured, their amps_rate_s-1 is PENDING_EQ4; --provisional-published-q then
writes the published rates into a deck marked PROVISIONAL (for the full-length run that measures the speeds;
README section 3: the eq. 4 rates are applied to that run by linear trace scaling).

    python3 srcHartley2/i3/nife/prepare_i3_nife.py                # write both files
    python3 srcHartley2/i3/nife/prepare_i3_nife.py --check        # are the checked-in files current?
    python3 srcHartley2/i3/nife/prepare_i3_nife.py --provisional-published-q --out-dir DIR
"""
from __future__ import annotations

import argparse
import csv
import math
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
REFERENCE = HERE / "reference"
CASES_CSV = REPO / "srcHartley2/i3/reference/i3_cases.csv"
SPECIES_INPUT = REPO / "input/species.input"
CASE_ID = "2"

AMU_KG = 1.66053906660e-27
BOLTZMANN_J_K = 1.380649e-23
EV_J = 1.602176634e-19
NUCLEUS_RADIUS_M = 2_500.0
DOMAIN_OUTER_RADIUS_M = 3.0e8          # user specification 2026-11-30: 3e5 km
SURFACE_TEMPERATURE_K = 175.0
RADIAL_CELL_COUNT = 2_000              # as I3
COURANT_NUMBER = 0.8                   # as I3
DIRECT_PARENT_SPEED_M_S = 2_500.0      # as I3: upper bound on direct-source particle speeds
TARGET_SURFACE_PARTICLES_PER_CELL = 800.0
AMR_MAX_REFINEMENT_LEVEL = 30          # must match the conf below
AMR_BLOCK_CELLS = 8
MAX_ITERATIONS = 150_000
SPECIES = ("H2O", "CO", "FECO5", "NICO4", "FE", "NI")   # compiled order
ROTATING = {"H2O": (3, 5)}             # nRotModes, RotZnum, as I3 (CO, carbonyls, atoms: no internal modes)

# Brightness records: key, species, transition, core model, g-factor provenance, line-centre tau diagnostic.
# The cross sections are for the strongest absorption line from the ground level in the window
# (NIST ASD f values, Doppler b = 1 km/s as the I3 O I diagnostic): sigma0 = pi e^2/(m_e c) f lambda/(sqrt(pi) b).
# They flag tau > 0.1 using the total column (all levels): a conservative diagnostic, never applied.
G_PROVENANCE = "CORE_NIFE_PROPOSAL_MULTILEVEL_KPK1978_KURUCZ2005_TSIS1_FISM2_CASE2"
EMISSIONS = (
    ("NI_227", "NI", "NI_I_227.0-237.0NM_IUVS", "NI_I_227_237NM_IUVS_1P66AU",
     2.366e-16, "DOPPLER_B1KMS_FOSC0.681_232.075NM_NI_I_GROUND_TOTAL_COLUMN_DIAGNOSTIC"),
    ("FE_227", "FE", "FE_I_227.0-237.0NM_IUVS", "FE_I_227_237NM_IUVS_1P66AU",
     8.427e-18, "DOPPLER_B1KMS_FOSC0.0245_229.888NM_FE_I_GROUND_TOTAL_COLUMN_DIAGNOSTIC"),
    ("FE_245", "FE", "FE_I_245.0-255.5NM_IUVS", "FE_I_245_2555NM_IUVS_1P66AU",
     2.019e-16, "DOPPLER_B1KMS_FOSC0.543_248.402NM_FE_I_GROUND_TOTAL_COLUMN_DIAGNOSTIC"),
    ("NI_245", "NI", "NI_I_245.0-255.5NM_IUVS", "NI_I_245_2555NM_IUVS_1P66AU",
     6.904e-19, "DOPPLER_B1KMS_FOSC0.00186_247.762NM_NI_I_GROUND_TOTAL_COLUMN_DIAGNOSTIC"),
)


def load_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def fmt(value: float) -> str:
    return f"{value:.12g}"


def species_masses_amu() -> dict[str, float]:
    """Masses of the compiled species from input/species.input (the catalog the build uses)."""
    text = SPECIES_INPUT.read_text(encoding="utf-8")
    masses = {}
    for block in re.split(r"#component=", text)[1:]:
        name = block.split()[0].upper()
        match = re.search(r"mass=([0-9.eE+-]+)\*_AMU_", block)
        if match and name in SPECIES:
            masses[name] = float(match.group(1))
    missing = [s for s in SPECIES if s not in masses]
    if missing:
        raise SystemExit("input/species.input lacks " + ", ".join(missing))
    return masses


def expand(products: str) -> list[str]:
    if products.strip().upper() == "NONE":
        return []
    out: list[str] = []
    for term in products.split("+"):
        term = term.strip()
        if "*" in term:
            n, sp = term.split("*", 1)
            out += [sp.strip().upper()] * int(n)
        else:
            out.append(term.upper())
    return out


def outward_mean_speed(mass_amu: float) -> float:
    return math.sqrt(2.0 * BOLTZMANN_J_K * SURFACE_TEMPERATURE_K / (math.pi * mass_amu * AMU_KG))


def collision_sigma(row: dict[str, str], temperature_k: float) -> float:
    if row["law"] == "CONSTANT":
        return float(row["sigma_ref_m2"])
    return float(row["sigma_ref_m2"]) * (temperature_k / float(row["tref_k"])) ** float(row["exponent"])


def load_collisions(path: Path) -> dict[tuple[str, str], dict[str, str]]:
    rows = load_csv(path)
    table = {}
    for row in rows:
        pair = tuple(sorted((row["species0"].upper(), row["species1"].upper())))
        if pair in table:
            raise SystemExit(f"duplicate collision pair {pair} in {path}")
        if row["law"] not in ("CONSTANT", "TEMPERATURE_POWER"):
            raise SystemExit(f"unknown collision law {row['law']}")
        if not row["source"].strip():
            raise SystemExit(f"collision pair {pair} has no source")
        table[pair] = row
    needed = {tuple(sorted((a, b))) for i, a in enumerate(SPECIES) for b in SPECIES[i:]}
    missing = sorted(needed - set(table))
    if missing:
        raise SystemExit(f"{path.name} lacks {len(missing)} of {len(needed)} pairs: " +
                         ", ".join("-".join(p) for p in missing))
    extra = sorted(set(table) - needed)
    if extra:
        raise SystemExit("collision pairs of species that are not compiled: " + ", ".join("-".join(p) for p in extra))
    return table


def characteristic_speeds(reactions, masses, direct) -> dict[str, int]:
    """Conservative speed bounds: direct sources DIRECT_PARENT_SPEED_M_S; a product adds the recoil it
    would get if it took the whole excess energy against the rest of the products (as I3)."""
    speed = {s: 0.0 for s in SPECIES}
    for s in direct:
        speed[s] = DIRECT_PARENT_SPEED_M_S
    for _ in range(len(SPECIES) + 1):
        changed = False
        for r in reactions:
            products = expand(r["products"])
            parent = r["reactants"].upper()
            if not products or speed[parent] <= 0.0:
                continue
            total = sum(masses[p] for p in products)
            for p in products:
                other = total - masses[p]
                recoil = math.sqrt(2.0 * float(r["excess_energy_ev"]) * EV_J * other /
                                   (masses[p] * total * AMU_KG))
                if speed[parent] + recoil > speed[p] + 1e-10:
                    speed[p] = speed[parent] + recoil
                    changed = True
        if not changed:
            break
    missing = [s for s, v in speed.items() if v <= 0.0]
    if missing:
        raise SystemExit("no source or reaction path for " + ", ".join(missing))
    return {s: math.ceil(v) for s, v in speed.items()}


def model_inputs(provisional: bool, collisions_path: Path):
    case = next(c for c in load_csv(CASES_CSV) if c["case_id"] == CASE_ID)
    reactions = load_csv(REFERENCE / "nife_reactions.csv")
    sources = {r["species"].upper(): r for r in load_csv(REFERENCE / "nife_case2_sources.csv")}
    masses = species_masses_amu()
    for r in reactions:  # exact mass balance in the compiled catalog
        products = expand(r["products"])
        if products and not math.isclose(sum(masses[p] for p in products), masses[r["reactants"].upper()],
                                         rel_tol=1e-12):
            raise SystemExit(f"{r['reaction_id']} does not conserve the compiled masses")
    rates, notes = {}, []
    for sp, row in sources.items():
        if row["amps_rate_s-1"] == "PENDING_EQ4":
            if not provisional:
                raise SystemExit(f"Q({sp}) awaits the eq. 4 rescaling; use --provisional-published-q for the "
                                 "run that measures the eq. 4 speeds")
            rates[sp] = float(row["published_rate_s-1"])
            notes.append(f"{sp}: PROVISIONAL published rate (eq. 4 rescaling pending)")
        else:
            rates[sp] = float(row["amps_rate_s-1"])
    collisions = load_collisions(collisions_path)
    return case, reactions, sources, masses, rates, notes, collisions


def surface_resolution(rates, masses, collisions):
    """Mixture mean free path at the 175-K surface, lambda_i = 1/(sqrt(2) sum_j n_j sigma_ij), with
    n_j = Q_j/(4 pi R^2 <v_n>_j) (I3 convention), floored 1% above the finest dyadic AMR cell."""
    area = 4.0 * math.pi * NUCLEUS_RADIUS_M ** 2
    n = {s: rates[s] / area / outward_mean_speed(masses[s]) for s in rates}
    lam = {s: 1.0 / (math.sqrt(2.0) * sum(n[j] * collision_sigma(collisions[tuple(sorted((s, j)))],
                                                                   SURFACE_TEMPERATURE_K) for j in n))
           for s in n}
    limiting = min(lam, key=lam.get)
    finest = (DOMAIN_OUTER_RADIUS_M - NUCLEUS_RADIUS_M) / (AMR_BLOCK_CELLS * 2 ** AMR_MAX_REFINEMENT_LEVEL)
    return limiting, lam[limiting], max(lam[limiting], 1.01 * finest)


def render_conf(reactions, collisions, collisions_path: Path) -> str:
    L = [
        "! Compile-time configuration of the 3I/ATLAS Ni/Fe model (i3_nife), case 2 only.",
        "! Generated by srcHartley2/i3/nife/prepare_i3_nife.py from srcHartley2/i3/nife/reference/; do not edit.",
        "!",
        "!   ./Config.pl -application=i3_nife      (selects this file; no input/i3_nife.input exists)",
        "!   ./amps -i i3_nife.in -case 2",
        "!",
        "! Physical rates, sources, mesh, brightness geometry and run controls are runtime values of",
        "! input/i3_nife.in; the placeholders below only satisfy the compile-time generator.",
        "! The I3 model (input/i3.conf, input/i3.in) is independent of this file.",
        "",
        "#main",
        "",
        "SpeciesList=" + ",".join(SPECIES),
        "",
        "makefile SOURCES=src",
        "makefile RUNDIR=run",
        "",
        "ProjectSourceDirectory=srcHartley2",
        "WorkingSourceDirectory=build",
        "SourceDirectory=src",
        "",
        "Prefix=AMPS",
        "DiagnosticStream=screen",
        "OutputDirectory=PT/plots",
        "StdoutErrorLog=on",
        "DebuggerMode=off",
        "ForceRepeatableSimulationPath=on",
        "",
        "TimeStepMode=SpeciesLocalTimeStep",
        "ParticleWeightMode=SpeciesLocalParticleWeight",
        "ParticleWeightCorrectionMode=off",
        "LocalTimeStepFluxResampling=on",
        "CouplerMode=off",
        "",
        "#endmain",
        "",
        "#include species.input",
        "",
        "#General",
        "  ReferenceInjectionParticleNumber=114",
        "  RequestedParticleBufferLength=20000000",
        f"  MaxMeshRefinmentLevel={AMR_MAX_REFINEMENT_LEVEL}",
        "  EnforceRequestedMeshResolution=on",
        f"  BlockCells={AMR_BLOCK_CELLS},1,1",
        "  GhostCells=2,0,0",
        "  NastranSurfaceUserData=off",
        "",
        "  define _PIC__PARTICLE_COLLISION_MODEL__CROSS_SECTION_ _PIC__PARTICLE_COLLISION_MODEL__CROSS_SECTION__USER_DEFINED_",
        "  define _PIC__PARTICLE_COLLISION_MODEL__MODE_ _PIC_MODE_ON_",
        "#endGeneral",
        "",
        "#IDF",
        "  ! As I3: only H2O carries rotational energy (Larsen-Borgnakke).  The temperature index 0.5 of",
        "  ! every H2O pair is the hard-sphere value consistent with the constant cross sections; pairs",
        "  ! without a rotating partner exchange no internal energy.",
        "  Model=LB",
        "  vtRelaxation=off",
        "  vvRelaxation=off",
        "  rtRelaxation=on",
    ]
    for sp, (modes, z) in ROTATING.items():
        L += [f"  nRotModes({sp}={modes})", f"  RotZnum({sp}={z})"]
    L += [f"  TemperatureIndex(H2O,{sp})=0.5" for sp in SPECIES]
    L += [
        "#endIDF",
        "",
        "#block ../input/hartley2.pl",
        "",
        "  RuntimeInputMode=on",
        "  Dimension=1",
        "  Geometry=Spherical",
        "",
        "  ! Nonphysical compile-time placeholders.  i3_nife.in is mandatory at runtime.",
        "  HeliocentricDistanceAU=1.0",
        "  CometRandomSeed=1",
        "  SurfaceSource=H2O   | UNIFORM | 1.0 | 175.0 | 0.0",
        "  SurfaceSource=FECO5 | UNIFORM | 1.0 | 175.0 | 0.0",
        "  SurfaceSource=NICO4 | UNIFORM | 1.0 | 175.0 | 0.0",
        "",
        f"  ! Collisions: every pair explicit ({collisions_path.name}); no completion database.",
        "  PhysicsDatabase=NONE",
    ]
    for pair in sorted(collisions, key=lambda p: (SPECIES.index(p[0]), SPECIES.index(p[1]))
                       if SPECIES.index(p[0]) <= SPECIES.index(p[1]) else (SPECIES.index(p[1]), SPECIES.index(p[0]))):
        row = collisions[pair]
        a, b = sorted(pair, key=SPECIES.index)
        src = row["source"].replace("|", "/").replace("!", "")
        if row["law"] == "CONSTANT":
            L.append(f"  NeutralCollision={a} | {b} | CONSTANT | {row['sigma_ref_m2']} | {src}")
        else:
            L.append(f"  NeutralCollision={a} | {b} | TEMPERATURE_POWER | {row['sigma_ref_m2']} | {row['tref_k']} | "
                     f"{row['exponent']} | {row['tmin_k']} | {row['tmax_k']} | {src}")
    L += [
        "  NeutralCollisionCompletion=NONE",
        "  CollisionTemperatureFloor=175.0",
        "  CollisionTemperatureMinimumSampleParticleNumber=1.0",
        "",
        "  ! Reaction topology and excess energies (reference/nife_reactions.csv).  A=0 is a placeholder;",
        "  ! i3_nife.in supplies every 1-AU rate (chemistry.rate.<ID>_1au_s-1).  No H2O, CO or carbonyl",
        "  ! chemistry other than these four channels.",
    ]
    for r in reactions:
        L.append(f"  ChemistryReaction={r['reaction_id']} | {r['reactants']} | {r['products']} | HELIOCENTRIC | "
                 f"0 | 0 | 0 | 1 | {r['excess_energy_ev']}")
    L += [
        "  ChemistryMode=on",
        "  ChemistryResidualSampling=systematic",
        "  CometDiagnostics=on",
        "",
        "  NucleusRadius=1.0",
        "  DomainOuterRadius=2.0",
        "  RadialCellNumber=1",
        "  NucleusSurfaceResolution=1.0",
        "",
        "  RadialSimulationMode=on",
        "  RadialCourantNumber=0.25",
        "  RadialInnerBoundaryTemperature=175.0",
        "  RadialSamplingLength=1",
        "  RadialParticleWeightAdaptation=off",
        "  RadialLoadBalanceInterval=1",
        "  RadialMaxIterations=1",
        "  RadialConvergenceTolerance=0.05",
        "  RadialConvergenceWindows=1",
        "",
    ]
    L += [f"  RadialCharacteristicSpeed={sp:<5} | 1" for sp in SPECIES]
    L += [
        "",
        "  BrightnessMode=off",
        "  DustMode=off",
        "",
        "#endblock",
        "",
        "#end",
        "",
    ]
    return "\n".join(L)


def render_deck(case, reactions, sources, masses, rates, notes, collisions) -> str:
    direct = list(rates)
    speeds = characteristic_speeds(reactions, masses, direct)
    limiting, mfp, resolution = surface_resolution(rates, masses, collisions)
    injection = math.ceil(max(TARGET_SURFACE_PARTICLES_PER_CELL * COURANT_NUMBER *
                              outward_mean_speed(masses[s]) / DIRECT_PARENT_SPEED_M_S for s in direct))
    geometry = " | ".join(case[k] for k in ("er_x", "er_y", "er_z", "los_x", "los_y", "los_z",
                                             "impact_x", "impact_y", "impact_z"))
    L = [
        "! 3I/ATLAS Ni/Fe model (i3_nife), MAVEN/IUVS case 2 (2025-10-03).",
        "! Generated by srcHartley2/i3/nife/prepare_i3_nife.py; do not edit.  Build: input/i3_nife.conf.",
        "!   ./amps -i i3_nife.in -case 2",
        "! Model and sources of every number: srcHartley2/i3/nife/README.md.",
    ]
    L += [f"! {n}" for n in notes]
    L += ["", "#begin application: comet", "  schema = 1", "  geometry = spherical", ""]
    for sp in direct:
        L += [f"  source.{sp}.distribution = {sources[sp]['distribution']}",
              f"  source.{sp}.temperature_k = {sources[sp]['temperature_k']}",
              f"  source.{sp}.bulk_speed_m_s = 0.0"]
    L += [
        "",
        "  collision.temperature_floor_k = 175.0",
        "  collision.minimum_sample_particles = 1.0",
        "  chemistry.enabled = true",
        "  chemistry.residual_sampling = systematic",
        "  diagnostics.enabled = true",
        "  cooling.H2O.model = GOMBOSI1986_H2O",
        "",
        f"  nucleus.radius_m = {fmt(NUCLEUS_RADIUS_M)}",
        f"  mesh.outer_radius_m = {fmt(DOMAIN_OUTER_RADIUS_M)}",
        f"  mesh.radial_cell_count = {RADIAL_CELL_COUNT}",
        f"  simulation.reference_injection_particles = {injection}",
        f"  simulation.courant_number = {fmt(COURANT_NUMBER)}",
        "  simulation.inner_boundary_temperature_k = 175.0",
        "  simulation.sampling_length = 10000",
        "  simulation.weight_adaptation_enabled = true",
        "  simulation.weight_adaptation_interval = 10000",
        "  simulation.particles_per_cell.minimum = 800",
        "  simulation.particles_per_cell.maximum = 3200",
        "  simulation.chemical_only_particles_per_cell.minimum = 50",
        "  simulation.chemical_only_particles_per_cell.maximum = 200",
        "  simulation.lock_direct_source_weights = true",
        "  ! Fe, Ni and CO start with the carrier W/dt of their own parents (the trace carbonyls), not that",
        "  ! of H2O: otherwise a photolysis event creates a product carrier with probability ~Q_carbonyl/Q_H2O",
        "  ! (1e-4) and the atoms stay practically unrepresented (srcHartley2/RadialSimulation.h).",
        "  simulation.daughter_carrier_initialization = REACTION_ANCESTORS",
        "  simulation.emergency_buffer_utilization = 0.75",
        "  simulation.allocation_low_watermark = 0.50",
        "  simulation.allocation_reserve_fraction = 0.10",
        "  simulation.max_face_transfer_multiplicity = 1",
        "  simulation.max_photochemical_products_per_reaction = 20",
        "  simulation.load_balance_interval = 50",
        f"  simulation.max_iterations = {MAX_ITERATIONS}",
        "  simulation.convergence_tolerance = 0.05",
        "  simulation.convergence_windows = 3",
    ]
    L += [f"  transport.characteristic_speed.{sp}_m_s = {speeds[sp]}" for sp in SPECIES]
    L += [
        "",
        "  brightness.enabled = true",
        f"  brightness.impact_parameter_grid = LOG | {fmt(NUCLEUS_RADIUS_M)} | {fmt(DOMAIN_OUTER_RADIUS_M)} | 200",
        "  brightness.velocity_domain_policy = ABORT",
    ]
    for key, sp, transition, model, sigma, tau_note in EMISSIONS:
        L.append(f"  brightness.emission.{key} = {sp} | {transition} | {model} | {G_PROVENANCE} | THIN | "
                 f"ISOTROPIC_4PI | LINE_CENTER | {sigma} | 0.1 | {tau_note} | 0")
    L += [
        "  dust.enabled = false",
        "",
        f"  #begin case: {CASE_ID}",
        f"    case.index = {CASE_ID}",
        f"    case.campaign_phase = {case['campaign_phase']}",
        f"    case.observation_start_utc = {case['observation_start_utc']}",
        f"    case.observation_end_utc = {case['observation_end_utc']}",
        f"    case.exposure_mean_f107p_sfu = {case['exposure_mean_f107p_sfu']}",
        f"    heliocentric_distance_au = {case['heliocentric_distance_au']}",
        "    random_seed = 104731",
    ]
    for sp in direct:
        L.append(f"    source.{sp}.rate_s-1 = {rates[sp]:.4e}")
    L.append(f"    ! Minimum mixture mean free path at the 175-K surface: {limiting} = {mfp:.12g} m.")
    L.append(f"    mesh.surface_resolution_m = {resolution:.12g}")
    for r in reactions:
        L.append(f"    chemistry.rate.{r['reaction_id']}_1au_s-1 = {fmt(float(r['rate_1au_s-1']))}")
    L += [
        f"    brightness.observation_geometry = {geometry}",
        f"    brightness.heliocentric_radial_velocity_km_s = {case['heliocentric_radial_velocity_km_s']}",
        "  #end case",
        "#end application",
        "",
    ]
    return "\n".join(L)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="fail if input/i3_nife.{conf,in} are not current")
    ap.add_argument("--provisional-published-q", action="store_true",
                    help="write the published carbonyl rates while eq. 4 is pending (the speed-measurement run only)")
    ap.add_argument("--collisions", type=Path, default=REFERENCE / "nife_collisions.csv")
    ap.add_argument("--out-dir", type=Path, default=REPO / "input")
    args = ap.parse_args()
    case, reactions, sources, masses, rates, notes, collisions = model_inputs(
        args.provisional_published_q, args.collisions)
    if args.collisions.resolve() != (REFERENCE / "nife_collisions.csv").resolve():
        notes.append(f"collision table {args.collisions} (not the reviewed reference table)")
    files = {"i3_nife.conf": render_conf(reactions, collisions, args.collisions),
             "i3_nife.in": render_deck(case, reactions, sources, masses, rates, notes, collisions)}
    if args.check:
        stale = [n for n, t in files.items() if not (args.out_dir / n).exists() or
                 (args.out_dir / n).read_text(encoding="utf-8") != t]
        if stale:
            raise SystemExit("stale: " + ", ".join(stale))
        return 0
    if (notes and args.out_dir.resolve() == (REPO / "input").resolve()):
        raise SystemExit("refusing to write a provisional deck into input/: use --out-dir")
    args.out_dir.mkdir(parents=True, exist_ok=True)
    for name, text in files.items():
        (args.out_dir / name).write_text(text, encoding="utf-8")
        print("wrote", args.out_dir / name)
    return 0


if __name__ == "__main__":
    sys.dont_write_bytecode = True
    raise SystemExit(main())
