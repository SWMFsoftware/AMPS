#!/usr/bin/env python3
"""Link the frozen AMPS inlet sampler and measure its S=10 +X moments."""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
import json
import math
from pathlib import Path
import random
import shlex
import subprocess

import numpy as np
from scipy.special import ndtr, hyp1f1
from scipy.stats import t

import goce_drifting_slab as slab
import goce_slab_moments as moments
from goce_slab_replay_report import reference as previous_reference


ARCHIVE = slab.ROOT / "test_output/srcOrbiter"
ROUND3 = ARCHIVE / "goce-publication-r3c-20261224"
BUILD = ARCHIVE / "goce-v5-pure-round2-20261222-builds/build-O_NRLMSIS.json"
SOURCE = Path(__file__).with_suffix(".cpp")
SEED_GENERATOR = 2026122411
SEEDS_PER_ARM = 64
SAMPLES_PER_SEED = 2**21
CPUS = tuple(range(18, 23))
FIELDS = (
    "seed", "samples", "prefix", "outside", "flux", "dv_x", "dv_y", "dv_z",
    "dv_x_sq", "dv_y_sq", "dv_z_sq", "hit_proxy", "drag_proxy",
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def checked(path, digest):
    require(slab.digest(path) == digest, f"Digest differs at {path}")


def load(path):
    return json.loads(path.read_text())


def quadrature(state, order):
    """Quadrature for the inward flux and centered velocity moments of +X."""
    mu = state["velocity"][0]
    g2 = slab.KB * state["gas_temperature_k"] / state["mass_kg"]
    vth = math.sqrt(2*g2)
    low = max(-10., mu/vth)
    x, weight = moments.rule(order)
    u = (10+low)/2 + (10-low)/2*x
    flux = (10-low)/2*weight*np.exp(-u*u)/math.sqrt(math.pi)*(-mu+vth*u)
    summed = flux.sum()
    return summed*state["number_density_m3"], [
        float(flux @ (-vth*u)/summed), 0., 0.,
        float(flux @ (vth*u)**2/summed), g2, g2,
    ]


def prepare(out):
    frozen = load(ROUND3 / "plan.json")
    checked(ROUND3 / "plan.json", (ROUND3 / "plan.sha256").read_text().split()[0])
    state = frozen["native_slab_control"]
    for path, digest in state["file_sha256"].items():
        checked(Path(path), digest)
    build = load(BUILD)
    checked(Path(build["executable"]), build["executable_sha256"])
    require(state["mass_kg"] == build["mass_kg"] == slab.MASS["O_NRLMSIS"],
            "Expected the archived oxygen mass")
    tree = Path(build["tree"])
    source_tree = tree / "build"
    for relative, digest in build["generated_source_sha256"].items():
        checked(source_tree / relative, digest)
    plotted = Path(state["slab_force_report"]).parent / "PT/plots"
    bdf, _, _, _ = slab.read_slab()
    require((plotted.parent.parent / "goce.bdf").read_text() == bdf,
            "Rectangular panel fixture differs from the scored AMPS surface")
    box, _, panels = moments.geometry(plotted / "VolumeMesh.dat")
    corners = np.asarray([p+x*a+y*b for _, _, p, a, b in panels for x in (0, 1) for y in (0, 1)])
    path = box[1][0]-corners[:, 0].min()
    clearance = np.minimum(corners.min(axis=0)-box[0], box[1]-corners.max(axis=0)) / path
    flux, velocity_moments = quadrature(state, 96)
    old_flux, old_velocity = quadrature(state, 64)
    require(math.isclose(flux, old_flux, rel_tol=1e-12) and
            np.allclose(velocity_moments, old_velocity, rtol=1e-12, atol=1e-13),
            "Velocity moment quadrature did not converge")
    u = np.asarray(state["velocity"])
    std = math.sqrt(slab.KB*state["gas_temperature_k"]/state["mass_kg"])
    wall = math.sqrt(slab.KB*state["wall_temperature_k"]/state["mass_kg"])
    face_bound = ndtr(u[0]/std)
    for axis in (1, 2):
        k = clearance[axis]
        face_bound += sum(ndtr((k*u[0]+sign*u[axis])/(std*math.sqrt(1+k*k))) for sign in (-1, 1))
    speed = np.linalg.norm(u)
    # Apply the Gaussian tail bound to the flux-weighted force integrand,
    # as in the earlier SPARTA comparison, without its clipped renormalizer.
    fourth = speed**4+10*std**2*speed**2+15*std**4
    tail_second = face_bound*(speed+math.sqrt(3)*10*std)**2+math.sqrt(6*ndtr(-10)*fourth)
    bound = (sum(p[1] for p in panels)*state["mass_kg"]*state["number_density_m3"]
             * (tail_second+wall*math.sqrt(face_bound*tail_second)))
    ref = previous_reference(state)
    coeff = {k[4:]: v for k, v in state.items() if k.startswith("cll_")}
    rate = sum(moments.steady(panels, u, state["mass_kg"], "cll", coeff, 96)[0:1])
    # Tabulate the analytical conditional Rice mean independently of the
    # solver's wall sampler. The observer uses the table only for reduction.
    spacing = 0.05
    w = np.arange(400_001)*spacing
    alpha = state["cll_normal_energy_accommodation"]
    var = alpha*wall**2
    recoil = math.sqrt(math.pi*var/2)*hyp1f1(-0.5, 1., -(1-alpha)*w*w/(2*var))
    require(np.all(np.isfinite(recoil)), "Nonfinite conditional recoil lookup")
    constants = [*u, state["gas_temperature_k"], state["mass_kg"], state["number_density_m3"],
                 slab.KB, state["cll_tangential_momentum_accommodation"], spacing,
                 clearance[1], clearance[2], len(panels), len(recoil)]

    out.mkdir(parents=True)
    (out / "lookup.bin").write_bytes(recoil.astype("<f8").tobytes())
    inputs = [" ".join(str(x) for x in constants),
              *(" ".join(str(x) for x in (*n, area)) for n, area, *_ in panels)]
    (out / "state.txt").write_text("\n".join(inputs)+"\n")
    (out / SOURCE.name).write_bytes(SOURCE.read_bytes())
    (out / Path(__file__).name).write_bytes(Path(__file__).read_bytes())
    log = BUILD.parent / "build-O_NRLMSIS.log"
    line, = (line for line in log.read_text().splitlines() if
             line.startswith("mpicxx ") and line.endswith("pic_vel_distribution.cpp -o pic_vel_distribution.o"))
    base = shlex.split(line)[:-3]
    native_source = source_tree / "pic/pic_vel_distribution.cpp"
    native_sampler = source_tree / "pic/pic_vel_distribution.o"
    native_rng = source_tree / "general/rnd.o"
    obj = out / "observer.o"
    compile_cmd = [*base, str(out / SOURCE.name), "-o", str(obj)]
    executable = out / "inlet"
    link_cmd = ["mpicxx", str(obj), str(native_sampler), str(native_rng),
                "-Wl,--wrap=MPI_Comm_rank", "-o", str(executable)]
    with (out / "build.log").open("x") as stream:
        for command in (compile_cmd, link_cmd):
            print(shlex.join(command), file=stream, flush=True)
            subprocess.run(command, stdout=stream, stderr=subprocess.STDOUT, cwd=tree, check=True)
    dependencies = (native_sampler, native_rng, native_source, source_tree/"general/rnd.cpp",
                    source_tree/"general/rnd.h", source_tree/"main/NormalFlux.h",
                    source_tree/"main/BoundaryInjection.cpp", source_tree/"main/main.cpp",
                    source_tree/"main/OrbiterRuntimeInput.cpp", plotted/"VolumeMesh.dat",
                    BUILD, log, ROUND3/"plan.json", slab.PLATE)
    inputs = [out / name for name in ("state.txt", "lookup.bin", SOURCE.name, Path(__file__).name, "inlet")]
    seeds = random.Random(SEED_GENERATOR).sample(range(1_200_000_000, 1_300_000_000), SEEDS_PER_ARM*2)
    jobs = [dict(seed=seed, samples=SAMPLES_PER_SEED, prefix=0 if i < SEEDS_PER_ARM else 3)
            for i, seed in enumerate(seeds)]
    slab.write_json(out/"plan.json", dict(native_and_input_sha256={str(p): slab.digest(p) for p in
        (*dependencies, *inputs)}, state=state, commands=[compile_cmd, link_cmd],
        seed_generator=SEED_GENERATOR, cpus=CPUS, jobs=jobs, flux_ref_m2_s=flux,
        velocity_moments_ref=velocity_moments, reference_drag_N=ref["drag_N"],
        reference_hits_s=rate, excluded_flux_drag_upper_bound_N=bound,
        relative_rice_interpolation_bound_N=math.sqrt(math.pi/2)*(1-alpha)/(math.sqrt(var))
            * spacing**2/8*rate*state["mass_kg"]))
    (out/"plan.sha256").write_text(slab.digest(out/"plan.json")+"\n")


def run(out):
    checked(out/"plan.json", (out/"plan.sha256").read_text().strip())
    plan = load(out/"plan.json")
    for name, digest in plan["native_and_input_sha256"].items():
        checked(Path(name), digest)
    seeds = out/"trajectories"
    seeds.mkdir()
    print(f"Starting {len(plan['jobs'])} independent isolated streams", flush=True)

    def worker(cpu, jobs):
        for job in jobs:
            command = ["taskset", "--cpu-list", str(cpu), str(out/"inlet"),
                       str(out/"state.txt"), str(out/"lookup.bin"),
                       *(str(job[k]) for k in ("seed", "samples", "prefix"))]
            stem = seeds/str(job["seed"])
            with stem.with_suffix(".log").open("x") as err:
                done = subprocess.run(command, text=True, stdout=subprocess.PIPE, stderr=err, check=True)
            words = done.stdout.strip().split(",")
            require(len(words) == len(FIELDS) and
                    [int(words[i]) for i in range(3)] == [job[k] for k in ("seed", "samples", "prefix")],
                    "Seed or sample exposure differs from plan")
            row = dict(zip(FIELDS, [*map(int, words[:4]), *map(float, words[4:])]))
            require(np.all(np.isfinite(list(row.values()))), "Nonfinite native sample moments")
            row.update(cpu=cpu, command=command)
            slab.write_json(stem.with_suffix(".tmp"), row)
            stem.with_suffix(".tmp").rename(stem.with_suffix(".json"))

    with ThreadPoolExecutor(max_workers=len(CPUS)) as executor:
        for work in as_completed(executor.submit(worker, cpu, plan["jobs"][index::len(CPUS)])
                                 for index, cpu in enumerate(CPUS)):
            work.result()


def interval(values):
    values = np.asarray(values)
    n = len(values)
    se = values.std(ddof=1)/math.sqrt(n)
    mean = values.mean()
    half = t.ppf(.975, n-1)*se
    return dict(mean=mean, low95=mean-half, high95=mean+half, seed_se=se, n=n)


def analyze(out):
    checked(out/"plan.json", (out/"plan.sha256").read_text().strip())
    plan = load(out/"plan.json")
    cohorts, rows = {}, []
    for job in plan["jobs"]:
        row = load(out/"trajectories"/f"{job['seed']}.json")
        require(all(row[k] == value for k, value in job.items()), "Native output differs from plan")
        for native, target in zip(FIELDS[5:11], plan["velocity_moments_ref"]):
            row[native+"_residual"] = row[native]-target
        row["flux_ratio_error"] = row["flux"]/plan["flux_ref_m2_s"]-1
        row["hit_proxy_s"] = row["flux"]*row["hit_proxy"]
        row["drag_uN"] = 1e6*(row["flux"]*row["drag_proxy"]-plan["reference_drag_N"])
        scale = plan["reference_drag_N"]/plan["reference_hits_s"]
        row["count_uN"] = 1e6*scale*(row["hit_proxy_s"]-plan["reference_hits_s"])
        row["impulse_uN"] = row["drag_uN"]-row["count_uN"]
        rows.append(row)
    for prefix in (0, 3):
        subset = [r for r in rows if r["prefix"] == prefix]
        metrics = [*(name+"_residual" for name in FIELDS[5:11]), "count_uN", "impulse_uN", "drag_uN"]
        cohorts[str(prefix)] = dict(trajectories=len(subset), total_samples=sum(r["samples"] for r in subset),
                                   excluded_draws=sum(r["outside"] for r in subset),
                                   metrics={field: interval([r[field] for r in subset]) for field in metrics})
    with (out/"streams.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    slab.write_json(out/"report.json", dict(cohorts=cohorts, max_relative_rate_error=max(
        abs(r["flux_ratio_error"]) for r in rows), plan_sha256=slab.digest(out/"plan.json"),
        output_sha256={str(p.relative_to(out)): slab.digest(p) for p in
                       [out/"streams.csv", *sorted((out/"trajectories").glob("*.json"))]}))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation", choices=("prepare", "run", "analyze"))
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    {"prepare": prepare, "run": run, "analyze": analyze}[args.operation](args.output.resolve())


if __name__ == "__main__":
    main()
