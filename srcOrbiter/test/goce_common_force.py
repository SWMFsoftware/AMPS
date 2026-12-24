#!/usr/bin/env python3
"""Freeze and launch the controlled Round 2 spacecraft runs in GOCE_COMMON_FORCE.md."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[2]
ARCHIVE = ROOT / "test_output/srcOrbiter"
V5 = ARCHIVE / "goce-v5-pure-round2-20261222"
SPARTA = ARCHIVE / "goce-phase3b-round3-CYX5pnzP"
CORES = (15, 16, 17)
N = 8
BURN = 2574
BLOCK = 1000
BLOCKS = 3
CASE = "goce-common-cll"
AMPS_OUTPUTS = ("PT/plots/force-history.jsonl", "PT/plots/force-components.jsonl",
                "PT/plots/force.json", "PT/plots/drag-coefficient-test.dat",
                "PT/plots/VolumeMesh.dat")
SPARTA_OUTPUTS = ("force-blocks.out", "log.sparta", "sparta-readback.surf")


def stamp():
    return datetime.now(timezone.utc).isoformat()


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check(path, expected):
    if digest(path) != expected:
        raise ValueError(f"Changed input or native record: {path}")


def save(path, value):
    with path.open("x") as stream:
        json.dump(value, stream, indent=2, allow_nan=False)
        stream.write("\n")


def load(path):
    return json.loads(path.read_text())


def reservoir(velocity, widths, thermal, dt, density):
    """Exact full inward flux integral; compare to finite SPARTA normal support.

    b is random normal velocity divided by sqrt(2*kT/m), measured inward.
    The incident density in b is (b+s) exp(-b²)/sqrt(pi) on b > -s.
    The tail diagnostic measures missing support before conditional resampling.
    It is neither a force estimate nor a correction to either simulation.
    """
    def integral(s, a, b):
        return ((math.exp(-a*a) - math.exp(-b*b))/(2*math.sqrt(math.pi))
                + s*(math.erfc(a) - math.erfc(b))/2)

    faces = []
    for i, u in enumerate(velocity):
        area = math.prod(w for j, w in enumerate(widths) if i != j)
        for sign in (1, -1):  # inward normal on the low and high faces
            s = sign*u/thermal
            full = integral(s, -s, math.inf)
            clipped = 0.0 if s <= -3 else integral(s, max(-s, -3), 3.0)
            faces.append(dict(axis=i, inward_sign=sign, full_rate_s=density*thermal*area*full,
                              outside_sparta_support_s=density*thermal*area*(full-clipped)))
    total = sum(row["full_rate_s"] for row in faces)
    slow = widths[0]/(BURN*dt)
    absolute_x = abs(velocity[0])
    return dict(faces=faces, weight=total*dt/500,
                fraction_outside_sparta_normal_support=sum(
                    r["outside_sparta_support_s"] for r in faces)/total,
                slow_direct_probability_upper=0.5*(math.erfc((absolute_x-slow)/thermal)
                                                   - math.erfc((absolute_x+slow)/thermal)))


def sparta_deck(state, seed):
    # CL tangential energy and momentum parameters use different conventions.
    # Equalize kT in SI using the constants compiled into the two native codes.
    ratio = 1.3806503e-23/1.380649e-23
    sigma = state["cll_tangential_momentum_accommodation"]
    def vector(v):
        return " ".join(format(x, ".17g") for x in v)
    return f"""# Controlled 300-facet GOCE force comparison
seed {seed}
dimension 3
units si
boundary o o o
create_box {vector(state['box_m'])}
create_grid 17 9 9
global fnum {state['reservoir']['weight']:.17g}
species gas.species O
mixture incident O nrho {state['number_density_m3']:.17g} temp {state['gas_temperature_k']*ratio:.17g} vstream {vector(state['velocity'])}
read_surf goce.sparta
write_surf sparta-readback.surf points yes
surf_collide kernel cll {state['wall_temperature_k']*ratio:.17g} {state['cll_normal_energy_accommodation']:.17g} {sigma*(2-sigma):.17g} 0 0
surf_modify all collide kernel
fix inlet emit/face incident all
timestep {state['dt_s']:.17g}
stats {BLOCK}
stats_style step cpu np nattempt ncoll nscoll
run {BURN}
reset_timestep 0
compute tally surf all incident fx fy fz n
fix sampled ave/surf all 1 {BLOCK} {BLOCK} c_tally[*]
compute total reduce sum f_sampled[1] f_sampled[2] f_sampled[3] f_sampled[4]
fix output ave/time {BLOCK} 1 {BLOCK} c_total[1] c_total[2] c_total[3] c_total[4] file force-blocks.out
stats_style step cpu np nattempt ncoll nscoll c_total[1] c_total[2] c_total[3]
run {BLOCKS*BLOCK}
"""


def prepare(out):
    import goce_sparta_slab as prior
    sys.path.insert(0, str(ROOT / "srcOrbiter/tool"))
    import prepare_goce_common_geometry as geometry

    # The pinned V5 plan binds the source slab input to its successful AMPS
    # oracle evaluation. Carry only the common gas and wall properties forward.
    plan_file = SPARTA / "controls-verified/plan.json"
    check(plan_file, "0bb6b2b56b3073b47f6b4d78c20a4a92b2d4dc7347b4d4acb63749da31fb289a")
    old = load(plan_file)
    for file, sha in old["state"]["file_sha256"].items():
        check(Path(file), sha)
    build = Path(str(V5)+"-builds") / "build-O_NRLMSIS.json"
    receipt = load(build)
    binary = {"amps": Path(receipt["executable"]), "sparta": SPARTA / "sparta-build/src/spa_"}
    check(binary["amps"], receipt["executable_sha256"])
    check(binary["sparta"], old["executable_sha256"])
    source = Path("/data/vtenishe/goce/raw/gas-surface-interaction/sparta") / (
        "sparta-"+old["sparta_version"]+".tar.gz")
    check(source, old["source_sha256"])
    tree = Path(receipt["tree"])
    for file, sha in receipt["generated_source_sha256"].items():
        check(tree / "build" / file, sha)
    check(tree / "goce-flight.conf", receipt["config_sha256"])
    check(tree / "species.input", receipt["species_input_sha256"])
    deck = (V5 / prior.CASE / "slab.in").read_text()
    keys = ("velocity", "gas_temperature_k", "wall_temperature_k", "mass_kg",
            "number_density_m3", "dynamic_pressure_pa", "cll_normal_energy_accommodation",
            "cll_tangential_momentum_accommodation")
    state = {k: old["state"][k] for k in keys}

    bdf = (ROOT / geometry.SOURCE).read_bytes()
    mesh, _ = geometry.canonical_source(bdf)
    surface = geometry.sparta_text(mesh)
    if isinstance(surface, str):
        surface = surface.encode("ascii")
    readback = ARCHIVE / "goce-common-geometry-20261223-THlNv76v/native-final.json"
    check(readback, "b0d12b5fc768f926258982f3d1b771c26ad71501e35fb552cd28904b5eefa000")
    if geometry.sha256(surface) != load(readback)["sparta_input_sha256"]:
        raise ValueError("Common geometry digest mismatch")
    box = []
    for coordinates in zip(*mesh.points):
        low, high = float(min(coordinates)), float(max(coordinates))
        pad = (high-low)/2
        box += [low-pad, high+pad]
    widths = [b-a for a, b in zip(box[::2], box[1::2])]
    # AMPS uses a 3x3x3 block with 5 dyadic refinements on this mesh.
    # Check the prediction against the native global step during readback.
    dt = 0.3*math.hypot(*widths)/(3*2**5*8000)
    thermal = math.sqrt(2*prior.slab.KB*state["gas_temperature_k"]/state["mass_kg"])
    state.update(box_m=box, dt_s=dt, reservoir=reservoir(
        state["velocity"], widths, thermal, dt, state["number_density_m3"]))

    out.mkdir(parents=True, exist_ok=True)
    frozen = out / "frozen"
    frozen.mkdir()
    for path in (plan_file, readback, build, tree/"goce-flight.conf", tree/"species.input",
                 ROOT/"srcOrbiter/GOCE_COMMON_FORCE.md", Path(__file__)):
        shutil.copyfile(path, frozen / path.name)
    jobs = {}
    for i in range(N):
        for engine in ("amps", "sparta"):
            name = f"{engine}-{i+1:02d}"
            path = out / name
            path.mkdir()
            if engine == "amps":
                cpu = CORES[i % 3]
                seed = 2016200100+100*i
                content = deck.replace(prior.CASE, CASE).replace(
                    "seed = 1733400300", f"seed = {seed}").replace(
                    "iterations = 3573", f"iterations = {BURN+BLOCK*BLOCKS-1}")
                (path / "goce.bdf").write_bytes(bdf)
                (path / "common.in").write_text(content)
                cmd = ["mpiexec", "-n", "1", "--bind-to", "none", "taskset", "-c",
                       str(cpu), str(binary[engine]), "-i", "common.in", "-case", CASE]
            else:
                # Front-load one SPARTA run for early infrastructure checks.
                # The third lane carries fewer of the longer AMPS jobs.
                cpu = (17, 15, 16, 17, 15, 16, 17, 17)[i]
                seed = 216210100+100*i
                (path / "goce.sparta").write_bytes(surface)
                (path / "gas.species").write_text(
                    f"O 15.9994 {state['mass_kg']:.17g} 0 0 0 0 0 1 0\n")
                (path / "common.in").write_text(sparta_deck(state, seed))
                cmd = [str(binary[engine]), "-in", "common.in"]
            jobs[name] = dict(engine=engine, seed=seed, ranks=1, cpu=cpu,
                              command=["taskset", "-c", str(cpu), *cmd],
                              input_sha256={p.name: digest(p) for p in sorted(path.iterdir())})
    save(out/"plan.json", dict(
        scope="Controlled common GOCE shape. No flight or table scoring.",
        created_utc=stamp(), revision=subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        state=state, seeds_per_solver=N, burn_moves=BURN, window_moves=BLOCK, windows=BLOCKS,
        force_sign="gas on body, signed BDF axes, drag along U", reference_area_m2=1,
        contrast="AMPS minus SPARTA. Independent trajectory means, pointwise Welch 95%.",
        combined_se_limits=[4, 4, 4, 1.96], jobs=jobs,
        executable={key: str(path) for key, path in binary.items()},
        executable_sha256={key: digest(path) for key, path in binary.items()},
        frozen_sha256={p.name: digest(p) for p in sorted(frozen.iterdir())}))
    (out/"plan.sha256").write_text(digest(out/"plan.json")+"  plan.json\n")


def verified_plan(out):
    check(out/"plan.json", (out/"plan.sha256").read_text().split()[0])
    plan = load(out/"plan.json")
    for name, sha in plan["frozen_sha256"].items():
        check(out/"frozen"/name, sha)
    return plan


def verify_job(path, spec, plan_sha):
    for name, sha in spec["input_sha256"].items():
        check(path/name, sha)
    receipt = load(path/"receipt.json")
    if (receipt["plan_sha256"] != plan_sha or receipt["returncode"] != 0
            or (path/"run.status").read_text() != "0\n"):
        raise ValueError(f"Native run incomplete: {path}")
    for name, sha in receipt["output_sha256"].items():
        check(path/name, sha)
    return receipt


def launch(out):
    # Hold the lock across native runs. Inherit it in the foreground solver
    # to prevent a second supervisor racing an interrupted first invocation.
    lock = (out/"supervisor.lock").open("a")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    plan = verified_plan(out)
    check(Path(__file__), plan["frozen_sha256"][Path(__file__).name])
    plan_sha = digest(out/"plan.json")
    os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    def lane(cpu):
        for name, spec in plan["jobs"].items():
            if spec["cpu"] != cpu:
                continue
            path = out/name
            if (path/"receipt.json").exists():
                verify_job(path, spec, plan_sha)
                continue
            check(out/"plan.json", plan_sha)
            engine = spec["engine"]
            check(Path(plan["executable"][engine]), plan["executable_sha256"][engine])
            for file, sha in spec["input_sha256"].items():
                check(path/file, sha)
            # Never append to a partial history. Keep the whole interrupted
            # directory, then recreate a fresh copy of the same frozen inputs.
            if set(p.name for p in path.iterdir()) != set(spec["input_sha256"]):
                archive = out/(name+".interrupted-"+str(time.time_ns()))
                path.rename(archive)
                path.mkdir()
                for file in spec["input_sha256"]:
                    shutil.copyfile(archive/file, path/file)
            start = stamp()
            tic = time.monotonic()
            with (path/"stdout.log").open("x") as stdout, (path/"stderr.log").open("x") as stderr:
                proc = subprocess.Popen(spec["command"], cwd=path, stdout=stdout, stderr=stderr,
                                        pass_fds=(lock.fileno(),))
                print(start, name, "pid", proc.pid, flush=True)
                save(path/"launch.json", dict(start_utc=start, pid=proc.pid, plan_sha256=plan_sha))
                rc = proc.wait()
            elapsed = time.monotonic()-tic
            (path/"run.status").write_text(f"{rc}\n")
            files = AMPS_OUTPUTS if engine == "amps" else SPARTA_OUTPUTS
            if engine == "amps":
                files += tuple(p.name for p in path.glob("*.TriangulationExternalNormalVector.bin"))
            files += ("stdout.log", "stderr.log", "run.status", "launch.json")
            save(path/"receipt.json", dict(
                start_utc=start, end_utc=stamp(), elapsed_s=elapsed, returncode=rc,
                plan_sha256=plan_sha, output_sha256={
                    file: digest(path/file) for file in files if (path/file).is_file()}))
            print(stamp(), name, "exit", rc, "seconds", elapsed, flush=True)
            verify_job(path, spec, plan_sha)
            if not all((path/file).is_file() for file in files):
                raise ValueError(f"Missing native output: {path}")
    with ThreadPoolExecutor(max_workers=len(CORES)) as pool:
        list(pool.map(lane, CORES))
    if not (out/"jobs-finished.json").exists():
        save(out/"jobs-finished.json", dict(end_utc=stamp(), plan_sha256=plan_sha,
                                            jobs=len(plan["jobs"])))
    lock.close()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation", choices=("prepare", "run"))
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    (prepare if args.operation == "prepare" else launch)(args.output.resolve())
