#!/usr/bin/env python3
"""Qualify a private SPARTA inlet build, then compare the 300-facet GOCE forces."""

import argparse
from contextlib import contextmanager
import copy
import csv
import fcntl
import math
import os
from pathlib import Path
import random
import re
import shutil
import subprocess

import numpy as np

import goce_common_force as common
import goce_common_force_report as reader
import goce_common_force_speed as speed
import goce_s10_amps_report as amps
import goce_s10_emitter as probe
import goce_s10_rng_control as mt
import goce_s10_sparta_replay as replay
import goce_slab_seed_spread as previous
from goce_slab_seed_spread_report import read_trial


CONTROL = common.ARCHIVE/"goce-s10-rng-control-20261224"
CONTROL_SHA = "a4e359851f59706ac9ee0d43fa8897437106e079262706759f039169938b2f49"
AMPS_CASE = common.ARCHIVE/"goce-s10-amps-20261224"
AMPS_REPORT = "1c90aaba637c236f9d97bb36bbd0c40fbab489ed89a6fd006dfb0296991fce53"
STARTS = (2016220100, 216222100)
SLAB_CPUS = tuple(range(18))
SPACECRAFT_CPUS = tuple(range(16))
DESIGN = (
    "Private serial monatomic one-pass SPARTA with the previously tested mt19937_64 inlet. "
    "Reproduce the prior native-order MT transport fixture exactly. Use 512 fresh slab seeds "
    "with the unchanged 800+2000 move slab deck. Require the original paired set of screens "
    "against the analytical force and independently converged 512-run AMPS estimate. Apply "
    "4 combined SE for XYZ and 1.96 for drag to each comparator. Verify each receipt, physical "
    "input, realized run and distinct effective MT seed. No interim scoring, seed substitution "
    "or pooling with earlier runs. After the new slab passes, run eight one-rank trajectories "
    "per solver with the original held campaign's physical and numerical settings. Compare "
    "AMPS minus SPARTA using the original component and drag screens and pointwise Welch "
    "95% intervals. Use the original burn and three equal scored windows per trajectory."
)


@contextmanager
def cpu_lanes(cpus):
    """Run the shared launchers and reader with this campaign's fixed lanes."""
    original = common.CORES
    common.CORES = cpus
    try:
        yield
    finally:
        common.CORES = original


def build(out):
    """Reuse the tested engine, but compile native transport without observers."""
    common.check(mt.EMITTER/"plan.json", mt.EMITTER_SHA)
    origin, _ = probe.verified_plan(mt.EMITTER)
    common.check(CONTROL/"plan.json", CONTROL_SHA)
    plan, _ = probe.verified_plan(CONTROL)
    if plan["source_sha256"] != mt.EMITTER_SHA:
        raise ValueError("Wrong RNG diagnostic lineage")
    for f, sha in origin["linked_revision_sha256"].items():
        common.check(Path(f), sha)
    constructor = replay.SOURCE/"fix_emit.cpp"
    # Retain all master draws and native reset side effects. Initialize
    # the replacement after that reset, using its exact rank-zero integer.
    text = probe.sole_replace(
        constructor.read_text(), probe.SEED_CALL,
        probe.SEED_CALL+"\n  goce_inlet_initialize(seed,me,comm->nprocs);")
    (out/constructor.name).write_text(
        "extern void goce_inlet_initialize(double,int,int);\n"+text)
    (out/"inlet-engine.cpp").write_text(mt.ENGINE+"""
#include <cstdio>
#include <cstdlib>

// Each sealed deck has a single serial face emitter. Refuse another
// instance rather than accidentally sharing its generator state.
void goce_inlet_initialize(double scalar, int rank, int ranks) {
  static bool initialized = false;
  if (initialized || rank != 0 || ranks != 1) std::abort();
  initialized = true;
  int seed = static_cast<int>(scalar*2147483647.0);
  if (seed == 0) seed = 1;
  engine.seed(seed);
  for (int i = 0; i < 100; ++i) (void) control_uniform();
  std::printf("GOCE inlet mt19937_64 reset integer %d\\n", seed);
}
""")
    # Only calls inside the existing one-pass method change. In particular
    # the count rounding, rejection loop, order of tangent draws, motion and
    # CLL wall RNG all remain those of the pinned solver.
    source = replay.EMIT.read_text()
    start = source.index("void FixEmitFace::perform_task_onepass()")
    end = source.index("void FixEmitFace::perform_task_twopass()")
    calls = source[start:end]
    if calls.count("random->uniform()") != 24:
        raise ValueError("Unexpected native emitter source")
    (out/replay.EMIT.name).write_text(
        "extern double control_uniform();\n"+source[:start]
        +calls.replace("random->uniform()", "control_uniform()")+source[end:])
    command = ["inlet-engine.cpp" if part == probe.CPP.name else part
               for part in origin["command"][:-1]]+["sparta-mt"]
    with (out/"build.log").open("x") as log:
        subprocess.run(command, cwd=out, stdout=log, stderr=subprocess.STDOUT, check=True)
    return command


def copy_deck(source, destination, original, input_name, new_seed):
    """The original deck defines all physical and numerical controls."""
    destination.mkdir()
    for name, sha in original["input_sha256"].items():
        path = source/name
        common.check(path, sha)
        if name == input_name:
            before = path.read_text()
            # One pass, one emitter, monoatomic oxygen and no collision
            # model. The engine is deliberately restricted to these decks.
            if (re.findall(r"^fix \S+ emit/\S+ .*", before, re.M)
                    != ["fix inlet emit/face incident all"]
                    or re.findall(r"^species (.*)", before, re.M) != ["gas.species O"]
                    or re.search(r"^(?:collide|react)\s", before, re.M)):
                raise ValueError("Unexpected SPARTA emitter regime")
            after = probe.sole_replace(before, f"\nseed {original['seed']}\n",
                                       f"\nseed {new_seed}\n")
            (destination/name).write_text(after)
        else:
            shutil.copyfile(path, destination/name)
    return {name: common.digest(destination/name) for name in original["input_sha256"]}


def registered_slab_seeds():
    # Compare disjoint deck identities. RanMars folds inputs over
    # 900,000,000, so keep the entire roster below that limit.
    used = set(previous.REPLICATION)
    for path in common.ARCHIVE.glob("*/plan.json"):
        plan = common.load(path)
        for key in ("jobs", "control_jobs"):
            jobs = plan.get(key, {})
            if isinstance(jobs, dict):
                used.update(v["seed"] for v in jobs.values() if isinstance(v, dict) and "seed" in v)
    prior, _ = probe.verified_plan(mt.EMITTER)
    used.update(row["deck_seed"] for row in prior["roster"])
    rng = random.Random(2026122411)
    roster = []
    while len(roster) < 512:
        seed = rng.randrange(100000000, 200000000)
        if seed not in used:
            roster.append(seed)
            used.add(seed)
    return roster


def prepare(out):
    common.check(previous.SOURCE/"plan.json", previous.SOURCE_SHA)
    original = common.verified_plan(previous.SOURCE)
    common.check(AMPS_CASE/"plan.json", amps.AMPS_SHA)
    reference_file = AMPS_CASE/"analysis/comparison.json"
    common.check(reference_file, AMPS_REPORT)
    baseline = common.load(reference_file)
    if baseline["amps_plan_sha256"] != amps.AMPS_SHA or baseline["AMPS"]["seeds"] != 512:
        raise ValueError("Wrong AMPS reference cohort")
    out.mkdir(parents=True)
    frozen = out/"frozen"
    frozen.mkdir()
    for name, sha in original["frozen_sha256"].items():
        common.check(previous.SOURCE/"frozen"/name, sha)
        shutil.copyfile(previous.SOURCE/"frozen"/name, frozen/name)
    command = build(frozen)
    modules = (common, reader, reader.geometry, speed, speed.slab, amps, probe, mt, replay)
    script_hashes = {str(Path(mod.__file__).resolve()): common.digest(Path(mod.__file__))
                     for mod in modules}
    script_hashes[str(Path(__file__).resolve())] = common.digest(Path(__file__))
    for path in script_hashes:
        p = Path(path)
        # Keep the Round 3 reader snapshot as provenance. A companion
        # file records the exact implementation used for this attempt.
        shutil.copyfile(p, frozen/("active-"+p.name))
    for part in command:
        candidate = Path(part)
        if candidate.is_absolute() and candidate.is_file():
            script_hashes[str(candidate)] = common.digest(candidate)

    executables = dict(original["executable"], sparta=str(frozen/"sparta-mt"))
    common.check(Path(executables["amps"]), original["executable_sha256"]["amps"])
    specs = copy.deepcopy(original["jobs"])
    for (name, spec), cpu in zip(specs.items(), SPACECRAFT_CPUS):
        source = previous.SOURCE/name
        engine = spec["engine"]
        seed = STARTS[reader.ENGINES.index(engine)]+100*(int(name[-2:])-1)
        if engine == "sparta":
            inputs = copy_deck(source, out/name, spec, "common.in", seed)
            if (out/name/"common.in").read_text() != common.sparta_deck(original["state"], seed):
                raise ValueError("Changed spacecraft physics")
            cmd = ["taskset", "-c", str(cpu), executables[engine], "-in", "common.in"]
        else:
            dest = out/name
            dest.mkdir()
            for file, sha in spec["input_sha256"].items():
                common.check(source/file, sha)
            shutil.copyfile(source/"goce.bdf", dest/"goce.bdf")
            old_deck = (source/"common.in").read_text()
            new_deck = probe.sole_replace(old_deck, f"seed = {spec['seed']}\n", f"seed = {seed}\n")
            (dest/"common.in").write_text(new_deck)
            inputs = {p.name: common.digest(p) for p in dest.iterdir()}
            pin = ["taskset", "-c", str(cpu)]
            cmd = pin+["mpiexec", "-n", "1", "--bind-to", "none"]+pin+[
                executables[engine], "-i", "common.in", "-case", common.CASE]
        spec.update(seed=seed, cpu=cpu, command=cmd, input_sha256=inputs)

    template = original["control_jobs"]["slab-01"]
    jobs = {}
    for i, seed in enumerate(registered_slab_seeds()):
        name = f"slab-{i+1:03d}"
        inputs = copy_deck(previous.SOURCE/"slab-01", out/name, template, "slab.in", seed)
        cpu = SLAB_CPUS[i % len(SLAB_CPUS)]
        jobs[name] = dict(template, seed=seed, cpu=cpu, input_sha256=inputs,
                          command=["taskset", "-c", str(cpu), executables["sparta"], "-in", "slab.in"])

    # Use the full independent AMPS transport ensemble as the second
    # comparator, with the four SE components archived before this run.
    control = copy.deepcopy(original["native_slab_control"])
    control["amps_force_N"] = [baseline["AMPS"][k]["force_N"]["mean"] for k in "XYZ"]
    control["amps_component_se_N"] = [baseline["AMPS"][k]["force_N"]["se"] for k in "XYZ"]
    control["amps_drag_se_N"] = baseline["AMPS"]["drag"]["force_N"]["se"]
    control["analytic_reference_N"] = [baseline["reference_N"][k] for k in "XYZ"]
    control["file_sha256"][str(reference_file)] = AMPS_REPORT
    fitted = CONTROL/"validation/0-False"
    validation = common.load(fitted/"receipt.json")
    for path, sha in validation.items():
        common.check(fitted/path, sha)
    vals = {f: validation[f] for f in ("gas.species", "surface.sparta", "slab.in")}
    recorded = (fitted/"inlet.txt").read_text().splitlines()[0]
    reset, = re.findall(r"effective integer (\d+) mode 0 inlet only 0$", recorded)
    path = out/"transport-replay"
    path.mkdir()
    for f in vals:
        shutil.copyfile(fitted/f, path/f)
    plan = dict(original, design=DESIGN, jobs=specs, control_jobs=jobs,
                native_slab_control=control, original_plan_sha256=previous.SOURCE_SHA,
                inlet_plan_sha256=CONTROL_SHA, amps_slab_reference_sha256=AMPS_REPORT,
                scope="S=10 pure O and CLL GOCE benchmark with the tested alternate SPARTA inlet.",
                executable=executables, executable_sha256={
                    k: common.digest(Path(v)) for k,v in executables.items()},
                source_sha256=script_hashes, build_command=command, created_utc=common.stamp(),
                revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                transport_replay=dict(input_sha256=vals, reset=int(reset),
                                      force_sha256=validation["force-blocks.out"]),
                frozen_sha256={p.name: common.digest(p) for p in frozen.iterdir()})
    with cpu_lanes(SPACECRAFT_CPUS):
        reader.validate_design(plan, STARTS)
    common.save(out/"plan.json", plan)
    (out/"plan.sha256").write_text(common.digest(out/"plan.json")+"  plan.json\n")


def read_reset(path):
    output = (path/"stdout.log").read_text()
    seed, = re.findall(r"^GOCE inlet mt19937_64 reset integer (\d+)$", output, re.M)
    if "Running on 1 MPI task(s)" not in output or not 0 < int(seed) < 2147483647:
        raise ValueError(f"Unexpected inlet engine or rank count in {path}")
    return int(seed)


def replay_transport(out, plan):
    spec = plan["transport_replay"]
    directory = out/"transport-replay"
    for file, sha in spec["input_sha256"].items():
        common.check(directory/file, sha)
    if not (directory/"force-blocks.out").is_file():
        with (directory/"stdout.log").open("x") as stream:
            subprocess.run([plan["executable"]["sparta"], "-in", "slab.in"], cwd=directory,
                           stdout=stream, stderr=subprocess.STDOUT, check=True)
    common.check(directory/"force-blocks.out", spec["force_sha256"])
    if read_reset(directory) != spec["reset"]:
        raise ValueError("The private build did not reproduce the tested inlet reset")


def audit_slab(out, plan, digest):
    """Read exact hits and independent run means before releasing any flight shape."""
    direction = np.asarray(plan["state"]["velocity"])/math.hypot(*plan["state"]["velocity"])
    first = out/"slab-001"
    template = {f: (first/f).read_text().replace(
        f"seed {plan['control_jobs']['slab-001']['seed']}\n","seed 216220001\n")
        for f in plan["control_jobs"]["slab-001"]["input_sha256"]}
    vals = []
    for name, spec in plan["control_jobs"].items():
        force, hits, rounding = read_trial(out/name, spec, digest, template, direction)
        vals.append((spec["seed"], read_reset(out/name), hits, rounding, *force))
    if len({v[1] for v in vals}) != 512:
        raise ValueError("Slab trajectories reuse an effective MT state")
    path = out/"slab-trajectories.csv"
    if not path.exists():
        with path.open("x", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(["seed", "mt_seed", "hits", "rounding_drag_N", "X_N", "Y_N", "Z_N", "drag_N"])
            writer.writerows(vals)
    return {v[1] for v in vals}


def execute(out, digest, action, destination=None):
    common.check(out/"plan.json", digest)
    plan = common.verified_plan(out)
    for p, sha in plan["source_sha256"].items():
        common.check(Path(p), sha)
    for k,p in plan["executable"].items():
        common.check(Path(p), plan["executable_sha256"][k])
    if len(plan["control_jobs"]) != 512 or plan["design"] != DESIGN:
        raise ValueError("Unexpected sealed design")
    if action == "qualify":
        with (out/"campaign.lock").open("a") as lock, cpu_lanes(SLAB_CPUS):
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            replay_transport(out, plan)
            gate = speed.slab_check(out, plan)
            audit_slab(out, plan, digest)
            print("SLAB", gate["status"], flush=True)
            return int(gate["status"] != "PASS")
    with (out/"campaign.lock").open("a") as lock, cpu_lanes(SPACECRAFT_CPUS):
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        # Recalculate the gate from the receipts rather than trusting a
        # status field that could have changed since qualification.
        with cpu_lanes(SLAB_CPUS):
            reader.require((out/"slab-comparison.json").is_file(), "Slab qualification required")
            for name in plan["control_jobs"]:
                reader.require((out/name/"receipt.json").is_file(), "Incomplete slab qualification")
            slab = speed.slab_check(out, plan)
        resets = audit_slab(out, plan, digest)
        reader.require(slab["status"] == "PASS", "Slab qualification failed")
        if action == "spacecraft":
            common.launch(out)
        for name, job in plan["jobs"].items():
            if job["engine"] == "sparta":
                seed = read_reset(out/name)
                reader.require(seed not in resets, "Reused effective MT initialization")
                resets.add(seed)
        report = reader.report(out, destination, STARTS)
        print("SPACECRAFT", report["status"], flush=True)
        return int(report["status"] != "PASS")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("prepare", "qualify", "spacecraft", "report"))
    parser.add_argument("archive", type=Path)
    parser.add_argument("--plan-sha256")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    out = args.archive.resolve()
    if args.action == "prepare":
        prepare(out)
    else:
        if not args.plan_sha256 or (args.action == "report" and args.output is None):
            parser.error("supply the registered plan SHA-256 and a fresh output directory for report")
        raise SystemExit(execute(out, args.plan_sha256, args.action,
                                 args.output.resolve() if args.output else out/"report"))
