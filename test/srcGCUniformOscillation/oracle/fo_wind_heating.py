"""Read-only attribution for the paired full-orbit SW-1 wind experiment.

Integer-state extensive energy is in Gaussian NORM units. See
FO_WIND_HEATING_ATTRIBUTION.md for the onset definition and limits.
"""
import argparse
from itertools import product
import json
import os
from pathlib import Path

import numpy as np

from application_screen import load_run, moments, read_packet, run_case, sha, write_json
from fo_warm_comparison import ARMS, CARD as PARENT_CARD, CASES, FRAMES, name
from solver_config import check_receipts, cold_expected
from sw1_orbit_equivalence import components

CARD = Path(__file__).resolve().parents[1] / "FO_WIND_HEATING_ATTRIBUTION.md"
SHORT_CASES = list(product((64,), (101,), ("advective", "local-smoothed"), FRAMES))
CHANNELS = ("electron_bulk", "electron_spread", "ion_bulk", "ion_spread", "field", "source_work")


def replay(archive, output, launcher):
    """Change only the output stride and the stopping time, keeping the solver fixed."""
    output.mkdir(exist_ok=True)
    plan = json.loads((archive / "final-warm/plan.json").read_text())
    binary = archive / "final-wind-build/amps"
    if sha(binary) != plan["binary"] or sha(PARENT_CARD) != plan["contract"]:
        raise ValueError("parent binary or physical test contract changed")
    write_json(output / "replay-plan.json", dict(binary=sha(binary), contract=sha(CARD),
               parent_contract=sha(PARENT_CARD), cases=SHORT_CASES, steps=4, stride=1))
    # An inherited diagnostic switch can select another current or particle stream.
    # run_case persists the seeded input and launches the normal production binary.
    for key in list(os.environ):
        if key.startswith("AMPS_SCREEN_"):
            del os.environ[key]
    for frame in FRAMES:
        parent = archive / "final-warm" / name((64,101,"advective",frame))
        case_name = f"smoke-{frame}"
        packet, config = read_packet(parent / "predictions.json", case_name)
        original = parent / "application-screen.params"
        if sha(original) != config["params_sha256"]:
            raise ValueError("parent parameter file changed")
        folder = output / f"inputs-{frame}"
        folder.mkdir()
        header, *modes = original.read_text().splitlines()
        tokens = header.split()
        if len(tokens) != 16 or tokens[0] != "AS_PERIODIC_1" or (tokens[4], tokens[14]) != ("32", "32"):
            raise ValueError("unrecognized SW-1 duration or sampling layout")
        tokens[4], tokens[14] = "4", "1"
        params = folder / config["params_file"]
        params.write_text("\n".join([" ".join(tokens), *modes, ""]))
        config.update(steps=4, params_sha256=sha(params))
        packet["cases"] = {case_name:config}
        write_json(folder / "predictions.json", packet)
    for count,seed,arm,frame in SHORT_CASES:
        os.environ["AMPS_SCREEN_CURRENT_ESTIMATOR"] = arm
        print(f"Replay {arm} {frame}", flush=True)
        rc = run_case(binary,output / f"inputs-{frame}/predictions.json",f"smoke-{frame}",
                      output / name((count,seed,arm,frame)),4,launcher,plan["revision"],full_orbit=True,ppc=count)
        if rc:
            raise RuntimeError(f"{arm} {frame} MPI exit {rc}; preserve attempt")


def field_energy_change(f, background, volume):
    """For F=F0+f integrate (|F|²−|F0|²)/(8 pi), retaining the cross term.

    The electric and magnetic triplets are on their respective lattices,
    each with one owner and the same h³ volume in this uniform periodic test.
    """
    f = np.asarray(f, dtype=np.longdouble).reshape(-1, 2, 3)
    return np.asarray(np.sum(f * (f + 2 * background), axis=(0, 2))
                      * volume / (8 * np.pi), dtype=float)


def snapshot_channels(directory, shape, steps, stride, ranks, background, volume):
    """Sum owner slots exactly once; a missing/duplicate face biases the work check."""
    expected = sorted(set(range(0, steps + 1, stride)) | {steps})
    shape = tuple(map(int, shape))
    seen = {t:np.zeros(shape, dtype=bool) for t in expected}
    energies = {t:np.zeros(2) for t in expected}
    for rank in range(ranks):
        blocks = {t:[] for t in expected}
        with (directory / f"application-fields-{rank}.dat").open() as stream:
            for line in stream:
                f = line.split()
                if len(f) != 10:
                    raise ValueError("invalid field row")
                t, *idx = map(int, f[:4])
                idx = tuple(idx)
                if (t not in seen or any(i < 0 or i >= n for i,n in zip(idx,shape))
                        or seen[t][idx]):
                    raise ValueError("invalid field time or owner")
                seen[t][idx] = True
                blocks[t].append([float.fromhex(v) for v in f[4:]])
        for t,v in blocks.items():
            energies[t] += field_energy_change(v, background, volume)
    if any(not seen[t].all() or not np.isfinite(energies[t]).all() for t in expected):
        raise ValueError("missing or nonfinite field snapshot")
    return {t:v - energies[0] for t,v in energies.items()}


def orbit_channels(rows, mass, axis):
    """Bulk is energy of the species mean; spread also contains resolved velocity shear."""
    bulk, spread, velocity, temperature = [], [], [], []
    for row in rows:
        u, temp = moments(row, axis, mass, False)
        bulk.append(0.5 * mass * row[1] * np.dot(u,u))
        # The trace in field-aligned coordinates has two perpendicular degrees of
        # freedom. This sum recovers Cartesian velocity spread on a fixed axis.
        spread.append(0.5 * row[1] * (temp[0] + 2 * temp[1]))
        velocity.append(u)
        temperature.append(temp)
    return tuple(np.asarray(v) for v in (bulk,spread,velocity,temperature))


def work_rows(path, steps, arm):
    """Check push work and source work separately; they have different signs/meaning."""
    push = {}
    source = {}
    for line in path.read_text().splitlines():
        f = line.split()
        if not f or f[0] not in ("SW1_ORBIT", "ECSIM_COMOVING_WORK"):
            continue
        step = int(f[1])
        dest, n = (push,5) if f[0] == "SW1_ORBIT" else (source,4)
        if step in dest or len(f) != n:
            raise ValueError("duplicate or malformed work record")
        dest[step] = [float(v) for v in f[2:]]
    if set(push) != set(range(steps+1)):
        raise ValueError("incomplete electron push work")
    electron = np.array([r[-1] for _,r in sorted(push.items())])
    if not np.isfinite(electron).all() or electron[0] != 0:
        raise ValueError("invalid electron push work")
    if arm == "laboratory" and not source:
        return electron, np.zeros(steps+1)
    if arm == "laboratory" or set(source) != set(range(1,steps+1)):
        raise ValueError("unexpected or incomplete Maxwell source work")
    per_step, cumulative = np.array([row for _,row in sorted(source.items())]).T
    if (not np.isfinite(cumulative).all() or not np.isfinite(per_step).all()
            or not np.allclose(np.cumsum(per_step), cumulative, atol=1e-14, rtol=1e-12)):
        raise ValueError("invalid Maxwell source work history")
    return electron, np.r_[0,cumulative]


def inspect_run(directory, case, plan, short=False):
    count,seed,arm,frame = case
    manifest, packet, config, r = load_run(directory)
    setup = r["APP_SETUP"][()]
    n = 4 if short else 32
    ranks = manifest["ranks"]
    diag = manifest["diagnostics"]
    if (manifest["executable_sha256"] != plan["binary"] or manifest["git_revision"] != plan["revision"]
            or config["angle_deg"] != 45 or config["frame"] != frame or config["steps"] != n
            or manifest["seed"] != seed or manifest["threads"] != 1 or ranks != 4
            or diag["AMPS_SCREEN_FULL_ORBIT"] != "1"
            or int(diag.get("AMPS_SCREEN_MARKERS_PER_SPECIES",16)) != count
            or int(diag.get("AMPS_SCREEN_COUNTER_STRIDE",512)) != (8192 if count == 64 else 512)):
        raise ValueError(f"wrong wind run {directory}")
    expected = cold_expected(arm, 1)
    expected["dt"] = config["dt_omega_i"] / packet["scales"]["alfven_over_c"]
    check_receipts(directory / "stdout.log", [expected])
    residual = max(r["APP_RESIDUAL"][t,][0] for t in range(1,n+1))
    if residual > 1e-12:
        raise ValueError(f"uncertified field solve in {directory}")
    axis = np.array([np.cos(np.pi/4), 0., np.sin(np.pi/4)])
    b0 = setup[8] * axis
    bg = np.array([np.cross(b0,[setup[14],0.,0.]),b0])
    h = setup[5]
    field0 = np.prod(setup[:3]) * h**3 * np.sum(bg*bg) / (8*np.pi)
    # APP_STATE[5] is the global energy of the *updated* B and E. Its
    # step-zero print is an uninitialized diagnostic accumulator (zero);
    # initialize from the prescribed uniform launched fields instead.
    if r["APP_STATE"][0,][3] != 0.:
        raise ValueError("nonuniform initial field")
    field = np.r_[field0, [r["APP_STATE"][t,][5] for t in range(1,n+1)]]
    electron_work, signed_work = work_rows(directory / "stdout.log",n,arm)
    fields, particles, variance = components(directory,n,ranks)
    local = np.asarray([variance[t] for t in range(n+1)])
    velocity, fixed, initial_fixed, energies, species_errors = [], [], [], [], []
    for species in (0,1):
        rows = np.array([r["APP_MOMENTS"][t,species] for t in range(n+1)])
        if not np.all(rows[:,0] == count * np.prod(setup[:3])) or not np.allclose(
                rows[:,1],rows[0,1],rtol=1e-13,atol=0):
            raise ValueError("species count or represented weight changed")
        bulk, spread, u, temp = orbit_channels(rows,setup[12+species],axis)
        velocity.append(u)
        initial_fixed.append(temp[0].tolist())
        fixed.append(100*(temp/temp[0]-1))
        energies.extend([bulk,spread])
        species_errors.append(np.max(np.abs(bulk+spread - rows[:,11])))
        if species == 0:
            electron_error = np.max(abs(np.diff(rows[:,11])-electron_work[1:]))
    partition = np.array([*energies, field, signed_work]).T
    initial_energy = np.sum(partition[0,:5])
    partition -= partition[0].copy()
    ledger_error = np.max(abs(np.sum(partition[:,:5],axis=1)-signed_work))
    separate = snapshot_channels(directory,setup[:3],n,1 if short else 32,ranks,bg,h**3)
    snapshot_error = max(abs(np.sum(en)-partition[t,4]) for t,en in separate.items())
    defects = dict(moment_kinetic=float(max(species_errors)), electron_push=float(electron_error),
                   field_snapshot=float(snapshot_error), energy_work=float(ledger_error))
    if max(defects.values()) > 1e-10 * initial_energy:
        raise ValueError(f"{directory} energy diagnostic mismatch {defects}, E0={initial_energy}")
    fixed = np.transpose(fixed,(1,0,2))
    local = 100*(local/local[0]-1)
    def first(mask):
        hit = np.flatnonzero(mask)
        return int(hit[0]) if len(hit) else None
    return dict(packet=manifest["prediction_sha256"], parameters=manifest["params_sha256"],
                initial_bits=[[fields[0,rank],particles[0,rank]] for rank in range(ranks)],
                initial_total=float(initial_energy), energy_change=partition.tolist(),
                field_split_change={str(t):v.tolist() for t,v in separate.items()},
                species_velocity=np.transpose(velocity,(1,0,2)).tolist(), initial_fixed_temperature=initial_fixed,
                local_parallel_percent=local.tolist(),
                fixed_temperature_percent=fixed.tolist(), bounds_check=defects, max_solve_residual=residual,
                first_5percent_crossing=[first((abs(local[:,s])>5) | np.any(abs(fixed[:,s])>5,axis=1)) for s in (0,1)],
                stdout_sha256=sha(directory/"stdout.log"), manifest_sha256=sha(directory/"run_manifest.json"),
                snapshot_sha256=[sha(directory/f"application-fields-{rank}.dat") for rank in range(ranks)])


def score(archive, output):
    baseline = archive / "final-warm"
    plan = json.loads((baseline / "plan.json").read_text())
    short_plan = json.loads((output / "replay-plan.json").read_text())
    if (plan["contract"] != sha(PARENT_CARD) or plan["cases"] != list(map(list,CASES))
            or short_plan != dict(binary=plan["binary"],contract=sha(CARD),parent_contract=sha(PARENT_CARD),
                                  cases=list(map(list,SHORT_CASES)),steps=4,stride=1)):
        raise ValueError("case contract changed")
    rows = {name(c):inspect_run(baseline/name(c),c,plan) for c in CASES}
    repeat_case = (64,101,"advective","moving")
    first = rows[name(repeat_case)]
    repeat = inspect_run(archive/"repeat-final-advective-moving-64",repeat_case,plan)
    if first["initial_bits"] != repeat["initial_bits"] or first["packet"] != repeat["packet"]:
        raise ValueError("unpaired repeat")
    spread = abs(np.array(first["energy_change"]) - repeat["energy_change"]).max(axis=0)
    onsets = {}
    for count,seed,frame in product((16,64),(101,203),FRAMES):
        group = [rows[name((count,seed,a,frame))] for a in ARMS]
        if any(r["initial_bits"] != group[0]["initial_bits"] or r["packet"] != group[0]["packet"]
               or r["parameters"] != group[0]["parameters"] for r in group[1:]):
            raise ValueError("unpaired current arms")
        # All three estimators are compared, using one onset rule for all signs.
        # Per-channel repeat spread is descriptive, with one repeat available.
        for ia,a in enumerate(ARMS):
            for ib in range(ia+1,len(ARMS)):
                b = ARMS[ib]
                threshold = np.maximum(2*spread,1e-10*group[ia]["initial_total"])
                diff = np.array(group[ia]["energy_change"]) - group[ib]["energy_change"]
                onset = []
                for column,tol in zip(diff.T,threshold):
                    hits = np.flatnonzero(abs(column) > tol)
                    onset.append(int(hits[0]) if len(hits) else None)
                onsets[f"{count}-{seed}-{frame}/{a}-minus-{b}"] = dict(
                    first_step=onset,threshold=threshold.tolist(),energy_difference=diff.tolist())
    frame_contrasts = {}
    for count,seed,arm in product((16,64),(101,203),ARMS):
        moving = rows[name((count,seed,arm,"moving"))]
        rest = rows[name((count,seed,arm,"rest"))]
        if not np.allclose(moving["initial_fixed_temperature"],rest["initial_fixed_temperature"],
                           rtol=1e-12, atol=0.):
            raise ValueError("moving and rest do not share the initial thermal moments")
        # Subtract the evolution from each run's own launch to remove the real
        # initial bulk-energy difference between the two physical frames.
        frame_contrasts[name((count,seed,arm,"moving"))] = (
            np.asarray(moving["energy_change"]) - rest["energy_change"]).tolist()
    replays = {}
    for c in SHORT_CASES:
        run_name = name(c)
        parent = rows[run_name]
        original = (baseline/run_name/"application-screen.params").read_text().split()
        modified = (output/run_name/"application-screen.params").read_text().split()
        if (len(original) != len(modified) or (modified[4],modified[14]) != ("4","1")
                or any(a != b for i,(a,b) in enumerate(zip(original,modified)) if i not in (4,14))):
            raise ValueError(f"short replay {run_name} changed physical parameters")
        child = inspect_run(output/run_name,c,plan,short=True)
        energy_rel = np.max(abs(np.array(parent["energy_change"][:5])-child["energy_change"]))/parent["initial_total"]
        temp_err = max(np.max(abs(np.array(parent[key][:5])-child[key]))
                       for key in ("fixed_temperature_percent","local_parallel_percent"))
        if parent["initial_bits"] != child["initial_bits"] or energy_rel > 1e-8 or temp_err > 1e-6:
            raise ValueError(f"short replay {run_name} differs from parent launch or history")
        replays[run_name]=dict(**child,parent_max_energy_relative=float(energy_rel),parent_max_temp_pp=float(temp_err))
    return dict(status="PASS", contract=sha(CARD), binary=plan["binary"], parent_revision=plan["revision"],
                energy_channel_order=CHANNELS, field_split_order=["electric","magnetic"],
                species_order=["electron","ion"], fixed_temperature_order=["parallel","perpendicular"],
                same_binary_repeat_max_change=spread.tolist(),repeat=repeat, runs=rows, paired=onsets, moving_minus_rest_energy_change=frame_contrasts, short_replays=replays)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    cmd=parser.add_subparsers(dest="action", required=True)
    replay_parser = cmd.add_parser("replay")
    assess = cmd.add_parser("score")
    for p in (replay_parser,assess):
        p.add_argument("archive",type=Path)
        p.add_argument("output",type=Path)
    replay_parser.add_argument("--launcher",default="mpiexec")
    assess.add_argument("result",type=Path)
    args=parser.parse_args()
    if args.action == "replay":
        replay(args.archive.resolve(),args.output.resolve(),args.launcher)
    else:
        write_json(args.result,score(args.archive,args.output))


if __name__=="__main__":
    main()
