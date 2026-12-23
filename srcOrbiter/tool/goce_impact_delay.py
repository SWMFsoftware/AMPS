#!/usr/bin/env python3
"""Replay the first archived N500 trajectory at 038 with an impact clock.

Only private source copies receive the observer. The two clock bytes and
the existing first-reflection marker must fit in native record padding.
The observer records the existing per-impact impulse rate in N before
the native time average, without drawing random numbers or changing dp.
"""

import argparse
import json
from pathlib import Path
import shutil
import subprocess

import numpy as np

from goce_burn_in import audit, checked_inputs, check_hash
from goce_convergence_compile import GENERATED_DATE, copy_source_tree, generated_sources
from goce_convergence_inventory import (
    BND, BUFFER, GENERATED_PATHS, INVENTORY_PREFIX, MAIN, MOVER, SAMPLE_PREFIX, SAMPLING, instrument_boundary,
    instrument_buffer, instrument_main, instrument_mover, instrument_sampling, once,
)
from goce_convergence_report import write_csv
from goce_direct_startup import PLANS
from goce_sampling_convergence import RUN_ROOT, read_json, sha256, write_json
from run_goce_interval import verify_mpi_group
from run_gracefo_sample import mpi_prefix, physical_cpus, run_case


ARCHIVE = "goce-phase4a-long-n500-20261223"
CASE = "two-orbits-038"


def source_run():
    """Require the frozen flight inputs, generated RNG and executable identity."""
    path = RUN_ROOT / ARCHIVE / "burn-in-plan.json"
    check_hash(path, PLANS[ARCHIVE])
    plan = read_json(path)
    job, = [j for j in plan["jobs"] if (j["case"], j["level"], j["replicate"]) == (CASE, "500", 1)]
    root, receipt, exe = checked_inputs(plan, job)
    return plan, job, root, receipt, exe


def observe_main(raw):
    raw = instrument_main(raw)
    raw = once(raw, b"long int reflected_offset=-1;", br'''long int reflected_offset=-1;
  unsigned int move=0;
  FILE *events=nullptr;

  void CheckLayout();
  void OpenClock() {
    CheckLayout();
    // This layout was measured in the six-rank archive. All three bytes
    // must precede the aligned exosphere fields in the original stride.
    if (reflected_offset!=73 || Exosphere::Sampling::ParticleData_SourceProcessID_Offset!=76 ||
        PIC::ParticleBuffer::GetParticleDataLength()!=84 || PIC::ParticleBuffer::GetAllPartNum()!=0)
      exit(__LINE__,__FILE__,"Impact clock requires the archived empty, 84-byte layout");
    char path[80];
    snprintf(path,sizeof(path),"delay-%d.csv",PIC::ThisThread);
    events=fopen(path,"wx");
    if (!events) exit(__LINE__,__FILE__,"Cannot create a fresh impact record");
    fprintf(events,"move,birth,repeat,species,dpx_N,dpy_N,dpz_N\n");
  }

  void Impact(long int ptr,int spec,const double *dp) {
    const auto *tag=PIC::ParticleBuffer::GetParticleDataPointer(ptr)+reflected_offset;
    const unsigned int birth=tag[1]+256u*tag[2];
    if (!birth || birth>move || tag[0]>1) exit(__LINE__,__FILE__,"Invalid impact clock");
    if (fprintf(events,"%u,%u,%u,%s,%.17g,%.17g,%.17g\n",move,birth,
                static_cast<unsigned int>(tag[0]),PIC::MolecularData::GetChemSymbol(spec),
                dp[0],dp[1],dp[2])<0) exit(__LINE__,__FILE__,"Impact record failed");
  }
''')
    raw = once(raw, b"GoceConvergenceInventory::reflected_offset,1);",
               b"GoceConvergenceInventory::reflected_offset,3);")
    raw = once(raw, b"    GoceConvergenceInventory::CheckLayout();",
               b"    GoceConvergenceInventory::OpenClock();")
    # Sample() runs before the associated move. The extra move on the
    # last TimeStep call belongs to the inventory but to no output window.
    raw = once(raw, b"\n      PIC::TimeStep();", br'''
      if (niter>=65535) exit(__LINE__,__FILE__,"Impact clock overflow");
      GoceConvergenceInventory::move=static_cast<unsigned int>(niter+1);
      PIC::TimeStep();''')
    anchor = b"  Orbiter::Sampling::DragCoefficient::dpX[thread]+=dp[0];"
    raw = once(raw, anchor, b"  GoceConvergenceInventory::Impact(ptr,spec,dp);\n" + anchor)
    return once(raw, b"    GoceConvergenceInventory::Write();", br'''
    if (fclose(GoceConvergenceInventory::events)!=0) exit(__LINE__,__FILE__,"Impact file close failed");
    GoceConvergenceInventory::Write();''')


def observe_boundary(raw):
    raw = once(instrument_boundary(raw), b"extern long int reflected_offset;",
               b"extern long int reflected_offset;\n  extern unsigned int move;")
    # Serialize bytewise since the clock may be unaligned. Its units are
    # move indices, not UTC timestamps or exact substep flight durations.
    anchor = b"newParticleData[GoceConvergenceInventory::reflected_offset]=0;"
    return once(raw, anchor, anchor + br'''
           newParticleData[GoceConvergenceInventory::reflected_offset+1]=GoceConvergenceInventory::move%256u;
           newParticleData[GoceConvergenceInventory::reflected_offset+2]=GoceConvergenceInventory::move/256u;''')


def observe_buffer(raw):
    # Normalize only the temporary sort signature. MPI serialization and
    # the particle's live data must retain the tag on every rank transfer.
    return once(instrument_buffer(raw), b"buffer[GoceConvergenceInventory::reflected_offset]=0;",
                b"memset(buffer+GoceConvergenceInventory::reflected_offset,0,3);")


def build(root, jobs):
    _, _, _, receipt, exe = source_run()
    root.mkdir()
    tree = root / "tree"
    copy_source_tree(exe.parent, tree)
    transforms = {MAIN: observe_main, BND: observe_boundary, BUFFER: observe_buffer,
                  MOVER: instrument_mover, SAMPLING: instrument_sampling}
    for file, transform in transforms.items():
        path = tree / file
        path.write_bytes(transform(path.read_bytes()))
    command = ["make", f"-j{jobs}", "amps", "LINK_SWMF_SHARED_LIB=on"]
    with (root / "build.log").open("x") as stream:
        subprocess.run(command, check=True, cwd=tree, stdout=stream, stderr=subprocess.STDOUT)
    # Compare every generated translation, allowing only the usual date
    # stamps and the exact observer additions above.
    generated = {GENERATED_PATHS[path]: transform for path, transform in transforms.items()}
    files = generated_sources(tree)
    if files != generated_sources(exe.parent) or not set(generated) <= files:
        raise ValueError("Unexpected source list in the diagnostic build")
    for path in files:
        expected = GENERATED_DATE.sub(b"[DATE]", (exe.parent / path).read_bytes())
        if path in generated:
            expected = generated[path](expected)
        if expected != GENERATED_DATE.sub(b"[DATE]", (tree / path).read_bytes()):
            raise ValueError(f"Unexpected difference in {path}")
    write_json(root / "build.json", dict(
        command=command, reference_executable_sha256=receipt["executable_sha256"],
        executable_sha256=sha256(tree / "amps"), generated_files=len(files),
        observer_sources={str(p): sha256(tree / p) for p in transforms}))


def run(root):
    """Repeat the sealed source run with freshly generated startup caches."""
    plan, job, original, receipt, _ = source_run()
    archived, _ = audit(plan, job, original, receipt)
    check_hash(archived / "force-history.jsonl",
               read_json(original / "burn-in-result.json")["force_files_sha256"]["force-history.jsonl"])
    variant = read_json(root / "build.json")
    exe = root / "tree/amps"
    check_hash(exe, variant["executable_sha256"])
    if receipt["executable_sha256"] != variant["reference_executable_sha256"]:
        raise ValueError("Reference build changed")
    cores = physical_cpus()
    if len(cores) != plan["mpi_ranks"]:
        raise ValueError("Use six distinct cores for the clock replay")
    verify_mpi_group(cores)
    point = root / CASE
    point.mkdir()
    native = point / CASE
    native.mkdir()
    (point / "amps").symlink_to(exe)
    shutil.copyfile(original / "flight.in", root / "flight.in")
    shutil.copyfile(original / CASE / CASE / "goce.bdf", native / "goce.bdf")
    check_hash(root / "flight.in", job["deck_sha256"])
    check_hash(native / "goce.bdf", plan["mesh_sha256"])
    write_json(root / "replay.json", dict(reference=job["directory"], rank_seeds=job["rank_seeds"],
                                           cpus=cores, plan_sha256=PLANS[ARCHIVE],
                                           build_sha256=sha256(root / "build.json")))
    if run_case(point, CASE, len(cores), cores, input_path="../../flight.in"):
        raise ValueError(f"Impact clock replay failed under {native}")


def lag_weights(delays, last, early, late):
    """Estimate the filling contribution to the difference of two window means.

    For steady injection into an initially empty collisionless domain, a hit
    of lag d can first occur on move 1+d. At the end of move N only N-d
    injection cohorts have had a chance to produce that lag. Dividing their
    observed sum by N-d estimates the contribution per injection move. This
    exposure correction is needed even for independent source arrivals.
    """
    if (not 0 < early[0] <= early[1] < late[0] <= late[1] <= last
            or np.any(delays < 0) or np.any(delays >= last)):
        raise ValueError("Inconsistent delays or observation windows")

    def fraction(window):
        first, end = window
        # Both bounds are one-based and inclusive. Hits in the very move
        # in which a particle was injected have lag zero.
        return np.clip(end - delays, 0, end - first + 1) / (end - first + 1)

    return (fraction(late) - fraction(early)) / (last - delays)


def delay_distribution(sampled, last, early, late):
    """Keep empirical counts and the theoretical window response separate.

    A count at lag d represents a hit in a sampled move, including the
    early startup moves. The reverse cumulative sums are the actual number
    of recorded hits at lag d or later. They are right-censored by the run
    length. The exposure correction belongs to the estimator only.
    """
    lags = sampled["move"] - sampled["birth"]
    delays = np.arange(last)
    weights = lag_weights(delays, last, early, late)
    rows = [dict(lag_moves=int(d), exposed_birth_moves=int(last-d),
                 window_fraction_change=float(w*(last-d)), per_hit_weight=float(w))
            for d, w in zip(delays, weights)]
    for flag, name in enumerate(("first", "repeat")):
        counts = np.bincount(lags[sampled["repeat"] == flag], minlength=last)
        for row, count, tail in zip(rows, counts, counts[::-1].cumsum()[::-1]):
            row[name + "_hits"] = int(count)
            row[name + "_at_or_above"] = int(tail)
    return rows


def plot_delays(output, rows, early, late):
    """Relate observed flight delays to the two equal-time sampling windows."""
    from goce_convergence_report import plt

    # Show the full nonzero tail and the entire range of lags that can
    # affect W1 minus W0. Do not replace a zero count by a positive floor.
    delay = np.array([r["lag_moves"] for r in rows])
    response = [r["window_fraction_change"] for r in rows]
    fig, (top, bottom) = plt.subplots(2, 1, sharex=True, figsize=(8.2, 4.7),
                                     gridspec_kw={"height_ratios": [2, 1]})
    fig.subplots_adjust(left=.135, right=.975, top=.885, bottom=.135, hspace=.10)
    xmax = late[1]
    for key, text, color in (("first", "First impact", "#17618D"),
                             ("repeat", "Subsequent impact", "#B8451D")):
        tail = np.array([r[key + "_at_or_above"] for r in rows])
        positive = tail > 0
        if positive.any():
            xmax = max(xmax, delay[positive][-1])
            top.step(delay[positive], tail[positive], where="pre", label=text, color=color, lw=1.6)
    top.set_yscale("log")
    top.set_ylabel("Recorded impacts\nat lag ≥ d")
    top.set_title("GOCE epoch 038   /   One six-rank replay", loc="left")
    top.legend(frameon=False, loc="upper right")
    bottom.plot(delay, response, color="#25374B", lw=1.65)
    bottom.set_ylabel("Window fraction\nW1 − W0")
    bottom.set_xlabel("Lag d from injection to impact (moves)")
    bottom.set_xlim(0, xmax * 1.02)
    bottom.set_ylim(-.04, 1.06)
    for axis in (top, bottom):
        axis.set_axisbelow(True)
        axis.grid(axis="y", color="#e2e7eb", lw=.6)
        axis.spines["top"].set_visible(False)
        axis.spines["right"].set_visible(False)
        # The shading starts at the first lag with a nonzero contrast.
        # A lag of exactly 1,574 already contributes to every W0 slot.
        axis.axvspan(early[0], late[1]-1, color="#eef3f7", zorder=-2)
    for extension in ("png", "eps"):
        fig.savefig(output / f"impact-delays.{extension}", dpi=300)
    plt.close(fig)


def read_events(native, last, species, ranks):
    """Read every rank. Fail on nonphysical clocks or incomplete species labels."""
    # Use integer fields throughout so a fractional move is never rounded
    # into a different sample window. The original dp is retained in SI.
    dtype = [("move", "i8"), ("birth", "i8"), ("repeat", "i8"), ("name", "U32"), ("dp", "f8", (3,))]
    files = [native / f"delay-{i}.csv" for i in range(ranks)]
    rows = []
    for path in files:
        with path.open() as stream:
            if stream.readline().strip() != "move,birth,repeat,species,dpx_N,dpy_N,dpz_N":
                raise ValueError(f"Invalid impact header at {path}")
            if path.stat().st_size == stream.tell():
                continue  # A rank may own no part of the spacecraft.
            # Older NumPy versions accept floating-point strings for
            # integer dtypes. Require strict integer conversion for tags.
            events = np.loadtxt(stream, dtype=dtype, delimiter=",", ndmin=1,
                                converters={key: int for key in (0, 1, 2)})
        if (np.any(np.diff(events["move"]) < 0) or np.any(events["move"] > last + 1)
                or np.any(events["birth"] <= 0) or np.any(events["birth"] > events["move"])
                or not np.isin(events["repeat"], (0, 1)).all()
                or not np.isin(events["name"], list(species)).all() or not np.isfinite(events["dp"]).all()):
            raise ValueError(f"Invalid impact record at {path}")
        rows.append(events)
    return np.concatenate(rows), {path.name: sha256(path) for path in files}


def check_clock(events, history, log):
    """Reconcile the timing tags with the mover, inventories and native sampler."""
    lines = log.read_text().splitlines()
    inv, = [json.loads(line[len(INVENTORY_PREFIX):]) for line in lines if line.startswith(INVENTORY_PREFIX)]
    counts = [tuple(map(int, line[len(SAMPLE_PREFIX):].split())) for line in lines if line.startswith(SAMPLE_PREFIX)]
    first_hits = int(np.count_nonzero(events["repeat"] == 0))
    expected = sorted(s["name"] for s in history[-1]["species"])
    if (inv["initial"] or first_hits != inv["first_reflections"] or inv["reflected_absorbed"]
            or first_hits != inv["reflected_escapes"] + inv["remaining_reflected"]
            or sorted(s["name"] for s in inv["species"]) != expected
            or any(inv[k] != sum(s[k] for s in inv["species"]) for k in ("injected", "remaining"))
            or any(s["absorbed"] or s["injected"] != s["escaped"] + s["remaining"] for s in inv["species"])):
        raise ValueError("Tagged first hits or particle counts disagree with the mover inventory")
    if counts != list(enumerate(np.cumsum([w["total"]["hits"] for w in history]))):
        raise ValueError("Native and cumulative mover hit counts differ")
    end, worst = 0, 0.0
    for index, row in enumerate(history):
        # The first slot observes the initial empty system. No hit in
        # the extra post-output move enters a sampled force. Use the
        # record index since a one-slot first window contains zero moves
        # and the second window would then also start at move 1.
        start = end + 1
        end += row["sample_length_iterations"] - int(index == 0)
        window = events[(events["move"] >= start) & (events["move"] <= end)]
        for s in row["species"]:
            dp = window["dp"][window["name"] == s["name"]]
            if len(dp) != s["hits"]:
                raise ValueError(f"Species hit count differs at output {row['output_number']}")
            # Compare before averaging. Rank-local double sums and a single
            # long-double re-sum may differ by summation roundoff. Scale
            # the residual by the absolute sum to handle cancelling forces.
            scale = np.asarray(s["abs_momentum_rate_sum_N"])
            for values, field in ((dp, "momentum_rate_sum_N"), (np.abs(dp), "abs_momentum_rate_sum_N")):
                delta = np.abs(values.sum(axis=0, dtype=np.longdouble) - s[field])
                if np.any(delta > 1e-11 * scale):
                    raise ValueError(f"Impulse accounting failed in {field} for {s['name']}")
                worst = max(worst, float(np.max(delta / np.maximum(scale, np.finfo(float).tiny))))
    return worst


def report(root, output):
    plan, job, original, receipt, _ = source_run()
    archived, windows = audit(plan, job, original, receipt)
    trial = read_json(root / "replay.json")
    check_hash(root / "build.json", trial["build_sha256"])
    build_record = read_json(root / "build.json")
    check_hash(root / "tree/amps", build_record["executable_sha256"])
    for name, digest in build_record["observer_sources"].items():
        check_hash(root / "tree" / name, digest)
    native = root / CASE / CASE
    # The solver executes through the per-case link. Validate that link,
    # the actual rank layout and the archived job identity together.
    command = mpi_prefix(plan["mpi_ranks"], trial["cpus"]) + ["../amps", "-i", "../../flight.in", "-case", CASE]
    if (trial["plan_sha256"] != PLANS[ARCHIVE] or trial["reference"] != job["directory"]
            or build_record["reference_executable_sha256"] != receipt["executable_sha256"]
            or len(set(trial["cpus"])) != len(trial["cpus"]) or len(trial["cpus"]) != plan["mpi_ranks"]
            or (native.parent / "amps").resolve(strict=True) != (root / "tree/amps").resolve(strict=True)
            or read_json(native / "command.json") != command
            or (native / "run.status").read_text().strip() != "0" or trial["rank_seeds"] != job["rank_seeds"]):
        raise ValueError("Missing successful replay of the original rank seeds")
    check_hash(root / "flight.in", job["deck_sha256"])
    check_hash(native / "goce.bdf", plan["mesh_sha256"])
    digests = read_json(original / "burn-in-result.json")["force_files_sha256"]
    for name in ("force-history.jsonl", "force-components.jsonl", "force.json"):
        check_hash(archived / name, digests[name])
        check_hash(native / "PT/plots" / name, digests[name])
    history = [json.loads(line) for line in (archived / "force-history.jsonl").read_text().splitlines()]
    last = windows[-1]["last_move_1_based"]
    species = sorted(plan["wall"]["species_parameters"])
    events, files = read_events(native, last, species, plan["mpi_ranks"])
    worst = check_clock(events, history, native / "amps.log")
    sampled = events[events["move"] <= last]
    early, late = [(w["first_move_1_based"], w["last_move_1_based"]) for w in windows[-4:-2]]
    conditions = read_json(original / CASE / "conditions.json")
    projection = -1e6 * np.asarray(conditions["along_grf"]) / conditions["mass_kg"]
    summary = []
    for name in species:
        subset = sampled[sampled["name"] == name]
        for repeat in (0, 1):
            group = subset[subset["repeat"] == repeat]
            lag = group["move"] - group["birth"]
            weights = lag_weights(lag, last, early, late)
            # Contrast the expected shift due to the source turning on
            # with the realized shift (which includes sampling noise).
            realized = np.zeros(len(group))
            for (a, b), sign in ((early, -1), (late, 1)):
                realized[(group["move"] >= a) & (group["move"] <= b)] = sign/(b-a+1)
            decel = group["dp"] @ projection
            summary.append(dict(
                species=name, repeat=repeat, sampled_hits=len(lag),
                max_lag_moves=int(lag.max()) if len(lag) else None,
                lag_ge_1575=int(np.sum(lag >= early[0])), lag_ge_2575=int(np.sum(lag >= late[0])),
                lag_contributing_hits=int(np.count_nonzero(weights)),
                startup_hits_per_move=float(weights.sum()), startup_deceleration_um_s2=float(weights @ decel),
                observed_hits_per_move=float(realized.sum()), observed_deceleration_um_s2=float(realized @ decel)))
    totals = {k: sum(s[k] for s in summary) for k in summary[0] if k.startswith(("observed_", "startup_"))}
    for key in ("hits_per_move", "deceleration_um_s2"):
        if abs(totals["observed_" + key] - (windows[-3][key] - windows[-4][key])) > 1e-11:
            raise ValueError("Reconstructed shift differs from the native window contrast")
    distribution = delay_distribution(sampled, last, early, late)
    # The grouped histogram must reproduce the per-event lag calculation.
    weighted = sum((r["first_hits"] + r["repeat_hits"]) * r["per_hit_weight"] for r in distribution)
    if abs(weighted - totals["startup_hits_per_move"]) > 1e-11:
        raise ValueError("Histogram and individual event weights disagree")
    output.mkdir()
    write_csv(output / "delays.csv", summary)
    write_csv(output / "lag-counts.csv", distribution)
    plot_delays(output, distribution, early, late)
    write_json(output / "result.json", dict(
        scope="One same-seed replay, lag diagnostic only", reference=trial, force_files_sha256=digests,
        source_sha256=sha256(Path(__file__)), native_log_sha256=sha256(native / "amps.log"),
        delay_files_sha256=files, windows=[early, late], last_sampled_move=last,
        sampled_impacts=len(sampled), post_output_impacts=len(events)-len(sampled),
        max_relative_accounting_error=worst, **totals))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("build", "run", "report"))
    parser.add_argument("root", type=Path)
    parser.add_argument("--jobs", type=int, default=3)
    parser.add_argument("--output", type=Path, help="Fresh directory for report")
    args = parser.parse_args()
    if args.command == "build":
        build(args.root.resolve(), args.jobs)
    elif args.command == "report":
        if args.output is None:
            parser.error("report requires --output")
        report(args.root.resolve(), args.output.resolve())
    else:
        run(args.root.resolve())
