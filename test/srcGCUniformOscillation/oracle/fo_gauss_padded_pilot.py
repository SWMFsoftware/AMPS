#!/usr/bin/env python3
"""Score the 32³ NORM bounded-sphere Gauss pilot against its frozen exposure.

The ON and OFF arms share a launch and initial fields. The two other OFF
seeds set the absolute admission budget independently. A physical transport
leg ends at the pre-relocation endpoint, or the actual sphere contact. A
numerical relocation changes the start point of the *next* physical push.
Counting either leg of that relocation as a physical crossing would bias the
estimate of the incoming flux, particularly as the upstream cloud depletes.
All coordinates here are in the body's rest frame.
"""
import argparse
from collections import Counter
import json
from pathlib import Path

import numpy as np

from fo_cloud_transport import markers, need, read_array, read_log

DT, H, STEPS = 1 / 8, 1 / 2, 128
GAMMA, ETA = 0.51, 0.5
LENGTH = 16.
CENTRE = np.array((8.125, 7.875, 8.125))
RADIUS = 1.0625


def load_run(path, *, padded, dt=DT, pushes=STEPS, mpi_ranks=4, markers_at_launch=30248):
    need((path / "exit.status").read_text().strip() == "0", f"incomplete {path}")
    run = read_log(path / "run.log", padded=padded)
    _, _, n, h, actual_dt, count, last, ranks = run[0]
    need(last == pushes and actual_dt == dt and ranks == mpi_ranks, "unexpected time/placement")
    need(n * h == (LENGTH if padded else 8.), "incorrect launch lattice")
    if padded:
        need(n == 32 and h == H and (markers_at_launch is None or count == markers_at_launch),
             "wrong padded-sphere fixture")
        need(len(run[2]) == pushes + 1, "missing per-step particle inventories")
    return run


def snapshot(path, name, step, n):
    record = read_array(path / f"cloud-{name}-{step}-0.bin")
    need(record.size == n ** 3, f"invalid {name} extent")
    return record


def calibrate(root):
    a, b = (root / f"off-{seed}" for seed in (203, 307))
    load_run(a, padded=True)
    load_run(b, padded=True)

    def requests(path):
        previous = snapshot(path, "rho", 0, 32)
        for k in range(1, STEPS + 1):
            current = snapshot(path, "rho", k, 32)
            gauss = snapshot(path, "G", k, 32)
            # Stored cloud-G is h div(E) minus the 1/2,1/2 charge history.
            # Refer it to the actual 1-gamma,gamma history and divide by
            # 4 pi h. This is the charge change eta R_gamma / (4 pi gamma).
            yield ETA / GAMMA * (gauss / (4 * np.pi * H) + (0.5 - GAMMA) * (current - previous))
            previous = current

    differences = [float(np.linalg.norm(x - y) * H ** 1.5 / np.sqrt(2.))
                   for x, y in zip(requests(a), requests(b))]
    abs_budget = 0.1 * max(differences)
    need(abs_budget > 0, "no independent OFF variation")
    (root / "budget.txt").write_text(f"{abs_budget:.17g}\n")
    return dict(seeds=[203, 307], peak_step=1 + int(np.argmax(differences)),
                volume_l2_pair_difference=2 ** 0.5 * max(differences),
                noise_scale=float(max(differences)), budget=abs_budget)


def transport(path, dt=DT, pushes=STEPS, mpi_ranks=4, markers_at_launch=30248):
    header, states, inventories, hits = load_run(path, padded=True, dt=dt, pushes=pushes,
                                                mpi_ranks=mpi_ranks, markers_at_launch=markers_at_launch)
    _, mode, _, _, _, count, _, ranks = header
    old = markers(path, 0, ranks, LENGTH)
    need(len(old) == count and np.array_equal(old[:, 0], np.arange(count)), "launch identity mismatch")
    bins = np.zeros((int(np.ceil(pushes * dt)), 2))
    wall_loss = np.zeros(2)
    sphere = np.zeros(2)
    first_wall = None
    margin = LENGTH
    max_abs_accounting_error = 0.
    for k in range(1, pushes + 1):
        new = markers(path, k, ranks, LENGTH)
        physical = markers(path, k, ranks, LENGTH, physical=True) if mode in ("relocate", "relocate-box") else new
        margin = min(margin, float(np.min(np.minimum(physical[:, 3:6], LENGTH - physical[:, 3:6]))))
        need(np.array_equal(physical[:, :3], new[:, :3]), "relocation changed marker identity or number")
        index = np.searchsorted(old[:, 0], physical[:, 0])
        need(np.all(index < len(old)) and np.array_equal(old[index, :3], physical[:, :3]),
             "missing old marker or changed represented number")
        survivors = old[index]
        hit = np.array(hits.get(k, [])).reshape(-1, 10)
        if len(hit):
            seen = np.searchsorted(old[:, 0], hit[:, 0])
            need(np.all(seen < len(old)) and np.array_equal(old[seen, :3], hit[:, :3]),
                 "missing or inconsistent collection record")
            need(not np.intersect1d(hit[:, 0], new[:, 0]).size, "hit marker was not absorbed")
            need(len(np.unique(hit[:, 0])) == len(hit), "duplicate hit ID")
            radial = np.linalg.norm(hit[:, 3:6] - CENTRE, axis=1) - RADIUS
            need(np.max(np.abs(radial)) < 2e-10, "inconsistent sphere contact point")
            sphere += np.bincount(hit[:, 1].astype(int), hit[:, 2], minlength=2)
            # The discarded substep beyond the contact cannot enter the disk tally.
            trajectories = np.concatenate((physical, hit[:, :9]))
            origin = np.concatenate((survivors, old[seen]))
        else:
            trajectories, origin = physical, survivors
        missing = np.setdiff1d(old[:, 0], trajectories[:, 0], assume_unique=True)
        if len(missing):
            if first_wall is None:
                first_wall = k * dt
            lost = old[np.searchsorted(old[:, 0], missing)]
            wall_loss += np.bincount(lost[:, 1].astype(int), lost[:, 2], minlength=2)
        face = CENTRE[0] - RADIUS
        candidates = (origin[:, 3] < face) & (trajectories[:, 3] >= face)
        a, b = origin[candidates], trajectories[candidates]
        fraction = (face - a[:, 3]) / (b[:, 3] - a[:, 3])
        yz = a[:, 4:6] + fraction[:, None] * (b[:, 4:6] - a[:, 4:6])
        inside = np.linalg.norm(yz - CENTRE[1:], axis=1) <= RADIUS
        # All hits and survivors belong to one push. Keep boundary-time
        # ambiguity of a terminal leg within its push's physical bin.
        time_bin = int((k - 1) * dt)
        bins[time_bin] += np.bincount(b[inside, 1].astype(int), b[inside, 2], minlength=2)
        live = np.bincount(new[:, 1].astype(int), new[:, 2], minlength=2)
        max_abs_accounting_error = max(max_abs_accounting_error,
            float(np.max(np.abs(live + sphere + wall_loss - inventories[0][2:]))),
            float(np.max(np.abs(live - inventories[k][2:]))),
            float(abs(sphere[1] - sphere[0] - states[k][0])))
        old = new
    need(max_abs_accounting_error < 2e-12, "missing charge in the live/collected/exit accounting")
    depletion = []
    for value in bins.T:
        positive = np.flatnonzero(value > 0)
        if positive.size:
            first = int(positive[0])
            depletion.append(next((k for k in range(first + 1, len(value) - 1)
                                   if max(value[k:k+2]) < 0.1 * value[first]), None))
        else:
            depletion.append("no-measured-inflow")
    return dict(net_sphere_charge=float(sphere[1] - sphere[0]), collected_species=sphere.tolist(),
                wall_loss_species=wall_loss.tolist(), first_wall_loss_t=first_wall,
                depletion_first_bin=depletion, first_layer_particle_clearance=margin,
                max_abs_accounting_error=max_abs_accounting_error,
                upstream_number_by_time_bin=bins.tolist())


def spectrum(path):
    run = load_run(path, padded=False)
    n = run[0][2]
    amplitude = []
    energies = []
    for k in range(STEPS + 1):
        field = read_array(path / f"cloud-E-{k}-0.bin").reshape(n, n, n, 3)
        axial = field[..., 0].mean(axis=(0, 1))
        amplitude.append(2 * np.abs(np.fft.rfft(axial)[1:9]) / n)
        energies.append(float(np.mean(np.sum(field * field, axis=-1)) / (8 * np.pi)))
    return dict(peak_by_mode=np.max(amplitude, axis=0).tolist(),
                final_by_mode=amplitude[-1].tolist(), max_E_energy_density=max(energies))


def exposure_end(*arms, dt=DT, pushes=STEPS):
    """Last common physical time preceding outer loss or source depletion."""
    cutoffs = [pushes * dt]
    for arm in arms:
        if arm["first_wall_loss_t"] is not None:
            # A loss is dated at push completion. Exclude the affected push.
            cutoffs.append(arm["first_wall_loss_t"] - dt)
        for start in arm["depletion_first_bin"]:
            if start == "no-measured-inflow":
                return 0.
            if start is not None:
                # Bin [t,t+1) first contains push ending at t+dt.
                cutoffs.append(float(start))
    return min(cutoffs)


def check_field_solves(path, pushes=STEPS):
    """Validate each linked Maxwell exit independently of correction admission.

    Expected settings are the frozen pilot values, in normalized units.
    The receipt gives the production residual of the returned unknown.
    Gauss relocation iterations are a different solve on centre charge.
    """
    lines = (path / "run.log").read_text().splitlines()
    settings = [s.split()[1:] for s in lines if s.startswith("FO_CLOUD_GMRES_SETTINGS_V1 ")]
    need(len(settings) == 1 and list(map(float, settings[0])) == [5e-13, 200, 3],
         "missing or changed Maxwell settings")
    rec = [s.split()[1:] for s in lines if s.startswith("FO_CLOUD_GMRES_V1 ")]
    need(len(rec) == pushes, "missing or duplicate Maxwell solve")
    maximum = 0.
    for expected, row in enumerate(rec, 1):
        need(len(row) == 9 and [int(row[0]), int(row[1])] == [expected, expected - 1]
             and row[-1] == "Converged", "incorrect Maxwell solve receipt")
        tolerance, rhs, residual, ratio = map(float, row[2:6])
        need(np.isfinite([rhs, residual, ratio]).all() and min(rhs, residual, ratio) >= 0
             and tolerance == 5e-13 and ratio <= tolerance
             and (rhs > 0 or residual == ratio == 0), "failed Maxwell residual")
        maximum = max(maximum, ratio)
    return maximum


def admission(path, exposure, dt=DT, pushes=STEPS, stride=1):
    real, eligible_real, eligible_applied = 0, 0, 0
    statuses = Counter()
    events = [line.split()[1:] for line in (path / "run.log").read_text().splitlines()
              if line.startswith("FO_CLOUD_ADMISSION ")]
    need([int(e[0]) for e in events] == list(range(stride, pushes + 1, stride)),
         "missing/duplicate admission event")
    for step, status, request, error, _, _ in events:
        need(np.isfinite([float(request), float(error)]).all() and float(error) >= 0
             and float(request) >= 0, "invalid requested charge or uncertainty")
        active = float(request) > float(error)
        need(active or status != "applied", "applied a numerically unresolved charge request")
        real += active
        statuses[status] += 1
        if int(step) * dt <= exposure:
            eligible_real += active
            eligible_applied += (status == "applied")
    applied = statuses["applied"]
    full = real >= 32 and 2 * applied >= real
    usable = eligible_real >= 32 and 2 * eligible_applied >= eligible_real
    return dict(scheduled=len(events), real=real, applied=applied, statuses=statuses,
                exposure_end=exposure, real_within_exposure=eligible_real,
                applied_within_exposure=eligible_applied,
                admission="PASS" if full and usable else "SKIPPED")


def direction_receipt(path, budget):
    """Reject an unselected algorithm, or an exclusion without its linear certificate.

    A single low-population centre can limit a bounded fit. Its charge stays
    in the requested norm. The event-specific norm comes from the complete
    saved request, restricted to the *original* production active mask.
    Both bounds in the direction record already include numerical margins
    and the sqrt(cell volume) conversion. A direction that passed this
    linear screen still needs the production endpoint and commit gates.
    """
    from fo_gauss_linear_audit import basis, deposit
    from fo_sphere_box_direction import protected

    lines = (path / "run.log").read_text().splitlines()
    config = [dict(word.split("=", 1) for word in line.split()[1:])
              for line in lines if line.startswith("FO_GAUSS_CONFIG_V1 ")]
    need(len(config) == 1, "missing or duplicate bounded correction configuration")
    fixed_numbers = dict(cadence=DT, eta=ETA, gamma=GAMMA, cap=1/64, compatible=0.05,
                         iterations=1024, ratio=0.25, halvings=6, abs_budget=budget,
                         sphere_x=CENTRE[0], sphere_y=CENTRE[1], sphere_z=CENTRE[2],
                         sphere_R=RADIUS)
    need(all(float(config[0][key]) == value for key, value in fixed_numbers.items())
         and all(config[0][key] == value for key, value in
                 dict(mode="constrained", units="NORM", legacy="off", active="unpinned",
                      compatibility="calibrated", body="impact-exclusion").items()),
         "changed charge budget, sphere geometry or correction policy")
    flag = [s for s in lines if s.startswith("FO_GAUSS_DIRECTION_V1 ")]
    need(flag == ["FO_GAUSS_DIRECTION_V1 sphere-box-admm beta_maxdiag=0.001 relaxation=1.6 "
                  "max_iterations=1024 interval=8 requested_fraction=0.70 support=retain-sparse "
                  "work_limit=error"], "incorrect bounded direction selected")
    entries = [dict(item.split("=", 1) for item in s.split()[1:]) for s in lines
               if s.startswith("FO_GAUSS_BOX ")]
    seen = set()
    sparse_history = []
    applications = Counter()
    for row in entries:
        k = int(row["step"])
        need(1 <= k <= STEPS and k not in seen, "duplicate/invalid direction step")
        seen.add(k)
        request = snapshot(path, "gauss-request", k, 32)
        mask = snapshot(path, "gauss-supported", k, 32)
        need(np.all((mask == 1) | (mask == 0)), "invalid active set")
        # An independent after-minus-before centre deposit gives the actual
        # unsupported charge, including refused events with zero motion.
        # The padded cloud is interior; explicitly establish that before
        # using the shared periodic-hat evaluator for this bounded fixture.
        physical = markers(path, k, 4, LENGTH, physical=True)
        final = markers(path, k, 4, LENGTH)
        take = (physical[:, 1] == 0) & ~protected(physical[:, 3:6])
        x, y = physical[take, 3:6], final[take, 3:6]
        q = -physical[take, 2]
        for positions in (x, y):
            need(np.all((positions > H / 2) & (positions < LENGTH - H / 2)),
                 "sparse centre audit requires interior marker support")
        need(np.all((x / H - 0.5) % 1 != 0), "initial centre knot requires one-sided derivative")
        count = np.zeros(mask.size, dtype=int)
        for keys, _, _ in basis(x, 32, H):
            count += np.bincount(keys, minlength=len(mask))
        sparse_rows = (mask == 1) & (count <= 2)
        need(np.count_nonzero(sparse_rows) == int(row["sparse_rows"]),
             "wrong sparse-row count")
        actual = deposit(y, q, 32, H) - deposit(x, q, 32, H)
        sparse_history.append(dict(step=k, rows=int(row["sparse_rows"]),
            signed_request=float(H**3 * np.sum(request[sparse_rows])),
            unsupported=float(H**1.5 * np.linalg.norm((request - actual)[sparse_rows]))))
        cap = min(budget, 0.05 * np.linalg.norm(request[mask == 1]) * H**1.5)
        bound = {key: float(row[key]) for key in ("upper", "full_lower", "inner_lower")}
        need(np.isfinite(list(bound.values())).all() and min(bound.values()) >= 0,
             "invalid primal/dual certificate")
        state = row["status"]
        if state == "feasible":
            need(bound["upper"] < cap and int(row["moved"]) > 0, "unsupported feasible direction")
        elif state == "full-cap-linear-refusal":
            need(bound["full_lower"] > cap, "uncertified full-box refusal")
        elif state == "inner-box-linear-refusal":
            need(bound["inner_lower"] > cap, "uncertified restricted-box refusal")
        else:
            raise ValueError(f"unresolved direction at step {k}: {state}")
        # Charge scatter is called once per ADMM iteration plus one exact
        # residual rebuild at each scored iterate. Charge gather is called
        # once per iteration plus once per evaluated support function.
        # There are five initial global reductions, one for each scatter
        # and support sum, and two extra motion reductions after feasibility.
        it, checks, reductions = [int(row[key]) for key in ("iterations", "checks", "reductions")]
        forward = it + checks
        dual_checks = reductions - 5 - forward - 2 * (state == "feasible")
        need(0 <= dual_checks <= checks and checks > 0, "inconsistent collective counts")
        applications.update(dict(J=forward, JT=it + dual_checks, reductions=reductions, restarts=0))
    early = {int(words[1]) for line in lines if line.startswith("FO_CLOUD_ADMISSION ")
             and (words := line.split())[2] in {"no-active-request", "no-request", "initial-knot"}}
    need(seen and seen == set(range(1, STEPS + 1)) - early,
         "missing direction or unexpected early-return certificate")
    return dict(statuses=Counter(row["status"] for row in entries),
                iterations=sum(int(row["iterations"]) for row in entries),
                operator_counts=applications,
                max_rows=max(int(row["rows"]) for row in entries),
                max_sparse_rows=max(int(row["sparse_rows"]) for row in entries),
                sparse_history=sparse_history)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("stage", choices=["calibrate", "off", "control", "on"])
    args = parser.parse_args()
    if args.stage == "calibrate":
        result = calibrate(args.root)
    elif args.stage == "off":
        result = transport(args.root / "off-101")
    elif args.stage == "control":
        result = {f"{n}-{seed}": spectrum(args.root / f"per-{n}-{seed}")
                  for n in (16, 32) for seed in (101, 203, 307)}
    else:
        path = args.root / "on-101"
        off = args.root / "off-101"
        off_header, *_ = load_run(off, padded=True)
        on_header, *_ = load_run(path, padded=True)
        need(off_header[1] == "native" and on_header[1] == "relocate-box", "wrong paired arms")
        # With distinct rank traversals arrays must be sorted by marker ID.
        # Identical IDs alone cannot certify identical launch velocities.
        need(np.array_equal(markers(off, 0, 4, LENGTH), markers(path, 0, 4, LENGTH)),
             "ON and OFF initial particles differ")
        need(np.array_equal(read_array(off / "cloud-E-0-0.bin"),
                            read_array(path / "cloud-E-0-0.bin")), "initial E differs")
        observed, baseline = transport(path), transport(off)
        exposure = exposure_end(observed, baseline)
        result = dict(on=observed, off=baseline, events=admission(path, exposure),
                      direction=direction_receipt(path, float((args.root / "budget.txt").read_text())),
                      max_returned_maxwell_residual={str(q.name): check_field_solves(q)
                                                     for q in (off, path)})
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
