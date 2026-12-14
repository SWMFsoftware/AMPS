#!/usr/bin/env python3
"""Launch and score the uniform sphere P3 correction cutoff campaign.

The launcher uses the archived launch packets and frozen development budgets.
It changes the runtime policy only. The scorer determines the charge moved
from the actual markers at each accepted endpoint.
"""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from hashlib import sha256
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import time


HERE = Path(__file__).resolve().parent
RANKS = 4
# Keep the event indices from the reviewed cards. Changing a baseline
# commit sequence invalidates the frozen anchors instead of moving them.
CARDS = {
    "a3-4101": ("a3-electrons-and-ions-4101", "0.125", 6),
    "a3-4103": ("a3-electrons-and-ions-4103", "0.125", 6),
    "a4-4101": ("a4-matched-final-4101", "0.0625", 12),
    "a4-4103": ("a4-matched-final-4103", "0.0625", 13),
}


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def digest(path):
    h = sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024**2), b""):
            h.update(block)
    return h.hexdigest()


def manifest(path):
    hashes = {}
    for line in path.read_text().splitlines():
        value, filename = line.split(maxsplit=1)
        require(filename not in hashes, f"duplicate manifest entry {filename}")
        hashes[filename] = value
    return hashes


def verify(path, expected):
    require(expected is not None and digest(path) == expected,
            f"missing or mismatched hash for {path}")


def utc():
    return datetime.now(timezone.utc).isoformat()


def record(path, obj):
    # Use a new filename at each step, so an interrupted run never
    # overwrites its earlier receipt or an immutable science output.
    with path.open("x") as handle:
        json.dump(obj, handle, indent=2, allow_nan=False)
        handle.write("\n")


def setting_text(runtime, off, cutoff):
    if off:
        return "#begin gauss_relocation: ecsim\n  method = off\n#end gauss_relocation\n"
    if cutoff is not None:
        end = "#end gauss_relocation"
        require(runtime.count(end) == 1, "cannot find the frozen settings block")
        return runtime.replace(end, f"  last_correction_event = {cutoff}\n{end}")
    return runtime


def prepare(args):
    binary, archive, output = (getattr(args, key).resolve() for key in
                               ("binary", "archive", "output"))
    require(args.jobs > 0, "parallel jobs must be positive")
    require(binary.is_file() and os.access(binary, os.X_OK), "missing executable")
    packet_hashes = manifest(archive / "packet-sha256")
    result_hashes = manifest(archive / "RESULTS.sha256")
    output.mkdir(parents=True, exist_ok=False)
    frozen_dir = output / "inputs"
    frozen_dir.mkdir()
    exe_hash = digest(binary)
    command_prefix = shlex.split(args.mpi) + ["-n", str(RANKS)]
    cases = {}
    tasks = []
    for name, (archived_name, step, last) in CARDS.items():
        seed = int(name.split("-")[-1])
        archived = archive / archived_name
        verify(archived / "result.json", result_hashes.get(archived_name + "/result.json"))
        calibration = json.loads((archived / "calibration.json").read_text())
        requests = json.loads((archived / "result.json").read_text())["requests"]
        expected_commits = [s["push"] for s in requests if s["refusal_status"] == "applied"]
        dt, stride, pushes = (calibration[key] for key in ("dt", "stride", "pushes"))
        require(dt == float(step) and stride == 1 and pushes * dt == 16,
                f"{name} does not match the reviewed time card")
        require(expected_commits == list(range(1, last + 1)),
                f"{name} does not match the reviewed commit card")
        packet_name = f"bounded-{seed}-dt{step}.txt"
        packet = archive / "packets" / packet_name
        # The historical manifest uses absolute paths. Match its basename
        # within the pinned packet catalogue so a transferred archive works.
        hashes = [v for key, v in packet_hashes.items() if Path(key).name == packet.name]
        require(len(hashes) == 1, f"ambiguous packet {packet_name}")
        verify(packet, hashes[0])
        shutil.copyfile(packet, frozen_dir / packet_name)
        packet = frozen_dir / packet_name
        verify(packet, hashes[0])
        hashes = manifest(archived / "inputs.sha256")
        for key in ("budget.txt", "runtime.in", "calibration.json", "off-predictions.json"):
            verify(archived / key, hashes.get(key))
        runtime = (archived / "runtime.in").read_text()
        require("last_correction_event" not in runtime
                and "movable_species = electrons-and-ions" in runtime
                and "max_cell_fraction = 0.015625" in runtime,
                f"wrong archived settings {name}")
        roles = {"off": None, "on": None, "first": 1, "before-last": last - 1}
        if args.explicit_last or args.refused_control and name == "a3-4101":
            roles["last"] = last
        if args.refused_control and name == "a3-4101":
            # Opportunity last+1 is the first naturally refused correction.
            # Comparing T_(last+1) with T_last is a zero-motion control.
            roles["refused"] = last + 1
        cases[name] = dict(dt=dt, stride=stride, pushes=pushes, last=last,
                           expected_commits=expected_commits, seed=seed,
                           budget=calibration["budget"], eta=calibration["eta"],
                           roles=roles, archive_arm=str(archived))
        for role, cutoff in roles.items():
            path = output / name / role
            path.mkdir(parents=True)
            off = role == "off"
            settings = path / "runtime.in"
            settings.write_text(setting_text(runtime, off, cutoff))
            if not off:
                for key in ("budget.txt", "calibration.json", "off-predictions.json"):
                    shutil.copyfile(archived / key, path / key)
                    verify(path / key, hashes[key])
            command = command_prefix + [str(binary), "--fo-charge-cloud", "sphere",
                "native" if off else "relocate-box", str(packet), str(pushes), "trace",
                "--settings", str(settings)]
            (path / "command.txt").write_text(shlex.join(command) + "\n")
            record(path / "run-inputs.json", dict(
                command=command, binary=str(binary), binary_sha256=exe_hash, seed=seed,
                packet=str(packet), packet_sha256=digest(packet), last_correction_event=cutoff,
                runtime_sha256=digest(settings), mpi_ranks=RANKS, omp_threads=1))
            tasks.append((path, command))
    record(output / "campaign.json", dict(started_utc=utc(), binary=str(binary),
           binary_sha256=exe_hash, source_revision=subprocess.check_output(
               ["git", "rev-parse", "HEAD"], cwd=HERE, text=True).strip(),
           launcher_sha256=digest(Path(__file__)), mpi=args.mpi, cards=cases))
    return tasks


def launch(task):
    path, command = task
    environment = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    started_utc, start = utc(), time.monotonic()
    with (path / "run.log").open("x") as log:
        result = subprocess.run(command, cwd=path, env=environment, stdout=log,
                                stderr=subprocess.STDOUT, check=False)
    (path / "exit.status").write_text(f"{result.returncode}\n")
    record(path / "completion.json", dict(started_utc=started_utc, closed_utc=utc(),
           runtime_seconds=time.monotonic()-start, exit_code=result.returncode))
    # Record all files only after the MPI processes closed them, before any
    # scoring. Closed runs remain readable even when one arm fails.
    files = sorted(p for p in path.rglob("*") if p.is_file())
    with (path / "raw.sha256").open("x") as handle:
        for filename in files:
            handle.write(f"{digest(filename)}  {filename.relative_to(path)}\n")
    print(f"{path.parent.name}/{path.name} exit {result.returncode}", flush=True)
    return result.returncode


# Existing charge-clock scorer uses this tolerance for the independent
# witness in NORM density-volume units. The position/velocity comparison
# uses the existing transport oracle's absolute roundoff envelope.
CHARGE_ROUNDING = 1e-12


def score(output, requested_cards=None):
    import numpy as np

    from fo_cloud_transport import Mesh, ROUND, markers, read_array, read_log
    from fo_gauss_padded_pilot import check_field_solves, exposure_end, snapshot, transport
    from fo_p3_pilot import GAMMA, H, N, V, field_divergence, norm
    from fo_sphere_box_direction import protected

    run = json.loads((output / "campaign.json").read_text())
    require(set(run["cards"]) == set(CARDS), "campaign does not match the reviewed cards")
    mesh = Mesh(N, H, False)

    class Trace:
        """Validated archive of physical and numerical histories, keyed by push."""

        def __init__(self, path, card, role, cutoff):
            self.path = path
            self.off = role == "off"
            self.dt, self.pushes, self.stride = (card[key] for key in ("dt", "pushes", "stride"))
            self.eta = card["eta"]
            self.status = {}
            self.deltas = {}
            self.suppressed = 0
            self.request_uncertainty = {}
            raw = manifest(path / "raw.sha256")
            # Bytes are checked before reading physics. Refuse incomplete
            # manifests, even if the files needed for one lag are present.
            members = {str(p.relative_to(path)) for p in path.rglob("*")
                       if p.is_file() and p != path / "raw.sha256"}
            require(members == raw.keys(), f"{path}: raw manifest coverage mismatch")
            for entry, value in raw.items():
                verify(path / entry, value)
            inp = json.loads((path / "run-inputs.json").read_text())
            require(inp["binary_sha256"] == run["binary_sha256"]
                    and (inp["seed"], inp["mpi_ranks"], inp["omp_threads"])
                        == (card["seed"], RANKS, 1)
                    and inp["last_correction_event"] == cutoff,
                    f"{path}: invalid launch receipt")
            verify(path / "runtime.in", inp["runtime_sha256"])
            verify(Path(inp["packet"]), inp["packet_sha256"])
            verify(Path(inp["binary"]), inp["binary_sha256"])
            require((path / "exit.status").read_text().strip() == "0",
                    f"{path}: linked execution failed")
            self.lines = (path / "run.log").read_text().splitlines()
            self.validate_cutoff(cutoff)
            self.header, _, _, self.hits = read_log(path / "run.log", padded=True)
            mode = "native" if self.off else "relocate-box"
            require(self.header[:5] == ("sphere", mode, N, H, self.dt)
                    and self.header[-2:] == (self.pushes, RANKS),
                    f"{path}: wrong geometry, mesh or physical clock")
            self.maxwell = check_field_solves(path, self.pushes)
            self.transport = transport(path, self.dt, self.pushes, RANKS, None)
            self.check_history(card, cutoff)

        def rows(self, prefix):
            return [line.split()[1:] for line in self.lines if line.startswith(prefix + " ")]

        def values(self, prefix):
            rows = self.rows(prefix)
            require(len(rows) == 1, f"{self.path}: missing or duplicate {prefix} receipt")
            return dict(word.split("=", 1) for word in rows[0])

        def validate_cutoff(self, expected):
            # The case prescribes the value independently of the input
            # file and driver. A valid m+1 can suppress zero extra moves
            # when the next attempt refuses. The receipt still catches it.
            actual = self.values("FO_CLOUD_CUTOFF_V1")
            stride = 0 if self.off else self.stride
            first = (expected + 1) * stride if expected is not None else 0
            if first > self.pushes:
                first = 0
            want = dict(last_correction_event=str(expected or 0), stride=str(stride),
                        first_suppressed_push=str(first))
            require(actual == want, f"{self.path}: wrong effective cutoff {actual}, expected {want}")
            return first

        def density(self, name, k):
            return snapshot(self.path, name, k, N)

        def field(self, name, k):
            return read_array(self.path / f"cloud-{name}-{k}-0.bin")

        def particles(self, k, pre=False):
            return markers(self.path, k, RANKS, N * H, physical=pre and not self.off)

        def charge_parts(self, k, phase="final"):
            return [self.density(f"{phase}-{slot}", k) for slot in ("plasma", "retained")]

        def residual(self, k):
            # E_k and the most recent charge bracket the staggered field
            # sample. Undo only the current correction's charge increment
            # in the stored final density, so the result is always r_k^-.
            a = field_divergence(self.path, k, mesh)
            old = self.density("rho", k - 1)
            current = self.density("rho", k)
            if k in self.deltas:
                current = current - self.deltas[k]
            charge = -((1 - GAMMA)*old + GAMMA*current)
            return a, charge

        def check_history(self, card, cutoff):
            if self.off:
                require(not self.rows("FO_CLOUD_ADMISSION") and
                        not self.rows("FO_CLOUD_HISTORY_V1"), f"{self.path}: relocation active in OFF")
                return
            config = self.values("FO_CLOUD_RELOCATION_V1")
            require(config["movable"] == "electrons-and-ions" and int(config["passes"]) == 1,
                    f"{self.path}: relocation receipt differs from the joint one-pass policy")
            policy = self.values("FO_GAUSS_CONFIG_V1")
            expected = dict(eta=self.eta, gamma=GAMMA, cadence=self.dt * self.stride,
                            cap=1 / 64, compatible=.05, iterations=1024,
                            abs_budget=card["budget"])
            require(all(float(policy[key]) == value for key, value in expected.items())
                    and policy["units"] == "NORM" and policy["legacy"] == "off",
                    f"{self.path}: correction receipt differs from the frozen policy")
            history = self.rows("FO_CLOUD_HISTORY_V1")
            require(history == [[f"push={k}", f"scheduled={int(k % self.stride == 0)}"]
                                for k in range(1, self.pushes + 1)],
                    f"{self.path}: missing or misaligned history rotation")
            rows = self.rows("FO_CLOUD_ADMISSION")
            require([int(r[0]) for r in rows] == list(range(self.stride, self.pushes+1, self.stride)),
                    f"{self.path}: missing, extra or duplicate opportunity")
            self.status = {int(row[0]): row[1] for row in rows}
            self.request_uncertainty = {int(row[0]): float(row[3]) for row in rows}
            suppressed_pushes = [k for k, status in self.status.items() if status == "cutoff-suppressed"]
            first = self.validate_cutoff(cutoff)
            expected_suppressed = list(range(first, self.pushes + 1, self.stride)) if first else []
            events = [dict(word.split("=", 1) for word in row)
                      for row in self.rows("FO_GAUSS_EVENT")]
            require([(int(event["step"]), event["status"]) for event in events]
                    == list(self.status.items()), f"{self.path}: inconsistent solver and cloud event receipts")
            require(suppressed_pushes == expected_suppressed and
                    all(float(row[4]) == 0 and int(row[5]) == 0 for row in rows
                        if row[1] == "cutoff-suppressed") and
                    all(float(event["iterations"]) == float(event["scale"]) == float(event["post"]) == 0
                        for event in events if event["status"] == "cutoff-suppressed"),
                    f"{self.path}: pending direction work or wrong actual cutoff")
            self.suppressed = len(suppressed_pushes)
            commits = [k for k, status in self.status.items() if status == "applied"]
            expected_commits = [k for k in card["expected_commits"]
                                if cutoff is None or k <= cutoff * self.stride]
            require(commits == expected_commits, f"{self.path}: archived commit sequence changed")
            previous = self.charge_parts(0)
            for k in range(1, self.pushes + 1):
                old, final = self.charge_parts(k, "old"), self.charge_parts(k)
                require(all(np.array_equal(a, b) for a, b in zip(old, previous)),
                        f"{self.path}: stale charge history at push {k}")
                require(norm(sum(final) - self.density("rho", k)) <= CHARGE_ROUNDING,
                        f"{self.path}: total charge witness mismatch at push {k}")
                pre, post = self.particles(k, pre=True), self.particles(k)
                require(np.array_equal(pre[:, :3], post[:, :3]) and
                        np.array_equal(pre[:, 6:], post[:, 6:]),
                        f"{self.path}: relocation changed marker attributes at push {k}")
                motion = post[:, 3:6] - pre[:, 3:6]
                changed = np.any(motion != 0)
                require(changed == (k in commits), f"{self.path}: unexpected re-deposit at push {k}")
                if changed:
                    require(np.max(np.abs(motion)) <= H/64 + ROUND,
                            f"{self.path}: displacement cap exceeded at push {k}")
                    require(not np.any(protected(pre[np.any(motion != 0, axis=1), 3:6])),
                            f"{self.path}: protected support moved at push {k}")
                    deposits = []
                    # Centre CIC deposits signed represented charge into
                    # actual cell volume. The surface store is identical
                    # on both sides of a numerical move.
                    for records in (pre, post):
                        sp = records[:, 1].astype(int)
                        deposit = mesh.scatter(records[:, 3:6], records[:, 2], sp, True)
                        deposits.append((deposit[1] - deposit[0]) / V)
                    require(norm(deposits[1] - final[0]) <= CHARGE_ROUNDING,
                            f"{self.path}: independent endpoint deposit mismatch at push {k}")
                    self.deltas[k] = deposits[1] - deposits[0]
                previous = final
            for k in self.status:
                a, charge = self.residual(k)
                b = (self.eta / GAMMA) * (a + charge)
                require(norm(b - self.density("gauss-request", k)) <= CHARGE_ROUNDING,
                        f"{self.path}: request clock mismatch at push {k}")

    def pairs_match(a, b, end, before_move=False, allow_suppression=False):
        """Compare histories through a post-move or pre-move endpoint."""
        maximum = {}
        require(a.header[:1] + a.header[2:] == b.header[:1] + b.header[2:],
                f"unmatched trace layouts for {a.path} and {b.path}")

        def compare(k, key, x, y, tol, norm_function=None):
            require(x.shape == y.shape, f"prefix shape {key} differs at push {k}")
            error = norm_function(x - y) if norm_function else float(np.max(np.abs(x-y), initial=0))
            maximum[key] = max(error, maximum.get(key, 0.))
            require(error <= tol, f"{a.path} {b.path}: prefix {key} at push {k} differs by {error:g}")

        for k in range(end + 1):
            is_anchor = before_move and k == end
            p, q = a.particles(k, pre=is_anchor), b.particles(k, pre=is_anchor)
            require(np.array_equal(p[:, :3], q[:, :3]), f"prefix marker IDs or weights differ at push {k}")
            compare(k, "particles", p[:, 3:], q[:, 3:], ROUND)
            x, y = (np.array(t.hits.get(k, ())).reshape(-1, 10) for t in (a, b))
            x, y = x[x[:, 0].argsort()], y[y[:, 0].argsort()]
            require(np.array_equal(x[:, [0, 1, 2, 9]], y[:, [0, 1, 2, 9]]),
                    f"prefix contact IDs/weights differ at push {k}")
            compare(k, "contacts", x[:, 3:9], y[:, 3:9], ROUND)
            for field in ("E", "J") if k else ("E",):
                compare(k, field, a.field(field, k), b.field(field, k), ROUND)
            if not is_anchor:
                compare(k, "rho", a.density("rho", k), b.density("rho", k), CHARGE_ROUNDING, norm)
            if not a.off and not b.off:
                if not is_anchor:
                    left_status, right_status = a.status.get(k), b.status.get(k)
                    statuses = {left_status, right_status}
                    same_motion = (allow_suppression and "cutoff-suppressed" in statuses
                                   and "applied" not in statuses and None not in statuses)
                    require(left_status == right_status or same_motion,
                            f"commit or refusal history differs at push {k}")
                phases = ([] if is_anchor else ["final"]) + (["old"] if k else [])
                for phase in phases:
                    for index, (x, y) in enumerate(zip(a.charge_parts(k, phase), b.charge_parts(k, phase))):
                        compare(k, f"{phase}-{index}", x, y, CHARGE_ROUNDING, norm)
                if k in a.status:
                    compare(k, "request", a.density("gauss-request", k),
                            b.density("gauss-request", k), CHARGE_ROUNDING, norm)
                    require(np.array_equal(a.density("gauss-supported", k), b.density("gauss-supported", k)),
                            f"prefix support differs at push {k}")
            if is_anchor and k:
                af, aq = a.residual(k)
                bf, bq = b.residual(k)
                compare(k, "pre-charge", aq, bq, CHARGE_ROUNDING, norm)
                compare(k, "pre-residual", af + aq, bf + bq, CHARGE_ROUNDING, norm)
        return maximum

    def project(a, b, k, direction, resolution, cutoff_time):
        fa, qa = a.residual(k)
        fb, qb = b.residual(k)
        fd, qd = fa - fb, qa - qb
        row = dict(push=k, time=k*a.dt, supplied=k*a.dt <= cutoff_time,
                   direction_norm=norm(direction), residual_norm=norm(fd+qd),
                   field_norm=norm(fd), charge_norm=norm(qd))
        if row["direction_norm"] <= resolution:
            return dict(row, status="SKIPPED", reason="unresolved deposited direction",
                        field=None, charge=None, persistence=None)
        # Volume weighting cancels in this ratio because the fixture's
        # cells all have the same volume. Report signed components and
        # retain overshoots. These are projections, not fractions of
        # surviving markers or proof of a monotonic decay.
        denominator = direction @ direction
        field = -float(fd @ direction / denominator)
        charge = -float(qd @ direction / denominator)
        return dict(row, status="MEASURED" if row["supplied"] else "POST-SUPPLY",
                    field=field, charge=charge, persistence=field+charge)

    def examine(anchor, m, previous, prefix_end, full, off, supplied):
        single = anchor.deltas.get(prefix_end, np.zeros(N**3))
        cumulative = sum(anchor.deltas.values(), np.zeros(N**3))
        resolution = anchor.request_uncertainty[prefix_end] * GAMMA / anchor.eta
        # Also account for the independently computed deposit envelope.
        resolution = max(CHARGE_ROUNDING, resolution)
        lags = set((1, 8, 16, 32))
        lags.update(round(t / anchor.dt) for t in (1, 2, 4))
        rows = []
        for lag in sorted(lags):
            k = prefix_end + lag
            row = dict(event=m, anchor_push=prefix_end, lag_pushes=lag, elapsed_time=lag*anchor.dt)
            if k > anchor.pushes:
                rows.append(dict(row, status="SKIPPED", reason="lag past final push"))
                continue
            row["single"] = project(anchor, previous, k, single, resolution, supplied)
            row["prefix"] = project(anchor, off, k, cumulative, resolution, supplied)
            af, aq = anchor.residual(k)
            ff, fq = full.residual(k)
            row["later_interventions_residual_norm"] = norm(ff + fq - af - aq)
            rows.append(row)
        return rows

    results = {}
    selected_cards = set(requested_cards or CARDS)
    for name, card in run["cards"].items():
        if name not in selected_cards:
            continue
        archive_name, dt, last_event = CARDS[name]
        require(Path(card["archive_arm"]).name == archive_name
                and card["dt"] == float(dt) and card["last"] == last_event
                and card["expected_commits"] == list(range(1, last_event + 1))
                and card["roles"]["first"] == 1 and card["roles"]["before-last"] == last_event - 1,
                f"{name}: frozen settings in campaign card changed")
        arm = {role: Trace(output / name / role, card, role, cutoff)
               for role, cutoff in card["roles"].items()}
        off, on, first, before = (arm[role] for role in ("off", "on", "first", "before-last"))
        last = arm.get("last", on)
        event, stride = card["last"], card["stride"]
        nominal, anchor1 = event * stride, stride
        supplied = exposure_end(*(a.transport for a in arm.values()), dt=card["dt"], pushes=card["pushes"])
        archived_on = Path(card["archive_arm"])
        archived_off = archived_on.parent / f"off-{card['seed']}-dt{dt}"
        archive_difference = {}
        for role, trace, reference in (("on", on, archived_on), ("off", off, archived_off)):
            if reference.is_dir():
                # Retrospective consistency check in h div(E) units.
                # Only current same-build, hash-verified prefixes are used
                # for attribution and the old working-tree run may differ
                # by ordinary relink roundoff (as established by A0).
                archive_difference[role] = max(float(np.max(np.abs(
                    trace.density("G", k) - snapshot(reference, "G", k, N))))
                    for k in range(1, card["pushes"] + 1))
        # Deliberately ask a real, valid T_(L-1) receipt to satisfy T_L.
        # This exercises the off-by-one check without modifying the input,
        # log or raw manifest.
        try:
            before.validate_cutoff(event)
        except ValueError as error:
            require("wrong effective cutoff" in str(error), str(error))
        else:
            raise ValueError(f"{name}: scorer accepted the valid but wrong cutoff")
        comparisons = {
            "first_vs_on_through_commit": pairs_match(first, on, anchor1),
            "before_last_vs_on_through_cut": pairs_match(before, on, nominal-stride),
            "off_vs_first_before_anchor": pairs_match(off, first, anchor1, before_move=True),
            "before_last_vs_last_before_anchor": pairs_match(before, last, nominal, before_move=True),
        }
        if last is not on:
            comparisons["explicit_last_vs_on"] = pairs_match(last, on, card["pushes"],
                                                             allow_suppression=True)
        # With no accepted move after L, the unconstrained T_L reuses
        # full ON. Runtime verifies no accepted displacement or clock
        # mutation on those pushes. The explicit-L control independently
        # compares a true cutoff against continuing unsuccessful trials.
        first_lag = examine(first, 1, off, anchor1, on, off, supplied)
        last_lag = examine(last, event, before, nominal, on, off, supplied)
        require(all(row["single"]["status"] != "SKIPPED" for row in (first_lag[0], last_lag[0])),
                f"{name}: frozen commit unresolved")
        zero_control = None
        if "refused" in arm:
            refused = arm["refused"]
            k = nominal + stride
            require(refused.status[k] != "applied", f"{name}: refused anchor made a move")
            comparisons["refused_anchor_vs_last_before_anchor"] = pairs_match(refused, last, k, before_move=True)
            comparisons["refused_anchor_vs_last_through_tail"] = pairs_match(
                refused, last, card["pushes"], allow_suppression=True)
            af, aq = refused.residual(k+1)
            bf, bq = last.residual(k+1)
            control = project(refused, last, k + 1, np.zeros(N**3), CHARGE_ROUNDING, supplied)
            require(control["persistence"] is None and norm(af+aq-bf-bq) <= CHARGE_ROUNDING,
                    f"{name}: zero-motion control failed")
            zero_control = dict(**control, intended_result="unresolved direction",
                                real_verdict=refused.status[k])
        results[name] = dict(status="PASS", supply_time=supplied, dt=card["dt"],
            archive_max_absolute_G_difference=archive_difference,
            last_role="last" if last is not on else "on with zero later moves",
            cutoff_receipt_control="PASS", comparisons=comparisons,
            arms={role: dict(maxwell_peak=a.maxwell, commits=list(a.deltas), suppressed=a.suppressed)
                  for role, a in arm.items()},
            first_event=first_lag, last_event=last_lag, refused_anchor_control=zero_control,
            single_event_sample_statuses=dict(Counter(
                (row.get("single", row)["status"] for row in first_lag + last_lag))))
        print(f"{name}: cutoff and paired prefix checks pass", flush=True, file=sys.stderr)
    return dict(status="PASS", scope="uniform development persistence", symbol_units="Gaussian NORM",
                checkout_revision_at_launch=run["source_revision"],
                scorer_sha256=digest(Path(__file__)),
                cards_unscored=sorted(set(CARDS) - selected_cards), cards=results)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="action", required=True)
    for action in ("run", "prepare"):
        run = sub.add_parser(action, help="prepare the immutable cards and their inputs")
        run.add_argument("--archive", type=Path, required=True)
        run.add_argument("--binary", type=Path, required=True)
        run.add_argument("--output", type=Path, required=True)
        run.add_argument("--jobs", type=int, default=2)
        run.add_argument("--mpi", default="mpiexec", help="MPI launcher and options")
        run.add_argument("--explicit-last", action="store_true",
                         help="run T_L directly for every card")
        run.add_argument("--refused-control", action="store_true",
                         help="run the zero-motion refused anchor on a3-4101")
    scoring = sub.add_parser("score", help="validate and score existing raw evidence")
    scoring.add_argument("--output", type=Path, required=True)
    scoring.add_argument("--result", type=Path, help="write JSON to a new file")
    scoring.add_argument("--case", action="append", choices=CARDS,
                         help="score a completed subset while other cards run")
    args = ap.parse_args()
    if args.action == "score":
        report = score(args.output.resolve(), args.case)
        if args.result is not None:
            record(args.result, report)
        else:
            print(json.dumps(report, indent=2, allow_nan=False))
    else:
        tasks = prepare(args)
        print(f"Prepared {len(tasks)} runs under {args.output.resolve()}", flush=True)
        if args.action == "run":
            with ThreadPoolExecutor(max_workers=args.jobs) as pool:
                codes = list(pool.map(launch, tasks))
            require(not any(codes), "one or more linked histories failed")


if __name__ == "__main__":
    main()
