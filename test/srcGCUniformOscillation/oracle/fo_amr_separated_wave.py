"""Screen, freeze and propagate the finer fixed-interface vacuum packet.

Units are normalized with c=1. The oblique selection only opens uniform
records. Mixed propagation requires the immutable selection and its inputs.
"""

import argparse
from dataclasses import asdict, dataclass, replace
from datetime import datetime, timezone
from hashlib import sha256
from pathlib import Path
import json

import numpy as np

from fo_amr_vacuum_wave import CENTER, Geometry, Maxwell, Packet, STEPS_PER_TIME, fresh, write_json


@dataclass(frozen=True)
class Setup:
    angle: str
    sigma: float
    length: int = 20
    first: int = 10
    far: int = 18
    up: float = 6 + 1 / 32
    down: float = 12 + 1 / 32
    end_time: int = 15

    def domain(self, variant):
        if variant == "primary":
            return self
        if variant == "period":
            return replace(self, length=self.length + 8)
        if variant == "far":
            return replace(self, length=self.length + 8, far=self.far + 4)
        raise ValueError(variant)

    def packet(self):
        return Packet(self.angle, self.length, self.sigma)

    def windows(self, t):
        return self.packet().windows(t, self.up, self.down, self.first)


SETUPS = {"normal": Setup("normal", .75, up=7 + 1 / 32),
          "A": Setup("oblique", 1.), "B": Setup("oblique", 1.25),
          "C": Setup("oblique", 1.1, 32, 14, 26, 7 + 1 / 32, 16 + 1 / 32, 25)}
DOMAINS = ("primary", "period", "far")
WIDTHS = (8, 16)
UNIFORM = (8, 16, 32)
SCREEN_LIMIT = .001


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_text())


def stamp():
    return datetime.now(timezone.utc).isoformat()


def case_dir(root, name, domain):
    return root / name / domain


def case_path(root, name, domain, arm, n, steps=None):
    stem = f"{arm}-{n}-{SETUPS[name].angle}"
    filename = f"{stem}-{steps}.npz" if steps else f"{stem}.json"
    return case_dir(root, name, domain) / filename


def analytic_screen(root, name):
    setup = SETUPS[name]
    packet = setup.packet()
    longer = setup.domain("period").packet()
    # This longer-period Fourier sum lifts the specular return path before
    # evaluating its envelope. It is a continuum control, separate from the
    # directly evolved, two-domain numerical perturbations.
    lifted = Packet(setup.angle, 100, setup.sigma)
    windows = ((setup.up, setup.up - CENTER, 1.8), (setup.up, 2 * setup.first - setup.up - CENTER, 2.),
               (setup.down, setup.down - CENTER, 2.))
    results = []
    for x, distance, half in windows:
        t0, t1 = (distance - half) / packet.vx, (distance + half) / packet.vx
        t = np.linspace(t0, t1, int(np.ceil((t1 - t0) * 512)) + 1)
        direct = packet.analytic(x, t)
        diff = direct - longer.analytic(x, t)
        virtual = lifted.analytic(2 * setup.far - x, t)
        # For a complex vector the supremum of the linear interpolant's
        # norm is at an endpoint. The interpolation remainder is bounded
        # by max |f''| dt^2/8; use the absolute modal second moments.
        factor = (t[1] - t[0])**2 / 8
        second = np.dot(packet.amplitude, packet.w**2)
        extra = np.dot(longer.amplitude, longer.w**2)
        lifted_second = np.dot(lifted.amplitude, lifted.w**2)
        results.append(dict(window=[t0, t1], sampled_peak=float(max(abs(direct))),
                            direct_bound=float(max(abs(direct)) + factor * second),
                            period_change_bound=float(max(abs(diff)) + factor * (second + extra)),
                            far_image_bound=float(max(abs(virtual)) + factor * lifted_second),
                            wrap_path=x + setup.length - CENTER, far_path=2 * setup.far - x - CENTER))
    denom = results[0]["sampled_peak"]
    worst = max(results[1]["direct_bound"], *(v[k] for v in results for k in
                                              ("period_change_bound", "far_image_bound"))) / denom
    separated = (all(0 <= v["window"][0] < v["window"][1] <= setup.end_time for v in results) and
                 results[0]["window"][1] < results[1]["window"][0])
    path = root / name / "analytic.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    write_json(path, {"setup": asdict(setup), "limits": SCREEN_LIMIT, "time_utc": stamp(),
                      "windows_incident_return_transmitted": results, "normalized_upper_bound": worst,
                      "contained_and_separated": separated, "admitted": bool(separated and worst <= SCREEN_LIMIT)})
    return read(path)


def require_prior_rejections(root, candidate):
    for name in ("A", "B", "C"):
        if name == candidate:
            break
        analytic = read(root / name / "analytic.json")
        if analytic["admitted"] and read(root / name / "uniform-screen.json")["admitted"]:
            raise ValueError(f"Previous candidate {name} passed; later candidates cannot be selected")


def uniform_screen(root, name):
    require_prior_rejections(root, name)
    setup = SETUPS[name]
    analytic_path = root / name / "analytic.json"
    if not read(analytic_path)["admitted"]:
        raise ValueError("The analytic background failed")
    hashes = {str(analytic_path.relative_to(root)): digest(analytic_path), "card.md": digest(root / "card.md")}
    raw = {}
    for n in UNIFORM:
        meta = case_path(root, name, "primary", "uniform", n)
        hashes[str(meta.relative_to(root))] = digest(meta)
        for steps in STEPS_PER_TIME:
            path = case_path(root, name, "primary", "uniform", n, steps)
            hashes[str(path.relative_to(root))] = digest(path)
            with np.load(path) as z:
                t, fields = z["time"], z["fields"][:, 0, :]
            if not np.array_equal(t, np.arange(steps * setup.end_time + 1) * (1 / steps)):
                raise ValueError(path)
            inc, ret, _ = setup.windows(t)
            ratios = np.max(abs(fields[ret]), axis=0) / np.max(abs(fields[inc]), axis=0)
            if not np.isfinite(ratios).all():
                raise ValueError(path)
            raw[f"{n}-{steps}"] = dict(zip(("TE", "TM"), map(float, ratios)))
    maximum = max(v for row in raw.values() for v in row.values())
    before_mixed = all(not any(d.glob("mixed-*")) for d in (root / name).iterdir() if d.is_dir())
    if not before_mixed:
        raise ValueError("Selection must precede mixed output")
    receipt = {"name": name, "setup": asdict(setup), "hashes": hashes, "mixed_records_present": False,
               "time_utc": stamp(), "backgrounds": raw, "max_background": maximum,
               "admitted": maximum <= SCREEN_LIMIT}
    screen_path = root / name / "uniform-screen.json"
    write_json(screen_path, receipt)
    if receipt["admitted"]:
        hashes = dict(hashes, **{str(screen_path.relative_to(root)): digest(screen_path)})
        source = Path(__file__).resolve().parent
        code = {s: digest(source / s) for s in ("fo_amr_separated_wave.py", "fo_amr_vacuum_wave.py",
                                                "fo_amr_cochain_transfer.py")}
        write_json(root / "oblique-lock.json", {"name": name, "setup": asdict(setup), "time_utc": stamp(),
                   "hashes": hashes, "source_hashes": code, "mixed_records_present": False})
    return receipt


def verify_lock(root, name):
    lock = read(root / "oblique-lock.json")
    if lock["name"] != name or lock["setup"] != asdict(SETUPS[name]):
        raise ValueError("Mixed run does not match frozen setup")
    if any(digest(root / name) != expected for name, expected in lock["hashes"].items()):
        raise ValueError("Changed source data for selection")
    source = Path(__file__).resolve().parent
    if any(digest(source / name) != expected for name, expected in lock["source_hashes"].items()):
        raise ValueError("Changed wave or selection code")
    return digest(root / "oblique-lock.json")


def run_arm(root, name, domain, arm, n):
    setup = SETUPS[name].domain(domain)
    if (arm == "mixed" and n not in WIDTHS) or (arm == "uniform" and (n not in UNIFORM or domain != "primary")):
        raise ValueError("Unregistered mesh")
    lock = None
    if name != "normal":
        if arm == "mixed":
            lock = verify_lock(root, name)
        elif not read(root / name / "analytic.json")["admitted"]:
            raise ValueError("Unscreened analytical reference")
    output = case_dir(root, name, domain)
    output.mkdir(parents=True, exist_ok=True)
    start = stamp()
    geom = Geometry(arm, n, setup.length, setup.first, setup.far)
    model = Maxwell(geom, setup.packet(), (setup.up, setup.down))
    write_json(case_path(root, name, domain, arm, n), {
        "topology": model.topology, "diagnostic_faults": model.diagnostic_faults(),
        "degrees": [len(t[1]) for t in model.trace], "leaves": len(geom.leaves),
        "setup": asdict(setup), "start_utc": start, "selection_sha256": lock})
    for steps in STEPS_PER_TIME:
        path = fresh(case_path(root, name, domain, arm, n, steps))
        print(f"Writing {path}", flush=True)
        model.advance(steps, path, setup.end_time)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    sub = parser.add_subparsers(dest="mode", required=True)
    for command in ("analytic", "select", "run"):
        child = sub.add_parser(command)
        child.add_argument("setup", choices=SETUPS)
        if command == "run":
            child.add_argument("domain", choices=DOMAINS)
            child.add_argument("arm", choices=("uniform", "mixed"))
            child.add_argument("n", type=int)
    a = parser.parse_args()
    if a.mode == "analytic":
        print(analytic_screen(a.root, a.setup))
    elif a.mode == "select":
        print(uniform_screen(a.root, a.setup))
    else:
        run_arm(a.root, a.setup, a.domain, a.arm, a.n)
