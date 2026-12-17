"""Identify and assess individual compressions in the radial piston experiment."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
import csv
from dataclasses import asdict, dataclass, replace
from hashlib import sha256
from itertools import groupby
import json
import math
from pathlib import Path
from tempfile import NamedTemporaryFile

from shock_state_readback import STENCILS, State, UnsupportedShock, balance, local_limits


# Match the fixed artificial-pressure ratio used by the spherical piston
# experiment. This detects a viscous compression region, including resolved
# compressive waves. Fast-shock classification is computed separately.
DETECTION_THRESHOLD = 0.02
PERMEABILITY_SI = 1.25663706212e-6
# These deliberately broad tracking bounds are acceleration-independent
# trial values in the heliocentric frame. Require a unique association
# under both. Changing the limit can alter an apparent track at a split.
TRACK_SPEED_LIMITS_M_S = (4.0e6, 6.0e6)
# This screen describes the conditional discontinuity readback. It is
# looser than the independent analytic tests, which require roundoff-scale
# flux closure. It does not set a physical event-admission tolerance.
FLUX_RESIDUAL_LIMIT = 0.05
FLUX_RESIDUALS = (
    "mass_flux_relative_jump", "normal_momentum_flux_relative_jump",
    "energy_flux_relative_jump", "normal_field_relative_jump",
)
CELL_INT = ("cell",)
CELL_FLOAT = ("left_m", "right_m", "center_m", "rho_kg_m3", "u_m_s",
              "pressure_pa", "radial_b_t", "artificial_pressure_pa", "total_pressure_pa")
ZONE_INT = ("zone", "first_cell", "last_cell")
ZONE_FLOAT = ("radius_m", "q_over_p_max")


@dataclass(frozen=True)
class Zone:
    """A connected set of viscously compressed radial cells on one cut."""

    index: int
    first_cell: int
    last_cell: int
    radius_m: float
    q_over_p_max: float
    left_m: float
    right_m: float


def verified_zones(profile, exported):
    """Check all exported regions against the underlying Q/P cell data."""
    quotients = []
    last = None
    for i, row in enumerate(profile):
        left, center, right = row["left_m"], row["center_m"], row["right_m"]
        if (row["cell"] != i or not 0 < left < center < right or
                (last is not None and left != last) or
                min(row["rho_kg_m3"], row["pressure_pa"], row["total_pressure_pa"]) <= 0 or
                row["artificial_pressure_pa"] < 0 or
                not all(math.isfinite(row[k]) for k in CELL_FLOAT)):
            raise ValueError("invalid cell order, geometry or thermodynamic state")
        last = right
        quotients.append(row["artificial_pressure_pa"]/row["total_pressure_pa"])
    found = []
    for active, indices in groupby(range(len(quotients)),
                                   lambda i: quotients[i] > DETECTION_THRESHOLD):
        if not active:
            continue
        cells = list(indices)
        # The detector centroid uses artificial pressure weights, not mass
        # or cell count. Validate it against the actual C++ export within
        # rounding tolerance, without assigning identities across cuts.
        weight = math.fsum(profile[i]["artificial_pressure_pa"] for i in cells)
        centroid = math.fsum(profile[i]["artificial_pressure_pa"]*profile[i]["center_m"]
                            for i in cells)/weight
        found.append(Zone(len(found), cells[0], cells[-1], centroid,
                          max(quotients[i] for i in cells),
                          profile[cells[0]]["left_m"], profile[cells[-1]]["right_m"]))
    if len(found) != len(exported):
        raise ValueError("zone export omitted or added a detected compression")
    for zone, row in zip(found, exported):
        indices = zone.index, zone.first_cell, zone.last_cell
        if (indices != tuple(row[k] for k in ZONE_INT) or
                not math.isclose(zone.radius_m, row["radius_m"], rel_tol=3.e-14) or
                not math.isclose(zone.q_over_p_max, row["q_over_p_max"], rel_tol=3.e-14)):
            raise ValueError("zone bounds, centroid or pressure ratio differ from cell data")
    return found


def match_cuts(previous, current, duration_s, cadence_s):
    """Accept only mutually unique links within both trial speeds."""
    # Subtracting elapsed epochs can lose more precision than one ULP
    # of the cadence. The nanosecond allowance only covers serialization.
    if not 0. < duration_s <= cadence_s + 1.e-9:
        return {}, {}
    incoming = defaultdict(list)
    outgoing = defaultdict(list)
    narrow, wide = TRACK_SPEED_LIMITS_M_S
    for left in previous:
        for right in current:
            # Compare the closest edges of the two finite Q/P zones. A
            # centroid alone can move across a narrowing region without
            # the surface making the same radial displacement.
            distance = max(0., left.left_m-right.right_m, right.left_m-left.right_m)
            if distance <= wide*duration_s:
                incoming[right.index].append((left.index, distance))
                outgoing[left.index].append(right.index)
    matched = {}
    for new, links in incoming.items():
        if len(links) == 1:
            old, distance = links[0]
            if len(outgoing[old]) == 1 and distance <= narrow*duration_s:
                matched[new] = old
    return matched, {new: [old for old, _ in links] for new, links in incoming.items()}


def track_speed(samples, index):
    """Use a three-cut derivative and record the two independent secants."""
    if len(samples) < 3:
        raise UnsupportedShock("fewer_than_three_associated_cuts")
    start = max(0, min(index-1, len(samples)-3))
    (t0, r0), (t1, r1), (t2, r2) = samples[start:start+3]
    left_dt, right_dt = t1-t0, t2-t1
    if min(left_dt, right_dt) <= 0.:
        raise UnsupportedShock("nonmonotone_track_clock")
    left, right = (r1-r0)/left_dt, (r2-r1)/right_dt
    atm = samples[index][0]-t0
    speed = left+(right-left)/(t2-t0)*(2*atm-left_dt)
    return speed, (left, right)


def analyse_cut(profile, zones, i):
    """Read both limits before associating a compression across time."""
    zone = zones[i]
    # Crop at both neighbours so a one-sided extrapolation cannot sample
    # the interior or the far side of any other Q/P region.
    start = zones[i-1].last_cell+1 if i > 0 else 0
    stop = zones[i+1].first_cell if i+1 < len(zones) else len(profile)
    reach = max(gap+width for gap, width in STENCILS.values())
    start, stop = max(start, zone.first_cell-reach), min(stop, zone.last_cell+1+reach)
    rows = [
        {"left_face_m": row["left_m"], "right_face_m": row["right_m"], "center_m": row["center_m"],
         "rho_kg_m3": row["rho_kg_m3"], "pressure_pa": row["pressure_pa"],
         "velocity_m_s": row["u_m_s"], "br_t": row["radial_b_t"],
         "region": ("interior" if index < zone.first_cell else
                    "ahead" if index > zone.last_cell else "compression")}
        for index, row in enumerate(profile[start:stop], start)
    ]
    limits = {}
    for stencil in STENCILS:
        try:
            (outer, outer_scatter), (inner, inner_scatter) = local_limits(rows, zone.radius_m, stencil)
            limits[stencil] = {"states": {"inner": asdict(inner), "outer": asdict(outer)},
                               "max_fit_scatter": {"inner": inner_scatter, "outer": outer_scatter}}
        except UnsupportedShock as err:
            limits[stencil] = {"reason": str(err)}
    return limits


def compare_states(inner, outer, speed, gamma):
    """Orient parallel shock-frame velocities and evaluate the discontinuity."""
    wi, wo = speed-inner.velocity, speed-outer.velocity
    if min(wi, wo) > 0.:
        up, down, side = outer, inner, "outer"
    elif max(wi, wo) < 0.:
        # The compression can advect outward while propagating into the
        # inner plasma. Reflect the radial coordinate before reusing the
        # positive-inflow jump routine. The sign of B_n follows that basis.
        up, down, side = inner, outer, "inner"
        up = replace(up, velocity=-up.velocity, radial_field=-up.radial_field)
        down = replace(down, velocity=-down.velocity, radial_field=-down.radial_field)
        speed = -speed
    else:
        return {"reason": "flow_not_throughgoing"}
    result = balance(up, down, speed, gamma, PERMEABILITY_SI)
    if side == "inner" and result["mass_implied_speed_m_s"] is not None:
        result["mass_implied_speed_m_s"] *= -1
    result["upstream_side"] = side
    # For a monatomic ideal gas of fixed composition, log(p2/p1) -
    # gamma*log(rho2/rho1) is the jump in specific entropy divided by c_v.
    # In the purely normal magnetic geometry the fastest characteristic
    # speed is max(sound speed, Alfvén speed) in the local plasma frame.
    result["log_entropy_ratio"] = (math.log(down.pressure/up.pressure)
                                   - gamma*math.log(down.density/up.density))
    for key, state in (("upstream", up), ("downstream", down)):
        sound = math.sqrt(gamma*state.pressure/state.density)
        alfven = abs(state.radial_field)/math.sqrt(PERMEABILITY_SI*state.density)
        speed_relative = speed-state.velocity
        result[f"{key}_sonic_mach"] = speed_relative/sound
        result[f"{key}_fast_mach"] = speed_relative/max(sound, alfven)
        result[f"{key}_alfven_mach"] = speed_relative/alfven if alfven else None
    return result


def classify(checks):
    """Require agreement between both readback windows and speed estimates."""
    if set(checks) != set(STENCILS):
        return "missing_one_sided_states"
    states = [s for stencil in checks.values() for s in stencil]
    if any("reason" in s for s in states) or len({s["upstream_side"] for s in states}) != 1:
        return "flow_orientation_unresolved"
    if not all(s["parallel_fast_characteristics"] for s in states):
        return "fast_characteristics_not_resolved"
    if not all(s["log_entropy_ratio"] > 0 and s["below_ideal_strong_shock_limit"] for s in states):
        return "compression_or_entropy_not_resolved"
    if not all(abs(s[key]) <= FLUX_RESIDUAL_LIMIT for s in states for key in FLUX_RESIDUALS):
        return "jump_residual"
    return "consistent_radial_fast_shock"


def read_rows(path, integers, floats):
    """Decode a finite CSV field using the declared units in its name."""
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream)
        required = {"arm", "epoch_s", *integers, *floats}
        if reader.fieldnames is None or not required.issubset(reader.fieldnames):
            raise ValueError(f"incomplete diagnostic header in {path}")
        for raw in reader:
            key = raw["arm"], float(raw["epoch_s"])
            if key[0] not in ("carried", "reset") or not math.isfinite(key[1]):
                raise ValueError(f"invalid arm or clock in {path}")
            decoded = {name: int(raw[name]) for name in integers}
            decoded.update({name: float(raw[name]) for name in floats})
            yield key, decoded


def analyse_case(case):
    """Stream one cut at a time, retaining only compressed-region diagnostics."""
    inputs = (case/"inputs.txt").read_text().splitlines()
    settings, ambient = inputs[0].split(), inputs[1].split()
    count, cadence, gamma = int(settings[0]), float(settings[1]), float(ambient[-1])
    if count < 1 or not math.isfinite(cadence) or cadence <= 0 or not math.isfinite(gamma) or gamma <= 1:
        raise ValueError("invalid piston cell count, cadence or adiabatic index")
    # Validate streamed cells against every timeline cut, including empty
    # zone cuts. A missing epoch must never become a zero-zone interval.
    cells = groupby(read_rows(case/"cells.csv", CELL_INT, CELL_FLOAT), lambda pair: pair[0])
    exports = defaultdict(list)
    for key, row in read_rows(case/"zones.csv", ZONE_INT, ZONE_FLOAT):
        exports[key].append(row)
    cuts = []
    tracks = defaultdict(list)
    previous = {}
    next_track = 1
    for key, timeline in read_rows(case/"timeline.csv", ("zone_count",), ()):
        group = next(cells, None)
        if group is None or group[0] != key:
            raise ValueError("missing, duplicate or reordered diagnostic cell cut")
        profile = [row for _, row in group[1]]
        if len(profile) != count:
            raise ValueError("diagnostic cut has incomplete material cells")
        zones = verified_zones(profile, exports.pop(key, []))
        if len(zones) != timeline["zone_count"]:
            raise ValueError("diagnostic cut disagrees with the timeline zone count")
        arm, epoch = key
        if arm not in previous:
            links, incoming = {}, {}
            track_ids = {}
        else:
            last, prior_zones, track_ids = previous[arm]
            if epoch <= last:
                raise ValueError("piston cut clock did not advance")
            links, incoming = match_cuts(prior_zones, zones, epoch-last, cadence)
        cut = {"arm": arm, "epoch_s": epoch, "zones": []}
        current_ids = {}
        for i, zone in enumerate(zones):
            if i in links:
                track_id = track_ids[links[i]]
            else:
                track_id = next_track
                next_track += 1
            current_ids[i] = track_id
            diagnostic = asdict(zone)
            diagnostic.update(track_id=track_id, predecessor_candidates=incoming.get(i, []),
                              linked_predecessor=links.get(i), readback=analyse_cut(profile, zones, i))
            cut["zones"].append(diagnostic)
            tracks[track_id].append((epoch, diagnostic))
        cuts.append(cut)
        previous[arm] = epoch, zones, current_ids
    if not cuts or next(cells, None) is not None or exports:
        raise ValueError("unmatched diagnostic cuts or empty timeline")

    statuses = Counter()
    for history in tracks.values():
        samples = [(epoch, z["radius_m"]) for epoch, z in history]
        for i, (_, zone) in enumerate(history):
            try:
                speed, secants = track_speed(samples, i)
            except UnsupportedShock:
                zone["classification"] = "fewer_than_three_associated_cuts"
            else:
                zone.update(centroid_speed_m_s=speed, centroid_secants_m_s=secants)
                checks = {}
                for name, readback in zone["readback"].items():
                    if "states" in readback:
                        inner = State(**readback["states"]["inner"])
                        outer = State(**readback["states"]["outer"])
                        checks[name] = [compare_states(inner, outer, s, gamma) for s in (speed, *secants)]
                zone.update(shock_frame_checks=checks, classification=classify(checks))
            statuses[zone["classification"]] += 1
    return {"cut_count": len(cuts), "track_count": len(tracks), "classification_counts": dict(statuses),
            "cell_count": count, "cadence_s": cadence, "gamma": gamma, "cuts": cuts}


def file_digest(path):
    digest = sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1048576), b""):
            digest.update(block)
    return digest.hexdigest()


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("campaign", type=Path, help="completed prehistory diagnostic output")
    parser.add_argument("output", type=Path, help="new JSON analysis path")
    args = parser.parse_args()
    receipt = args.campaign/"receipt.json"
    manifest = json.loads(receipt.read_text())
    if manifest["status"] != "PASS" or not manifest["cases"]:
        raise SystemExit("piston campaign has no accepted numerical output")
    result = {"schema": "bastille-piston-compression-tracks-v1", "physical_event_admission": "SKIP",
              "detection_q_over_p": DETECTION_THRESHOLD, "tracking_speed_limits_m_s": TRACK_SPEED_LIMITS_M_S,
              "flux_residual_limit": FLUX_RESIDUAL_LIMIT, "state_stencils": STENCILS,
              "campaign": str(args.campaign), "campaign_receipt_sha256": file_digest(receipt),
              "analysis_source_sha256": {name: file_digest(Path(__file__).with_name(name))
                                         for name in ("piston_compression_tracks.py", "shock_state_readback.py")},
              "cases": {}}
    if args.output.exists():
        raise FileExistsError(args.output)
    for record in manifest["cases"]:
        label = record["label"]
        if not label or label in (".", "..") or Path(label).name != label or label in result["cases"]:
            raise ValueError("invalid or repeated campaign case label")
        case = args.campaign/label
        hashes = {}
        for name in ("inputs.txt", "timeline.csv", "cells.csv", "zones.csv"):
            digest = file_digest(case/name)
            if digest != record["sha256"].get(name):
                raise ValueError(f"campaign receipt missing or changed {case/name}")
            hashes[name] = digest
        result["cases"][case.name] = dict(analyse_case(case), sha256=hashes)
    # A reader sees either a complete analysis from pinned inputs or no
    # analysis. Keep the original campaign bytes untouched.
    temporary_path = None
    try:
        with NamedTemporaryFile(dir=args.output.parent, mode="w", delete=False) as stream:
            temporary_path = Path(stream.name)
            json.dump(result, stream, indent=2, allow_nan=False)
            stream.write("\n")
        temporary_path.rename(args.output)
    finally:
        if temporary_path is not None:
            temporary_path.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
