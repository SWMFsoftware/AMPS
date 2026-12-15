"""Size the predeclared upstream and projection controls using AMPS.

This is a proposal diagnostic. It consumes the same conditional front as
inspect_front.py and never opens particle observations or transport results.
Run it after the nominal probe, using a fresh output directory each time.
"""
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys

import numpy as np

from inspect_front import oblique_root, read, summarize


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def variants(text, settings):
    """Change one physical input at a time, retaining clocks and 1 AU endpoint."""
    fields = {
        "field_multiplier": "ambient.magnetic_calibration_magnitude_t",
        # The provider has no alpha particles on this deck. Quasineutrality
        # makes changing n_e at the reference point scale n_p by the same factor.
        "electron_and_proton_density_multiplier": "ambient.electron_density_at_reference_m3",
        "early_height_angle_from_sky_plane_deg": "history.knot_radii_m",
    }
    if set(fields) != set(settings):
        raise ValueError("unrecognized or missing front sensitivity")
    yield "nominal", text
    for kind, name in fields.items():
        prefix = "  " + name + " = "
        original, = (s for s in text.splitlines() if s.startswith(prefix))
        value = original[len(prefix):]
        for factor in settings[kind]:
            if kind == "early_height_angle_from_sky_plane_deg":
                # This angle is an assumed tilt out of the sky plane, unrelated
                # to the three image position angles. Refit the PCHIP after
                # changing the projected heights, including its final derivative.
                r1, r2, r3, end = value.split(",")
                cosine = math.cos(math.radians(factor))
                projected = [format(float(r)/cosine, ".17g") for r in (r1, r2, r3)]
                replacement = ",".join(projected + [end])
            else:
                replacement = format(float(value)*factor, ".17g")
            yield f"{kind}-{factor:g}", text.replace(original, prefix+replacement)


def size(folder):
    inputs = Path(__file__).resolve().parent
    # Read the explicitly reviewed proposal revision. Never pick a file by
    # modification time, since an older receipt must keep its original digest.
    plan = inputs/"pilot_design_v1_review3.json"
    design = json.loads(plan.read_text())["pilot_background_only"]
    template = inputs/design["input"]
    if digest(template) != design["input_sha256"]:
        raise ValueError("conditional event differs from design")
    root = folder/"variants"
    root.mkdir()
    report = {"scope": "independent front queries only", "design_sha256": digest(plan),
              "cases": {}}
    for name, text in variants(template.read_text(), design["vary_one_at_a_time"]):
        case = root/name
        case.mkdir()
        deck = case/"conditional.event"
        deck.write_text(text)
        field = "analytic_quadrupole.csv"
        (case/field).write_bytes((inputs/field).read_bytes())
        csv = case/"minute.csv"
        with csv.open("wb") as rows, (case/"minute.log").open("wb") as log:
            result = subprocess.run([folder/"front-sizing", case], stdout=rows, stderr=log)
        # A rejected physical query leaves a gap, and the rest of the table
        # is useful for sizing. Execution failures cannot be treated that way.
        if result.returncode not in (0, 2):
            raise RuntimeError(f"cannot evaluate {name}, see {case}/minute.log")
        data = read(csv, [*range(0, 100272, 60), 100272])
        row = report["cases"][name] = {
            "input_sha256": digest(deck), "minute_sha256": digest(csv),
            "probe_exit": result.returncode, "counts": summarize(data),
            "initial_speed_km_s": data["Vn_km_s"][0],
            "terminal_speed_km_s": data["Vn_km_s"][-1], "at_elapsed_s": {}}
        # Report isolated one- and two-hour points. A single sound jump
        # cannot qualify the history before it. The independent compression
        # uses only upstream values and is never patched into the CSV.
        for i in (60, 120):
            sample = row["at_elapsed_s"][str(i*60)] = {}
            for key in ("radius_Rsun", "Vn_km_s", "fast_Mach", "m", "beta", "theta1_deg"):
                sample[key] = data[key][i]
            if data["fast_Mach"][i] > 1:
                sample["independent_compression"] = oblique_root(data, i)
            if data["downstream_MAn"][i] > 1:
                for key in ("compression", "theta2_deg", "q", "bohm_scale_MeV"):
                    sample[key] = data[key][i]
        # T_B is a local confinement scale. Find a sampled downward crossing,
        # never infer an acceleration time or bridge a gap in the jump record.
        energy = data["bohm_scale_MeV"]
        below = np.flatnonzero((energy[:-1] >= 100) & (energy[1:] < 100)) + 1
        row["downcrossings_100_MeV_s"] = data["elapsed_s"][below].tolist()
    return report


if __name__ == "__main__":
    print(json.dumps(size(Path(sys.argv[1]).resolve()), indent=2, allow_nan=False))
