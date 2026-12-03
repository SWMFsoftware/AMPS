#!/usr/bin/env python3
"""Create the declared GCV-10 thermal development inputs from C2."""

import argparse
from decimal import Decimal
import hashlib
import json
import math
from pathlib import Path


def parameters(text):
    return {tokens[0]: tokens[1:] for line in text.splitlines()
            if (tokens := line.split("#", 1)[0].split())}


def plan(output, unit, level_count, seed=100, polarization="on"):
    fixture = Path(__file__).resolve().parents[1] / f"gcv05v3_params_{unit}_c2.txt"
    text = fixture.read_text()
    original = parameters(text)
    initial_dt = Decimal(original["dt"][0])
    base_steps = 8
    temperature_factors = (1, 1)
    result = {
        "scope": "declared development U preflight, one seed and no order gate",
        "base": str(fixture),
        "base_sha256": hashlib.sha256(text.encode()).hexdigest(),
        "unit_mode": unit,
        "seed": seed,
        "temperature_factors": temperature_factors,
        "temperature_formula": "T_s = factor_s * mu_C2 * |B0| in mover code units",
        "duration": str(base_steps * initial_dt),
        "sampling_resolution_sigma": math.sqrt(2 * 53 * math.log(2)),
        "max_gyro_energy_over_T": 53 * math.log(2),
        "levels": {},
        "magnetic_work_indicator": 1e-14,
    }
    for level in range(level_count):
        n_steps = base_steps * 2**level
        dt = initial_dt / Decimal(2**level)
        replacements = {"case": "U", "n_steps": str(n_steps), "dt": str(dt), "polarization": polarization}
        lines = []
        for line in text.splitlines():
            words = line.split("#", 1)[0].split()
            if words and words[0] in replacements:
                key = words[0]
                lines.append(f"{key} {replacements[key]}")
            else:
                lines.append(line)
        lines.extend((f"gcv10_thermal_seed {seed}",
                      f"gcv10_temperature_factors {' '.join(map(str, temperature_factors))}"))
        optim = "\n".join(lines) + "\n"
        run = output / f"{unit}-L{level}"
        run.mkdir()
        (run / "gcv05.params").write_text(optim)
        result["levels"][str(level)] = {
            "dt": str(dt), "steps": n_steps, "parameters_sha256": hashlib.sha256(optim.encode()).hexdigest(),
        }
    (output / f"{unit}-plan.json").write_text(json.dumps(result, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("unit", choices=("norm", "si"))
    parser.add_argument("--levels", type=int, choices=range(1, 5), default=1)
    parser.add_argument("--seed", type=int, default=100)
    parser.add_argument("--polarization", choices=("on", "off"), default="on")
    args = parser.parse_args()
    if not 0 <= args.seed < 2**64:
        parser.error("the thermal seed must fit an unsigned 64-bit integer")
    plan(args.output, args.unit, args.levels, args.seed, args.polarization)


if __name__ == "__main__":
    main()
