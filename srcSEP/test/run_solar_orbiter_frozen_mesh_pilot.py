"""Measure finite-time preparation and pitch-mesh sensitivity on a frozen slab.

Use the compiled production exchange probe and the same physical 250 SEP/m³
shell as the two-branch feedback pilot. Keeping both spectra fixed removes
the back reaction and the possibility of overdrawing them. Vary the particle
preparation quadrature at constant pitch spacing and then the spacing at
constant quadrature. Each independent replica includes all strata. This is
a development experiment, with no fitted allowances or qualification verdict.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import statistics
from concurrent.futures import ThreadPoolExecutor

from run_solar_orbiter_slab_pilot import campaign_seeds, controlled_deck, run, wall_quadrature


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("probe", type=Path, help="compiled solar_orbiter_slab_onset executable")
    parser.add_argument("--output", type=Path, required=True, help="new receipt directory")
    args = parser.parse_args()
    probe = args.probe.resolve(strict=True)
    deck = controlled_deck()
    designs = [(8, 4, .04), (8, 16, .04), (16, 16, .04), (16, 16, .02), (16, 16, .01)]
    cuts = [.5, 1., 2., 50., 100.]
    args.output.mkdir(exist_ok=False)
    design = dict(designs=designs, cuts_s=cuts, density_per_m3=250, representatives=6, keys=4,
                  source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  binary_sha256=hashlib.sha256(probe.read_bytes()).hexdigest(),
                  fixture=deck["fixture_sha256"])
    (args.output / "design.json").write_text(json.dumps(design, indent=2) + "\n")
    incomplete = False
    for speed, pitch, spacing in designs:
        tag = f"s{speed}-p{pitch}-h{spacing}"
        shell = wall_quadrature(speed, pitch, spacing)
        keys = campaign_seeds([("pilot-bias", tag, i, "B-frozen") for i in range(4)], 64)

        def replica(key):
            return dict(key=key, **run(probe, key["key_u64"], 6, deck, shell, spacing, cuts, True, 250.))

        # In the frozen arm, E[sum_m Delta E_B,m] equals the expectation
        # of the predictable work integral int sum_m r_m Delta E_B,m dt.
        # The probe accumulates both along each actual trajectory. Only
        # entire independent shells supply uncertainty samples at each cut.
        with ThreadPoolExecutor(max_workers=2) as pool:
            records = list(pool.map(replica, keys))
        estimates = []
        if all(row["returncode"] == 0 for row in records):
            for i, t in enumerate(cuts):
                summary = {"time": t}
                for branch in ("plus", "minus"):
                    values = [row["cuts"][i][branch + "_predictable_J"] for row in records]
                    summary[branch] = [statistics.mean(values),
                                       statistics.stdev(values) / math.sqrt(len(values))]
                estimates.append(summary)
        report = dict(tag=tag, records=records, estimates=estimates)
        (args.output / (tag + ".json")).write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
        if estimates:
            print(tag, estimates[-1], flush=True)
        else:
            incomplete = True
            # One physical or precision refusal invalidates the group's
            # ensemble mean. Preserve the other designs and their own
            # verdicts, including failures at finer pitch spacings.
            refused = [row["diagnostic"] for row in records if row["returncode"]]
            print(tag, "incomplete", refused, flush=True)
    return int(incomplete)


if __name__ == "__main__":
    raise SystemExit(main())
