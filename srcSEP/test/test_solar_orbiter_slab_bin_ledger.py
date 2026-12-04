"""Replay the same first host interval on live and externally held spectra.

Before the first publication the marked generators, physical phase points and
keys coincide. Every individual energy payment must therefore agree by branch
and recipient bin. The live publication stores the payment and the frozen
publication retains its initial value. This branching check is deterministic.
"""
import copy
import json
from pathlib import Path
import sys

from run_solar_orbiter_slab_pilot import audit_bins, campaign_seeds, controlled_deck, run, wall_quadrature


def main(probe, output):
    key = campaign_seeds([("control", "bin-payment-first-cut", 0, "B-common")], 64)[0]
    deck = controlled_deck()
    shell = wall_quadrature(4, 2, .04)
    rows = [run(probe, key["key_u64"], 6, deck, shell, .04, [50.], frozen, 1., retain_bins=True)
            for frozen in (False, True)]
    if any(row["returncode"] for row in rows):
        raise RuntimeError(f"first interval did not complete: {[row['diagnostic'] for row in rows]}")
    live, frozen = [row["cuts"][0] for row in rows]
    if not live["events"] or live["events"] != frozen["events"]:
        raise AssertionError("expected identical nonzero marked event counts")
    for branch in ("plus", "minus"):
        booked = live["magnetic_bins_J"][branch]
        held = frozen["magnetic_bins_J"][branch]
        if [v[:2] for v in booked] != [v[:2] for v in held] or sum(v[1] != 0 for v in booked) < 2:
            raise AssertionError("first-cut recipient payments differ or have insufficient support")
    # Exchange two reported payments while preserving branch total and
    # actual bin readbacks. This tests whether the bin audit can distinguish
    # a recipient error that a branch-level energy ledger cannot detect.
    wrong = copy.deepcopy(live)
    bins = wrong["magnetic_bins_J"]["plus"]
    first = next(i for i, row in enumerate(bins) if row[1] != 0)
    second = next(i for i, row in enumerate(bins) if row[0] > 0 and row[1] != bins[first][1])
    bins[first][1], bins[second][1] = bins[second][1], bins[first][1]
    try:
        audit_bins([wrong], False)
    except ValueError as exc:
        if str(exc) != "live bin publication disagrees with realized work":
            raise
    else:
        raise AssertionError("wrong recipient survived the live-bin publication audit")
    with output.open("x") as f:
        json.dump(dict(key=key, fixture_sha256=deck["fixture_sha256"], live=live, frozen=frozen,
                       wrong_recipient_detected=True), f, indent=2, allow_nan=False)
        f.write("\n")
    print("PASS SolarOrbiter first-interval bin payments")


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve(), Path(sys.argv[2]))
