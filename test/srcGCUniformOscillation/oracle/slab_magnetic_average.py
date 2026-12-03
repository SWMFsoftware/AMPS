"""Separate left-endpoint B sampling from linked slab profile refinement."""

import argparse
import json
import math
from pathlib import Path

import numpy as np

from slab_null_modes import read_fields
from slab_profiles import profile_indices, read_profile, reference


def averages(directory, window):
    profile, setup = read_profile(directory, window)
    steps = int((directory/"slab-eq.input").read_text().split()[1])
    first, last = profile_indices(directory, steps, window)
    field = read_fields(directory)
    if first not in field or last not in field:
        raise ValueError("a sampled magnetic snapshot is required at each averaging endpoint")

    # The linked profile takes B^n before the field advance at each
    # n in [first,last). The field trace gives B^step after that many
    # advances, in B_ref units. Thus adding (B^last-B^first)/(2N)
    # to this left sum gives its trapezoid average. Subtract before
    # the yz average to avoid a large constant background in the sum.
    edge = field[last][..., 5]-field[first][..., 5]
    correction = np.array([math.fsum(plane.flat)/plane.size for plane in edge])/(2*(last-first))
    left = np.array([row[2] for row in profile])
    scale = max(np.max(np.abs(field[step][..., 5])) for step in (first, last))
    normalized_endpoint_allowance = float(scale)*2.0**-53/(last-first)
    duration = setup[2]/steps
    return {"setup": setup, "window": [first*duration,last*duration], "indices": [first,last],
            "left": left, "correction": correction, "trapezoid": left+correction,
            "endpoint_conversion_allowance": normalized_endpoint_allowance}


def compare(coarse, fine, window):
    first = averages(coarse, window)
    second = averages(fine, window)
    if first["setup"] != second["setup"] or first["window"] != second["window"]:
        raise ValueError("the profile averages must use the same physical window and slab setup")
    _, b = reference(first["setup"][0])
    scale = max(b)-min(b)
    norm = lambda row: float(np.max(np.abs(row)))/scale
    return {
        "scope": "diagnostic trapezoid correction for the same linked B states",
        "transition_windows": [first["indices"],second["indices"]],
        "window_times_omega": list(map(str, first["window"])),
        "coarse_and_fine_correction_over_peak_to_peak": [norm(first["correction"]),norm(second["correction"])],
        "coarse_and_fine_endpoint_conversion_allowance_over_peak_to_peak": [
            first["endpoint_conversion_allowance"]/scale, second["endpoint_conversion_allowance"]/scale
        ],
        "left_difference_over_peak_to_peak": norm(first["left"]-second["left"]),
        "trapezoid_difference_over_peak_to_peak": norm(first["trapezoid"]-second["trapezoid"]),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("coarse", type=Path)
    parser.add_argument("fine", type=Path)
    parser.add_argument("--window")
    args = parser.parse_args()
    print(json.dumps(compare(args.coarse, args.fine, args.window), indent=2, allow_nan=False))
