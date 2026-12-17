"""Conditional orthographic SSE projection of the pinned LASCO edge picks."""

import argparse
import json
import math
from pathlib import Path
import sys

from prepare_coronal_inputs import ASSETS_NAME, lasco_heights, read_catalog, verify_asset
from prepare_event import ARCHIVE, digest


# The axes project at the catalog measurement position angle, 273 degrees.
# These are illustrative geometries. Their spread supplies no confidence
# interval and the axis direction is defined in the image frame, not HCI.
SCENARIOS = ((20.0, 25.0), (20.0, 45.0), (35.0, 25.0), (35.0, 45.0))
AXIS_POSITION_ANGLE_DEG = 273.0


def leading_factor(projected_center, sphere_radius, separation):
    """Outermost intersection of a ray with a circle, in apex-radius units."""
    along = projected_center * math.cos(separation)
    across = projected_center * math.sin(separation)
    discriminant = sphere_radius**2 - across**2
    # Permit rounding at an analytic tangent. Rays that miss the leading
    # surface are unavailable, including positive discriminants behind the Sun.
    roundoff = 8 * sys.float_info.epsilon * max(sphere_radius**2, across**2)
    if discriminant < -roundoff:
        return None
    root = along + math.sqrt(max(0.0, discriminant))
    return root if root > 0.0 else None


def projection_factors(tilt_deg, half_width_deg, axis_pa_deg, edge_pa_deg):
    """Map one apex radius to the apparent edge and the Sun–SOHO radial cut."""
    if not all(math.isfinite(x) for x in (tilt_deg, half_width_deg, axis_pa_deg, edge_pa_deg)):
        raise ValueError("nonfinite projection angle")
    if not 0.0 <= tilt_deg <= 90.0 or not 0.0 < half_width_deg < 90.0:
        raise ValueError("expected forward-facing axis and finite positive SSE half width")
    tilt = math.radians(tilt_deg)
    sin_width = math.sin(math.radians(half_width_deg))
    # The SSE sphere center and radius both scale with apex radius. The
    # orthographic silhouette is the circle tangent to the sight lines. Its
    # outer root has x·n >= 0, so it belongs to the sphere's leading cap.
    center = 1.0 / (1.0 + sin_width)
    radius = center * sin_width
    edge = leading_factor(center * math.sin(tilt), radius,
                          math.radians(edge_pa_deg - axis_pa_deg))
    # This radial cut diagnoses geometric coverage only. A magnetic tube
    # connected to SOHO can intersect the cap away from this radial ray.
    sun_soho = leading_factor(center, radius, tilt)
    return edge, sun_soho


def screen(path, spec):
    verify_asset(path, spec)
    catalog = lasco_heights(path)
    cases = []
    for tilt, half_width in SCENARIOS:
        heights = []
        for row in catalog["rows"]:
            edge, sun_soho = projection_factors(tilt, half_width, AXIS_POSITION_ANGLE_DEG,
                                                 row["position_angle_deg"])
            apparent = row["apparent_radius_Rsun"]
            apex = apparent / edge if edge else None
            heights.append({"reception_utc": row["reception_utc"], "apex_radius_Rsun": apex,
                            "edge_to_apex_ratio": edge,
                            "soho_radial_intercept_Rsun": None if apex is None or sun_soho is None
                            else apex * sun_soho})
        cases.append({"axis_tilt_from_sun_soho_deg": tilt, "axis_position_angle_deg": AXIS_POSITION_ANGLE_DEG,
                      "angular_half_width_deg": half_width,
                      "contains_sun_soho_ray": tilt <= half_width, "heights": heights})
    return {"schema": "bastille-c3-lasco-projection-screen-v1",
            "scope": "conditional orthographic geometry at observed LASCO epochs only",
            "event_front_admission": "SKIP",
            "limitations": ["three edge picks at 270.6–275.6 degrees do not constrain an entire rim",
                            "edge identity as shock or ejecta is unresolved",
                            "finite observer distance and HCI rotations are required for an event fit",
                            "clock remains the archived reception time",
                            "Sun–SOHO radial coverage is not magnetic connectivity"],
            "inputs": {"lasco_height_sha256": spec["sha256"], "lasco_height_url": spec["url"],
                       "screen_sha256": digest(Path(__file__)),
                       "lasco_parser_sha256": digest(Path(__file__).with_name("prepare_coronal_inputs.py"))},
            "lasco": catalog, "prescribed_cases": cases}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--height-file", type=Path,
                        default=ARCHIVE / ASSETS_NAME / "height.yht")
    parser.add_argument("receipt", type=Path)
    args = parser.parse_args()
    result = screen(args.height_file, read_catalog()["files"]["height.yht"])
    with args.receipt.open("x") as stream:
        json.dump(result, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
