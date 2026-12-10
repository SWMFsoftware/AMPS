#!/usr/bin/env python3
"""Audit integrated B9 initialization, capacity and the native clock guard."""

import argparse
import hashlib
from pathlib import Path

import numpy as np

from b11_benchmark_contract import digest
from b11_conditional_replay import maximum_withdrawal_j
from b9_feedback_evidence import init_panels, read_campaign
from b9_refusal_bounds import independent_clock_guard, integrated_bound
from run_b11_legacy_benchmark import native_particles, read_contract
from run_b9_feedback_qualification import BRANCHES, SIGNS, publish


def initial_image(path):
    """Hash the immutable cut-zero rows, excluding the final particle state."""
    image = hashlib.sha256()
    rows = 0
    with path.open("rb") as stream:
        header = stream.readline()
        if not header.startswith(b"cut,id,"):
            raise ValueError("unexpected initial particle evidence format")
        image.update(header)
        for line in stream:
            if not line.startswith(b"0,"):
                break
            image.update(line)
            rows += 1
    if rows == 0:
        raise ValueError("empty initial particle evidence")
    return dict(sha256=image.hexdigest(), particles=rows)


def preflight(directory, native_source=None):
    # Bind initialization to a reviewed source path and a hashed archive.
    # The 16 midpoint speeds, full-shell quadrature, weights and positions
    # are populated before evolution. Only the random clock depends on a
    # campaign key. A different executable/configuration needs a new check.
    manifest, rows = read_campaign(directory)
    source = Path(__file__).resolve().parents[1]
    native_source = source if native_source is None else native_source
    checked = ("util/sep_b9_native_validation.cpp", "util/sep_b9_legacy_exchange.cpp",
               "legacy_b9_exchange.cpp")
    if any(manifest["sources"].get(name) != digest(native_source/name) for name in checked):
        raise ValueError("integrated initialization or native owner source differs from the pilot")
    if (manifest["suite"] != "pilot" or manifest["config"] !=
            {"density_per_m3": 250, "host_step_s": 100, "host_steps": 24} or
            any(row["status"] != "PASS" or row["case"]["model"] != "integrated" or
                row["case"]["orientation"] != 1 or row["case"]["ranks"] != 1 or
                row["case"]["representatives"] != 60 for row in rows)):
        raise ValueError("unsupported integrated native clock pilot configuration")

    contract, deck = read_contract()
    result = {}
    for branch in BRANCHES:
        for sign in SIGNS:
            used = [r for r in rows if r["case"]["branch"] == branch and
                    r["case"]["arm"] in (f"feedback-{sign}", f"feedback-{sign}-frozen")]
            live = {r["case"]["seed"] for r in used if not r["case"]["arm"].endswith("-frozen")}
            frozen = {r["case"]["seed"] for r in used if r["case"]["arm"].endswith("-frozen")}
            if not live or live != frozen or len(used) != 2*len(live):
                raise ValueError("missing or duplicate live/frozen integrated keys")
            artifacts = [directory/r["check"]/"report/B11N01/replicate-0" for r in used]
            images = [initial_image(path/"b11-particles-0.csv") for path in artifacts]
            if any(image != images[0] for image in images):
                raise ValueError("integrated cut-zero initialization changed with key or arm")

            initial = native_particles(artifacts[0], 1)[0]
            panels, seed = init_panels(initial, deck, False)
            chains = [(panel, *panel.generator(seed)) for panel in panels]
            wave = integrated_bound(chains, 2400, seed[0])
            # With fixed p′ and closed pitch intervals the signed work
            # telescopes. The orbital endpoints bound work on every
            # reachable path under the declared no-motion-after-refusal
            # continuation, before a separate encoding/rounding bound.
            withdrawal = []
            credit = []
            for panel, chain, work in chains:
                links = chain.right[:-1] > 0
                withdrawal.append(2*maximum_withdrawal_j(panel.state, panel.weight, work, links)[0])
                credit.append(2*maximum_withdrawal_j(panel.state, panel.weight, -work, links)[0])
            raw_range = [-float(np.sum(credit)), float(np.sum(withdrawal))]
            # The source probe checks rate scaling from 0 to 7 J and a
            # 0.512 s^-1 ceiling for the same 16 momenta and both field-branch
            # senses. The pilot endpoint envelope is padded in integrated_bound.
            wave_ceiling_j = wave["effective_horizon_s"]*seed[0]/2400
            hazard = .512
            if wave_ceiling_j >= 7 or max(max(chain.rate) for _, chain, _ in chains)*7 >= hazard:
                raise ArithmeticError("integrated supported wave/rate envelope changed")
            clock = independent_clock_guard(len(initial), 100, 24, hazard,
                                            significand_bits=int(np.finfo(np.longdouble).nmant)+1)

            # Relativistic addition maximizes |v_parallel| at an extremal
            # primed pitch, v'_max + v_A divided by 1 + v'_max v_A/c^2.
            # From the center only half of the 2e10 m cell is available.
            v_prime = contract["wave_frame_speed_m_per_s"] + contract["speed_half_width_m_per_s"]
            speed = (v_prime+deck.alfven)/(1+v_prime*deck.alfven/deck.c**2)
            clearance_m = 1e10-2400*speed
            if clearance_m <= 0:
                raise ArithmeticError("B9 slab does not enclose all reachable particle pitches")
            result[f"{branch}:{sign}"] = dict(initial=images[0], panels=len(chains),
                                              keys=sorted(live), wave_budget=wave,
                                              magnetic_ceiling_j=wave_ceiling_j, clock=clock,
                                              raw_reachable_work_range_j=raw_range,
                                              held_at_last_commit_work_range_j=[
                                                  raw_range[0], min(raw_range[1], 2*seed[0])],
                                              confinement_clearance_m=clearance_m)

    # A tape of two IID open words has (2^53-1)^2 possible tuples. The image
    # of any deterministic two-word observation made with a 64-bit seed has
    # at most 2^64 tuples. Thus direct small-TV transfer from IID to native
    # tapes cannot work. This size argument says nothing about the native
    # probability of this particular refusal event.
    iid_support_mass_upper = 2**64/(2**53-1)**2
    rng_source = native_source.parent/"src/models/sep_common/sep_transport_common.cpp"
    return dict(status="UNRESOLVED_NATIVE_BRIDGE", native_refusal_probability_upper=None,
                scope="pinned integrated pilot; conditional finite-word clock audit",
                manifest_sha256=digest(directory/"manifest.json"),
                executable_sha256=manifest["executable_sha256"],
                native_sources={name: manifest["sources"][name] for name in checked},
                current_rng_source_sha256=digest(rng_source),
                preflight_source_sha256=digest(Path(__file__)),
                bound_source_sha256=digest(source/"validation/physics/b9_refusal_bounds.py"),
                iid_two_draw_mass_on_native_support_upper=iid_support_mass_upper,
                preparations=result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("campaign", type=Path)
    parser.add_argument("--native-source", type=Path, help="srcSEP in the archived build source tree")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    publish(args.output, preflight(args.campaign, args.native_source))
