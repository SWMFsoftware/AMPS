"""Optional 100-s two-frame, frozen-wave mesh sensitivity and cost study.

Run with --output a NEW directory and single-threaded BLAS. The four
predeclared offsets are deterministic quadrature over the relative alignment
of the two energy axes. Their spread is a discretization diagnostic, never
four independent draws. The last 4096² level is reserved for a check of
the earlier sequence. No order or asymptotic extrapolation is assumed.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import resource
import tempfile
import time

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

import numpy as np
import scipy

from solar_orbiter_joint_continuum import frozen_history
from solar_orbiter_qualification import controlled_deck


LEVELS = (2048, 2560, 3072, 4096)
OFFSETS = (0, .25, .50, .75)


def save(path, value):
    # Atomic, exclusive receipts preserve every completed member if the
    # external run budget expires. The planning record predates any solve.
    with tempfile.NamedTemporaryFile(mode="w", dir=path.parent) as stream:
        json.dump(value, stream, indent=2, allow_nan=False)
        stream.write("\n")
        stream.flush()
        os.link(stream.name, path)


def aligned_meshes():
    """Put the four inner resonance surfaces near dual boundaries by geometry.

    At fixed plus-frame energy y, the two plus-branch inner walls satisfy
    Y_minus - y = (gamma_rel-1)y + offset ± near. The other branch gives
    (1/gamma_rel-1)y + (±near-offset)/gamma_rel. Each line's extrema in the
    box occur at its ends. The high-k cut is the relevant inner wall: the
    low-k cut lies beyond |pitch|=1 everywhere for this particular deck.
    Select a base near 512 from these intercepts alone; double its density.
    Reversing branches leaves the set of fitted walls unchanged.
    """
    deck = controlled_deck()
    va, c, v0 = deck["alfven_m_per_s"], deck["light_speed_m_per_s"], deck["speed_m_per_s"]
    ga = 1/np.sqrt(1-(va/c)**2)
    rel = 1+2*(ga*va/c)**2
    omega = (float(deck["physical_proton"]["charge_c"])*float(deck["cell"]["field_t"])
             /float(deck["physical_proton"]["mass_kg"]))
    offset = 2*(ga*va/v0)**2
    lo, hi = .20, .85
    kmin, kmax = map(float, deck["band_rad_per_m"])
    near = 2*ga**3*va*omega/(v0**2*kmax)
    if near*kmax/kmin <= 2*ga**2*va/v0*np.sqrt(hi*(2+(v0/c)**2*hi)):
        raise ValueError("outer spectral wall also intersects the physical box")
    walls = [(rel-1)*y+offset+sign*near for y in (lo, hi) for sign in (-1, 1)]
    walls += [(1/rel-1)*y+(sign*near-offset)/rel for y in (lo, hi) for sign in (-1, 1)]

    def fit(n):
        # On the circle of fractional mesh offsets, the complement of the
        # largest empty gap is the shortest arc containing ALL walls.
        # Shift minus centers so the midpoint of that arc is halfway between
        # adjacent centers. The remaining maximum wall error is half its arc.
        phases = np.sort((np.asarray(walls)*n/(hi-lo)) % 1.)
        gaps = np.diff(np.r_[phases, phases[0]+1])
        i = int(np.argmax(gaps))
        width = 1-gaps[i]
        phase = (phases[(i+1) % len(phases)] + width/2 - .5) % 1.
        return float(width/2), n, float(phase)
    base = min(fit(n) for n in range(461, 564))[1]
    return [fit(m*base) for m in (1, 2, 4, 8, 10)]


def predict_holdout(pilot, final_n):
    """Fit y(N)=y_inf+b N^-p on two monotone triples before observing final_n.

    The fits share coarse levels and are sensitivity estimates. Reject a
    nonmonotone sequence or an order outside [0.5,2], a broad interval for
    the unresolved wall discretization. A fit cannot turn a failed holdout
    or a wider phase envelope into evidence for the requested allocation.
    """
    from scipy.optimize import brentq

    raw = pilot.read_bytes()
    prior = json.loads(raw)
    xs = np.array([record["cells"] for record in prior["levels"]], dtype=float)
    if xs.tolist() != list(LEVELS) or final_n <= xs[-1]:
        raise ValueError("holdout requires the complete disjoint coarse-level sequence")
    ys = np.array([record["mean_J"] for record in prior["levels"]])
    fits = []
    for values in ys.T:
        triples = []
        for i in range(2):
            x0, x1, x2 = xs[i:i+3]
            d0, d1 = np.diff(values[i:i+3])
            if d0*d1 <= 0:
                triples.append(None)
                continue
            def ratios(p):
                return ((x1/x0)**p-1)/(1-(x1/x2)**p) - d0/d1
            try:
                order = brentq(ratios, .5, 2.)
            except ValueError:
                triples.append(None)
                continue
            limit = values[i+2]+d1/((x2/x1)**order-1)
            target = limit + (values[i+2]-limit)*(x2/final_n)**order
            triples.append(dict(order=order, estimated_limit_J=limit,
                                predicted_holdout_J=target))
        fits.append(triples)
    return dict(pilot_sha256=hashlib.sha256(raw).hexdigest(), fits=fits,
                desired_fractional_reference_allocation=.005,
                diagnostic_prediction_fraction=.005/4)


def run(directory, cut_mass=False, wall_aligned=False, holdout=None):
    directory.mkdir(exist_ok=False)
    start = time.monotonic()
    fitted = aligned_meshes() if wall_aligned else []
    levels = tuple(m[1] for m in fitted) if wall_aligned else LEVELS
    by_level = {n: phase for _, n, phase in fitted}
    if holdout and (cut_mass or wall_aligned):
        raise ValueError("the extrapolation diagnostic uses the full-cell phase-mean family")
    if holdout:
        levels = (5120,)
    offsets_for_study = (.125, .375, .625, .875) if holdout else OFFSETS
    plan = dict(horizon_s=100., mass_quadrature="clipped-dual" if cut_mass else "full-cell-center", energy_cells_per_axis=levels,
                wall_alignment=fitted, minus_axis_offsets_in_cells=None if wall_aligned else offsets_for_study, joint_plus_fraction=.75,
                additional_single_branch_fraction=1., final_check_cells=levels[-1],
                desired_reference_fractional_allocation=.005,
                expected_output_units=["J", "J", "J"],
                components=["magnetic_plus", "magnetic_minus", "particle_net"],
                deck_sha256=controlled_deck()["fixture_sha256"],
                source_sha256={p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                               for p in (Path(__file__), Path(__file__).with_name(
                                   "solar_orbiter_joint_continuum.py"))},
                numpy_version=np.__version__, scipy_version=scipy.__version__,
                address_space_limit_bytes=resource.getrlimit(resource.RLIMIT_AS)[0])
    if holdout:
        plan["coarse_predictions"] = predict_holdout(holdout, levels[-1])
    save(directory/"design.json", plan)
    rows = []
    for n in levels:
        # One-branch control at zero offset on each level uses the separate
        # 1-D B11 solution. All four offsets of the two-branch case use the
        # same joint shell, 0.75/0.25 J frozen spectrum and 100 plasma seconds.
        joint_offsets = (by_level[n],) if wall_aligned else offsets_for_study
        control_offsets = (by_level[n],) if wall_aligned else (0,)
        for fraction, offsets in ((.75, joint_offsets), (1., control_offsets)):
            for offset in offsets:
                before = time.monotonic()
                stem = f"n{n}-plus{int(100*fraction)}-offset{int(100*offset)}"
                try:
                    history = frozen_history(n, [0., 100.], plus_fraction=fraction,
                                             minus_axis_offset_cells=offset, cut_wall_mass=cut_mass)
                    t = history["cuts"][-1]
                    if (t["minimum_cell_count_fraction"] < 0 or
                            t["passive_gap_center_l1_change"] > 1.e-12 or
                            abs(t["particle_work_J"]+2*sum(t["exchange_to_magnetic_J"])) > 1.e-10):
                        raise ArithmeticError("negative probability, passive-gap leakage or energy error")
                    values = t["exchange_to_magnetic_J"]+[t["particle_work_J"]]
                    row = dict(case=stem, cells=n, fraction=fraction, offset=offset,
                               wall_s=time.monotonic()-before, components_J=values,
                               peak_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
                    save(directory/(stem+".json"), dict(summary=row, history=history))
                    rows.append(row)
                    print(stem, values, f"{row['wall_s']:.1f}s", flush=True)
                except Exception as exc:
                    save(directory/(stem+"-error.json"), dict(error=repr(exc),
                                                             elapsed_s=time.monotonic()-before))
                    raise
    # All changes use the fixed units of the corresponding signed fine-grid
    # mean. Also report the entire range over phases; an average alone can
    # hide a discontinuity. The 0.5% reference allocation isn't a theorem
    # from inter-grid differences, and this pilot cannot auto-qualify it.
    arrays = [np.array([r["components_J"] for r in rows if r["fraction"]==.75 and r["cells"]==n])
              for n in levels]
    fine = np.mean(arrays[-1], axis=0)
    summary = []
    for n, a in zip(levels, arrays):
        summary.append(dict(cells=n, mean_J=a.mean(axis=0).tolist(),
                            range_J=np.ptp(a,axis=0).tolist(),
                            full_range_over_fine_magnitude=(np.ptp(a,axis=0)/abs(fine)).tolist(),
                            mean_minus_fine_over_magnitude=((a.mean(axis=0)-fine)/abs(fine)).tolist()))
    report = dict(scope="Uncertified mesh sensitivity", levels=summary,
                  elapsed_s=time.monotonic()-start, all_runs=rows)
    if holdout:
        # A stricter empirical diagnostic reserves room for the spread over
        # phases, coarse estimated limit and holdout prediction error. Even
        # a small envelope is evidence of measured sensitivity, not a proof
        # that unobserved higher-order terms are bounded.
        metrics = []
        for component, fits in enumerate(plan["coarse_predictions"]["fits"]):
            if None in fits:
                metrics.append(dict(extrapolation="Rejected fit"))
                continue
            mean = fine[component]
            phase = max(abs(arrays[-1][:, component]-mean))/abs(mean)
            tail = max(abs(f["estimated_limit_J"]-mean) for f in fits)/abs(mean)
            mismatch = max(abs(f["predicted_holdout_J"]-mean) for f in fits)/abs(mean)
            metrics.append(dict(max_offset_fraction=phase, coarse_tail_fraction=tail,
                                holdout_mismatch_fraction=mismatch,
                                empirical_sum_fraction=phase+tail+mismatch,
                                inside_diagnostic_prediction_allowance=bool(mismatch < .005/4),
                                inside_reference_share=bool(phase+tail+mismatch < .005)))
        report["coarse_predictions_vs_holdout"] = metrics
    save(directory/"summary.json", report)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--cut-wall-mass", action="store_true",
                        help="integrate phase mass within each branch-accessibility region")
    parser.add_argument("--wall-aligned", action="store_true",
                        help="fit control-volume faces to the analytic inner gap locations")
    parser.add_argument("--holdout-pilot", type=Path,
                        help="freeze two estimates from a coarse full-cell summary and run shifted 5120² checks")
    args = parser.parse_args()
    run(args.output, args.cut_wall_mass, args.wall_aligned, args.holdout_pilot)
