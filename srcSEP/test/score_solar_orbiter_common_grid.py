"""Independently evolve the exported stationary two-frame prototype generator."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
from scipy import sparse
from scipy.integrate import quad
from scipy.sparse.linalg import expm_multiply
from scipy.stats import poisson

PHYSICS = Path(__file__).resolve().parents[1]/"validation/physics"
sys.path.insert(0, str(PHYSICS))
from solar_orbiter_qualification import controlled_deck
from solar_orbiter_joint_live import ResolvedSlab
from solar_orbiter_joint_mesh_study import save


def export_graph(probe, packet, cells, archive, anchors=None):
    """Read the actual marked rates and phase-point operands from C++.

    Put the initial anchor on a cell centre of the independent energy mesh.
    This common special case permits a matched-grid comparison. The probe
    separately exercises anchors at arbitrary physical phase points.
    """
    h = .65/cells
    center = .20 + (round((.50-.20)/h-.5)+.5)*h
    anchors = (center, center) if anchors is None else anchors
    with tempfile.TemporaryFile(mode="w+") as stream:
        proc = subprocess.run([probe, str(cells), *(str(y) for y in anchors)],
                              input=packet, text=True, stdout=stream, stderr=subprocess.PIPE)
        if proc.returncode:
            raise RuntimeError("common-grid export failed: "+proc.stderr)
        stream.seek(0)
        head = stream.readline().split()
        if len(head) != 9 or head[:2] != ["GRAPH", "1"] or int(head[2]) != cells:
            raise ValueError("unexpected common-grid header: "+str(head))
        _, _, _, hs, vs, anchor_id, ns, ms, limit = head
        if abs(float(hs)/h-1) > 2.e-14:
            raise ValueError("grid spacing differs from requested pitch graph")
        # The two row types have fixed arity. Vectorized loading avoids
        # constructing a Python dictionary for each mark of a fine grid.
        digest = hashlib.sha256()
        def block(n, tag, fields):
            def lines():
                for _ in range(n):
                    line = stream.readline()
                    if not line.startswith(tag+" "):
                        raise ValueError("missing or unexpected "+tag+" record")
                    digest.update(line.encode("ascii"))
                    yield line[len(tag)+1:]
            a = np.loadtxt(lines(), ndmin=2)
            if a.shape != (n, fields) or not np.isfinite(a).all():
                raise ValueError(tag+" shape or numeric format differs")
            return a
        states = block(int(ns), "STATE", 6)
        links = block(int(ms), "LINK", 7)
        if stream.read().strip():
            raise ValueError("extra common-grid records")
    header = dict(axis_cells=cells, step=h, speed_scale=float(vs), anchors=anchors, anchor_id=int(anchor_id),
                  states=len(states), links=len(links), unit_energy_exit_ceiling_per_s=float(limit),
                  operands_sha256=digest.hexdigest())
    save(archive/f"graph-{cells}.json", header)
    return header, states, links


def initial_population(deck, header, states):
    """Evaluate host-time weights by the Jacobian of (E'_+,E'_-).

    The invariant density is proportional to bump(v')(1+εx)/γ'^5 in
    momentum coordinates. The host measure is proportional to γ_pl dy+dy-.
    Total counts are in units of n'_SEP V. Keep their finite-mesh quadrature
    error; renormalization could otherwise hide a bad mass or support map.
    """
    h, v0 = header["step"], header["speed_scale"]
    mass = float(deck["physical_proton"]["mass_kg"])
    va, c = deck["alfven_m_per_s"], deck["light_speed_m_per_s"]
    width = deck["speed_half_width_m_per_s"]
    s = (v0/c)**2
    ga = 1/math.sqrt(1-(va/c)**2)
    index, ip, im, yp, ym, j_native = states.T
    if not np.array_equal(index, np.arange(len(states))) or v0 != deck["speed_m_per_s"]:
        raise ValueError("incomplete node ordering or unexpected velocity normalization")
    for anchor, i, y in zip(header["anchors"], (ip, im), (yp, ym)):
        if (not np.all(i == i.astype(int))
                or np.max(abs(anchor+h*i-y)) > 4.e-15):
            raise ValueError("node does not lie on its anchored Cartesian energy grid")
    a = header["anchor_id"]
    if not 0 <= a < len(states) or (ip[a], im[a]) != (0, 0):
        raise ValueError("missing initial physical anchor")
    gp = 1+s*yp
    gpl = (1+s*(yp+ym)/2)/ga
    np.testing.assert_allclose(j_native, gpl, rtol=3.e-15, atol=0.)
    pprime = np.sqrt(yp*(2+s*yp))
    parallel = v0*(ym-yp)/(2*ga*va)
    pitch = ga*(parallel-(va/v0)*gpl)/pprime
    if np.max(abs(pitch)) > 1+1.e-12:
        raise ArithmeticError("graph includes states outside the physical mass shell")
    v = v0*pprime/gp
    def bump(x):
        return math.exp(-1/(1-x*x)) if abs(x) < 1. else 0.
    normalization = width*quad(lambda x:(v0+width*x)**2*bump(x), -1., 1.,
                               epsabs=0., epsrel=2.e-13)[0]
    x = (v-v0)/width
    shape = np.zeros_like(x)
    active = abs(x) < 1.
    shape[active] = np.exp(-1/(1-x[active]**2))
    n = h*h*v0**4/(2*ga**2*va)*gpl*shape*(1+.2*pitch)/(2*gp**5*normalization)
    # Subtract a common rest-energy offset analytically. It cancels for
    # every link and across a conservative population update.
    kinetic = mass*v0*v0*(yp+ym)/(2*ga)
    p_parallel = mass*v0*parallel
    return n, kinetic, p_parallel, gpl


def generator_operands(deck, header, states, links, kinetic, momentum):
    """Identify exactly which invariant each exported mark holds fixed.

    Cost and impulse are reconstructed from encoded node energies/momenta.
    Every marked link conserves E'_σ and has ΔK=σv_A Δp_parallel; its wave
    bill in magnetic joules is −ΔK/2 per physical proton. Multiple marked
    bins may contribute to one node pair but must remain distinguishable.
    """
    ids = links[:, :4].astype(int)
    left, right, branch, bins = ids.T
    if (not np.array_equal(links[:, :4], ids) or np.min(ids[:, :2]) < 0
            or np.max(ids[:, :2]) >= len(states) or not np.isin(branch, (-1, 1)).all()
            or np.any(bins < 0) or np.any(bins >= 128) or np.any(links[:, 4] <= 0)):
        raise ValueError("nonpositive conductance or invalid mark identity")
    if (not np.array_equal(states[right, 1]-states[left, 1], (branch == -1).astype(int)) or
            not np.array_equal(states[right, 2]-states[left, 2], (branch == 1).astype(int))):
        raise ArithmeticError("a mark moves in the wrong wave frame")
    dK = kinetic[right]-kinetic[left]
    dp = momentum[right]-momentum[left]
    # Subtracting nearby node energies loses relative digits on fine
    # meshes. Budget the actual operands before comparing link readbacks.
    bound = 32*np.finfo(float).eps*(abs(kinetic[right])+abs(kinetic[left]))
    va = deck["alfven_m_per_s"]
    if (np.any(abs(dK-branch*va*dp) > bound) or np.any(abs(dK+2*links[:,5]) > bound)
            or np.any(va*abs(dp-links[:,6]) > bound) or np.any(dK <= 16*bound)):
        raise ArithmeticError("unresolved, wrong-sign or wrong-size common-grid payment")
    slot = bins + 128*(branch < 0)
    return left, right, slot, links[:, 4], -.5*dK


def advance(pop, jac, energy, operands, count_scale, step, limit, absorbing=None):
    """Apply the forward master equation and its 256 physical-bin reward rows.

    A host interval freezes W. The column generator takes each symmetric C
    to rates C W_j/J_i and C W_j/J_l at the two endpoints. The reward rows
    integrate the signed number current times the independently decoded bill.
    SciPy's matrix exponential acts on these unscaled operands without
    invoking the C++ event scheduler or its keyed draws.
    """
    left, right, slot, coeff, bill = operands
    n = len(pop)
    forward = coeff*energy[slot]/jac[left]
    backward = coeff*energy[slot]/jac[right]
    if absorbing is not None:
        # Mass that has ever touched an artificial energy-box face stays on
        # that face. This measures the first-passage probability. Merely
        # counting mass there at the final cut would miss returning paths.
        forward[absorbing[left]] = 0.
        backward[absorbing[right]] = 0.
    exit_rate = np.bincount(left, forward, n)+np.bincount(right, backward, n)
    if np.max(exit_rate) > limit*np.max(energy)*(1+64*np.finfo(float).eps):
        raise ArithmeticError("actual total exit rate exceeds graph bound")
    row = np.r_[right, left, np.arange(n), n+slot, n+slot]
    col = np.r_[left, right, np.arange(n), left, right]
    rate = np.r_[forward, backward, -exit_rate, count_scale*bill*forward, -count_scale*bill*backward]
    op = sparse.csr_matrix((rate, (row,col)), shape=(n+len(energy),)*2)
    result = expm_multiply(step*op, np.r_[pop, np.zeros_like(energy)])
    if (not np.isfinite(result).all() or result[:n].min() < -np.finfo(float).eps
            or abs(result[:n].sum()-pop.sum()) > 1.e-12):
        raise ArithmeticError("invalid forward master-equation population")
    return result[:n], result[n:]


def compare(probe, packet, directory, cells):
    deck = controlled_deck()
    header, nodes, marks = export_graph(probe, packet, cells, directory)
    pop, kinetic, momentum, mass = initial_population(deck, header, nodes)
    operands = generator_operands(deck, header, nodes, marks, kinetic, momentum)
    slab = ResolvedSlab(cells, density=250.)
    energy = slab.initial.magnetic_J
    scale = 250.*float(deck["cell"]["volume_m3"])
    limit = header["unit_energy_exit_ceiling_per_s"]
    mid, first = advance(pop, mass, energy, operands, scale, 50., limit)
    if np.min(energy+first) < 0:
        raise ArithmeticError("infeasible first reference wave batch")
    branches, work = {}, {}
    for arm, waves in (("frozen", energy), ("live", energy+first)):
        last, second = advance(mid, mass, waves, operands, scale, 50., limit)
        if arm == "live" and np.min(waves+second) < 0:
            raise ArithmeticError("infeasible second reference wave batch")
        reward = (first+second).reshape(2, 128)
        branch = reward.sum(axis=1)
        kinetic_work = scale*float((last-pop) @ kinetic)
        if abs(kinetic_work+2*branch.sum()) > 1.e-10:
            raise ArithmeticError("decoded kinetic energy fails the closed cell ledger")
        ref = slab.history(50., frozen=arm=="frozen")
        expected = np.array(ref["requested_bin_J"])
        # Compare the full signed spectral payment on the common grid to a
        # separately constructed FV operator, propagated by positive Poisson
        # mixtures. Check totals and the signed spectrum; a bin shift can
        # conserve both the particle and branch work.
        error_l1 = abs(reward-expected).sum(axis=1)/abs(expected).sum(axis=1)
        branches[arm] = dict(compiled_branch_J=branch.tolist(), FV_branch_J=expected.sum(axis=1).tolist(),
                             matched_bin_L1_relative=error_l1.tolist(), kinetic_J=kinetic_work,
                             energy_residual_J=kinetic_work+2*branch.sum())
        work[arm] = kinetic_work
    result = dict(header=header, arms=branches, contrast_J=work["live"]-work["frozen"],
                  count_per_wave_frame_count=float(pop.sum()))
    save(directory/f"comparison-{cells}.json", result)
    return result


def score_sampler(probe, packet, directory):
    """Test the time and mark sampler against the discrete forward equation.

    Start 32,768 independent keyed protons at a specified physical point.
    Its two primed pitch angles are in the interior of powered intervals.
    Fix both spectra throughout. Under that condition no particle acts on
    another, so the Dvoretzky–Kiefer–Wolfowitz bound applies separately to
    each marginal energy CDF. Bonferroni accounts for comparing two CDFs
    from the same particles without assuming independent marginals.
    """
    n, samples, seconds, seed = 128, 32768, 100, 20261204
    anchors = (.50054321, .53445678)
    family_alpha, tolerance = .01, .02
    radius = math.sqrt(math.log(4/family_alpha)/(2*samples))
    directory.mkdir()
    save(directory/"design.json", dict(axis_cells=n, anchors=anchors, samples=samples, time_s=seconds,
                                      seed=seed, family_alpha=family_alpha, dkw_radius=radius,
                                      allowed_population_cdf_distance=tolerance))
    header, states, links = export_graph(probe, packet, n, directory, anchors)
    deck = controlled_deck()
    _, kinetic, momentum, jac = initial_population(deck, header, states)
    operands = generator_operands(deck, header, states, links, kinetic, momentum)
    start = np.zeros(len(states))
    start[header["anchor_id"]] = 1.
    energy = ResolvedSlab(n, density=250.).initial.magnetic_J
    expected, _ = advance(start, jac, energy, operands, 1., seconds, header["unit_energy_exit_ceiling_per_s"])
    coordinates = states[:, 1:3].astype(int)
    face = np.any((coordinates == coordinates.min(axis=0)) | (coordinates == coordinates.max(axis=0)), axis=1)
    killed, _ = advance(start, jac, energy, operands, 1., seconds,
                        header["unit_energy_exit_ceiling_per_s"], absorbing=face)
    first_passage = float(killed[face].sum())
    distance = int(np.min(np.abs(coordinates[face]).sum(axis=1)))
    # The anchor index is (0,0) and each mark changes exactly one coordinate
    # by one. Hitting any face therefore needs at least 'distance' marks.
    # Uniformization with the certified global rate gives a conservative
    # probability even if the numerical exponential truncates a very tiny tail.
    poisson_bound = float(poisson.sf(distance-1, seconds*np.max(energy)*header["unit_energy_exit_ceiling_per_s"]))
    with (directory/"endpoints.txt").open("w") as out:
        subprocess.run([probe, "--ensemble", str(n), *(str(y) for y in anchors)],
                       input=packet, text=True, stdout=out, check=True)
    with (directory/"endpoints.txt").open() as inp:
        tag = inp.readline().split()
        if len(tag) != 6 or tag[:5] != ["ENSEMBLE", "1", str(samples), str(seconds), str(seed)]:
            raise ValueError("sampled graph ensemble differs from the frozen design")
        events = int(tag[5])
        keys = {tuple(x.astype(int)): row for row, x in enumerate(states[:, 1:3])}
        counts = np.zeros(len(expected), dtype=int)
        for line in inp:
            mark, i, j, count = line.split()
            row = keys[int(i), int(j)]
            if mark != "COUNT" or counts[row] or int(count) <= 0:
                raise ValueError("invalid or duplicate sampled endpoint")
            counts[row] = int(count)
    if counts.sum() != samples or events <= 0:
        raise ArithmeticError("incomplete stationary ensemble")
    errors = []
    for axis in (1, 2):
        coordinate = states[:, axis].astype(int)
        bins = coordinate-coordinate.min()
        # Sum all states at each coordinate before taking the CDF. Sorting
        # individual nodes without grouping ties would test a different law.
        residual = np.bincount(bins, counts/samples-expected).cumsum()
        errors.append(float(np.max(np.abs(residual))))
    # Refusing or retaining a path at a computational boundary can change a
    # marginal CDF by at most its first-passage probability. The sampler also
    # refuses the complete ensemble on any actual box visit.
    passed = (first_passage <= poisson_bound+1.e-15 and
              max(errors)+radius+poisson_bound <= tolerance)
    save(directory/"summary.json", dict(cdf_errors=errors, family_radius=radius, tolerance=tolerance,
                                       events=events, occupied_nodes=int(np.count_nonzero(counts)),
                                       artificial_box_first_passage=first_passage,
                                       minimum_jumps_to_box=distance, box_poisson_upper=poisson_bound, passed=passed))
    if not passed:
        raise ArithmeticError("stationary sampler CDF exceeds its simultaneous allowance")
    print("PASS SO common-grid sampled distribution")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--probe", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path, help="new result directory")
    parser.add_argument("--pilot", action="store_true", help="extend the sequence to a finer graph")
    args = parser.parse_args()
    directory = args.output
    directory.mkdir(parents=True, exist_ok=False)
    probe = args.probe.resolve(strict=True)
    packet = subprocess.check_output([sys.executable, "-B", str(PHYSICS/"b9_exchange_reference.py"),
                                      "packet"], text=True)
    cells = (128, 256, 512, 1024) if args.pilot else (128, 256)
    # Predeclare the statistic and its allocation before running any graph.
    # The source test checks 2% on matched *discrete* signed-bin work. The
    # optional refinement also quotes the distance to the independent fine
    # frozen reference. An empirical 0.5% reference allocation has already
    # been checked for the three frozen moments, not for arbitrary spectra.
    anchor_file = Path(__file__).parent/"b9/solar_orbiter_grid_frozen_reference.json"
    anchor_hash = hashlib.sha256(anchor_file.read_bytes()).hexdigest()
    if anchor_hash != "9f8304e4b99459be98d395786a9037307f08d9691579c88eefa23941925ceb98":
        raise ValueError("the frozen fine-grid reference artifact changed")
    archived = json.loads(anchor_file.read_bytes())
    level, = archived["levels"]
    if level["cells"] != 5120 or not all(m["inside_reference_share"] for m in archived["coarse_predictions_vs_holdout"]):
        raise ValueError("frozen reference lacks its 5,120-cell phase and sensitivity checks")
    # The frozen master equation is linear in particle counts. The reference
    # used one particle per m³, so scale all three energy moments to 250/m³.
    fine = np.array(level["mean_J"])*250.
    inputs = (Path(__file__), PHYSICS/"solar_orbiter_joint_live.py",
              PHYSICS/"solar_orbiter_joint_continuum.py", PHYSICS/"solar_orbiter_qualification.py")
    design = dict(scope="stationary prescribed two-wave slab common-grid prototype",
                  axis_cells=cells, time_s=100., host_step_s=50., density_per_m3=250.,
                  fractional_matched_bin_L1_limit=.02, continuum_moment_allocation=.02,
                  reserved_frozen_reference_fraction=.005, frozen_fine_moments_J=fine.tolist(),
                  frozen_reference_summary_sha256=anchor_hash,
                  probe_sha256=hashlib.sha256(probe.read_bytes()).hexdigest(),
                  packet_sha256=hashlib.sha256(packet.encode("ascii")).hexdigest(),
                  source_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs})
    save(directory/"design.json", design)
    rows = []
    matched = True
    for n in cells:
        value = compare(probe, packet, directory, n)
        f = value["arms"]["frozen"]
        discrepancy = (np.r_[f["compiled_branch_J"], f["kinetic_J"]]-fine)/abs(fine)
        row = dict(axis_cells=n, frozen_relative_discrepancy=discrepancy.tolist(),
                   frozen_within_reserved_allocation=(abs(discrepancy)+.005 <= .02).tolist(),
                   contrast_J=value["contrast_J"])
        for arm, work in value["arms"].items():
            row[arm+"_matched_bin_L1_relative"] = work["matched_bin_L1_relative"]
            matched = matched and max(work["matched_bin_L1_relative"]) <= .02
        if value["contrast_J"] >= -2.e-10:
            matched = False
        rows.append(row)
    finest_frozen = all(rows[-1]["frozen_within_reserved_allocation"])
    save(directory/"summary.json", dict(design=design, levels=rows, matched_graph_work_pass=matched,
                                       finest_frozen_allocation_pass=finest_frozen))
    if not matched:
        raise ArithmeticError("signed spectral work or direction of live feedback misses the matched-grid gate")
    print("PASS SO common-grid matched work")
    if not finest_frozen:
        raise ArithmeticError("finest frozen work misses its reserved continuum allowance")
    score_sampler(probe, packet, directory/"sampler")


if __name__ == "__main__":
    main()
