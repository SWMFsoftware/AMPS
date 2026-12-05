"""Common-state full-orbit SW-1 current and signed electric work, Gaussian NORM.

See FO_WIND_HEATING_ATTRIBUTION.md. Only the selected arm enters the linked
Maxwell solve. Both source laws are independently replayed on every captured
microscopic state; comparisons never require two nonlinear histories to agree.
"""
import argparse
from itertools import product
import os
from pathlib import Path

import numpy as np

from application_screen import load_run, read_packet, run_case, sha, write_json
from fo_warm_comparison import name
from solver_config import check_receipts, cold_expected
from sw1_orbit_equivalence import components

CASES = tuple(product((64,), (101, 203), ("advective", "local-smoothed"), ("moving", "rest")))
CORNERS = tuple(product((0, 1), repeat=3))
TOL = 1e-10


def launch(archive, out, binary, revision):
    """Retain the archived physical stream, including its 8192 counter stride."""
    for key in list(os.environ):
        if key.startswith("AMPS_SCREEN_"):
            del os.environ[key]
    os.environ["AMPS_SCREEN_WIND_SOURCE"] = "1"
    out.mkdir()
    for case in CASES:
        count, seed, arm, frame = case
        parent = archive / "final-warm" / name(case)
        key = f"smoke-{frame}"
        base, config = read_packet(parent / "predictions.json", key)
        original = parent / "application-screen.params"
        if sha(original) != config["params_sha256"] or config["seed"] != seed:
            raise ValueError(f"archived inputs changed for {case}")
        header, *modes = original.read_text().splitlines()
        values = header.split()
        if (values[0], values[4], values[14]) != ("AS_PERIODIC_1", "32", "32"):
            raise ValueError("unrecognized archived SW-1 input")
        values[4], values[14] = "2", "1"
        packet_dir = out / ("input-" + name(case))
        packet_dir.mkdir()
        params = packet_dir / config["params_file"]
        params.write_text("\n".join([" ".join(values), *modes, ""]))
        config.update(steps=2, params_sha256=sha(params))
        base["cases"] = {key: config}
        packet = packet_dir / "predictions.json"
        write_json(packet, base)
        os.environ["AMPS_SCREEN_CURRENT_ESTIMATOR"] = arm
        print("Running", name(case), flush=True)
        if run_case(binary, packet, key, out / name(case), 4, "mpiexec", revision,
                    full_orbit=True, ppc=count):
            raise RuntimeError(f"MPI error in {name(case)}")


def read_parts(folder, kind, width, ranks):
    """Use memory maps so two million markers need never reside in a work array."""
    files = [folder / f"wind-source-v1-{kind}-{r}.bin" for r in range(ranks)]
    parts = []
    for path in files:
        if path.stat().st_size % (8*width):
            raise ValueError(f"partial capture record in {path}")
        parts.append(np.memmap(path, dtype=np.float64, mode="r").reshape(-1, width))
    return files, parts


def owned(parts, n):
    table = np.concatenate(parts)
    table = table[np.argsort(table[:, 0])]
    if not np.array_equal(table[:, 0], np.arange(n)) or not np.isfinite(table).all():
        raise ValueError("duplicate, missing or nonfinite owner/solver row")
    return table


def cic(x, dims):
    """Periodic CIC from physical indices, x fastest; pass x/h−1/2 for centres."""
    base = np.floor(x).astype(int)
    f = x-base
    for dx, dy, dz in CORNERS:
        cell = (base + [dx, dy, dz]) % dims
        key = cell[:, 0] + dims[0]*(cell[:, 1] + dims[1]*cell[:, 2])
        w = (f[:, 0] if dx else 1-f[:, 0]) * (f[:, 1] if dy else 1-f[:, 1]) * (f[:, 2] if dz else 1-f[:, 2])
        yield key, w


def gather(taps, field):
    return sum(w[:, None]*field[key] for key, w in taps)


def scatter(target, taps, values):
    for key, w in taps:
        for d in range(values.shape[1]):
            target[:, d] += np.bincount(key, weights=w*values[:, d], minlength=len(target))


def rotate(v, t):
    """Solve (I−cross_right(t)) vbar=v, t=q dt B/(2 m c), in Cartesian axes."""
    return (v + np.cross(v, t) + t*np.sum(v*t, axis=1)[:, None])/(1+np.sum(t*t, axis=1)[:, None])


def smooth(field, strides):
    result = field
    for stride in strides:
        for axis in (2, 1, 0):  # x, y, z on arrays indexed [z,y,x,component]
            result = .5*result + .25*(np.roll(result, stride, axis) + np.roll(result, -stride, axis))
    return result


def chunks(parts):
    for part in parts:
        for start in range(0, len(part), 32768):
            yield part[start:start+32768]


def replay_inputs(grid, parts, dims, h, dt):
    """Separate velocity smoothing, particle rotation and the actual 27-block M.

    Cross-check M E_m via D[alpha q dt/(2m) G E_m]. The particle re-deposit
    is independent of the solver's compact coefficient storage and halo path.
    No fitted parameter or uniform-background substitution enters either term.
    """
    n = len(grid)
    shape = (*dims[::-1], 3)
    moment = np.zeros((n, 4))
    counts = np.zeros(2, dtype=int)
    species_weight = np.zeros(2)
    for p in chunks(parts):
        if not np.isfinite(p).all() or np.any(p[:, 6] <= 0) or np.any(p[:, 8] <= 0) or np.any(p[:, 7] == 0):
            raise ValueError("invalid marker")
        ion = (p[:, 7] > 0).astype(int)
        counts += np.bincount(ion, minlength=2)
        species_weight += np.bincount(ion, weights=p[:, 6], minlength=2)
        m = p[:, 6]*p[:, 8]
        scatter(moment, cic(p[:, :3]/h, dims), np.column_stack((m, m[:, None]*p[:, 3:6])))
    if np.min(moment[:, 0]) <= 0:
        raise ValueError("empty owner on a declared full-support control")
    u = smooth((moment[:, 1:]/moment[:, :1]).reshape(shape), (1, 2, 1, 2, 1)).reshape(n, 3)
    b = grid[:, 1:4]
    bg = sum(np.roll(b.reshape(shape), (z, y, x), axis=(0, 1, 2))
             for x, y, z in CORNERS).reshape(n, 3)/8
    em = -np.cross(u, bg)  # c_sim=1 in this NORM build
    # Every 3x3 block contributes, including across the three periodic seams.
    # roll(-offset)[g] samples the field at g+offset.
    matrix = grid[:, 13:].reshape(n, 3, 3, 27)
    me = np.zeros_like(u)
    shifts = (0, -1, 1)
    for a in range(27):
        offset = [shifts[a//9], shifts[(a//3)%3], shifts[a%3]]
        neighbor = np.roll(em.reshape(shape), -np.array(offset), (0, 1, 2)).reshape(n, 3)
        me += np.einsum("nde,ne->nd", matrix[:, :, :, a], neighbor)
    deposit = np.zeros((n, 13))
    for p in chunks(parts):
        position = p[:, :3]/h
        taps = list(cic(position, dims))
        qmass = (dt/2*p[:, 7]/p[:, 8])[:, None]
        t = qmass*gather(cic(position-.5, dims), b)
        up = gather(taps, u)
        charge = p[:, 6]*p[:, 7]/h**3
        currents = np.column_stack((rotate(p[:, 3:6], t), rotate(up, t),
                                    rotate(qmass*gather(taps, em), t), up, np.ones(len(p))))
        scatter(deposit, taps, charge[:, None]*currents)
    lab, shift, particle_me, carried = (deposit[:, i:i+3] for i in (0, 3, 6, 9))
    # Split carried current again: collocated rho*U and the CIC interpolation
    # remainder D[G U]−rho U. Neutrality is global; rho at a corner may vary.
    rho_u = deposit[:, 12, None]*u
    return dict(lab=lab, shift=shift, me=me, particle_me=particle_me, carried=carried, charge=deposit[:,12],
                rho_u=rho_u, counts=counts, represented=species_weight)


def error_check(label, value, scale):
    error = float(np.max(np.abs(value)))
    bound = TOL * float(scale)
    if not np.isfinite(error) or not np.isfinite(bound) or error > bound:
        raise ValueError(f"{label}: observed {error:.9g}, bound {bound:.9g}")
    return error


def spectrum(field, current, shape, factor, archive=None, key=None):
    """Signed work with both conjugates (and only one copy of self-conjugate modes).

    numpy's forward-normalized full DFT gives sum_x E·J=N sum_k Re(E_k* J_k).
    The direct dot and the k=0 contribution use the actual motional background.
    """
    axes = (0, 1, 2)
    e = np.fft.fftn(field.reshape(*shape, 3), axes=axes, norm="forward")
    j = np.fft.fftn(current.reshape(*shape, 3), axes=axes, norm="forward")
    modes = factor*len(field)*np.sum((e.conj()*j).real, axis=3)
    if archive is not None:
        # Preserve complex Cartesian currents and every signed Fourier work
        # value. The small JSON report only lists the largest conjugate pairs.
        archive["E_mid"] = e
        archive[key+"_current"] = j
        archive[key+"_signed_work"] = modes
    power = np.sum(abs(j)**2, axis=3)
    direct = float(factor*np.sum(field*current))
    unsigned = float(abs(factor)*np.sum(abs(field*current)))
    parseval = error_check("Parseval", modes.sum()-direct, unsigned)
    # Store largest independent pairs in physical (kx,ky,kz) index order.
    # Rank by absolute *signed pair work*; do not silently discard the DC mode.
    index = np.arange(len(field)).reshape(shape)
    partner = index[np.ix_(*[(-np.arange(n)) % n for n in shape])]
    keep = index <= partner
    multiplicity = 1 + (index != partner).astype(int)
    pair = (modes*multiplicity)[keep]
    keys = np.argwhere(keep)
    largest = []
    for i in np.argsort(abs(pair))[-5:][::-1]:
        signed = (keys[i]+np.array(shape)//2) % shape-np.array(shape)//2
        largest.append(dict(mode=signed[::-1].tolist(), work=float(pair[i])))
    return dict(work=direct, mean_mode=float(modes.flat[0]), nonzero_modes=float(modes.ravel()[1:].sum()),
                rms=float(np.sqrt(power.sum())), peak_pairs=largest, parseval_error=parseval,
                unsigned_work=unsigned)


def short_mode_mask(shape):
    """Full-DFT mask for wavelength ≤4h along any axis, including exact equality."""
    high = np.zeros(shape, dtype=bool)
    for axis, freq in enumerate(np.ogrid[tuple(slice(0,s) for s in shape)]):
        # Bin N-1 represents −1. Counting it as a large positive wavenumber
        # would split conjugate modes and inflate the measured short-wave power.
        high |= np.minimum(freq, shape[axis]-freq)*4 >= shape[axis]
    return high


def score_case(archive, folder, case, spectral_dir, *, count_scan=False):
    count, seed, arm, frame = case
    manifest, packet, config, records = load_run(folder)
    # All count-scan arms use the original 64-marker physical packet. Only
    # the 64-marker count should have the exact archived random realization.
    parent_case = (64,seed,arm,frame) if count_scan else case
    parent = archive / "final-warm" / name(parent_case)
    parent_manifest, _, parent_config, parent_records = load_run(parent)
    expected = cold_expected(arm, 1)
    expected["dt"] = config["dt_omega_i"]/packet["scales"]["alfven_over_c"]
    check_receipts(folder / "stdout.log", [expected])
    steps = 32 if count_scan else 2
    if (manifest["ranks"] != 4 or manifest["threads"] != 1 or config["steps"] != steps
            or config["frame"] != frame or config["angle_deg"] != 45 or config["seed"] != seed
            or not np.array_equal(records["APP_SETUP"][()][5:], parent_records["APP_SETUP"][()][5:])):
        raise ValueError("unexpected physical configuration")
    if {k:v for k,v in config.items() if k not in ("steps","params_sha256")} != {
            k:v for k,v in parent_config.items() if k not in ("steps","params_sha256")}:
        raise ValueError("physical case differs from archived run")
    if not count_scan or count==64:
        bits = components(folder, steps, 4)
        parent_bits = components(parent, 32, 4)
        if any(bits[i][0,r] != parent_bits[i][0,r] for i in (0,1) for r in range(4)):
            raise ValueError("different initial fields or markers")
    # These two certificates qualify the capture. The existing physical
    # scorer independently requires every solve through step 32 to pass.
    residual = max(float(records["APP_RESIDUAL"][s,][0]) for s in (1,2))
    if residual > 1e-12:
        raise ValueError("failed independent solver certificate")
    setup = records["APP_SETUP"][()]
    dims = np.array(setup[:3], dtype=int)
    shape = tuple(dims[::-1])
    h, dt = setup[5:7]
    n = int(np.prod(dims))
    files, parts = read_parts(folder, "particles", 9, 4)
    gf, grids = read_parts(folder, "grid", 256, 4)
    rf, rows = read_parts(folder, "rhs", 6, 4)
    grid = owned(grids, n)
    rhs = owned(rows, 3*n)
    state = replay_inputs(grid, parts, dims, h, dt)
    target_weight = [records["APP_MOMENTS"][1,s][1] for s in (0,1)]
    if np.any(state["counts"] != count*n):
        raise ValueError("wrong species populations")
    error_check("represented populations", state["represented"]-target_weight, max(target_weight))
    lab, shift, me = (state[k] for k in ("lab","shift","me"))
    peculiar = lab-shift
    sp = smooth(peculiar.reshape(*shape,3), (1,)).reshape(n,3)
    adv = lab + (sp-peculiar)
    local = sp-me
    used = adv if arm=="advective" else local
    delta = adv-local
    e = grid[:, 4:7]
    scale = max(np.abs(a).max() for a in (lab, shift, me, sp, grid[:, 10:13]))
    beta = -4*np.pi*.5*dt
    if not np.array_equal(rhs[:,5], np.arange(3*n)%3) or not np.allclose(rhs[:,3], beta, rtol=1e-14, atol=0):
        raise ValueError("unexpected current component or RHS coefficient")
    stored, other, coeff = rhs[:,1:4].T
    rhs_scale = max(rhs[:,4]+abs(coeff*used.ravel()))
    checks = dict(lab=error_check("native laboratory deposit", lab-grid[:,7:10], scale),
                  mass=error_check("M E_m versus particle mass action", me-state["particle_me"], scale),
                  prepared=error_check("prepared source", used-grid[:,10:13], scale),
                  difference=error_check("two-source difference", delta-(shift+me), scale),
                  rhs=error_check("assembled GMRES source", stored-(other+coeff*used.ravel()), rhs_scale))
    # Predict the selected arm from its companion with one faulty term.
    # Test against the independently stored b, including vacuum and mass
    # contributions, so a missing term in the actual RHS is resolvable.
    direction = 1 if arm=="advective" else -1
    companion = local if arm=="advective" else adv
    faults = {}
    for fault, contrast in (("omit_shift",me),("omit_mass",shift),
                            ("reverse_shift",me-shift),("reverse_mass",shift-me)):
        bad_source = companion+direction*contrast
        faults[fault] = float(abs(stored-other-coeff*bad_source.ravel()).max()/(TOL*rhs_scale))
    if frame=="moving" and min(faults.values()) <= 1:
        raise ValueError("unresolved moving-frame source fault")
    parts_to_score = dict(shift=shift, mass_motional=me, difference=delta, carried=state["carried"],
                          rotation_remainder=shift-state["carried"]+me,
                          charge_times_velocity=state["rho_u"], shape_remainder=state["carried"]-state["rho_u"],
                          adv_minus_lab=adv-lab, local_minus_lab=local-lab)
    fourier = {}
    spec = {k:spectrum(e, a, shape, -dt*h**3, fourier, k) for k,a in parts_to_score.items()}
    measured = [float(line.split()[2]) for line in (folder/"stdout.log").read_text().splitlines()
                if line.startswith("ECSIM_COMOVING_WORK 2 ")]
    if len(measured)!=1:
        raise ValueError("missing or duplicate production signed work")
    selected = spec["adv_minus_lab" if arm=="advective" else "local_minus_lab"]
    checks["work"] = error_check("signed source work", selected["work"]-measured[0], selected["unsigned_work"])
    power = np.sum(abs(fourier["difference_current"])**2, axis=3)
    # Descriptive short-scale split: include a mode if its wavelength along
    # any mesh direction is 4h or shorter. Power is summed over the full DFT.
    high = short_mode_mask(shape)
    nr = np.linalg.norm(delta)
    spatial = dict(fraction_power_x=float(np.linalg.norm(delta[:,0])**2/nr**2),
                   fraction_power_four_cells_or_shorter=float(power[high].sum()/power.sum()),
                   relative_rms_error_charge_times_velocity=float(np.linalg.norm(delta-state["rho_u"])/nr),
                   relative_rms_error_carried=float(np.linalg.norm(delta-state["carried"])/nr),
                   largest_single_mode_power_fraction=float(power.max()/power.sum()))
    if count_scan:
        # Forward normalization makes the sum of Fourier powers the spatial
        # mean square. Charge is a corner CIC deposit; its units are in
        # Gaussian normalized charge per volume. Keep a direct charge
        # observable at rest, where multiplication by the wind gives zero.
        rho_k = np.fft.fftn(state["charge"].reshape(shape),norm="forward")
        fourier["corner_charge"] = rho_k
        spatial["short_charge_rms"] = float(np.linalg.norm(rho_k[high]))
        spatial["short_current_rms"] = float(np.sqrt(power[high].sum()))
        spatial["all_charge_rms"] = float(np.linalg.norm(rho_k))
        error_check("charge Parseval", np.linalg.norm(state["charge"])/np.sqrt(n)-
                    spatial["all_charge_rms"], spatial["all_charge_rms"])
        for spec in range(2):
            # Independently fixed n0*h^3 times the number of cells. Varying
            # marker statistics must not change the represented density.
            error_check("physical species density",state["represented"][spec]-setup[7]*h**3*n,setup[7]*h**3*n)
    file = spectral_dir / (name(case)+".npz")
    np.savez_compressed(file, **fourier)
    return dict(frame=frame, seed=seed, arm=arm, checks=checks, scale=scale,
                fault_to_budget=faults, maximum_residual=residual, owner_count=n, marker_counts=state["counts"].tolist(),
                work=spec, spatial=spatial, work_factor=-dt*h**3, observed_work=measured[0],
                binary_sha256=manifest["executable_sha256"],
                parent_binary_sha256=parent_manifest["executable_sha256"], spectral_sha256=sha(file),
                inputs={p.name:sha(p) for p in [*files,*gf,*rf,folder/"application-screen.params",folder/"stdout.log"]})


def paired_work(spectral_dir, results, seed, frame):
    """Exact two-state product rule for the observed difference of source work.

    Let A and L be source increments relative to the laboratory current and
    let bars average the two linked states. Δ(E·J) = Ebar·ΔJ + ΔE·Jbar.
    Split ΔJ further into the average source-law contrast on identical inputs
    and the difference of the law-averaged sources on the two evolving states.
    This isolates input-history differences without assuming identical fields.
    All vectors here are full complex DFTs with normalization 1/N.
    """
    a, l = [name((64,seed,arm,frame)) for arm in ("advective","local-smoothed")]
    with np.load(spectral_dir/(a+".npz")) as sa, np.load(spectral_dir/(l+".npz")) as sl:
        ea, el = sa["E_mid"], sl["E_mid"]
        aa, al = sa["adv_minus_lab_current"], sl["adv_minus_lab_current"]
        la, ll = sa["local_minus_lab_current"], sl["local_minus_lab_current"]
        ebar = (ea+el)/2
        factor = results[a]["work_factor"]*results[a]["owner_count"]
        def dot(e,j):
            return float(factor*np.vdot(e,j).real)
        law = dot(ebar, ((aa-la)+(al-ll))/2)
        history = dot(ebar, ((aa-al)+(la-ll))/2)
        response = dot(ea-el, (aa+ll)/2)
        observed = results[a]["observed_work"]-results[l]["observed_work"]
        scale = results[a]["work"]["adv_minus_lab"]["unsigned_work"]+results[l]["work"]["local_minus_lab"]["unsigned_work"]
        error_check("two-trajectory signed product rule", law+history+response-observed, scale)
        return dict(observed=observed, source_law=law, input_history=history, electric_response=response)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    for command in ("launch", "score"):
        p = sub.add_parser(command)
        p.add_argument("archive", type=Path)
        p.add_argument("runs", type=Path)
        if command=="launch":
            p.add_argument("binary", type=Path)
            p.add_argument("revision")
        else:
            p.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.command=="launch":
        launch(args.archive.resolve(), args.runs.resolve(), args.binary.resolve(), args.revision)
        return
    results = {}
    spectral_dir = args.output.parent/(args.output.stem+"-spectra")
    spectral_dir.mkdir()
    for case in CASES:
        print("Scoring", name(case), flush=True)
        results[name(case)] = score_case(args.archive, args.runs/name(case), case, spectral_dir)
    if len({v["binary_sha256"] for v in results.values()})!=1:
        raise ValueError("binary differs across cases")
    paired = {}
    for seed, arm in product((101,203), ("advective","local-smoothed")):
        moving, rest = [results[name((64,seed,arm,f))]["work"] for f in ("moving","rest")]
        paired[f"{arm}-{seed}"] = {k:moving[k]["work"]-rest[k]["work"] for k in moving}
    budgets = {f"{seed}-{frame}":paired_work(spectral_dir, results, seed, frame)
               for seed, frame in product((101,203), ("moving","rest"))}
    write_json(args.output, dict(status="PASS", runs=results, moving_minus_rest_work=paired,
                                 observed_work_decomposition=budgets))


if __name__=="__main__":
    main()
