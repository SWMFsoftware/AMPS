"""Score live AMPS cochain vacuum histories with independent sparse Maxwell solves."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse.linalg import LinearOperator, cg, splu

import fo_amr_cochain_transfer as cochain
from fo_amr_linked_audit import mesh_geometry, parse


INVERSE_STEPS = (32, 64, 128)
HISTORY_LIMIT = 2.e-11
STATE_LIMIT = 2.e-10
COLUMNS = (
    "inverse_step", "step", "time", "energy", "weak_electric", "magnetic",
    "ampere_row", "faraday_row", "iterations",
)


def launch_potential(key):
    axes, lo, width = key
    d, = axes
    xyz = np.array(lo, dtype=float) / 4
    xyz[d] += width / 8
    u = (xyz - (4., 2., 2.)) / 2
    bump = np.maximum(0., 1. - u*u)**2
    return width / 4 * (1., -.5, .25)[d] * np.prod(bump)


class Reference:
    def __init__(self, refined):
        self.leaves = mesh_geometry(refined)
        self.trace = [cochain.transfers(self.leaves, degree) for degree in range(4)]
        (self.G, self.C, self.D), _, defects = cochain.differentials(self.leaves, self.trace)
        if max(defects) != 0.:
            raise ValueError("independent hanging trace failed its incidence identity")
        self.keys = [data[1] for data in self.trace]
        self.ME, self.MB = (
            cochain.metric(self.leaves, self.trace[d][0], d, .25).astype(float).tocsr()
            for d in (1, 2)
        )
        self.ME_lu = splu(self.ME.tocsc())
        self.inverse = LinearOperator(self.ME.shape, self.ME_lu.solve)
        self.weak_ampere = self.C.T @ self.MB
        self.curl_metric_curl = self.weak_ampere @ self.C
        a = np.array([launch_potential(key) for key in self.keys[1]])
        self.e0 = np.zeros_like(a)
        self.b0 = self.C @ a
        self.initial_energy = self.energy(self.e0, self.b0)
        self.ne, self.nb = len(self.e0), len(self.b0)

    def energy(self, e, b):
        return .5*(e @ (self.ME @ e) + b @ (self.MB @ b))

    def phase_error(self, e, b, target_e, target_b):
        return float(np.sqrt(self.energy(e-target_e, b-target_b)/self.initial_energy))

    def midpoint(self, inverse_dt):
        dt = 1/inverse_dt
        schur = self.ME + (dt / 2)**2 * self.curl_metric_curl
        e, b = self.e0.copy(), self.b0.copy()
        all_e, all_b = [e], [b]
        for _ in range(inverse_dt//4):
            rhs = self.ME @ e + (dt / 2)*(self.weak_ampere @ b)
            # Unlike the AMPS-linked Jacobi/owner-assembled solver, this
            # matrix and full mass preconditioner use the independently
            # quadrature-checked global sparse assembly.
            mid, status = cg(schur, rhs, x0=e, M=self.inverse, tol=3e-15, atol=0., maxiter=120)
            if status != 0:
                raise ValueError(f"reference midpoint failed to solve, CG code {status}")
            e = 2*mid-e
            b = b-dt*(self.C @ mid)
            all_e.append(e)
            all_b.append(b)
        return np.array(all_e), np.array(all_b)

    def continuous(self, rtol, atol):
        def rhs(_, y):
            e, b = y[:self.ne], y[self.ne:]
            return np.r_[self.ME_lu.solve(self.weak_ampere @ b), -(self.C @ e)]
        # DOP853 advances the continuous-in-time semidiscrete equations.
        # This time reference has no midpoint dispersive error and uses
        # exactly the same compatible spatial operator on a given mesh.
        out = solve_ivp(rhs, (0., .25), np.r_[self.e0, self.b0], method="DOP853",
                        rtol=rtol, atol=atol, t_eval=[.25])
        if not out.success or not np.isfinite(out.y).all():
            raise ValueError("reference DOP853 failed to advance")
        return out.y[:self.ne, -1], out.y[self.ne:, -1], out.nfev


def load(packet, ranks, refined, ref):
    geometry = packet / "linked-cochain.tsv"
    meta, leaves, dofs, _, checks, crosswalk = parse(geometry)
    if (meta[:3] != (ranks, int(refined), len(ref.leaves))
            or set(leaves) != {(leaf.lower, leaf.size) for leaf in ref.leaves}
            or set(leaves.values()) != set(range(ranks))
            or any(set(dofs[d]) != set(ref.keys[d]) for d in range(4))
            or max(abs(x) for x in crosswalk) != 0.
            or any(checks[n] != 0. for n in ("grad_transfer", "curl_transfer", "div_transfer", "curl_grad", "div_curl"))):
        raise ValueError(f"Unexpected live ownership, degrees or compatibility {geometry}")
    where = [{key:i for i, key in enumerate(dofs[d])} for d in (1, 2)]
    electric, magnetic = [[lookup[k] for k in key] for lookup, key in zip(where, ref.keys[1:3])]
    binary = packet / "linked-vacuum.f64"
    data = np.fromfile(binary, dtype="=f8")
    cols = len(COLUMNS)+ref.ne+ref.nb
    expected_count = sum(dt//4+1 for dt in INVERSE_STEPS)
    if (not np.array_equal(data[:5], [1., ref.ne, ref.nb, ranks, len(INVERSE_STEPS)])
            or len(data) != 5+cols*expected_count or not np.isfinite(data).all()):
        raise ValueError(f"Malformed cochain field receipt {binary}")
    data = data[5:].reshape(expected_count, cols)
    groups = []
    for inverse_dt in INVERSE_STEPS:
        arr = data[data[:,0] == inverse_dt]
        n = inverse_dt//4
        if (len(arr) != n+1 or not np.array_equal(arr[:,1], np.arange(n+1))
                or not np.array_equal(arr[:,2], np.arange(n+1)/inverse_dt)
                or arr[0,8] != 0 or np.any(arr[1:,8] < 1)
                or np.any(arr[1:,8] >= 600) or not np.all(arr[:,8] == arr[:,8].astype(int))):
            raise ValueError("Noncanonical step time or Krylov receipt")
        groups.append((arr[:, :len(COLUMNS)], arr[:, len(COLUMNS)+np.array(electric)],
                       arr[:, len(COLUMNS)+ref.ne+np.array(magnetic)]))
    return groups, hashlib.sha256(binary.read_bytes()).hexdigest()


def scale_error(data, reference):
    return float(np.max(np.linalg.norm(data-reference, axis=1)/
                        np.maximum(1., np.linalg.norm(reference, axis=1))))


def measure(ref, metadata, e, b, dt):
    columns = []
    wrong_faraday = 0.
    for n, (en, bn) in enumerate(zip(e, b)):
        weighted_e = ref.ME @ en
        weak_e = np.max(abs(ref.G.T @ weighted_e))/max(1., np.max(abs(weighted_e)))
        div_b = np.max(abs(ref.D @ bn))/max(1., np.max(abs(bn)))
        energy = ref.energy(en, bn)
        ampere, faraday = 0., 0.
        if n:
            before_e, before_b = e[n-1], b[n-1]
            e_source = dt*(ref.weak_ampere @ ((bn+before_b)*.5))
            e_change = ref.ME @ (en-before_e)
            ampere = np.max(abs(e_change-e_source))/max(1., np.max(abs(e_change)), np.max(abs(e_source)))
            b_source = dt*(ref.C @ ((en+before_e)*.5))
            b_change = bn-before_b
            b_scale = max(1., np.max(abs(bn)), np.max(abs(before_b)))
            faraday = np.max(abs(b_change+b_source))/b_scale
            wrong_faraday = max(wrong_faraday, np.max(abs(b_change-b_source))/b_scale)
        columns.append((energy, weak_e, div_b, ampere, faraday))
    measured = np.array(columns)
    stats = dict(zip(("energy_drift", "weak_electric", "magnetic", "ampere_row", "faraday_row"),
                     map(float, np.max(abs(measured / np.r_[ref.initial_energy, np.ones(4)]-[1,0,0,0,0]), axis=0))))
    # The separately measured archived monitor values must match the
    # receipt. Compare after normalizing both energy readings by launch energy.
    receipt = float(np.max(abs(measured-metadata[:,3:8]) / np.r_[ref.initial_energy, np.ones(4)]))
    altered_e = e[-1:].copy()
    altered_e[0,np.argmax(abs(altered_e[0]))] += 1.e-5
    perturbation = scale_error(altered_e, e[-1:])
    return stats, receipt, wrong_faraday, perturbation


def campaign(packet, name):
    refined = name == "mixed"
    ref = Reference(refined)
    # Require the manufactured launch to drive a resolved change of flux
    # on the refined x face at x=4. In the hanging space the compatible
    # coarse face carries that flux and its fine traces are constrained.
    interface = np.array([key[0] == (1,2) and key[1][0] == 16 and
                          max(key[1][1:]) < 16 for key in ref.keys[2]])
    if not np.any(interface):
        raise ValueError("missing x-normal interface face keys")
    exact = ref.continuous(2e-12, 2e-13)
    tighter = ref.continuous(5e-13, 5e-14)
    oracle_gap = ref.phase_error(*exact[:2], *tighter[:2])
    midpoint = [ref.midpoint(dt) for dt in INVERSE_STEPS]
    layouts = [load(packet/f"{name}-{r}", r, refined, ref) for r in (1, 4)]
    output = {}
    for (groups, digest), ranks in zip(layouts, (1, 4)):
        results = []
        for (metadata, e, b), (want_e, want_b), s in zip(groups, midpoint, INVERSE_STEPS):
            stats, receipt, sign, perturbation = measure(ref, metadata, e, b, 1/s)
            error_e, error_b = scale_error(e, want_e), scale_error(b, want_b)
            interface_signal = float(np.max(abs(b[:,interface]-ref.b0[interface])))
            error_time = ref.phase_error(e[-1], b[-1], *tighter[:2])
            ok = (max(stats.values()) <= HISTORY_LIMIT and receipt <= HISTORY_LIMIT and
                  max(error_e,error_b) <= STATE_LIMIT and sign > HISTORY_LIMIT and
                  perturbation > STATE_LIMIT and interface_signal > STATE_LIMIT)
            results.append(dict(inverse_dt=s, steps=len(e)-1, pass_=ok, independent=stats,
                                monitor_disagreement=receipt, max_state_errors=[error_e,error_b],
                                phase_error_final=error_time, interface_face_flux_change=interface_signal,
                                wrong_faraday_sign_defect=sign, perturbed_state_defect=perturbation,
                                max_iterations=int(np.max(metadata[:,8]))))
        errors = [r["phase_error_final"] for r in results]
        ratios = [a/b for a, b in zip(errors, errors[1:])]
        output[str(ranks)] = dict(steps=results, temporal_ratios=ratios,
                                  temporal_pass=errors[2] < errors[0] and all(3.5 <= r <= 4.5 for r in ratios),
                                  history_sha256=digest)
    paired = [[scale_error(a[1],b[1]),scale_error(a[2],b[2])] for a,b in zip(layouts[0][0],layouts[1][0])]
    smallest_time_error = min(r["phase_error_final"] for arm in output.values() for r in arm["steps"])
    support_pass = oracle_gap <= min(1e-9, smallest_time_error/100)
    ok = all(r["temporal_pass"] and all(s["pass_"] for s in r["steps"]) for r in output.values())
    return dict(status="PASS" if ok and max(map(max,paired)) <= STATE_LIMIT and support_pass else "FAIL",
                dt_limit=HISTORY_LIMIT, state_limit=STATE_LIMIT, layouts=output, rank_errors=paired,
                launch_energy=float(ref.initial_energy), dop853_rhs_evaluations=[exact[2],tighter[2]],
                oracle_support=dict(pass_=support_pass, normalized_difference=oracle_gap),
                interface_face_keys=int(np.count_nonzero(interface)))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("packet", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--uniform-only", action="store_true")
    a = p.parse_args()
    try:
        arms = {"uniform": campaign(a.packet, "uniform")}
        if not a.uniform_only and arms["uniform"]["status"] == "PASS":
            arms["mixed"] = campaign(a.packet, "mixed")
        status = "PASS" if all(r["status"] == "PASS" for r in arms.values()) else "FAIL"
        result = dict(status=status, arms=arms,
                      qualification=dict(production_amr="SKIPPED", wave_scattering="SKIPPED", particles="SKIPPED"))
    except (OSError, ValueError) as error:
        result = dict(status="ERROR", diagnostic=str(error))
    with a.output.open("x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")
    print(result["status"], flush=True)
    return 0 if result["status"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
