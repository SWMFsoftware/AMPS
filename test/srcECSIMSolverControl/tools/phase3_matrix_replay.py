#!/usr/bin/env python3
"""Replay the periodic ECSIM field solves from a Phase-3 development dump."""
import argparse
from dataclasses import dataclass
from decimal import Decimal, localcontext
from fractions import Fraction
import json
from pathlib import Path

import numpy as np


@dataclass
class System:
    # The C-order vector layout is (z, y, x, component), with 3 components.
    shape: tuple
    columns: np.ndarray
    coefficients: np.ndarray
    vacuum: np.ndarray
    rhs: np.ndarray
    solution: np.ndarray
    tolerance: float
    iterations: int
    restarts: int
    production_report: dict

    def apply(self, vector):
        return np.sum(self.coefficients * vector[self.columns], axis=1)


def read_system(directory, step):
    pattern = f"phase3_matrix_n{step:04d}_r*.txt"
    files = sorted(directory.glob(pattern))
    if not files:
        raise ValueError(f"no matrix files for step {step}")
    rows = {}
    common_header = None
    for expected_rank, path in enumerate(files):
        with path.open() as stream:
            tag, n, rank, ranks, nx, ny, nz, count, tol, cap, resets, iters, rho, pc = stream.readline().split()
            if (tag != "AMPS_ECSIM_MATRIX_1" or int(n) != step
                    or int(rank) != expected_rank or int(ranks) != len(files)):
                raise ValueError(f"incomplete or mismatched rank records in {path}")
            header = (nx, ny, nz, tol, cap, resets, iters, rho, pc)
            if common_header is not None and header != common_header:
                raise ValueError(f"inconsistent solve metadata in {path}")
            common_header = header
            for _ in range(int(count)):
                row_tag, index, b, x, entries = stream.readline().split()
                row_index = int(index)
                if row_tag != "R" or row_index in rows:
                    raise ValueError(f"invalid or duplicate row {index} in {path}")
                columns, coefficients, vacuum = [], [], []
                for _ in range(int(entries)):
                    column_tag, column, a, av = stream.readline().split()
                    if column_tag != "C":
                        raise ValueError(f"invalid column record in {path}")
                    columns.append(int(column))
                    coefficients.append(float(a))
                    vacuum.append(float(av))
                if not columns or len(set(columns)) != len(columns):
                    raise ValueError(f"empty row or duplicate columns in row {index}")
                rows[row_index] = (float(b), float(x), columns, coefficients, vacuum)
            if stream.read().strip():
                raise ValueError(f"unexpected trailing data in {path}")

    shape = (int(nz), int(ny), int(nx))
    size = 3 * np.prod(shape)
    if min(shape) < 3 or sorted(rows) != list(range(size)):
        raise ValueError("expected one owned row per component of each periodic corner")
    width = max(len(row[2]) for row in rows.values())
    columns = np.zeros((size, width), dtype=np.intp)
    coefficients, vacuum = np.zeros_like(columns, dtype=float), np.zeros_like(columns, dtype=float)
    rhs, solution = np.empty(size), np.empty(size)
    for index, (b, x, c, a, av) in rows.items():
        if min(c) < 0 or max(c) >= size:
            raise ValueError(f"invalid column index in row {index}")
        rhs[index], solution[index] = b, x
        columns[index, :len(c)] = c
        coefficients[index, :len(c)], vacuum[index, :len(c)] = a, av
    if not all(np.all(np.isfinite(vec)) for vec in (rhs, solution, coefficients, vacuum)):
        raise ValueError("matrix, RHS and solution must be finite")
    if not (0 < float(tol) < 1 and int(cap) > 0 and int(resets) >= 0 and np.isfinite(float(rho))):
        raise ValueError("invalid production solver metadata")
    return System(shape, columns, coefficients, vacuum, rhs, solution,
                  float(tol), int(cap), int(resets),
                  {"preconditioner": pc, "iterations": int(iters), "reported_relative_residual": float(rho)})


def periodic_stencils(system):
    """Unwrap each corner's 27 offsets in physical order, preserving 3x3 blocks."""
    n = system.rhs.size
    offsets = np.array(np.unravel_index(system.columns // 3, system.shape))
    coordinates = np.array(np.unravel_index(np.arange(n) // 3, system.shape))
    period = np.array(system.shape)[:, None, None]
    offsets = (offsets - coordinates[:, :, None] + 1) % period - 1
    active = (system.coefficients != 0) | (system.vacuum != 0)
    if np.any(offsets[:, active] > 1):
        raise ValueError("assembled matrix reaches beyond the compact periodic stencil")
    shifted = offsets[:, active] + 1
    stencil_column = ((9*shifted[0] + 3*shifted[1] + shifted[2])*3
                      + (system.columns[active] % 3))
    row = np.nonzero(active)[0]

    def reorder(values):
        stencil = np.zeros((n, 81))
        stencil[row, stencil_column] = values[active]
        return stencil.reshape(-1, 3, 3, 3, 3, 3).transpose(0, 2, 3, 4, 1, 5)

    return reorder(system.coefficients), reorder(system.vacuum)


def reference_inverse(stencil, shape):
    """Invert a one-cell block-circulant reference, P r(g) = Σ P_d r(g+d)."""
    symbol_input = np.zeros(shape + (3, 3))
    for offset in np.ndindex(3, 3, 3):
        # ifft gives the +ik·d phase of the forward operator on a Fourier mode.
        mesh_offset = tuple((i-1) % width for i, width in zip(offset, shape))
        symbol_input[mesh_offset] = stencil[offset]
    symbol = np.fft.ifftn(symbol_input, axes=(0, 1, 2)) * np.prod(shape)
    inverse = np.linalg.inv(symbol.reshape(-1, 3, 3)).reshape(symbol.shape)

    def apply(vector):
        modes = np.fft.fftn(vector.reshape(shape+(3,)), axes=(0, 1, 2))
        result = np.fft.ifftn(np.einsum("...ij,...j->...i", inverse, modes), axes=(0, 1, 2))
        return result.real.ravel()

    return apply


def stencil_defect(stencils, reference):
    # Relative infinity norm of A-Pref, including each off-diagonal block and
    # neighbour. This catches loss of translation symmetry as particles move.
    return float(np.max(np.sum(np.abs(stencils-reference), axis=(1, 2, 3, 5)))
                 / np.max(np.sum(np.abs(stencils), axis=(1, 2, 3, 5))))


def solve(system, inverse, certify=None):
    """Modified Gram-Schmidt GMRES with right preconditioning.

    Match the linked solver's zero start per call and iterative-refinement
    policy. Recompute b-Ax on the original matrix after each call. NumPy
    evaluation and summation order differ from the linked SWMF/MPI solver.
    """
    rhs = system.rhs
    x = np.zeros_like(rhs)
    residual = rhs.copy()
    norm_b = np.linalg.norm(rhs)
    rho = 0.0 if norm_b == 0 else 1.0
    counts = []
    certificates = []
    if certify is not None and norm_b == 0.0:
        certificates.append(certify(x).report())
    for _ in range(system.restarts + 1):
        if rho <= system.tolerance:
            break
        target = max(np.finfo(float).eps*rho, system.tolerance)*norm_b
        limit = min(system.iterations, len(rhs))
        basis = np.empty((limit+1, len(rhs)))
        h = np.zeros((limit+1, limit))
        cosine, sine = np.zeros(limit), np.zeros(limit)
        g = np.zeros(limit+1)
        g[0] = np.linalg.norm(residual)
        basis[0] = residual/g[0]

        for j in range(limit):
            w = system.apply(inverse(basis[j]))
            for i in range(j+1):
                h[i, j] = np.dot(basis[i], w)
                w -= h[i, j]*basis[i]
            next_norm = np.linalg.norm(w)
            h[j+1, j] = next_norm
            for i in range(j):
                top, bottom = h[i, j], h[i+1, j]
                h[i, j] = cosine[i]*top + sine[i]*bottom
                h[i+1, j] = -sine[i]*top + cosine[i]*bottom
            diagonal = np.hypot(h[j, j], next_norm)
            if diagonal == 0:
                raise ValueError("singular Krylov projection on recorded system")
            cosine[j], sine[j] = h[j, j]/diagonal, next_norm/diagonal
            h[j, j] = diagonal
            g[j+1], g[j] = -sine[j]*g[j], cosine[j]*g[j]
            if abs(g[j+1]) <= target or next_norm == 0:
                break
            basis[j+1] = w/next_norm

        used = j+1
        triangular = np.triu(h[:used, :used])
        x += inverse(np.linalg.solve(triangular, g[:used]) @ basis[:used])
        counts.append(used)
        if certify is None:
            residual = rhs - system.apply(x)
        else:
            check = certify(x)
            certificates.append(check.report())
            if check.residual is None:
                break
            residual = check.residual
        rho = np.linalg.norm(residual)/norm_b
        if certify is not None:
            if check.status != "definite_miss":
                break
            # A definite miss goes through the existing refinement loop even
            # if the rounded central estimate happens to reach tolerance.
            rho = max(rho, check.interval[0])
    reached = bool(rho <= system.tolerance)
    verification = len(counts)
    if certify is not None:
        reached = bool(certificates and certificates[-1]["status"] == "certified")
        verification = len(certificates)
    result = {"iterations_per_call": counts, "operator_applications": sum(counts)+verification,
              "relative_residual": float(rho), "reached_tolerance": reached}
    if certify is not None:
        result["certificates"] = certificates
    return result


def replay(system, certify=None):
    assembled, vacuum = periodic_stencils(system)
    # Centre the average on an actual row. Direct summation of thousands of
    # identical binary64 coefficients can create an artificial symmetry defect.
    reference = assembled[0] + (assembled-assembled[0]).mean(axis=0)
    vacuum_reference = vacuum[0] + (vacuum-vacuum[0]).mean(axis=0)
    vacuum_defect = stencil_defect(vacuum, vacuum_reference)
    if vacuum_defect > 128*np.finfo(float).eps:
        raise ValueError("vacuum rows do not define a one-cell periodic reference")
    identity = np.eye(3)
    # C1 is the linked BlockJacobiMass rule P_g = I+(A-A_vac)_{gg}.
    # C2 inverts the vacuum stencil, including its identity contribution
    # on the longitudinal and Nyquist null modes of curl_h curl_h.
    # C3 inverts the one-cell translation average of the full assembled A,
    # including consistent off-diagonal mass terms. Taking an average makes
    # it a reference even when the actual particles are no longer periodic
    # at the cell scale. Every Krylov product still uses the full original A.
    local_mass = assembled[:, 1, 1, 1] - vacuum[:, 1, 1, 1]
    local_inverse = np.linalg.inv(identity + local_mass)

    def mass_block(vector):
        return np.einsum("nij,nj->ni", local_inverse, vector.reshape(-1, 3)).ravel()

    # Independently check the residual in canonical ordering at the *linked*
    # solution, using long-double products and sums on the original rows.
    b = system.rhs.astype(np.longdouble)
    x = system.solution.astype(np.longdouble)
    norm_b = np.sqrt(b @ b)
    residual = b - system.apply(x)
    residual_norm = np.sqrt(residual @ residual)
    relative = (residual_norm/norm_b if norm_b > 0 else 0.0 if residual_norm == 0 else np.inf)
    if not np.isfinite(relative):
        raise ValueError("zero RHS with nonzero linked residual")
    candidates = {
        "none": lambda vector: vector,
        "mass_block": mass_block,
        "vacuum_fft": reference_inverse(vacuum_reference, system.shape),
        "averaged_assembled_fft": reference_inverse(reference, system.shape),
    }
    report = {
        "scope": "development replay, periodic compact rows",
        "shape_zyx": system.shape,
        "tolerance": system.tolerance,
        "max_iterations_per_call": system.iterations,
        "max_refinement_restarts": system.restarts,
        "production": dict(system.production_report, rhs_norm=float(norm_b),
                           independently_recomputed_residual=float(relative)),
        "relative_inf_norm_assembled_symmetry_defect": stencil_defect(assembled, reference),
        "relative_inf_norm_vacuum_symmetry_defect": vacuum_defect,
        "candidates": {name: solve(system, inverse, certify) for name, inverse in candidates.items()},
    }
    if certify is not None:
        report["production"]["compensated_residual_certificate"] = certify(system.solution).report()
    return report


def exact_residual(system):
    """Certification oracle for small dumps, using the exact represented A,b,x.

    Accumulate dyadic products and the squared norms as rational numbers.
    Compare ||b-Ax||² against τ²||b||² before performing any square root.
    The returned binary64 endpoints bracket the exact ratio by verified
    squared comparisons. Decimal sqrt only supplies the initial guess.
    """
    x = list(map(Fraction, system.solution.tolist()))
    b = list(map(Fraction, system.rhs.tolist()))
    r2, b2 = Fraction(0), Fraction(0)
    for row, rhs in enumerate(b):
        residual = rhs
        for col, a in zip(system.columns[row], system.coefficients[row]):
            if a != 0 and x[col]:
                residual -= Fraction(float(a))*x[col]
        r2 += residual*residual
        b2 += rhs*rhs
    if not b2:
        return {"zero_rhs": True, "residual_exactly_zero": not r2,
                "relative_residual_bound": [0.0, 0.0] if not r2 else ["+inf", "+inf"],
                "within_tolerance": not r2}

    squared_ratio = r2/b2
    within = r2 <= Fraction(system.tolerance)**2*b2
    with localcontext() as context:
        context.prec = 80
        estimate = float((Decimal(squared_ratio.numerator)/Decimal(squared_ratio.denominator)).sqrt())
    if np.isfinite(estimate):
        nearest_square = Fraction(estimate)**2
        lo = float(np.nextafter(estimate, 0.0)) if nearest_square > squared_ratio else estimate
        hi = float(np.nextafter(estimate, np.inf)) if nearest_square < squared_ratio else estimate
    else:
        lo, hi = np.finfo(float).max, np.inf
    if not (Fraction(lo)**2 <= squared_ratio and (not np.isfinite(hi) or Fraction(hi)**2 >= squared_ratio)):
        raise ValueError("could not enclose the exact original-system residual")
    return {"zero_rhs": False, "residual_exactly_zero": not r2,
            "relative_residual_bound": [lo, hi if np.isfinite(hi) else "+inf"],
            "within_tolerance": within}


def exact_field_update_terms(system, old, new, conversion, theta, spacing, check):
    """Return the two signed numerical sources in the periodic Gauss ledger.

    Inputs old/new are in the represented field-buffer units. The solver
    unknown and b use the original Gaussian units. The two signed terms are
    div_h[E_conv(E_new-E_old) - x/theta] and -div_h(r)/theta. The charge and
    current ledger requires additional production records.
    """
    if check.residual is None:
        raise ValueError("field-update witness requires bounded signed residual components")
    if any(not np.isfinite(v) or v <= 0 for v in (conversion, theta, spacing)):
        raise ValueError("invalid field-update units, time centring or mesh spacing")
    scale, theta, spacing = map(Fraction, (conversion, theta, spacing))
    defect = [scale*(Fraction(float(b))-Fraction(float(a))) - Fraction(float(x))/theta
              for a, b, x in zip(old, new, system.solution)]

    def face_difference(entries, sign):
        # Reproduce the uniform periodic geometry of ComputeDivE.
        # Each component uses the four transverse corners on each face.
        field = np.asarray(entries, dtype=object).reshape(system.shape+(3,))
        total = np.zeros(system.shape, dtype=object)
        for component, axis in enumerate((2, 1, 0)):
            faces = field[..., component]
            for transverse in (d for d in range(3) if d != axis):
                faces = faces + np.roll(faces, -1, axis=transverse)
            total += np.roll(faces, -1, axis=axis) + sign*faces
        return total.ravel()/(4*spacing)

    storage = face_difference(defect, -1)
    solver = -face_difference([Fraction(float(r)) for r in check.residual], -1)/theta
    # Propagate |div_h| applied to the component error bounds. The plus
    # sign adds both sides of each face. No cancellation is assumed.
    solver_error = face_difference([Fraction(float(e)) for e in check.component_error], 1)/theta
    return storage, solver, solver_error


def field_update_report(directory, step, system, check):
    data = np.fromfile(directory/f"gcv11_dump_n{step:04d}.bin", dtype=np.float64)
    x, b, old, _, new, _ = data.reshape(6, system.rhs.size)
    if (not np.array_equal(x, system.solution) or not np.array_equal(b, system.rhs)
            or not np.isfinite(old).all() or not np.isfinite(new).all()):
        raise ValueError("field dumps and represented system disagree")
    manifest = dict(line.split(maxsplit=1) for line in
                    (directory/"gcv11_manifest.txt").read_text().splitlines()
                    if len(line.split(maxsplit=1)) == 2)
    conversion = float(manifest["ecsim_E_conv"])
    theta = float(manifest["ecsim_theta"])
    spacing = float(manifest["cell_size"])*float(manifest["ecsim_length_conv"])
    storage, solver, error = exact_field_update_terms(system, old, new, conversion,
                                                      theta, spacing, check)
    if sum(storage) != 0 or sum(solver) != 0:
        raise ValueError("periodic field-update terms do not telescope")

    # The reported norms are descriptive. The per-cell terms and bounds
    # above are rational, based on the exact represented inputs.
    storage_norm, solver_norm, error_norm = (float(np.linalg.norm(v.astype(float)))
                                            for v in (storage, solver, error))
    return {"units": "Gaussian ECSIM divergence units",
            "storage_divergence_norm": storage_norm,
            "solver_divergence_norm": solver_norm,
            "solver_divergence_error_bound_norm_estimate": error_norm,
            "storage_to_solver_norm_ratio": storage_norm/solver_norm if solver_norm else None}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--step", type=int, required=True)
    parser.add_argument("--exact-residual", action="store_true",
                        help="include a rational enclosure of the linked residual for small systems")
    parser.add_argument("--certificate-library", type=Path,
                        help="use the native Dot2 certificate for replay stopping and the linked solution")
    parser.add_argument("--field-update-witness", action="store_true",
                        help="compare the signed periodic storage and solver terms from stored field data")
    args = parser.parse_args()
    if args.field_update_witness and args.certificate_library is None:
        parser.error("--field-update-witness requires --certificate-library")
    system = read_system(args.directory, args.step)
    certify = None
    if args.certificate_library is not None:
        # Python -I does not put the script directory on the module path.
        from importlib.util import module_from_spec, spec_from_file_location
        spec = spec_from_file_location("phase3_certificate", Path(__file__).with_name("phase3_certificate.py"))
        binding = module_from_spec(spec)
        spec.loader.exec_module(binding)
        certify = binding.ResidualCertifier(args.certificate_library).prepare(system)
    result = replay(system, certify)
    if args.exact_residual:
        result["exact_residual_oracle"] = exact_residual(system)
    if args.field_update_witness:
        result["gauss_field_update_witness"] = field_update_report(
            args.directory, args.step, system, certify(system.solution))
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
