#!/usr/bin/env python3
"""B1.1 smooth fixed-source forces and B1.2 prescribed point forces.

Use the real AMPS Q1 corner chart and no live particles. The analytic
Poisson source is the same function in physical coordinates on each grid.
This prevents a shrinking particle shape from masquerading as convergence.
All field, force and energy values are Gaussian NORM in the box frame.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import LinearOperator, cg, splu

from p3_b1_forms import (
    CORNERS, GEOMETRIES, HALF, PATCH, TOL, ScalarChart, derivative, evaluate_poly,
    fold, hats, leaf_moments, partition, polynomial, rule, tensor_blocks,
)


def norm_ratio(a, b):
    return float(np.linalg.norm(a) / np.linalg.norm(b))


def potential(axis):
    factors = [[1, 0, -1] for _ in range(3)]
    if axis is not None:
        factors[axis] = [0, *factors[axis]]
    return polynomial(factors)


def load_and_matrix(mesh, axis, order=3, fault=None):
    """Candidate element integration, with optional deliberately bad trace.

    Gauss order 3 integrates w times the manufactured Laplacian exactly.
    The stiffness uses differentiated trial and test hats at the same
    sample. Keeping volume with its leaf is essential at the 2:1 face.
    """
    phi = potential(axis)
    grad = [derivative(phi, d) for d in range(3)]
    lap = [derivative(g, d) for d, g in enumerate(grad)]
    x, w = rule(order)
    basis, slope = hats(x)
    element = np.einsum("q,qid,qjd->ij", w, slope, slope)
    trace, scale = mesh.trace, mesh.h.copy()
    if fault == "layer":
        d = axis
        if mesh.geometry == "uniform":
            layer = mesh.lower[:, d] == 0.
        else:
            near, far = map(np.array, PATCH[mesh.geometry])
            face = near[d] if near[d] > -HALF else far[d]
            layer = mesh.lower[:, d] == (face if near[d] > -HALF else face-mesh.h)
            leaf_centre = mesh.lower+.5*mesh.h[:, None]
            layer &= np.all((leaf_centre > near) & (leaf_centre < far), axis=1)
        if not np.any(layer):
            raise ValueError("empty planted stiffness layer")
        scale[layer] *= 1.5
    if fault == "transpose":
        # Drop one actual hanging contribution from the test trace only.
        # Trial interpolation stays intact. The projected Ampere and
        # force tests must never reuse this altered trace as reference.
        widths = np.diff(trace.indptr)
        possible = np.flatnonzero(widths > 1)
        j = next(j for j in possible if np.any(mesh.free_s[trace[j].indices]))
        trace = trace.tolil(copy=True)
        i = next(i for i in trace.rows[j] if mesh.free_s[i])
        trace[j, i] = 0.
        trace = trace.tocsr()
    k = (trace.T @ sparse.kron(sparse.diags(scale), element, format="csr")
         @ mesh.trace).tocsr()
    q = []
    for i in range(0, mesh.nc, 512):
        sl = slice(i, i+512)
        points = mesh.lower[sl, None, :] + mesh.h[sl, None, None]*x
        rho4 = -sum(evaluate_poly(p, points) for p in lap)
        q.append((rho4*w) @ basis * mesh.h[sl, None]**3)
    rhs = trace.T @ np.vstack(q).ravel()
    exact = mesh.trace.T @ (-sum(leaf_moments(p, mesh, True) for p in lap)).ravel()
    return k, rhs, exact, grad


def solve(mesh, k, b):
    u = np.zeros(mesh.ns)
    f = mesh.free_s
    a = k[f][:, f]
    if a.shape[0] < 6000 or sparse.linalg.norm(a-a.T)>TOL*sparse.linalg.norm(a):
        u[f] = splu(a.tocsc()).solve(b[f])
    else:
        # Factorization fill on the finest 3-D chart is much larger
        # than the actual operator. SPD interior systems use a diagonal
        # inverse and a strict cap. Certify the actual residual below.
        diagonal = a.diagonal()
        preconditioner = LinearOperator(a.shape, matvec=lambda v: v/diagonal)
        u[f], status = cg(a, b[f], M=preconditioner, tol=5e-14, atol=0., maxiter=1024)
        residual=norm_ratio(a@u[f]-b[f],b[f])
        if status or residual>TOL/10:
            raise ArithmeticError(f"Poisson CG status {status}, true residual {residual:.3g}")
    return u


def score(mesh, chart, field, reference, axis, sign, order, scale=1.):
    lo, size, owner, masks = chart
    probe, weight = rule(order)
    metrics = {m: dict(error2=0., exact2=0., peak=0., location=None,
                        signed_component_min=[0.]*3, signed_component_max=[0.]*3,
                        numerical_uncertainty2=0.) for m in masks}
    for start in range(0, len(owner), 256):
        sl = slice(start, start+256)
        leaf = owner[sl]
        points = lo[sl, None, :] + size[sl, None, :]*probe
        rel=(points-mesh.lower[leaf,None,:])/mesh.h[leaf,None,None]
        x=points/HALF
        bubble=1-x*x
        # Differentiate the manufactured target directly in physical
        # units. Gather the Q1 electric field using four opposite-face
        # corner differences per direction. This is algebraically the
        # derivative of all eight hats but avoids a large 4-D temporary.
        truth = np.empty_like(points)
        error = np.empty_like(points)
        difference = np.empty_like(points)
        for d in range(3):
            first,second=(d+1)%3,(d+2)%3
            transverse=bubble[...,first]*bubble[...,second]
            analytic=-2*x[...,d]*transverse
            if axis is not None:
                analytic=analytic*x[...,axis]
                if d==axis:
                    analytic+=bubble.prod(axis=-1)
            truth[...,d]=-sign*analytic/HALF
            low=CORNERS[:,d]==0
            high=~low
            basis=np.where(CORNERS[low,first],rel[...,first,None],1-rel[...,first,None])
            basis*=np.where(CORNERS[low,second],rel[...,second,None],1-rel[...,second,None])
            delta=field[leaf][:,high]-field[leaf][:,low]
            ref_delta=reference[leaf][:,high]-reference[leaf][:,low]
            error[...,d]=-scale*np.einsum("lqk,lk->lq",basis,delta)/mesh.h[leaf,None]-truth[...,d]
            difference[...,d]=np.einsum("lqk,lk->lq",basis,delta-ref_delta)/mesh.h[leaf,None]
        err2, truth2, diff2 = [np.sum(v*v, axis=-1) for v in (error, truth, difference)]
        jac = size[sl].prod(axis=1)[:, None]*weight
        for name, mask in masks.items():
            take = mask[sl]
            if not np.any(take):
                continue
            item = metrics[name]
            for kind, values in (("error2", err2), ("exact2", truth2),
                                 ("numerical_uncertainty2", diff2)):
                item[kind] += float(np.sum(jac[take]*values[take]))
            i, j = np.unravel_index(np.argmax(err2[take]), err2[take].shape)
            peak = float(np.sqrt(err2[take][i, j]))
            if peak > item["peak"]:
                item.update(peak=peak, location=points[take][i, j].tolist())
            selected = error[take].reshape(-1, 3)
            item["signed_component_min"] = np.minimum(item["signed_component_min"], selected.min(axis=0)).tolist()
            item["signed_component_max"] = np.maximum(item["signed_component_max"], selected.max(axis=0)).tolist()
    for item in metrics.values():
        item["rms"] = np.sqrt(item["error2"]/item["exact2"])
        item["rms_solve_difference"] = np.sqrt(item["numerical_uncertainty2"]/item["exact2"])
    return metrics


def case(mesh, chart, k_ref, axis, sign=1, fault=None):
    k, b, b_ref, _ = load_and_matrix(mesh, axis, fault=fault)
    b, b_ref = sign*b, sign*b_ref
    u, control = solve(mesh, k, b), solve(mesh, k_ref, b_ref)
    f = mesh.free_s
    raw = k_ref@u-b_ref
    # The full gradient Gibbs identity for constants relates the missing
    # wall equations to the total load. Keep reaction signed on all walls.
    action = norm_ratio((k-k_ref)@control, k_ref@control)
    # Evaluate the actual gather on all leaf affine columns. This exposes
    # coordinate or derivative scale faults even when errors still halve.
    scale = 1.02 if fault == "scale" else 1.
    _, slope = hats(np.array([[.375,.5,.625]]))
    positions = (mesh.trace @ mesh.xyz).reshape(-1,8,3)
    # Remove the constant part before multiplying to limit cancellation.
    positions -= positions[:,:1,:].copy()
    gathered = scale*np.einsum("qkd,lkh->lqdh",slope,positions)/mesh.h[:,None,None,None]
    affine = float(np.max(abs(gathered-np.eye(3))))
    receipt = {
        "load": norm_ratio(b[f]-b_ref[f], b_ref[f]),
        "element_action": action,
        "free_residual": norm_ratio(raw[f], b_ref[f]),
        "wall_reaction": float(abs(raw[~f].sum()+b_ref.sum())/np.sum(abs(b_ref))),
        "affine_gradient": affine,
    }
    if fault == "transpose":
        # Independent adjoint test including prescribed wall nodes.
        receipt["transpose"] = float(sparse.linalg.norm(k-k.T)/sparse.linalg.norm(k_ref))
    fields = (mesh.trace @ u).reshape(-1, 8)
    exact = (mesh.trace @ control).reshape(-1, 8)
    four = score(mesh, chart, fields, exact, axis, sign, 4, scale)
    five = score(mesh, chart, fields, exact, axis, sign, 5, scale)
    # Four-point peak is a sampling specification, so shifting the
    # probes to fifth-order abscissas is a separate diagnostic. Enclose
    # arithmetic with the assembly-to-reference coefficient difference.
    slope_bound = 2*np.sqrt(3)*np.max(abs(fields-exact)/mesh.h[:, None])
    for region, m in four.items():
        m["rms_uncertainty"] = (abs(m["rms"]-five[region]["rms"]) +
                                m["rms_solve_difference"]+512*np.finfo(float).eps)
        m["peak_uncertainty"] = slope_bound+512*np.finfo(float).eps*max(1., m["peak"])
        m["five_point_peak"] = five[region]["peak"]
    receipt["volume"] = {name: float(chart[1][mask].prod(axis=1).sum())
                         for name, mask in chart[-1].items()}
    return dict(checks=receipt, regions=four)


def rates(cases):
    result = {}
    for name, fine in cases[-1]["regions"].items():
        result[name] = {}
        for key in ("rms", "peak"):
            previous = [v["regions"][name] for v in cases[:-1]]
            raw = [a[key]/b[key] for a,b in zip(previous, (*previous[1:],fine))]
            lower = (previous[-1][key]-previous[-1][key+"_uncertainty"])/(fine[key]+fine[key+"_uncertainty"])
            result[name][key] = dict(ratios=raw, last_lower=lower)
    return result


def run_static(exports, geometry):
    records = []
    labels = [(None, "F"), (0, "xF"), (1, "yF"), (2, "zF")]
    keys = [(d, law, s, None) for d, law in labels for s in (1,-1)]
    keys.extend((d, law, 1, "layer") for d, law in labels if d is not None)
    keys += [(None, "F", 1, "scale")]
    level_rows = {}
    for n in (8, 16, 32):
        mesh = ScalarChart(exports/f"{geometry}-{n}.tsv", n)
        mesh.geometry = geometry
        chart = partition(mesh, PATCH if geometry=="uniform" else [geometry])
        reference = fold(mesh.trace, tensor_blocks()[1], mesh.h)
        level_rows[n] = {}
        for axis, label, sign, fault in keys:
            level_rows[n][label,sign,fault] = case(mesh, chart, reference, axis, sign, fault)
        print(f"{geometry}, h_c={32/n:g}: {len(keys)} cases complete", file=sys.stderr,flush=True)
        if geometry != "uniform" and n == 16:
            healthy = level_rows[n]["xF",1,None]
            wrong = case(mesh, chart, reference, 0, fault="transpose")
            # Analytic tube volume recomputed on the conforming unit lattice.
            # Shift the registered region deliberately and compare both
            # side membership, because a pure shift can preserve volume.
            centred = chart[0]+.5*chart[1]
            band = chart[-1][geometry+"-band"]
            near, far = map(np.array,PATCH[geometry])
            independent = np.zeros(len(band), bool)
            shifted = independent.copy()
            for d in range(3):
                areas = [a for a in range(3) if a != d]
                side = np.all((centred[:,areas]>near[areas]-1) &
                              (centred[:,areas]<far[areas]+1), axis=1)
                for plane in (near[d],far[d]):
                    if abs(plane)<HALF:
                        independent |= side & (abs(centred[:,d]-plane)<1)
                        shifted |= side & (abs(centred[:,d]-plane-32/n)<1)
            actual = wrong["checks"]
            records.append(dict(fault="transpose/band", geometry=geometry,
                                status="PASS" if (actual["transpose"]>TOL and actual["free_residual"]>TOL
                                                  and np.array_equal(band,independent)
                                                  and np.any(band!=shifted)
                                                  and healthy["checks"]["free_residual"]<=TOL) else "FAIL",
                                data=wrong, shifted_misclassified_volume=float(
                                    chart[1][shifted!=band].prod(axis=1).sum())))
    for _, label, sign, fault in keys:
        data = [level_rows[n][label,sign,fault] for n in (8,16,32)]
        reduction = rates(data)
        bands = ["box"] + (["plane"]+[g+"-band" for g in PATCH] if geometry=="uniform"
                            else [geometry+"-band"])
        minimum = min(reduction[b][m]["last_lower"] for b in bands for m in ("rms","peak"))
        if fault=="layer":
            # For the specified uniform x-layer control the local rate
            # must also fail. The local element check works for rotations.
            detected = min(row["checks"]["element_action"] for row in data)>TOL
            if geometry=="uniform" and label=="xF":
                detected &= min(reduction["plane"][m]["last_lower"] for m in ("rms","peak"))<1.5
        elif fault=="scale":
            detected = min(row["checks"]["affine_gradient"] for row in data)>TOL
        else:
            detected = minimum>=1.5 and all(max(v for k,v in row["checks"].items() if k!="volume")<=TOL for row in data)
        records.append(dict(geometry=geometry, potential=label, sign=sign, fault=fault,
                            status="PASS" if detected else "FAIL", minimum=minimum,
                            reductions=reduction, widths=[4,2,1], cases=data))
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exports", type=Path)
    parser.add_argument("geometry", choices=GEOMETRIES)
    args = parser.parse_args()
    print(json.dumps(run_static(args.exports, args.geometry), indent=2, allow_nan=False))


if __name__=="__main__":
    main()
