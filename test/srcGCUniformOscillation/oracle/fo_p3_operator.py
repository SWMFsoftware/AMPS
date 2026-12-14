#!/usr/bin/env python3
"""Independent rank-revealing reference for the AMPS joint Gauss pilot.

All coordinates, charges and displacements are Gaussian NORM on a grid of
unit width and volume. The sampled charge uses tensor-product centre hats.
The derivative in one coordinate is obtained by differencing exact deposits
on both sides of the position within the same hat piece. This computes the
actual charge Jacobian without using the C++ shape, sign or indexing code.
"""
import argparse
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path

import numpy as np


def deposit(x, q, n, wrap):
    """Exact deposition. Unwrap the given segment before testing either end."""
    weights = []
    for a in x:
        j = int((a - F(1, 2)) // 1)
        f = a - F(1, 2) - j
        w = [(i % n, v) for i, v in ((j, 1 - f), (j + 1, f))
             if wrap or 0 <= i < n]
        norm = sum(v for _, v in w)
        weights.append([(i, v / norm) for i, v in w])
    result = {}
    for (i, fx), (j, fy), (k, fz) in product(*weights):
        cell = i + n * (j + n * k)
        result[cell] = result.get(cell, 0) + q * fx * fy * fz
    return result


def jacobian(particle, n, wrap):
    matrix = np.zeros((n**3, 3 * len(particle)))
    for k, (x, q) in enumerate(particle):
        for d in range(3):
            f = (x[d] - F(1, 2)) % 1
            if not f:
                raise ValueError("initial shape derivative is ambiguous on a knot")
            eps = min(F(1,256), f/4, (1-f)/4)
            samples = [deposit(tuple(v + sign * eps if i == d else v
                                     for i, v in enumerate(x)), q, n, wrap)
                       for sign in (-1, 1)]
            for i in samples[0].keys() | samples[1].keys():
                matrix[i, 3 * k + d] = (samples[1].get(i, 0) - samples[0].get(i, 0)) / (2 * eps)
    return matrix


def fixtures():
    a = (tuple(F(t, 64) for t in (95, 121, 150)), F(1))
    b = (tuple(F(t, 64) for t in (99, 145, 183)), F(-3, 8))
    seam = ((F(1, 32), F(7, 4), F(5, 4)), F(-1, 2))
    far = ((F(13, 4), F(13, 4), F(13, 4)), F(3, 4))
    endpoint = ((tuple(F(t, 64) for t in (97, 123, 147)), a[1]), b)
    for name, particles, wrap in (
            ("interior", [a], False), ("joint", [a, b], False),
            ("joint_swapped", [b, a], False), ("periodic_seam", [seam, a], True),
            ("zero", [a, b], False), ("null", [a, b], False),
            ("disconnected", [a, far], False), ("oblique_after_knot", endpoint, False)):
        n = 5
        j = jacobian(particles, n, wrap)
        if name == "null":
            rhs = np.ones(n**3)
        elif name == "zero":
            rhs = np.zeros(n**3)
        else:
            drive = np.resize(np.array([1, -2, 3, -5, 7, -11])/1024, j.shape[1])
            if name == "joint_swapped":
                drive = np.roll(drive, 3)
            rhs = j @ drive
        yield name, n, wrap, particles, j, rhs


def write(work):
    for name, n, wrap, particles, _, rhs in fixtures():
        with (work / (name + ".input")).open("x") as f:
            print(n, int(wrap), len(particles), file=f)
            for x, q in particles:
                print(*(str(float(v)) for v in (*x, q)), file=f)
            print(*(f"{v:.17g}" for v in rhs), file=f)


def observe(work, name, ranks, shape):
    actual = np.zeros(shape)
    d = np.zeros(shape[1])
    seen = set()
    for rank in range(ranks):
        with (work / f"{name}.n{ranks}.{rank}").open() as data:
            for _ in range(int(next(data))):
                p = int(next(data))
                assert p not in seen and p % ranks == rank
                seen.add(p)
                for _ in range(8):
                    k, *columns = next(data).split()
                    actual[int(k), 3*p:3*p+3] += list(map(float, columns))
                d[3*p:3*p+3] = list(map(float, next(data).split()))
            if rank == 0:
                image = np.array(list(map(float, next(data).split())))
                normal = float(next(data))
            assert data.read() == ""
    assert seen == set(range(shape[1]//3))
    return actual, d, image, normal


def score(work):
    sheet0 = deposit((F(3, 4), F(1, 2), F(1, 2)), F(1), 4, False)
    sheet1 = deposit((F(3, 4) + F(1, 64), F(1, 2), F(1, 2)), F(1), 4, False)
    assert (sheet1[0] - sheet0[0], sheet1[1] - sheet0[1]) == (-F(1, 64), F(1, 64))
    results = []
    by_name = {}
    for name, _, _, particles, j, rhs in fixtures():
        scale = np.sqrt(np.repeat([abs(float(q)) for _, q in particles], 3))
        # A = J / sqrt(|Q|) has the same row-space as J. Solve the
        # reference by SVD and independently recover the image and physical
        # minimum-charge-weighted displacement.
        a = j / scale
        expected = np.linalg.lstsq(a, rhs, rcond=1e-13)[0] / scale
        truth = j @ expected
        for ranks in (1, 4):
            observed, d, image, normal = observe(work, name, ranks, j.shape)
            np.testing.assert_array_equal(observed, j)
            np.testing.assert_allclose(d, expected, atol=5e-13, rtol=1e-11)
            np.testing.assert_allclose(image, truth, atol=1e-14, rtol=1e-11)
            scale_image = max(1e-14, np.linalg.norm(truth))
            residual = np.linalg.norm(image - j @ d) / scale_image
            assert residual <= 1e-12
            if name == "joint":
                for faulty in (j*np.repeat([-1, 1], 3), j*np.repeat([1, 0], 3), j*(4*np.pi)):
                    assert np.linalg.norm(faulty @ d - image) > 1e-5
            if name == "oblique_after_knot":
                assert np.linalg.norm(by_name["joint"] @ d - image) > 1e-5
            results.append(dict(case=name, ranks=ranks, residual=residual, normal=normal))
        by_name[name] = j
    print(json.dumps({"status": "PASS", "results": results}, indent=2))


def external_fixture(source):
    """Read the pinned reference's compact pre-pass export.

    Its centre rows store z fastest. AMPS stores x fastest. Convert both
    indices and the 27-neighbor offsets explicitly before comparison.
    """
    by_rank = lambda what: [np.loadtxt(path,ndmin=2) for path in sorted(source.glob(what))]
    rp = by_rank("p3-rows-*.tsv")
    pp = by_rank("p3-particles-*.tsv")
    assert len(rp)==4 and len(pp)==4
    r = np.concatenate(rp)
    r = r[(r[:,0]==1)&(r[:,1]==0)]
    raw_p = np.concatenate(pp)
    p = raw_p[(raw_p[:,0]==1)&(raw_p[:,1]==0)&(raw_p[:,2]==0)]
    keys = p[:,3:6]
    assert len(np.unique(keys,axis=0))==len(keys)
    p = p[np.lexsort((p[:,5],p[:,4],p[:,3]))]
    four_pi = 4*3.14159265359
    rhs=np.zeros(64)
    dense=np.zeros((64,64))
    perm=r[:,2:5].astype(int)@np.array([1,4,16])
    assert set(perm)==set(range(64)) and len(perm)==64
    for i, ni in enumerate(perm):
        s = r[i,2:5].astype(int)
        rhs[ni]=r[i,5]/four_pi
        for ix,off in enumerate(product(range(-1,2),repeat=3)):
            pos=(s+off) % 4
            dense[ni,pos @ np.array([1,4,16])]=r[i,11+ix]
    particles = [(tuple(F(x) for x in row[7:10]+2),F(row[6])) for row in p]
    return particles,rhs,dense


def external_prepare(work,source):
    particles,rhs,_=external_fixture(source)
    with (work/"external.input").open("x") as out:
        print(4,1,len(particles),file=out)
        for x,q in particles:
            print(*(str(float(v)) for v in (*x,q)),file=out)
        print(*(f"{x:.17g}" for x in rhs),file=out)


def external_score(work,source):
    particles,b,h=external_fixture(source)
    weight=np.repeat([abs(float(q)) for _,q in particles],3)
    target=h @ np.linalg.lstsq(h,b,rcond=1e-13)[0]
    j=jacobian(particles,4,True)
    results=[]
    for ranks in (1,4):
        signed,d,image,normal=observe(work,"external",ranks,j.shape)
        ae = np.linalg.norm(j-signed)/np.linalg.norm(j)
        he = np.linalg.norm(signed @ (signed/weight).T-h)/np.linalg.norm(h)
        ie = np.linalg.norm(image-target)/np.linalg.norm(target)
        re = np.linalg.norm(image-signed @ d)/np.linalg.norm(target)
        residual=np.linalg.norm(b-signed@d)/np.linalg.norm(b)
        reference_residual=np.linalg.norm(b-target)/np.linalg.norm(b)
        scale=np.linalg.norm(signed/np.sqrt(weight))*np.linalg.norm(b)
        assert ae<=1e-11 and he<=1e-11 and ie<=1e-11 and re<=1e-12
        assert residual<=1e-12 and reference_residual<=1e-13
        results.append(dict(ranks=ranks,particles=len(particles),signed_jacobian=ae,
                            gram=he,projected_image=ie,independent_returned_image=re,
                            true_residual=residual, direct_reference_residual=reference_residual,
                            absolute_normal_residual=normal, scaled_normal_residual=normal/scale))
    print(json.dumps(dict(status="PASS",results=results),indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("action", choices=("prepare", "score", "external-prepare", "external-score"))
    parser.add_argument("--external",type=Path)
    args = parser.parse_args()
    if args.action.startswith("external-"):
        if args.external is None:
            parser.error("an external action requires --external")
        (external_prepare if args.action.endswith("prepare") else external_score)(
            args.directory,args.external)
    else:
        (write if args.action == "prepare" else score)(args.directory)
