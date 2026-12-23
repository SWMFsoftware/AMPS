#!/usr/bin/env python3
"""Integrate free-molecular momentum transfer to the finite V7 grooves."""

import argparse
from collections import Counter, defaultdict
import ctypes
import hashlib
import json
import math
from pathlib import Path
import subprocess

import numpy as np
from scipy.special import ndtri
from scipy.stats import qmc


SOURCE = Path(__file__).with_name("v7_groove_ray_oracle.cpp")
BUFFER = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def mesh(path):
    """Require a finite, consistently outward closed solid in metre coordinates."""
    spec = json.loads(path.read_text())
    triangles = np.ascontiguousarray(spec["triangles_m"], dtype=float)
    if (triangles.ndim != 3 or triangles.shape[1:] != (3, 3)
            or not len(triangles) or not np.isfinite(triangles).all()):
        raise ValueError(f"Expected a finite triangular mesh in {path}")
    normals = np.cross(triangles[:, 1]-triangles[:, 0], triangles[:, 2]-triangles[:, 0])
    length = np.linalg.norm(normals, axis=1)
    if np.any(length == 0):
        raise ValueError(f"Degenerate triangles in {path}")
    edges = Counter()
    for triangle in triangles:
        a, b, c = map(tuple, triangle)
        edges.update(((a,b), (b,c), (c,a)))
    if any(n != 1 or edges.get((b,a)) != 1 for (a,b),n in edges.items()):
        raise ValueError(f"Mesh edges fail the closed oriented shell check in {path}")
    volume = math.fsum(np.einsum("ij,ij->i", triangles[:, 0], normals))/6
    if volume <= 0 or not math.isclose(volume, spec["volume_m3"], rel_tol=1e-12):
        raise ValueError(f"Signed volume fails the independent check in {path}")
    if not np.allclose(normals / length[:, None], spec["outward_normals"], rtol=0, atol=1e-12):
        raise ValueError(f"Facet normals disagree with fixture description in {path}")
    return spec, triangles


def reflection_axes(spec, triangles):
    """Verify symmetries on oriented patch boundaries, without comparing diagonals."""
    groups = defaultdict(list)
    if len(spec["face_roles"]) != len(triangles):
        raise ValueError("Every ray-traced triangle must have a fixture patch label")
    for name, triangle in zip(spec["face_roles"], triangles):
        groups[name].append(triangle)
    boundaries = set()
    for group in groups.values():
        a,b,c = group[0]
        normal = np.cross(b-a,c-a)
        group = np.asarray(group)
        if np.max(np.abs((group-a) @ normal)) > 1e-12*np.linalg.norm(normal):
            raise ValueError("A fixture patch claimed as planar is not coplanar")
        edges = Counter()
        for triangle in group:
            a,b,c = map(tuple,triangle)
            edges.update(((a,b), (b,c), (c,a)))
        # Every interior triangulation diagonal cancels in opposite senses.
        boundary = frozenset((a,b) for a,b in edges if (b,a) not in edges)
        if not boundary:
            raise ValueError("A planar patch has no oriented boundary")
        boundaries.add(boundary)
    symmetric = []
    for axis in range(3):
        if spec["velocity_m_s"][axis] != 0.0:
            continue
        def reflect(point):
            return tuple(-x if i == axis else x for i,x in enumerate(point))
        # A reflection reverses the orientation of a triangle. Reverse each
        # edge so the reflected patch still has its outward winding.
        reflected = {frozenset((reflect(b),reflect(a)) for a,b in patch) for patch in boundaries}
        if reflected == boundaries:
            symmetric.append(axis)
    return symmetric


def open_tracer(output):
    """Build the ray integrator without any AMPS library or headers."""
    path = output/"ray-oracle.so"
    command = ["g++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
               "-shared", "-fPIC", str(SOURCE), "-o", str(path)]
    with (output/"build.log").open("x") as log:
        subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
    function = ctypes.CDLL(str(path.resolve())).groove_trace
    function.argtypes = [BUFFER, ctypes.c_size_t, BUFFER, ctypes.c_size_t,
                         ctypes.c_int, ctypes.c_int, ctypes.c_int,
                         ctypes.c_double, ctypes.c_double, BUFFER]
    function.restype = ctypes.c_int
    return function, command


def trace(function, triangles, points, max_hits, diffuse, radius, wall_speed):
    values = np.zeros(14)
    status = function(triangles, len(triangles), points, len(points), points.shape[1],
                      max_hits, int(diffuse), radius, wall_speed, values)
    if status:
        raise ValueError(f"Independent ray integrator returned error code {status}")
    return values


def smoke(function, spec, triangles):
    """At 90 degrees a vertical ray off the apex bounces twice and reverses."""
    if int(spec["angle_deg"]) != 90:
        return
    radius = 1.05*np.linalg.norm(triangles, axis=2).max()
    # For direction -z, the transverse basis is +y followed by +x.
    # This ray hits the right face off the diagonal and the left face next.
    points = np.array([[0.0, 0.0, -1.0, (0.20/radius)**2, 0.25]])
    values = trace(function, triangles, points, 8, False, radius, 1.0)
    np.testing.assert_allclose(values[:3], [0,0,-2], atol=5e-12, rtol=0)
    np.testing.assert_allclose(values[3:6], [-1,0,-1], atol=5e-12, rtol=0)
    np.testing.assert_allclose(values[9:], [1,1,1,0,0], atol=0, rtol=0)


def replicate(function, spec, triangles, power, seed, max_hits):
    # The homogeneous reservoir distribution is a volume density in velocity.
    # Each projected disk has area pi R² and receives |v| times this density.
    # This supplies all incident directions, including side and rear incidence.
    velocity = np.asarray(spec["velocity_m_s"])
    mass,density,kb = (spec[k] for k in ("mass_kg","number_density_m3","boltzmann_j_k"))
    gas_std = math.sqrt(kb*spec["temperature_k"]/mass)
    wall_std = math.sqrt(kb*spec["wall_temperature_k"]/mass)
    # The norm of a flux Maxwellian has a chi distribution with four
    # degrees of freedom. Its speed is independent of the cosine direction.
    mean_speed = 3*math.sqrt(2*math.pi)/4*wall_std
    radius = 1.05*np.linalg.norm(triangles, axis=2).max()
    n_points = 2**power
    sampler = qmc.Sobol(5+2*max_hits, scramble=True, seed=seed)
    totals = np.zeros((2,14))
    chunk = min(n_points, 2**14)
    for _ in range(n_points//chunk):
        points = sampler.random(chunk)
        # Sobol's endpoints are a measure-zero set under this transform.
        points[:, :3] = velocity + gas_std * ndtri(
            np.clip(points[:, :3], np.finfo(float).eps, 1.0-np.finfo(float).eps))
        for diffuse in (0,1):
            totals[diffuse] += trace(function, triangles, points, max_hits, diffuse,
                                     radius, mean_speed)
    if np.any(totals[:,13]):
        raise ValueError(f"Ray histories exceeded {max_hits} wall hits: {totals[:,13]}")
    force_scale = math.pi*radius**2*density*mass/n_points
    rate_scale = force_scale/mass
    return [dict(seed=seed, incident_points=n_points, rays_hitting_body=int(row[11]),
                 force_N=(row[:3]*force_scale).tolist(),
                 repeat_force_N=(row[3:6]*force_scale).tolist(),
                 first_force_N=(row[6:9]*force_scale).tolist(),
                 first_hit_rate_s_1=float(row[9]*rate_scale),
                 later_hit_rate_s_1=float(row[10]*rate_scale))
            for row in totals]


def reference(samples, direction, symmetric):
    """Replicate scrambles independently, then estimate quadrature standard error."""
    force = np.asarray([r["force_N"] for r in samples])
    repeat = np.asarray([r["repeat_force_N"] for r in samples])
    first = np.asarray([r["first_force_N"] for r in samples])
    drag,repeat_drag = force @ direction, repeat @ direction
    if not np.allclose(force, first+repeat, atol=1e-18, rtol=1e-12):
        raise ValueError("Momentum of first and later interactions does not close")
    factor = math.sqrt(len(samples))
    mean = np.mean(force, axis=0)
    force_se = np.std(force, axis=0, ddof=1)/factor
    repeat_mean = np.mean(repeat, axis=0)
    repeat_se = np.std(repeat, axis=0, ddof=1)/factor
    raw = dict(force_N=mean.tolist(), force_se_N=force_se.tolist(),
               repeat_force_N=repeat_mean.tolist(), repeat_force_se_N=repeat_se.tolist())
    # Each verified reflection preserves the inflow, wall law and hit order.
    # The odd component of both total and later-hit force is exactly zero.
    mean[symmetric] = force_se[symmetric] = 0.0
    repeat_mean[symmetric] = repeat_se[symmetric] = 0.0
    return dict(force_N=mean.tolist(), force_se_N=force_se.tolist(),
                drag_N=float(drag.mean()), drag_se_N=float(drag.std(ddof=1)/factor),
                repeat_force_N=repeat_mean.tolist(), repeat_force_se_N=repeat_se.tolist(),
                repeat_drag_N=float(repeat_drag.mean()),
                repeat_drag_se_N=float(repeat_drag.std(ddof=1)/factor),
                repeat_drag_fraction=float(repeat_drag.mean()/drag.mean()),
                first_hit_rate_s_1=float(np.mean([r["first_hit_rate_s_1"] for r in samples])),
                later_hit_rate_s_1=float(np.mean([r["later_hit_rate_s_1"] for r in samples])),
                symmetry_zero_axes=symmetric, raw_quadrature=raw, scrambles=samples)


def run(output, paths, power, n_scrambles, max_hits, seed):
    if n_scrambles < 2 or not 8 <= power <= 24 or not 8 <= max_hits <= 64:
        raise ValueError("Use independent replicated scrambles and a positive ray history limit")
    output.mkdir(parents=True)
    function, command = open_tracer(output)
    cases = {}
    for path in paths:
        spec, triangles = mesh(path)
        smoke(function, spec, triangles)
        symmetric = reflection_axes(spec, triangles)
        speed = np.asarray(spec["velocity_m_s"], dtype=float)
        speed /= np.linalg.norm(speed)
        samples = [[],[]]
        for index in range(n_scrambles):
            results = replicate(function, spec, triangles, power, seed+index, max_hits)
            for series,row in zip(samples,results):
                series.append(row)
        for model,series in zip(("specular","diffuse"),samples):
            case = f'{model}-{spec["angle_deg"]}'
            if case in cases:
                raise ValueError(f"Duplicate geometry case {case}")
            cases[case] = dict(reference(series,speed,symmetric), geometry_sha256=digest(path),
                               bdf_sha256=spec["mesh_sha256"])
            result = cases[case]
            print(case, "drag N", result["drag_N"], "reference SE N", result["drag_se_N"],
                  "later drag fraction", result["repeat_drag_fraction"], flush=True)
    result = dict(reference="Projected-disk Maxwellian flux and independent finite-face ray quadrature",
                  points_per_scramble=2**power, seed=seed, max_wall_hits=max_hits,
                  ray_source_sha256=digest(SOURCE), driver_sha256=digest(Path(__file__)),
                  executable_sha256=digest(output/"ray-oracle.so"), build_command=command,
                  cases=cases)
    (output/"oracle.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("geometry", nargs="+", type=Path)
    parser.add_argument("--power", type=int, default=18)
    parser.add_argument("--scrambles", type=int, default=8)
    parser.add_argument("--max-hits", type=int, default=32)
    parser.add_argument("--seed", type=int, default=1733700000)
    args = parser.parse_args()
    run(args.output.resolve(), args.geometry, args.power, args.scrambles, args.max_hits, args.seed)
