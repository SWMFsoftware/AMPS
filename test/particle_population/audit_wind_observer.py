#!/usr/bin/env python3
"""Validate Phase 2 read-only observer files independently of the driver.

This streams consecutive pairs of generations, retaining one previous
snapshot for the trajectory check. Conservation refers to physical represented
particles. It cannot be inferred from a count of slots after resampling.
The experiment uses ordinary AMPS with control OFF. The only births in
these files are inlet particles and the only deaths are physical events.
"""
import argparse
import csv
import itertools
import json
import math
from pathlib import Path
import numpy as np

RECORD = np.dtype([("x", "<f8", 3), ("v", "<f8", 3), ("w", "<f8"),
                   ("slot", "<u8"), ("cell", "<u8"), ("s", "<u4"), ("arrival", "<u4")])
TOL = 2.e-13
KB = 1.380649e-23
SPECIES = ("electron", "proton")


def check(ok, why):
    if not ok:
        raise ValueError(why)


def table(path, delimiter="\t"):
    with path.open() as stream:
        reader = csv.DictReader(stream, delimiter=delimiter)
        check(reader.fieldnames and len(set(reader.fieldnames)) == len(reader.fieldnames), "schema")
        for row in reader:
            check(None not in row and None not in row.values(), "invalid table width")
            yield row


def mesh(n, patch):
    """Independent integer tiling. Tick size is half a coarse cell.

    A coarse cell covers 8 ticks by volume, a fine cell covers one. A
    unique sorted key must cover every unit volume exactly once. This
    avoids coordinate searches and detects a covered parent left active.
    """
    check(n in (16, 32, 64) and 0 <= patch < 2, "unreviewed geometry")
    half = round(patch*n/2)
    check(half == patch*n/2 and (n-half) % 2 == 0, "unaligned patch")
    ijk = np.indices((n,)*3).reshape(3, -1).T*2
    high = n+half
    keep = ~np.all((ijk >= n-half) & (ijk < high), axis=1)
    fine = np.indices((2*half,)*3).reshape(3, -1).T+n-half
    keys = np.vstack((np.column_stack((ijk[keep], np.full(keep.sum(), 2))),
                      np.column_stack((fine, np.ones(len(fine), int)))))
    check((keys[:, 3]**3).sum() == (2*n)**3, "mesh volume")
    return keys


def encode(keys, n):
    """Unique integer representation of valid (x,y,z,width) tick tuples."""
    xyz, w = keys[:, :3], keys[:, 3]
    check(np.all((xyz >= 0) & (xyz < 2*n)) and np.isin(w, [1, 2]).all(), "invalid cell ticks")
    return 2*((xyz[:, 0]*(2*n)+xyz[:, 1])*(2*n)+xyz[:, 2])+w-1


def verify_tiling(keys, n, patch):
    expected = encode(mesh(n, patch), n)
    check(np.array_equal(np.sort(encode(keys, n)), np.sort(expected)), "leaf tiling")


def masks(centre, width, radius, coarse, patch, body):
    """Use entire leaves for actions and exterior centres for analysis.

    Coordinates are solver lengths relative to the Moon. U32 is the
    uniform control for C16. Use the *same physical* C16 masks there.
    Each region has its own denominator, including empty eligible cells.
    """
    lower, upper = centre-width[:, None]/2, centre+width[:, None]/2
    b = patch+2*coarse
    x, y, z = centre.T
    r = np.linalg.norm(centre, axis=1)
    perp = np.hypot(y, z)
    outside = (r > radius) if body else np.ones(len(x), bool)
    data = {
        "wake": (x > -3*radius) & (x < -1.5*radius) & (perp < .75*radius),
        "outer_wake": (x > -3.6*radius) & (x < -3*radius) & (perp < 1.25*radius),
        "upstream": (x > 2*radius) & (x < 3.5*radius) & (perp < 1.25*radius),
        "outlet": x < -1.5,
        "downstream": upper[:, 0] <= -b,
        "lateral": (upper[:, 0] <= patch) & ((lower[:, 1:] >= b) |
                                             (upper[:, 1:] <= -b)).any(axis=1),
        "core": np.max(np.abs(centre), axis=1) < patch/2,
        "surface_band": (r > radius) & (r <= radius+coarse),
    }
    for d, axis in enumerate("xyz"):
        cross = np.max(np.abs(np.delete(centre, d, axis=1)), axis=1) < patch-coarse
        for direction, label in [(1, "+"), (-1, "-")]:
            u = direction*centre[:, d]
            data[axis+label] = cross & (u >= patch-coarse) & (u < patch)
    return {k: m & outside for k, m in data.items()}


def field_veto(centre, width, field, b):
    """Independent line vs closed slabs. A reversal cannot change the answer."""
    field = np.broadcast_to(field, centre.shape)
    bound = b + width[:, None]/2
    zero = field == 0
    safe = np.where(zero, 1., field)
    lo = (-bound-centre)/safe
    hi = (bound-centre)/safe
    a = np.where(zero, -np.inf, np.minimum(lo, hi)).max(axis=1)
    z = np.where(zero, np.inf, np.maximum(lo, hi)).min(axis=1)
    return (~np.isfinite(field).all(axis=1) | zero.all(axis=1) |
            (~np.any(zero & (np.abs(centre) > bound), axis=1) & (a <= z)))


def weighted_moments(records, ids, size):
    """Use a two-pass centred sum within each cell to avoid drift cancellation."""
    s = records["s"]
    w = records["w"]
    check(np.isfinite(w).all() and np.all(w > 0) and (s < 2).all(), "weight or species")
    check(len(ids) == len(w) and np.all(ids != 0), "missing marker identity")
    check(np.isfinite(records["v"]).all() and np.isfinite(records["x"]).all(), "nonfinite marker")
    check(np.all(records["arrival"] <= 1), "invalid arrival flag")
    check(np.all(records["cell"] < size), "unowned moment row")
    rows = []
    for kind in (0, 1):
        take = s == kind
        v = records["v"][take]
        weights = w[take]
        cell = records["cell"][take].astype(np.int64)
        def sums(values):
            return np.bincount(cell, weights=values, minlength=size)
        mass = sums(weights)
        speed = np.column_stack([sums(weights*u) for u in v.T])/np.where(mass, mass, 1)[:, None]
        thermal = sums(weights*np.sum((v-speed[cell])**2, axis=1))
        neff = mass**2/np.where(mass, sums(weights**2), 1)
        rows.append((mass, speed, thermal, neff))
    return rows


def regions(moments, cfg, field, widths, selected):
    result = {}
    scale = float(cfg["speed_m_s"])
    l3 = float(cfg["length_m"])**3
    w0 = float(cfg["marker_weight_unit"])
    guide = np.array([float(cfg["imf_"+d]) for d in "xyz"])
    perturbation = np.sum((field-guide)**2, axis=1)
    for label, valid in selected.items():
        report = dict(cells=int(valid.sum()))
        result[label] = report
        if not valid.any():
            report["status"] = "unavailable"
            continue
        volume = widths[valid]**3
        report["B_rms_nT"] = float(cfg["B_T"])*1.e9*math.sqrt(np.average(perturbation[valid], weights=volume))
        for s, (weights, mean, trace, neff) in enumerate(moments):
            prefix = "ei"[s]
            mass = weights[valid]
            number = mass.sum()
            report[prefix+"_density_m3"] = number*w0/(volume.sum()*l3)
            report[prefix+"_neff_mean"] = neff[valid].mean()
            if number == 0:
                report[prefix+"_status"] = "empty"
                continue
            u = np.average(mean[valid], axis=0, weights=mass)
            report[prefix+"_u_m_s"] = (u*scale).tolist()
            # Match the nightly flow observable. The solar wind travels along -x.
            report[prefix+"_speed_km_s"] = -u[0]*scale/1000.
            factor = float(cfg["mass_"+prefix+"_kg"])*scale**2/(3*KB*number)
            within = trace[valid].sum()
            # Law of total variance. A mixture of two cold drifts has
            # zero local temperature but nonzero pooled thermal spread.
            between = np.sum(mass*np.sum((mean[valid]-u)**2, axis=1))
            report[prefix+"_T_local_K"] = factor*within
            report[prefix+"_T_pooled_K"] = factor*(within+between)
    return result


def stream(directory, name, rank, step=None, suffix="tsv"):
    stamp = f"-s{step}" if step is not None else ""
    return directory/f"population_{name}_v1-r{rank}{stamp}.{suffix}"


def vec(row, keys):
    return np.array([float(row[k]) for k in keys])


def events(directory, cfgs):
    """Return one signed physical event ledger, without pooling species."""
    result = {}
    taps = {}
    for rank, cfg in enumerate(cfgs):
        previous_step = 1
        for i, event in enumerate(table(stream(directory, "transport", rank)), start=1):
            check(int(event["event"]) == i, "duplicate or missing event")
            step, identity = int(event["step"]), int(event["id"])
            check(previous_step <= step <= int(cfg["steps"]) and identity > 0, "invalid event")
            previous_step = step
            x, w = vec(event, "xyz"), float(event["weight"])
            check(0 <= float(event["fraction"]) <= 1 and w > 0 and np.isfinite(w), "event time/weight")
            kind, face = event["kind"], int(event["face"])
            check(kind in ("in", "out", "hit") and int(event["species"]) in (0, 1), "event labels")
            source, dest = int(event["from_rank"]), int(event["to_rank"])
            # Delivered inlet records belong to the receiver. Rim pairs
            # and physical terminations are recorded on the source rank.
            check(0 <= source < len(cfgs) and (dest == -1 or (kind == "in" and dest == rank))
                  and (dest >= 0 or source == rank), "event rank")
            if kind == "hit":
                check(cfg["body"] == "1" and face == -1 and
                      abs(np.linalg.norm(x-2)-float(cfg["radius"])) < 1.e-12, "surface location")
            else:
                check(0 <= face < 6 and x[face//2] == 4*(face%2) and
                      ((float(event["v"+"xyz"[face//2]]) * (-1 if face % 2 else 1) > 0)
                       == (kind == "in")), "face or direction")
            target = result.setdefault(step, {}).setdefault(identity, {})
            check(kind not in target, "duplicate crossing")
            target[kind] = event
        for tap in table(stream(directory, "contact", rank)):
            key = (int(tap["step"]), int(tap["id"]))
            taps.setdefault(key, []).append(tap)
    return result, taps



def read_rank(path, rank, step, checks):
    cells = list(table(stream(path, "cells", rank, step)))
    check([int(c["cell"]) for c in cells] == list(range(len(cells))), "local index")
    records_path = stream(path, "particles", rank, step, "bin")
    ids_path = stream(path, "ids", rank, step, "bin")
    check(records_path.stat().st_size % RECORD.itemsize == 0 and ids_path.stat().st_size % 8 == 0,
          "truncated data")
    rec = np.fromfile(records_path, dtype=RECORD)
    ids = np.fromfile(ids_path, dtype="<u8")
    check(len(rec) == len(ids) and (rec["cell"] < len(cells)).all(), "missing local cell")
    check(np.unique(rec["slot"]).size == len(ids), "duplicate live slot")
    for species in range(2):
        row = checks[step, species]
        own = rec["s"] == species
        entering = own & (rec["arrival"] == 1)
        check(len(cells) == int(row["cells"]) and own.sum() == int(row["count"]) and
              entering.sum() == int(row["arrivals"]), "rank census")
        check(math.isclose(rec["w"][own].sum(), float(row["weight"]), rel_tol=TOL) and
              math.isclose(rec["w"][entering].sum(), float(row["arrival_weight"]), rel_tol=TOL),
              "rank represented weights")
    return cells, rec, ids


def shape_ledger(path, rank_count):
    """Build an independent touch map, retaining cross-rank parent masters."""
    masters = {}
    for r in range(rank_count):
        for row in table(stream(path, "trace", r)):
            point = tuple(int(row[x]) for x in ("i", "j", "k", "width"))
            check(float(row["factor"]) > 0, "nonpositive master factor")
            masters.setdefault(point, set()).add(int(row["master"]))
    return masters


def trace_protection(keys, centres, widths, cfg, masters, protected):
    # Touching any master used by a contact cell is unsafe even if the
    # trilinear corner on this side of the interface has zero weight for
    # the particular particle being sampled. Use the whole possible support.
    radius = float(cfg["radius"])
    near = np.linalg.norm(np.maximum(np.abs(centres)-widths[:, None]/2, 0), axis=1)
    surface = near <= radius
    size = int(cfg["base_cells"])
    tick = 2./size
    if max(x[3] for x in masters) == 1 and max(keys[:, 3]) == 2:
        # The uniform operator may use the coarse lattice as integer unit.
        keys = keys//2
    points = [tuple(x) for x in keys]
    check(set(points) == set(masters), "trace ownership")
    affected = set()
    for key, touch in zip(points, surface):
        if touch:
            affected.update(masters[key])
    shared = np.array([bool(affected.intersection(masters[key])) for key in points])
    # All contacts lie on the uniform fine lattice in a mixed sphere test.
    # A receiving centre lies within h_f per axis. A cell reaching it has
    # radius at most another h_c in that metric, even across a level change.
    # The protected flag is a conservative superset, never a release test.
    cell_width = tick if float(cfg["patch_half"]) else 2*tick
    dist = np.abs(centres)-widths[:, None]/2
    support = np.linalg.norm(np.maximum(dist-cell_width-2*tick, 0.), axis=1) <= radius
    check(protected[shared | support].all(), "missed contact support")
    return dict(body_cells=int(surface.sum()), shared_master_cells=int(shared.sum()),
                protected_cells=int(protected.sum()))



def topology(rows, cfg):
    n, patch = int(cfg["base_cells"]), float(cfg["patch_half"])
    first = np.array([vec(r, ("x0","y0","z0")) for r in rows])
    h = np.array([float(r["h"]) for r in rows])
    scaled = np.column_stack((first, h)) * (n/2)
    keys = scaled.astype(int)
    check(np.array_equal(scaled, keys), "cell alignment")
    verify_tiling(keys, n, patch)
    return first, h, keys


def check_motion(before, after, events_step, dt, ranks):
    """Rebind by ID, never by slot. Check the full post-kick drift through MPI."""
    old, rec, owner = before
    new, dst, target = after
    active, i, j = np.intersect1d(old, new, assume_unique=True, return_indices=True)
    check(np.all(rec["s"][i] == dst["s"][j]) and np.all(dst["arrival"][j] == 0), "marker identity")
    check(np.all(np.abs(rec["w"][i]-dst["w"][j]) <= TOL*rec["w"][i]), "transported weight")
    check(np.max(np.abs(rec["x"][i]+dt*dst["v"][j]-dst["x"][j]), initial=0) < 1.e-13,
          "post-kick trajectory")
    removed = np.ones(len(old), bool)
    removed[i] = False
    added = np.ones(len(new), bool)
    added[j] = False
    check(np.array_equal(dst["arrival"], added), "missing inlet generation")
    lost = {int(old[q]): (rec[q], owner[q]) for q in np.flatnonzero(removed)}
    born = {int(new[q]): (dst[q], target[q]) for q in np.flatnonzero(added)}
    rim = 0
    for key, group in events_step.items():
        if set(group) == {"in", "out"}:
            entry, out = group["in"], group["out"]
            check(not np.any(old == key) and not np.any(new == key) and
                  entry["species"] == out["species"] and entry["weight"] == out["weight"] and
                  entry["to_rank"] == "-1" and float(entry["fraction"]) <= float(out["fraction"]),
                  "invalid rim events")
            start = vec(entry, "xyz")
            v = vec(entry, ("vx", "vy", "vz"))
            elapsed = dt*(float(out["fraction"])-float(entry["fraction"]))
            check(np.max(np.abs(start+elapsed*v-vec(out,"xyz"))) <= 1.e-13, "rim trajectory")
            rim += 1
            continue
        check(len(group) == 1, "ambiguous event")
        kind, event = next(iter(group.items()))
        marker = born if kind == "in" else lost
        check(key in marker, "unexpected terminal identity")
        r, rank = marker.pop(key)
        check(event["species"] == str(r["s"]) and
              math.isclose(float(event["weight"]), r["w"], rel_tol=TOL), "terminal attributes")
        x, v = vec(event, "xyz"), vec(event, ("vx", "vy", "vz"))
        t = float(event["fraction"])
        if kind == "in":
            check(int(event["to_rank"]) == rank and np.array_equal(r["v"], v), "inlet ownership")
            projected = x + (1-t)*dt*v
        else:
            check(int(event["from_rank"]) == rank, "loss ownership")
            projected = x - t*dt*v
        check(np.max(np.abs(projected-r["x"])) <= 1.e-13, "event position")
    check(not lost and not born, "unexplained birth or death")
    # A transfer cannot create a new particle in the global ledger.
    # Keep both signs locally, including a zero receipt for an idle rank.
    cross = owner[i] != target[j]
    receipts = []
    for s in range(2):
        moving = cross & (rec["s"][i] == s)
        left, right = i[moving], j[moving]
        def by_rank(indices, weights=None):
            return np.bincount(indices, weights=weights, minlength=ranks)
        sent, received = by_rank(owner[left]), by_rank(target[right])
        net = by_rank(target[right], dst["w"][right])-by_rank(owner[left], rec["w"][left])
        check(sent.sum() == received.sum() and
              abs(math.fsum(net)) <= TOL*math.fsum(rec["w"][left]), "unbalanced transfer")
        receipts.append(dict(sent=sent.tolist(), received=received.tolist(), net_weight=net.tolist()))
    return dict(survivors=int(len(active)), transfers=int(cross.sum()), rim=rim,
                migration_by_species=receipts)


def face_budget(entries, row, species, cfg):
    """Rebuild the five phase-space moments at the physical face.

    'represented_number' is in solver weights, despite its name. The
    charge and mass units are the positive elementary charge and proton
    mass. Use gross moment contributions to bound cancellation errors.
    """
    check(len(entries) == int(row["macro_count"]), "face count")
    mass = float(cfg["mass_"+"ei"[species]+"_kg"])/float(cfg["mass_i_kg"])
    w = np.array([float(e["weight"]) for e in entries])
    v = np.array([vec(e, ("vx","vy","vz")) for e in entries]).reshape(-1, 3)
    columns = np.column_stack([w, (2*species-1)*w, mass*w[:, None]*v,
                               .5*mass*w*np.sum(v*v, axis=1)])
    for name, terms in zip(("represented_number","charge_norm","px_norm","py_norm","pz_norm",
                            "kinetic_norm"), columns.T):
        check(abs(math.fsum(terms)-float(row[name])) <= TOL*math.fsum(abs(terms)),
              "independent face ledger "+name)



def verify_samples(path, k, nproc, cfg, centre, widths, field, moments, hit):
    """Cross-check existing SI products. These are separate output clocks."""
    volume = path/f"plasma-{k}-r0.csv"
    if not volume.exists():
        return False
    arrays = [np.genfromtxt(path/f"plasma-{k}-r{r}.csv", names=True, delimiter=",").reshape(-1)
              for r in range(nproc)]
    sample = np.concatenate(arrays)
    unit = float(cfg["marker_weight_unit"])
    length = float(cfg["length_m"])
    verify = lambda got, ref: np.allclose(got, ref, rtol=TOL, atol=0)
    check(len(sample) == len(centre) and verify(sample["width_m"], widths*length), "science widths")
    for axis, c in enumerate("xyz"):
        check(verify(sample[c+"_m"], centre[:, axis]*length), "science coordinates")
        check(verify(sample["b"+c+"_T"], field[:, axis]*float(cfg["B_T"])), "magnetic clock")
    spectrum = list(table(path/f"spectrum-{k}.csv", ","))
    surface = list(table(path/f"surface-{k}.csv", ",")) if cfg["body"] == "1" else []
    for s, (w, mean, trace, _) in enumerate(moments):
        tag = "ei"[s]
        check(verify(sample[tag+"_density_m3"]*(widths*length)**3, w*unit), "density or volume")
        present = w > 0
        # Test weak components against a velocity scale with cancellation,
        # never the ratio of a component to its almost zero reference mean.
        for axis, name in enumerate("xyz"):
            test = sample[tag+"_u"+name+"_m_s"][present]/float(cfg["speed_m_s"])
            check(np.all(np.abs(test-mean[present,axis]) < TOL), "science velocity")
        mass = float(cfg["mass_"+tag+"_kg"])
        expected = (trace[present]/w[present])*mass*float(cfg["speed_m_s"])**2/(3*KB)
        reported = sample[tag+"_temperature_K"][present]
        check(np.all(np.abs(reported-expected) <= TOL*np.maximum(1., expected)), "science temperature")
        bins = [float(b["represented_particles"]) for b in spectrum if b["species"] == SPECIES[s]]
        check(len(bins) == 66 and math.isclose(math.fsum(bins), w.sum()*unit, rel_tol=1.e-12),
              "speed histogram")
        if cfg["body"] == "1":
            areas = [float(b["area_m2"])*float(b["fluence_m2_inverse"])
                     for b in surface if b["species"] == SPECIES[s]]
            check(len(areas) == 288 and math.isclose(math.fsum(areas), hit[s]*unit, rel_tol=TOL),
                  "surface fluence")
    return True


def audit(path):
    cfg = next(table(stream(path, "config", 0)))
    ranks, steps, n = (int(cfg[a]) for a in ("ranks", "steps", "base_cells"))
    ticks = 2./n
    patch, dt, radius = (float(cfg[x]) for x in ("patch_half", "dt", "radius"))
    body = cfg["body"] == "1"
    guide = vec(cfg, ("imf_x", "imf_y", "imf_z"))
    check(RECORD.itemsize == int(cfg["marker_bytes"]), "ABI mismatch")
    check({int(cfg["species_e"]), int(cfg["species_i"])} == {0, 1}, "pooled species")
    check(ranks > 0 and 0 < steps <= int(cfg["run_steps"]) and dt > 0, "clock or ranks")
    cfgs, checks = [], []
    for r in range(ranks):
        values = list(table(stream(path, "config", r)))
        check(values == [dict(cfg, rank=str(r))], "inconsistent rank metadata")
        cfgs.extend(values)
        rows = list(table(stream(path, "balance", r)))
        check([(int(a["step"]), int(a["species"])) for a in rows] ==
              list(itertools.product(range(steps+1), range(2))), "missing or duplicate species ledger")
        check(len({a["mesh_revision"] for a in rows}) == 1, "changing local mesh epoch")
        checks.append({(int(a["step"]), int(a["species"])): a for a in rows})
    crossing, taps = events(path, cfgs)
    history, charges, contact_cells = [], {}, set()
    all_faces = {}
    for evt in table(path/"boundary-flux.tsv", "\t"):
        key = int(evt["step"]), SPECIES.index(evt["species"]), evt["direction"], evt["face"]
        check(key not in all_faces, "duplicate face")
        all_faces[key] = evt
    before = None
    expected, gross, hit = np.zeros(2), np.zeros(2), np.zeros(2)
    largest = 0.
    saved = 0
    for k in range(steps+1):
        pieces, ids, owners, cells = [], [], [], []
        for r in range(ranks):
            block, part, identity = read_rank(path, r, k, checks[r])
            part["cell"] += len(cells)
            pieces.append(part)
            ids.append(identity)
            owners.append(np.full(len(part), r, dtype=np.int32))
            cells.extend(block)
        particle, uid, owner = map(np.concatenate, (pieces, ids, owners))
        check(np.unique(uid).size == len(uid), "duplicate marker across ranks")
        origin, h, keys = topology(cells, cfg)
        if k == 0:
            fixed = keys
        check(np.array_equal(keys, fixed), "unstable owner order")
        loc = particle["cell"].astype(int)
        check(np.all(particle["x"] >= origin[loc]) and np.all(particle["x"] < origin[loc]+h[loc,None]),
              "marker assigned to wrong leaf")
        field = np.array([vec(c, ("bx","by","bz")) for c in cells])
        centre = origin+h[:, None]/2-2.
        moments = weighted_moments(particle, uid, len(cells))
        present = np.array([m[0].sum() for m in moments])
        veto = lambda key: np.array([bool(int(c[key])) for c in cells])
        protected = veto("protected")
        if body and k == 0:
            support = trace_protection(keys, centre, h, cfg, shape_ledger(path, ranks), protected)
        if not body:
            check(not protected.any(), "false surface protection")
            support = {}
        closest = np.maximum(abs(centre)-h[:, None]/2, 0.)
        check(np.array_equal(veto("body_overlap"), body & (np.linalg.norm(closest, axis=1) <= radius)),
              "sphere-cell overlap")
        check(np.array_equal(protected, body & (np.linalg.norm(np.maximum(closest-4*ticks, 0.),
                                                              axis=1) <= radius)), "surface protection")
        # U32 uses the same diagnostic mask as the fixed C16 2:1 patch
        # even though the corresponding action scope there is empty.
        physical_patch = patch if patch else 1.
        coarse = 2*ticks if patch else .25
        masks_by_region = masks(centre, h, radius, coarse, physical_patch, body)
        good = (h == coarse) & bool(patch)
        imposed = good & field_veto(centre, h, guide, patch+2*coarse)
        local = good & field_veto(centre, h, field, patch+2*coarse)
        check(np.array_equal(imposed, veto("imposed_veto")) and
              np.array_equal(local, veto("local_veto")), "field-line veto")
        for region in ("downstream", "lateral"):
            check(np.array_equal(veto(region), good & masks_by_region[region]), "action mask")
        forecast = {}
        for label in ("downstream", "combined"):
            mask = veto("downstream")
            if label == "combined":
                mask |= veto("lateral")
            clear = mask & ~(protected | imposed | local)
            take = clear[loc] & (particle["s"] == 0) & (particle["arrival"] == 0)
            forecast[label] = dict(cells=int(mask.sum()), imposed=int((mask & imposed).sum()),
                                   local=int((mask & local).sum()), union=int((mask & (imposed|local)).sum()),
                                   clear=int(clear.sum()), electron_weight=particle["w"][take].sum())
        after = (uid, particle, owner)
        transfer = {}
        if not k:
            check(not particle["arrival"].any(), "launch marked as arrival")
            expected[:] = gross[:] = present
        else:
            changes = crossing.get(k, {})
            transfer = check_motion(before, after, changes, dt, ranks)
            # Convert the surface store to integrated solver charge only
            # once. Prefix comparisons use gross collection even for a
            # nearly neutral body, so cancellation cannot inflate the score.
            delta = [[], []]
            face = {}
            for key, group in changes.items():
                for kind, e in group.items():
                    s, w = int(e["species"]), float(e["weight"])
                    delta[s].append(w if kind == "in" else -w)
                    if kind != "hit":
                        face.setdefault((s, kind, int(e["face"])), []).append(e)
                        continue
                    hit[s] += w
                    deposits = taps.pop((k, key), [])
                    q = (2*s-1)*w
                    check(math.isclose(math.fsum(float(t["signed_weight"]) for t in deposits), q,
                                       rel_tol=TOL), "contact partition")
                    point = vec(e, "xyz")
                    for t in deposits:
                        target = vec(t, "xyz")
                        partial = float(t["signed_weight"])
                        # Independently evaluate all actual centre-CIC taps
                        # on the checked fine patch (uniform if patch=0).
                        spacing = ticks if patch else 2*ticks
                        factors = np.maximum(0., 1.-np.abs(point-target)/spacing)
                        check(abs(q*np.prod(factors)-partial) <= TOL*abs(q), "contact CIC")
                        cell = tuple(target)
                        charges[cell] = charges.get(cell, 0.) + partial
                        contact_cells.add(cell)
            for s, kind, f in itertools.product(range(2), ("in", "out"), range(6)):
                label = "xyz"[f//2]+("-max" if f%2 else "-min")
                face_budget(face.get((s, kind, f), []), all_faces[k, s, kind, label], s, cfg)
            for s in range(2):
                gross[s] += math.fsum(map(abs, delta[s]))
                expected[s] += math.fsum(delta[s])
        if body:
            observed = np.array([float(c["retained_density"]) for c in cells])*h**3
            reference = np.array([charges.get(tuple(r+2.), 0.) for r in centre])
            check(np.all(np.abs(reference-observed) <= TOL*hit.sum()), "retained charge distribution")
            check(abs(observed.sum()-hit[1]+hit[0]) <= TOL*hit.sum(), "retained charge sign")
            check(np.all(protected[observed != 0.]), "unprotected contact centre")
        before = after
        defect = max(abs(expected-present)/gross)
        check(defect <= TOL, "species budget")
        largest = max(largest, defect)
        saved += int(verify_samples(path, k, ranks, cfg, centre, h, field, moments, hit))
        unit = float(cfg["marker_weight_unit"])
        history.append(dict(step=k, count=len(uid), weight=present.tolist(), transport=transfer,
                            represented=(present*unit).tolist(), collected=(hit*unit).tolist(),
                            retained_C=(hit[1]-hit[0])*unit*float(cfg["charge_C"]),
                            eligibility=forecast, regions=regions(moments, cfg, field, h, masks_by_region)))
    check(not taps, "unmatched contact taps")
    check(saved >= 1, "no science samples")
    return dict(status="PASS", method=cfg["method"], body=body, steps=steps, ranks=ranks,
                support=support, contact_centres=len(contact_cells), max_scaled_defect=largest,
                science_snapshots=saved, history=history)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    print(json.dumps(audit(args.directory), indent=2, sort_keys=True, allow_nan=False))
