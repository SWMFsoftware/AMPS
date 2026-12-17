#!/usr/bin/env python3
"""Prepare and score the linked P3 static shell and prescribed contact fixtures.

All positions in AMPS are on [0,32]^3. Reference positions are relative to the
sphere centre, in Gaussian NORM. Input files contain only signed surface doses,
Dirichlet boundary values or prescribed trajectories, never reference fields.
"""
import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from itertools import product
import json
from pathlib import Path
import shlex
import subprocess

import numpy as np
from scipy import linalg as la

from p3_b1_dynamics import Forms
from p3_b1_forms import ScalarChart, TOL, hats
from p3_enriched_nodal import Mesh
from p3_sphere_static import FOUR_PI, PoissonOracle, SHELLS, shell_rule

GEOMETRIES = ("uniform", "central", "shifted")
CHARGE_TOL = 2.e-12


def marker(q, x, v, shift=(0., 0., 0.)):
    return dict(q=q, x=x, v=v, shift=shift)


def paths():
    """A tangential path crosses x=0 before hitting the shifted patch.

    The last pair are a resolved near miss and a short chord with both
    trial endpoints outside, even at the smaller timestep.
    """
    radial = (4.+5/128, 0., 0.)
    inward = (-.25, 0., 0.)
    drift = (radial, inward, inward)
    return {
        "positive": [marker(1., radial, inward)],
        "negative": [marker(-1., radial, inward)],
        "cancel": [marker(1., radial, inward), marker(-1., radial, inward)],
        "separate": [marker(1., radial, inward), marker(-.5, (0., 0., 4.+5/128), (0., 0., -.25))],
        "cross": [marker(-.5, (-1/64, 4.+5/128, 1/4), (.25, -.25, -.0625),
                         (.125, -.125, .03125))],
        "graze": [marker(1., (-1/64, 4.+2**-17, 0.), (.5, 0., 0.))],
        "chord": [marker(1., (-1/64, 4.-2**-19, 0.), (.5, 0., 0.))],
        "drift": [marker(1., *drift)],
    }


def experiments(group):
    if group == "static":
        for geometry, method, ranks, shell in product(GEOMETRIES, ("native", "composite"), (1, 4), SHELLS):
            yield dict(geometry=geometry, method=method, ranks=ranks, shell=shell)
        for fault in ("omitted", "reversed", "duplicated"):
            yield dict(geometry="central", method="composite", ranks=4, shell="dipole_z", fault=fault)
    else:
        for geometry, method, ranks, dt in product(GEOMETRIES, ("native", "composite"), (1, 4), (.125, .0625)):
            for path in ("positive", "negative", "cancel", "separate", "cross", "graze", "chord"):
                yield dict(geometry=geometry, method=method, ranks=ranks, dt=dt, path=path, source="lab")
            for source in ("lab", "split", "relative"):
                yield dict(geometry=geometry, method=method, ranks=ranks, dt=dt, path="drift", source=source)
        for source in ("split", "relative"):
            yield dict(geometry="shifted", method="composite", ranks=4, dt=.0625, path="cross", source=source)
        for fault, path, source in (("missing-terminal", "positive", "lab"),
                                     ("overshoot", "chord", "lab"),
                                     ("replay-charge", "negative", "lab"),
                                     ("hanging", "cross", "lab"),
                                     ("reverse-shift", "cross", "split"),
                                     ("stationary-current", "positive", "lab")):
            yield dict(geometry="shifted", method="composite", ranks=4, dt=.0625,
                       path=path, source=source, fault=fault)


def prepare(root, group, executable, exports):
    cases = {}
    for directory in ("inputs", "runs"):
        (root/directory).mkdir(parents=True, exist_ok=True)
    charts = {}
    if group == "static":
        for geometry in GEOMETRIES:
            oracle = PoissonOracle(ScalarChart(exports/f"{geometry}-8.tsv", 8))
            charts[geometry] = oracle
    for case in experiments(group):
        case.setdefault("dt", .125)
        case.setdefault("fault", "none")
        case["steps"] = 8 if group == "static" else 8+round(.25/case["dt"])
        name = "-".join(str(value) for value in case.values())
        cases[name] = case
        run = root/"runs"/name
        (run/"PT/plots").mkdir(parents=True)
        if group == "static":
            geom, shell, fault = (case[key] for key in ("geometry", "shell", "fault"))
            deck = root/"inputs"/f"{geom}-{shell}-{fault}.in"
            if not deck.exists():
                oracle = charts[geom]
                # Use a different pole axis and order from the reference.
                points, areas = shell_rule(oracle.tick,18)
                points = np.roll(points,1,axis=1)
                charge, axis = SHELLS[shell]
                density = charge/(FOUR_PI*16) if axis is None else 3*(points@axis)/(FOUR_PI*4)
                dose = areas*density*{"omitted":0.,"reversed":-1.,"duplicated":2.}.get(fault,1.)
                wall = oracle.project_wall(SHELLS[shell])
                with deck.open("w") as f:
                    f.write(f"shell {len(points)}\n")
                    np.savetxt(f,np.column_stack((points+16.,dose)),fmt="%.17g")
                    f.write(f"{len(wall)}\n")
                    np.savetxt(f,np.column_stack((oracle.mesh.xyz[oracle.wall]+16.,wall)),
                               fmt=("%d","%d","%d","%.17g"))
        else:
            deck = root/"inputs"/f'{case["path"]}-{case["source"]}-{case["dt"]}.in'
            markers = paths()[case["path"]]
            with deck.open("w") as f:
                f.write(f'delivery {len(markers)} {case["steps"]-8} {case["source"]}\n')
                for p in markers:
                    f.write(" ".join(map(str,(p["q"],*(np.array(p["x"])+16),*p["v"],*p["shift"])))+"\n")
        cmd = ["mpirun","--bind-to","none","-np",str(case["ranks"]),"--wdir",str(run),
               str(executable),"--fo-b1-sphere",*(str(case[key]) for key in ("method","geometry","dt")),
               str(deck),str(case["steps"]),case["fault"]]
        (run/"command").write_text(shlex.join(cmd)+"\n")
    (root/"cases.json").write_text(json.dumps(cases,indent=2)+"\n")


def launch(root, group, jobs):
    """Keep individual status files even when another MPI run fails."""
    names = json.loads((root/"cases.json").read_text())

    def run(name):
        folder = root/"runs"/name
        command = shlex.split((folder/"command").read_text())
        with (folder/"run.log").open("w") as log:
            try:
                result = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT,
                                        check=False, timeout=180)
                status = result.returncode
            except subprocess.TimeoutExpired:
                status = 124
        (folder/"status").write_text(f"{status}\n")
        return name,status

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        good = True
        for name,status in pool.map(run,names):
            print(group,name,status,flush=True)
            good &= status==0
    return good


def read(run, case):
    records = defaultdict(list)
    with (run/"b1-history.tsv").open() as data:
        key, method, ranks, dt, nv, rank, _, fault = next(data).split()
        if (key,method,int(ranks),float(dt),fault) != ("META",*(case[k] for k in ("method","ranks","dt","fault"))):
            raise ValueError("linked case and receipt differ")
        for line in data:
            key,*values = line.split()
            row = np.array(values,dtype=float)
            if not np.isfinite(row).all():
                raise ValueError(f"nonfinite {key}")
            records[key].append(row)
    if not np.array_equal(np.array(records["STEP"])[:,0], np.arange(1,case["steps"]+1)):
        raise ValueError("incomplete step history")
    return int(nv), int(rank), {key:np.array(rows) for key,rows in records.items()}


def check_geometry(mesh,kind):
    mid = mesh.lower+mesh.h[:,None]/2
    patch = np.all(abs(mid)<8,axis=1)
    if kind=="uniform":
        patch[:] = False
    elif kind=="shifted":
        patch &= mid[:,0]>0
    if not np.array_equal(mesh.h,np.where(patch,2,4)):
        raise ValueError("unexpected physical leaf geometry")


def maxabs(v):
    return float(np.max(np.abs(v),initial=0.))


def static(run, case, cache):
    nv, _, r = read(run,case)
    data = (run/"b1-chart.tsv").read_bytes()
    if data not in cache:
        mesh = ScalarChart(run/"b1-chart.tsv",8)
        oracle = PoissonOracle(mesh)
        cache[data]=(oracle,oracle.shell_loads(20))
    oracle,sources = cache[data]
    check_geometry(oracle.mesh,case["geometry"])
    shell = case["shell"]
    expected = -sources["positive"] if shell=="negative" else sources[shell]
    wall = oracle.project_wall(SHELLS[shell])
    potential = oracle.solve(expected,wall)
    returned = -r["WALL"][0].copy()
    returned[oracle.free] = -r["E0"][0,nv:]
    error = returned-potential
    scale = float(potential @ (oracle.stiffness @ potential))
    checks = dict(source=maxabs(r["Q0"][0]-expected)/maxabs(expected),
                  wall=maxabs(returned[oracle.wall]-wall)/maxabs(wall),
                  energy_norm=np.sqrt(max(0.,error@(oracle.stiffness@error))/scale),
                  weak=maxabs((oracle.stiffness@returned)[oracle.free]/FOUR_PI-expected[oracle.free])/maxabs(expected),
                  fixed_point=max(maxabs(r["E"]-r["E0"]),maxabs(r["B"]))/maxabs(r["E0"]),
                  vector=maxabs(r["E0"][0,:nv]),solver=maxabs(r["STEP"][:,2]))
    if case["fault"]=="none":
        passed = max(checks.values())<=TOL
    else:
        passed = checks["source"]>TOL and checks["weak"]>TOL and checks["energy_norm"]>TOL
    return dict(status="PASS" if passed else "FAIL", checks=checks,
                leaves=oracle.mesh.nc, scalar_pivots=len(oracle.free))


def first_hit(x,v):
    """Find the first root over the continuous path in long double.

    Project onto the velocity line and use its minimum distance to the
    origin. This evaluates the two roots differently from the mover.
    """
    x,v = (np.array(a,dtype=np.longdouble) for a in (x,v))
    speed = np.linalg.norm(v)
    direction = v/speed
    along = x@direction
    transverse = x-along*direction
    gap = 16-transverse@transverse
    if gap<0:
        return np.inf
    return float((-along-np.sqrt(gap))/speed)


def impulse(mesh,start,end,transport):
    """Integrate N and grad(w) on each leaf with independent four-point Gauss."""
    change = end-start
    cuts = {0.,1.}
    for d in range(3):
        if change[d]:
            planes = np.unique(np.r_[mesh.lower[:,d],mesh.lower[:,d]+mesh.h])
            t = (planes-start[d])/change[d]
            cuts.update(t[(t>0)&(t<1)])
    cuts = sorted(cuts)
    xi, weights = np.polynomial.legendre.leggauss(4)
    vector = np.zeros((mesh.ns,3))
    gradient = np.zeros(mesh.ns)
    for a,b in zip(cuts,cuts[1:]):
        leaf = mesh.leaf(start+(.5*(a+b))*change)
        for x,w in zip(xi,weights):
            basis, grad = mesh.evaluate(leaf,start+(.5*(a+b)+.5*(b-a)*x)*change)
            vector += .5*(b-a)*w*basis[:,None]*transport
            gradient += .5*(b-a)*w*(transport@grad)
    return vector.ravel()[mesh.wind_free],gradient[mesh.free_s]


def reference(mesh,case):
    dt = case["dt"]
    flight = case["steps"]-8
    markers = paths()[case["path"]]
    shape = lambda p: mesh.evaluate(mesh.leaf(p),p)[0]
    initial = sum(p["q"]*shape(p["x"]) for p in markers)
    rows = np.zeros((case["steps"],np.count_nonzero(mesh.wind_free)+np.count_nonzero(mesh.free_s)))
    live = np.zeros((case["steps"],mesh.ns))
    body = np.zeros_like(live)
    hits = []
    for i,p in enumerate(markers):
        q,x,v,s = p["q"],*(np.asarray(p[k]) for k in ("x","v","shift"))
        hit = first_hit(x,v)
        if 0<=hit<=flight*dt:
            hits.append(np.r_[i,hit,x+hit*v+16.,q])
        else:
            hit = np.inf
        for step in range(case["steps"]):
            start,stop = min(step*dt,hit,flight*dt),min((step+1)*dt,hit,flight*dt)
            end = x+stop*v
            (body if stop==hit else live)[step] += q*shape(end)
            if stop>start:
                drift = s if case["source"]!="lab" else 0.
                vector,grad = impulse(mesh,x+start*v,end,(stop-start)*(v-drift))
                if case["source"]=="split":
                    grad=shape(end)[mesh.free_s]-shape(x+start*v)[mesh.free_s]
                rows[step] += FOUR_PI*q*np.r_[vector,grad]
    return initial,rows,live,body,np.array(hits),sum(abs(p["q"]) for p in markers)


def dynamic(run, case, cache, fine):
    nv, rank, r = read(run,case)
    data = (run/"b1-chart.tsv").read_bytes()
    if data not in cache:
        mesh = Mesh(run/"b1-chart.tsv",8)
        forms = Forms(mesh)
        vector = forms.vector_coordinates("S")
        embed = la.block_diag(vector,np.eye(len(forms.k)))
        curl = np.column_stack((forms.reference_c,np.zeros((3*mesh.nc,len(forms.k)))))
        gram = forms.reference
        cache[data] = mesh,forms,embed,curl,embed.T@gram@embed,curl@embed,{}
    mesh,forms,embed,curl,mass,c,solvers = cache[data]
    check_geometry(mesh,case["geometry"])
    if nv!=len(forms.root) or nv-rank!=embed.shape[1]-len(forms.k):
        raise ValueError("disagreement with independent vector rank")
    dt = case["dt"]
    half = dt/2
    if dt not in solvers:
        solvers[dt] = la.cho_factor(mass+half**2*(c.T@c))
    chol = solvers[dt]
    initial,j,live,body,hits,gross = reference(mesh,case)
    order = lambda h: h[np.argsort(h[:,0])] if len(h) else h
    if hits.shape!=r.get("HIT",np.array([])).shape:
        raise ValueError("unexpected event count")
    event = maxabs(order(hits)-order(r.get("HIT",np.array([]))))
    if len(hits) and not np.array_equal(order(hits)[:,0],order(r["HIT"])[:,0]):
        event = 1.
    j_observed = r["I"].copy()
    j_observed[:,:nv] *= forms.root
    energy = lambda e,b: float(e@(forms.reference@e)+b@b)
    obs = np.vstack((r["E0"],r["E"])); obs[:,:nv] /= forms.root
    bobs = np.vstack((np.zeros(3*mesh.nc),r["B"]))
    e = np.r_[np.zeros(embed.shape[1]-len(forms.k)),
              la.cho_solve(forms.k_factor,-FOUR_PI*initial[mesh.free_s])]
    b = np.zeros(3*mesh.nc)
    scale = max(energy(embed@e,b),gross**2)
    histories = [energy(obs[0]-embed@e,b)/scale]
    work = []
    held = []
    snapshots = []
    for n,row in enumerate(j):
        mid = la.cho_solve(chol,mass@e+half*c.T@b-.5*(embed.T@row))
        e,b = 2*mid-e,b-dt*(c@mid)
        histories.append(energy(obs[n+1]-embed@e,bobs[n+1]-b)/scale)
        work.append(abs(energy(obs[n+1],bobs[n+1])-energy(obs[n],bobs[n])+
                        (obs[n]+obs[n+1])@j_observed[n])/scale)
        if n>=case["steps"]-9:
            physical = (live[n]+body[n])[mesh.free_s]
            measured = -(forms.reference@obs[n+1])[nv:]/FOUR_PI
            held.append(maxabs(physical-measured)/gross)
            # The full energy-metric projection uses the mixed block in
            # measured, followed by the independent scalar Poisson solve.
            eq = la.cho_solve(forms.k_factor,-FOUR_PI*physical)
            projected = la.cho_solve(forms.k_factor,-FOUR_PI*measured)
            diff = eq-projected
            snapshots.append(np.sqrt(max(0.,diff@forms.k@diff)/scale))
    actual = live+body
    delta = np.diff(np.vstack((initial,actual)),axis=0)[:,mesh.free_s]
    checks = dict(event=event,initial=maxabs(initial-r["Q0"][0])/gross,
                  live=maxabs(live-r["LIVE"])/gross,body=maxabs(body-r["BODY"])/gross,
                  impulse=maxabs(j-j_observed)/(FOUR_PI*gross),
                  continuity=maxabs(j_observed[:,nv:]/FOUR_PI-delta)/gross,
                  history=np.sqrt(max(0.,max(histories))),held=max(held),
                  projected=max(snapshots),work=max(work),solver=maxabs(r["STEP"][:,2]))
    fault=case["fault"]
    detector={"replay-charge":"body","missing-terminal":"held","overshoot":"impulse",
              "hanging":"impulse","reverse-shift":"impulse","stationary-current":"impulse"}
    if fault!="none":
        passed = checks[detector[fault]]>TOL and checks["event"]<=CHARGE_TOL
    else:
        ordinary = ("history","projected","work","solver","impulse")
        charge = ("event","initial","live","body","continuity","held")
        if case["source"]=="relative":
            ordinary = tuple(k for k in ordinary if k!="projected")
            charge = tuple(k for k in charge if k not in ("continuity","held"))
        passed = max(checks[k] for k in ordinary)<=TOL and max(checks[k] for k in charge)<=CHARGE_TOL
        if case["source"]=="relative":
            missed = np.sum(delta-j[:,nv:]/FOUR_PI,axis=0)
            measured = -(forms.reference@obs[-1])[nv:]/FOUR_PI
            checks["omitted_signed_balance"] = maxabs(measured-actual[-1,mesh.free_s]+missed)/gross
            passed &= checks["omitted_signed_balance"]<=CHARGE_TOL and checks["held"]>CHARGE_TOL
    result = dict(status="PASS" if passed else "FAIL", checks=checks, contacts=len(hits),
                  retained_charge=float(r["BODY"][-1].sum()), leaves=mesh.nc)
    if fine is not None and fault=="none":
        # The uniform-fine solution uses the identical final physical
        # locations and charges. Sample at fixed exterior locations off
        # grid faces. A probe can still fall within the support of a
        # coarse deposited source. These are numerical witness differences.
        load = np.zeros(fine.mesh.ns)
        for p in paths()[case["path"]]:
            t = np.clip(first_hit(p["x"],p["v"]),0.,(case["steps"]-8)*dt)
            point = np.asarray(p["x"])+t*np.asarray(p["v"])
            l = fine.locate(point[None])[0]
            basis,_ = hats((point-fine.mesh.lower[l])/fine.mesh.h[l])
            load += p["q"]*(fine.mesh.trace[8*l:8*(l+1)].T@basis)
        fphi = fine.solve(load,np.zeros(len(fine.wall)))
        probe = np.array([[5.125,.375,.625],[-.625,5.375,.125],[.125,.625,-5.375],
                          [-5.625,.375,.125],[.375,-6.125,.625],[.625,.125,5.375]])
        weak = -(forms.reference@obs[-1])[nv:]/FOUR_PI
        potential = np.zeros(mesh.ns)
        potential[mesh.free_s] = la.cho_solve(forms.k_factor,FOUR_PI*weak)
        field = np.array([-mesh.evaluate(mesh.leaf(x),x)[1]@potential for x in probe])
        expected = fine.sample(fphi,probe)
        result["uniform_fine_witnesses"] = dict(
            absolute_rms=float(np.linalg.norm(field-expected)/np.sqrt(len(probe))),
            reference_rms=float(np.linalg.norm(expected)/np.sqrt(len(probe))))
    return result


def score(root, group, exports=None):
    cache = {}
    fine = (PoissonOracle(ScalarChart(exports/"uniform-16.tsv",16))
            if group=="delivery" and exports is not None else None)
    result = {}
    for name,case in json.loads((root/"cases.json").read_text()).items():
        run = root/"runs"/name
        try:
            if (run/"status").read_text().strip()!="0":
                raise ValueError("linked launch failed")
            verdict = static(run,case,cache) if group=="static" else dynamic(run,case,cache,fine)
        except (ValueError, OSError, IndexError, KeyError, ArithmeticError, la.LinAlgError) as failure:
            verdict = dict(status="ERROR",reason=str(failure))
        result[name] = dict(case=case, **verdict)
    print(json.dumps(result,indent=2,allow_nan=False))
    return all(row["status"]=="PASS" for row in result.values())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("prepare","run","score"))
    parser.add_argument("group",choices=("static","delivery"))
    parser.add_argument("root",type=Path)
    parser.add_argument("--executable",type=Path)
    parser.add_argument("--exports",type=Path)
    parser.add_argument("--jobs",type=int,default=2)
    a = parser.parse_args()
    if a.action=="prepare":
        prepare(a.root.resolve(),a.group,a.executable.resolve(),a.exports)
    elif a.action=="run":
        raise SystemExit(0 if launch(a.root,a.group,a.jobs) else 1)
    else:
        raise SystemExit(0 if score(a.root,a.group,a.exports) else 1)
