"""Frozen, one-dimensional periodic reference for selective magnetic diffusion.

The transverse Maxwell fields are represented by y+i*z. A cell-centred
velocity for each cold species retains the CIC gather and its adjoint scatter.
This is a direct discrete reference. It never consumes or generates PIC logs.
Run with OPENBLAS_NUM_THREADS=1 and pass a new JSON output file.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

from fo_front_wave import K0, front, front_reference, wave_mode, width


def sensor(b):
    """Return a shared Euclidean third-difference sensor on lower corners."""
    v = b-np.roll(b, 1)
    u, w = np.roll(v, 1), np.roll(v, -1)
    # Scale all six real components together before taking a norm. This
    # preserves rotation covariance while preventing overflow inside the
    # ratio. The final cap enforces the triangle inequality at roundoff.
    scale = np.maximum.reduce([np.abs(component) for value in (u,v,w)
                               for component in (value.real,value.imag)])
    divisor = np.where(scale>0,scale,1.)
    u,v,w = [value.real/divisor+1j*(value.imag/divisor) for value in (u,v,w)]
    den = abs(u)+2*abs(v)+abs(w)
    return np.minimum(1.,np.divide(abs(w-2*v+u), den, where=den>0, out=np.zeros_like(den)))


def initial(kind, nx):
    h = 32/nx
    x = np.arange(nx)*h
    if kind=="wave":
        # Independent native circular eigenvector in solver units. B, ve,
        # vi all carry the half-cell spatial phase relative to E.
        positions = x[None,:]+h*np.array([0,.5,.5,.5])[:,None]
        return wave_mode(h)[1][:,None]*np.exp(1j*K0*positions)
    def profile(x):
        return front(x) if kind=="front" else np.exp(.5j*np.pi*front(x))
    return np.array([-1j*profile(x), profile(x+h/2)])


def midpoint_system(nx, plasma):
    """Return the undamped Maxwell/cold-plasma operator and Faraday curl.

    C=i(T-I)/h maps corners to centres on the periodic index lattice.
    C† maps centres to corners and S=(I+T)/2 gathers E to a centre.
    The particle gyro term is -i Omega_s*v_s. Ampère contains -4*pi*J.
    """
    h = 32/nx
    i = np.arange(nx)
    identity = sparse.eye(nx, format="csc")
    shift = sparse.csc_matrix((np.ones(nx),(i,(i+1)%nx)), shape=(nx,nx))
    curl = (1j/h)*(shift-identity)
    gather = (identity+shift)/2
    if plasma:
        blocks = [[None,curl.getH(),4*np.pi*gather.T,-4*np.pi*gather.T],
                  [-curl,None,None,None], [-gather,None,25j*identity,None],
                  [.04*gather,None,None,-1j*identity]]
    else:
        blocks = [[None,curl.getH()],[-curl,None]]
    return sparse.bmat(blocks,format="csc"), curl


def frozen_generator(native, curl, kappa, groups):
    """Assemble L(K) for one midpoint solve. K is sampled at corners.

    Faraday gains -C diag(K) C† B_mid on the B rows; every other
    equation and all units are those of midpoint_system(). The same
    assembly supports prescribed K histories in the feedback test.
    """
    nx = len(kappa)
    zero = sparse.csc_matrix((nx, nx))
    bb = -curl@sparse.diags(kappa)@curl.getH()
    return native+sparse.block_diag([zero, bb]+[zero]*(groups-2), format="csc")


def midpoint_step(old, dt, identity, generator):
    """Solve for the stored increment under a fixed operator L(K)."""
    delta = spsolve(identity-.5*dt*generator, dt*(generator@old.ravel()))
    return old+delta.reshape(old.shape)


def run(kind, grid, time, angle=0., speed=.125, activation=sensor):
    nx = 32*grid
    h = 32/nx
    plasma = kind=="wave"
    dt = 2*np.pi/(wave_mode(0)[0]*48*time) if plasma else .5/time
    steps = (144 if plasma else 16)*time
    old = initial(kind,nx)*np.exp(1j*angle)
    scales = np.max(abs(old),axis=1)
    state_size = old.size
    native, curl = midpoint_system(nx,plasma)
    identity = sparse.eye(state_size,format="csc")
    weights = np.array([1/(8*np.pi), 1/(8*np.pi)]+([.5,12.5] if plasma else []))
    def energy(y):
        return h*np.sum(weights[:,None]*abs(y)**2)
    e0 = energy(old)
    trace = [old.copy()]
    max_residual = np.zeros(len(old))
    work = []
    closure = first_peak = 0.
    sensor_min, sensor_max = 1., 0.
    for step in range(steps):
        chi = activation(old[1])
        if step==0:
            first_peak = float(max(chi))
        sensor_min = min(sensor_min, min(chi))
        sensor_max = max(sensor_max, max(chi))
        kappa = .5*h*speed*chi
        # Freeze K once. Solve all field and particle increments in the
        # same midpoint system. The B-B block is -C diag(K) C†. Its order
        # matters even on a uniform mesh because K varies across corners.
        generator = frozen_generator(native, curl, kappa, len(old))
        new = midpoint_step(old, dt, identity, generator)
        mid = .5*(old+new)
        # Re-evaluate both ORIGINAL equations from the returned states.
        # Use periodic differences on stored samples, independently of the
        # sparse assembly above. Signs follow curl(E) = i*forward(E)/h.
        e, b = mid[:2]
        adj_b = 1j*(b-np.roll(b,1))/h
        electric = e+kappa*adj_b
        rhs = [adj_b.copy(), -1j*(np.roll(electric,-1)-electric)/h]
        if plasma:
            ve, vi = mid[2:]
            velocity = ve-vi
            rhs[0] += 2*np.pi*(velocity+np.roll(velocity,1))
            gathered = .5*(e+np.roll(e,-1))
            rhs.extend([-gathered+25j*ve, .04*gathered-1j*vi])
        residual = np.max(abs((new-old)-dt*np.array(rhs)),axis=1)/scales
        max_residual = np.maximum(max_residual,residual)
        # c=1 in NORM. Each component shares the same scalar K, so
        # W = -(dt/4pi) sum h*K*|C†B_mid|². Audit against stored energy.
        work.append(float(-h*dt*np.dot(kappa,abs(adj_b)**2)/(4*np.pi*e0)))
        closure = max(closure,abs((energy(new)-e0)/e0-sum(work)))
        trace.append(new)
        old = new
    diagnostics = dict(max_residual_by_equation=max_residual.tolist(), energy_ledger=float(closure),
                       largest_step_work=max(work), net_work=sum(work), sensor_min=float(sensor_min),
                       sensor_max=float(sensor_max), initial_sensor_max=first_peak)
    return np.array(trace), diagnostics, dt


def wave_measures(trace, h, dt, per):
    x = h*np.arange(trace.shape[-1])[None,:]+h*np.array([0,.5,.5,.5])[:,None]
    phase = np.exp(1j*K0*x)
    mode = (trace*phase.conj()).mean(axis=2)
    leakage = abs(trace-mode[:,:,None]*phase)/abs(mode[0,:,None])
    amp = abs(mode[::per,:2])
    frequency = -np.diff(np.unwrap(np.angle(mode[:,:2]),axis=0)[::per],axis=0)/(per*dt)
    return dict(max_loss=float((1-amp[1:]/amp[:-1]).max()),
                phase_error=float(abs(frequency/wave_mode(0)[0]-1).max()),
                nonfundamental=float(leakage.max()))


def front_measures(trace,h,dt):
    b = trace[:,1,:].real
    native = front_reference(b.shape[1],dt,len(b)-1,0)[:,:,1]
    def overshoot(y):
        return float(max(0.,y.max()-1,-y.min()))
    physical = 2*np.arcsin(np.arctanh(.8*np.tanh(4))/4)/K0
    widths = [width(frame,4+dt*j+offset,h,bool(offset))
              for j,frame in enumerate(b) for offset in (0,16)]
    return dict(native_overshoot=overshoot(native), overshoot=overshoot(b),
                added_width=None if None in widths else float(max(widths)-physical))


def campaign(speed=.125, activation=sensor):
    rows = {}
    for grid in (1,2):
        h = 1/grid
        for time in (1,2):
            for kind in ("front","rotation","wave"):
                trace, d, dt = run(kind,grid,time,speed=speed,activation=activation)
                angle = .37
                rotated, rd, _ = run(kind,grid,time,angle,speed=speed,activation=activation)
                covariance = float(np.max(abs(trace*np.exp(1j*angle)-rotated)/
                                          np.max(abs(trace[0]),axis=1)[:,None]))
                numerical = (covariance<1e-10 and all(max(m["max_residual_by_equation"])<1e-10
                             and m["energy_ledger"]<1e-10 and m["largest_step_work"]<=1e-10
                             and m["net_work"]<0 and 0<m["sensor_max"]<=1+1e-14 for m in (d,rd)))
                if kind=="wave":
                    metrics = wave_measures(trace,h,dt,48*time)
                    passed = metrics["max_loss"]<=.02 and metrics["phase_error"]<=.02 and metrics["nonfundamental"]<.004
                    decision = "PASS" if passed else "FAIL"
                elif kind=="front":
                    metrics = front_measures(trace,h,dt)
                    width_ok = metrics["added_width"] is not None and metrics["added_width"]<=1
                    if metrics["native_overshoot"]<=.001 and width_ok:
                        decision = "SKIPPED"
                    else:
                        decision = "PASS" if width_ok and metrics["overshoot"]<=.5*metrics["native_overshoot"] else "FAIL"
                else:
                    x = (np.arange(trace.shape[-1])+.5)*h
                    exact = np.exp(.5j*np.pi*front(x[None,:]-dt*np.arange(len(trace))[:,None]))
                    metrics = dict(max_vector_error=float(abs(trace[:,1,:]-exact).max()))
                    decision = "DIAGNOSTIC"
                rows[f"{kind}-g{grid}-t{time}"] = dict(numerics="PASS" if numerical else "FAIL",
                    physical=decision, rotation_error=covariance, **metrics, **d)
    states = {r["physical"] for r in rows.values()}
    status = "FAIL" if "FAIL" in states or any(r["numerics"]!="PASS" for r in rows.values()) else (
        "SKIPPED" if "SKIPPED" in states else "PASS")
    return dict(evidence="independent axial periodic midpoint model",status=status,rows=rows)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    result = campaign()
    with args.output.open("x") as f:
        json.dump(result,f,indent=2,allow_nan=False)
        f.write("\n")
    print(result["status"])
    raise SystemExit({"PASS":0,"FAIL":1,"SKIPPED":3}[result["status"]])
