"""Initial FO slab-ring current and finite-timestep witness in NORM units."""
import argparse
import json
import math
import random
from pathlib import Path

N = 64
A = 0.1
K = 2 * math.pi / N
B0 = 1 / 1024
# Species values from the linked NORM electron/proton fixture. The ion
# mass is one and the two charges have equal binary64 magnitudes.
M = float.fromhex('0x1.1f9d2625adabap-11')
Q = -float.fromhex('0x1.fffffffffffffp-1')
RHO = 1 / 64


def plan(beta, step, seeds, rho_over_h=RHO):
    # Code length is one cell. T_parallel = pmean/n and beta=8*pi*pmean/B0^2.
    pmean = beta * B0**2 / (8 * math.pi)
    omega0 = abs(Q) * B0 / M
    speed = rho_over_h * omega0 * math.sqrt((1-beta*A)/(2*(1+A)))
    density = pmean / (M * speed**2)
    dt = step / omega0

    def field(x):
        return B0 * math.sqrt(1-beta*A*math.cos(K*x))

    def pressure_gradient(x):
        return -pmean*A*K*math.sin(K*x)

    target = [pressure_gradient(x)/field(x) for x in range(N)]
    scale = max(map(abs, target))
    results = []
    for seed in range(seeds):
        rng = random.Random(seed)
        instantaneous = [0.0]*N
        midpoint = [0.0]*N
        midpoint_x = [0.0]*N
        second_moment = [0.0]*N
        rho_max = 0.0
        for cell in range(N):
            for offset in (.25, .75):
                xgc = cell + offset
                bgc = field(xgc)
                p = pmean*(1+A*math.cos(K*xgc))
                mu = p/(density*bgc)
                # B' = -4*pi p'/B from perpendicular pressure balance.
                d_b = -4*math.pi*pressure_gradient(xgc)/bgc
                vd = mu*d_b/(Q*bgc)
                omega = Q*bgc/M
                vperp = math.sqrt(2*mu*bgc/M)
                rho_max = max(rho_max, abs(vperp/omega))
                phase = rng.uniform(0.0, 2*math.pi)
                for q in range(4):
                    phi = phase + q*math.pi/2
                    vx = vperp * math.cos(phi)
                    vg = vperp * math.sin(phi)
                    # In uniform B, X_gc = x - b×v_perp/Omega is invariant.
                    x = xgc - vg/omega
                    c = math.floor(x)
                    if c != cell:
                        raise ValueError('orbit crosses a CIC break')
                    # Solve vbar = v + (Omega*dt/2)*(vbar × b) at E=0.
                    # Use the analytic B at the displaced particle for this witness.
                    t = Q*field(x)*dt/(2*M)
                    vy = vg + vd
                    vbar_y = (vy-t*vx)/(1+t*t)
                    vbar_x = (vx+t*vy)/(1+t*t)
                    for j,w in ((c,1-(x-c)), ((c+1)%N,x-c)):
                        weight = density*w/8
                        instantaneous[j] += Q*weight*vy
                        midpoint[j] += Q*weight*vbar_y
                        midpoint_x[j] += Q*weight*vbar_x
                        second_moment[j] += weight*0.5*M*vperp*vperp
        results.append(dict(seed=seed, rho_max_over_h=rho_max,
            instant_error=max(abs(q-r) for q,r in zip(instantaneous,target))/scale,
            midpoint_error=max(abs(q-r) for q,r in zip(midpoint,target))/scale,
            midpoint_minus_instant=max(abs(q-r) for q,r in zip(midpoint,instantaneous))/scale,
            midpoint_x=max(map(abs,midpoint_x))/scale,
            pressure_profile_error=max(abs(p-pmean*(1+A*math.cos(K*j))) for j,p in enumerate(second_moment))/(A*pmean)))
    return dict(beta=beta, absOmegaDt=step, q=Q, m=M, B0=B0, dt=dt,
        density=density, v_parallel=speed, peak_current=scale,
        step_count_five_ion_periods=math.ceil(10*math.pi/(M*step)), runs=results)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--out', required=True, type=Path)
    cli.add_argument('--beta', action='append', type=float)
    cli.add_argument('--omega-dt', action='append', type=float)
    cli.add_argument('--rho-over-h', type=float, default=RHO)
    args = cli.parse_args()
    betas = args.beta or (.01, .05)
    steps = args.omega_dt or (.2, .1, .05)
    if not 0 < args.rho_over_h*K <= .01 or any(not 0 < beta*A < 1 for beta in betas):
        cli.error('rho_e/L must be in (0, 0.01] and beta*a in (0, 1)')
    if any(not 0 < step <= .2 for step in steps):
        cli.error('use reference cyclotron steps in (0, 0.2]')
    data = [plan(beta, step, 8, args.rho_over_h) for beta in betas for step in steps]
    args.out.write_text(json.dumps(data,indent=2)+'\n')
