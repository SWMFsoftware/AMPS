#!/usr/bin/env python3
"""Independent A5.9 L1-X reference trajectory, A5 plan sections 2.6 and 5.8.

SI energies below are magnetic joules. A wave packet's total energy is
twice its magnetic energy. Lower and upper refer to physical x along B.
Each mode uses the donor from its own side of the face. Empty helicities
are exact zeros; include them explicitly to detect spurious mode mixing.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path

import mpmath as mp
import a5_continuum_chronology_reference as plan
import a5_material_deck_encoding as wire


def derive():
    source = plan.f2_setup()
    # Round every input once as a binary64 deck would. Lift that value
    # exactly before doing the independent geometry and remap quadratures.
    horizon = source['t_end']
    deck = dict(horizon_s=horizon, strain0_per_s=math.expm1(.2)/horizon,
                volume_m3=plan.VOL0, length_m=plan.L1X_L0, alfven0_m_s=plan.VA0,
                k_edges_per_m=[source['k_lo']*(source['k_hi']/source['k_lo'])**(j/4)
                               for j in range(5)],
                plus_minus_J=[source['w_bins'][s] for s in (1,-1)],
                parallel_perpendicular_kg_m_s=list(plan.plasma_source()[:2]))
    deck['grid'] = wire.centered_grid(deck['k_edges_per_m'])
    deck['k_edges_per_m'] = deck['grid']['published_edges_per_m']
    schedule = wire.split_intervals(horizon,4,deck['strain0_per_s'])
    mp.mp.prec = 256
    a0 = mp.mpf(deck['strain0_per_s'])
    vol = mp.mpf(deck['volume_m3'])
    edges = list(map(mp.mpf, deck['k_edges_per_m']))
    widths = [b-a for a,b in zip(edges, edges[1:])]
    # The source particle has positive wave-frame pitch on both F2
    # orbits; the reference names the occupied helicities by pitch sign
    # and records the unused array explicitly for each propagation branch.
    reservoir = {s:[mp.mpf(w)/4]*4 for s,w in zip((1,-1),deck['plus_minus_J'])}
    bins = {s:list(values) for s,values in reservoir.items()}
    ppar,pperp = deck['parallel_perpendicular_kg_m_s']
    result = []
    for n, interval in enumerate(schedule):
        start = mp.mpf(interval['begin_s'])
        tau = mp.mpf(interval['duration_s'])
        # The independent physical integral is log(Fxx_end/Fxx_begin);
        # WKB's wire is binary64. Both are retained and the assumed input
        # is the actual rounded wire, including its host-time construction.
        physical_strain = mp.log1p(a0*tau/(1+a0*start))
        strain = mp.mpf(interval['strain'])
        stretch = mp.exp(strain)
        sweeps = [-vol*strain,2*vol*strain,-vol*strain]
        step = {'interval_s':[interval['begin_s'],interval['end_s']], 'duration_s':float(tau),
                'physical_log_stretch':float(physical_strain),
                'log_stretch':float(strain),'sweeps_m3':list(map(float,sweeps)),
                'branches':{}}
        for s in (1,-1):
            old = bins[s]
            lower,upper = (reservoir[s],old) if s==1 else (old,reservoir[s])
            pressure = [[float(sweep*w/vol) for w in donor]
                        for sweep,donor in zip(sweeps,(lower,upper,old))]
            # Constant-volume upwind transport: the incoming characteristic
            # sweeps A0*vA0*tau and supplies the captured reservoir density.
            fraction = plan.VA0*tau/plan.L1X_L0
            advected = [(1-fraction)*w+fraction*r for w,r in zip(old,reservoir[s])]
            density = [w/dk for w,dk in zip(advected,widths)]
            # k_final=k_initial/stretch. Integrate each constant density
            # over the intersection with the preimage of the destination bin.
            mapped = [sum(d*max(0,min(stretch*hi,right)-max(stretch*lo,left))
                          for d,left,right in zip(density,edges,edges[1:]))
                      for lo,hi in zip(edges,edges[1:])]
            escape = density[0]*(stretch-1)*edges[0]
            if not mp.almosteq(sum(mapped)+escape,sum(advected)):
                raise ArithmeticError('spectral remap lost magnetic energy')
            bins[s] = mapped
            step['branches'][s] = dict(pressure_lower_upper_side_J=pressure,
                    after_advection_J=list(map(float,advected)), escape_lower_J=float(escape),
                    escape_upper_J=0, after_remap_J=list(map(float,mapped)),
                    empty_helicity_J=[0]*4)
        # Prescribed two explicit midpoint updates with coefficients at the
        # half-step midpoint, exactly as specified for the discrete oracle.
        midpoint_rate = deck['strain0_per_s']/(1+deck['strain0_per_s']*(interval['begin_s']+interval['duration_s']/2))
        ppar,pperp = plan.explicit_midpoint_rates(ppar,pperp,plan.x_strain_rates(midpoint_rate),float(tau))
        step['material_momenta_kg_m_s'] = [ppar,pperp]
        if n == 0:
            speed = float(plan.VA0*(1+a0*tau))
            field = float(plan.B0*(1+a0*tau))
            ew,pw,z,gamma,u = plan.orbit(ppar,pperp,1,speed)
            ks = plan.k_star(pw,gamma,field)
            h = 1/256
            owner, = [j for j in range(4) if edges[j]<ks/(z+h)<ks/z<edges[j+1]]
            debit = plan.W_REP*gamma*u*pw*h/2
            bins[1][owner] -= debit
            if bins[1][owner] <= 0:
                raise ArithmeticError('forced mark exhausted its target')
            ppar = gamma*(pw*(z+h)+u*ew/plan.C_L**2)
            pperp = pw*math.sqrt(1-(z+h)**2)
            step['forced'] = dict(key=1, clock_s=0, background_s=float(tau),
                    mark='PlusPlus', bin_increasing_k=owner, debit_magnetic_J=debit)
        step['final_momenta_kg_m_s'] = [ppar,pperp]
        step['end_bins_J'] = {s:list(map(float,row)) for s,row in bins.items()}
        result.append(step)
    # Before running the assembled nominal trajectory, independently size
    # the local error of the material map in both smooth flows. These
    # are single half-step errors, distinct from the accumulated stage work.
    gp = Path(__file__).with_name('a5_g4_fixture.json')
    g4 = json.loads(gp.read_text())['fixtures']['G4']
    refinement = {}
    pp,pt = deck['parallel_perpendicular_kg_m_s']
    for flow in ('P','X'):
        rows = []
        for steps in (4,8,16,32):
            if flow == 'P':
                dt = g4['horizon_s']/(2*steps)
                H = g4['expansion_per_s']
                numerical = plan.explicit_midpoint_p(pp,pt,H,dt)
                exact = (pp, pt*math.exp(-H*dt))
            else:
                dt = horizon/(2*steps)
                stretch = 1+deck['strain0_per_s']*dt
                numerical = plan.explicit_midpoint_rates(pp,pt,
                    plan.x_strain_rates(deck['strain0_per_s']/(1+deck['strain0_per_s']*dt/2)),dt)
                exact = (pp/stretch,pt*math.sqrt(stretch))
            errors = [abs(a/b-1) for a,b in zip(numerical,exact)]
            row = dict(steps=steps,half_step_s=dt,errors_parallel_perp=errors)
            if rows:
                row['orders']=[math.log2(a/b) for a,b in zip(rows[-1]['errors_parallel_perp'],errors)]
            rows.append(row)
        refinement[flow] = rows
    theta = 2*g4['expansion_per_s']*g4['horizon_s']/8
    return dict(status='candidate for review',deck=deck,steps=result,material_refinement=refinement,
                P_magnetic_factor_per_half=math.exp(-theta/2),
                PI_side_work_per_stored_magnetic_J=math.expm1(theta),
                source_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest()
                               for p in (Path(__file__), Path(plan.__file__), Path(wire.__file__), gp)})


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    with parser.parse_args().output.open('x') as destination:
        json.dump(derive(),destination,indent=2,sort_keys=True,allow_nan=False)
        destination.write('\n')
