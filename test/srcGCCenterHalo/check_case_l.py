#!/usr/bin/env python3
"""Independent GCV-02 L reference for the two moments and solver current."""

import argparse
from collections import defaultdict
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import product
import json
import math
from pathlib import Path
import struct


N = 8
CELLS = tuple(product(range(N), repeat=3))
VERTICES = tuple(product(range(2), repeat=3))
BLOCKS = set(product((0, 4), repeat=3))
U = F(1, 2**53)
LIMIT = 1e-12
SUPPORT = LIMIT/10
C_SI = 299792458
C_G = 100*C_SI
Q_SI = F(-1602176565, 10**28)
M_SI = F(548579909, 10**12)*F(166053906660, 10**38)


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def gamma(operations):
    return operations*U/(1-operations*U)


def mod(cell):
    return tuple(d % N for d in cell)


def input_parameters(si, doubled):
    with localcontext() as ctx:
        ctx.prec = 80
        root2 = Decimal(2).sqrt()
        small, large = (float((2+s*root2).sqrt()/2) for s in (-1, 1))
    shape = [F(value) for value in (small, large, large, small, -small, -large, -large, -small)]
    q_code = Q_SI if si else Q_SI*F(C_SI,1000)
    m_code = M_SI if si else M_SI*F(C_G**2,1000)
    q_gauss = Q_SI*F(C_G,10) if si else q_code
    m_gauss = 1000*M_SI if si else m_code
    field = F(1,2500) if si else F(4)
    speed = F(C_SI if si else 1)
    h_gauss, c_gauss = (100, C_G) if si else (1, 1)
    drift = speed/32
    v_perp = speed/4096
    v_parallel = [v_perp*s for s in shape]
    mu = m_code*v_perp**2/(2*field)
    omega_h_over_c = abs(q_code)*field/(m_code*speed)
    return {"field": field, "e": field*drift, "q_code": q_code, "m_code": m_code, "q_gauss": q_gauss,
            "m_gauss": m_gauss, "mu_g_factor": 1000 if si else 1, "h_g": h_gauss, "c_g": c_gauss,
            "velocity_g_factor": 100 if si else 1,
            "mu": mu, "drift": drift, "v_parallel": v_parallel, "w": 4 if doubled else 2,
            "dt": 1/(8*speed), "speed": speed, "alpha": omega_h_over_c}


def independent(u):
    # Transverse lattice is uniform. Sum its rational S2 taps to one
    # exactly, then convolve the x profile with (1,6,1)/8.
    alpha = u['alpha']
    m_mu = -u['w']*u['mu']*u['mu_g_factor']/u['h_g']**3
    mv_scale = -u['w']*u['m_code']*u['drift']*u['mu_g_factor']/(u['field']*u['h_g']**3)
    moments, source_abs = [], []
    for x in range(N):
        flow = [F(w,8)*mv_scale*u['v_parallel'][(x+d)%N] for d,w in ((-1,1),(0,6),(1,1))]
        moments.append((m_mu,sum(flow)))
        source_abs.append(sum(map(abs,flow)))
    a = F(u['c_g'],u['h_g'])
    curl_v = [a*(moments[x][1]-moments[x-1][1]) for x in range(N)]
    max_curl = max(map(abs,curl_v))
    # CIC deposits q_G * w * V_hat_G / cell volume. Convert the
    # mover's velocity from m/s to cm/s for the Gaussian SI solver.
    hat_scale = u['q_gauss']*u['w']*u['velocity_g_factor']/u['h_g']**3
    j_hat = [hat_scale*(u['v_parallel'][x]+u['v_parallel'][x-1])/2 for x in range(N)]
    hat_abs = [abs(hat_scale)*(abs(u['v_parallel'][x])+abs(u['v_parallel'][x-1]))/2 for x in range(N)]
    # Each centre uses 27 particle terms. A correct implementation adds
    # disjoint partial sums and each path sees at most 26 nonzero additions.
    # gamma(64) also covers load/units, field gather, moment multiplies,
    # volume and 8-tap curl. Use the uncombined absolute particle sums.
    # gamma(36) includes the affine velocity response and all nonzero
    # additions of 8 velocity and 8 moving z terms after the corner join.
    # Both B buffers are bitwise equal. Hence the projected lag is zero.
    # The worst error in the zero SI gradient is <= gamma(32) B/h since
    # the absolute S2 derivative weights at a cell centre sum to 1/h.
    centre_bound = gamma(64)*max(source_abs)
    # Each dipole direction contributes to at most two curl components.
    # The factors 3/2 and 3 bound their Euclidean combination.
    moving_bound = [F(3,2)*gamma(64)*a*(source_abs[x]+source_abs[x-1]) for x in range(N)]
    intrinsic_bound = gamma(64)*3*a*abs(m_mu)
    response_remainder = (2*abs(hat_scale)*gamma(32)*u['speed']/(4096**2)*
                          (u['dt']*u['speed']/4+1/(2*alpha)))
    velocity_bound = [gamma(36)*term+response_remainder for term in hat_abs]
    # The same marker terms, zero time lag and uniform field are used on
    # both layouts. Shared arithmetic cancels in a layout comparison.
    # Allow 26 centre sums, and 15 corner sums per layout for the two
    # nonzero z-current paths. Allow extra terms for the curl components.
    layout_bound = [3*gamma(36)*a*(source_abs[x]+source_abs[x-1])+2*gamma(16)*hat_abs[x]+2*intrinsic_bound
                    for x in range(N)]
    bounds = {"moment_relative": float(max(centre_bound/max(abs(m[1]) for m in moments),gamma(64))),
              "moving_curl_relative": float(max(moving_bound)/max_curl),
              "intrinsic_curl_absolute": float(intrinsic_bound),
              "total_current_relative": float(max(v+m+intrinsic_bound for v,m in zip(velocity_bound,moving_bound))/max_curl),
              "layout_total_relative": float(max(layout_bound)/max_curl),
              "current_support_floor": float(max_curl),
              "nonzero_face_ratio": float(min(abs(curl_v[x]) for x in (0,4))/max_curl)}
    return moments, curl_v, j_hat, bounds


def parse(run):
    require((run/'exit_code').read_text().strip()=='0','linked witness exited unsuccessfully')
    paths = sorted(run.glob('center-production-rank-*.txt'))
    require(bool(paths), 'missing production-rank records')
    points, blocks_by_rank, metadata, rows = {}, {}, None, {}
    for path in paths:
        rank = int(path.stem.rsplit('-',1)[1])
        require(rank not in blocks_by_rank,'duplicate rank records')
        blocks_by_rank[rank] = set()
        headers = set()
        with path.open() as stream:
            for line in stream:
                tag,*a = line.split()
                if tag in ('I','Q'):
                    require(tag not in headers,'duplicate rank header')
                    headers.add(tag)
                if tag=='I':
                    require(tuple(map(int,a[:3]))==(rank,len(paths),1),'rank layout or periodic mismatch')
                elif tag=='Q':
                    key = (*map(int,a[:2]), *map(float.fromhex,a[2:]))
                    if metadata is None:
                        metadata = key
                    require(key==metadata and len(key)==12,'inconsistent case L inputs')
                elif tag=='P':
                    key = tuple(map(int,a[:3]))
                    require(key not in points,'duplicate particle')
                    points[key] = tuple(map(float.fromhex,a[3:]))
                elif tag in ('L','K','R'):
                    size = 4 if tag=='R' else 6
                    key = (tag,rank,*map(int,a[:size]))
                    if tag!='R':
                        blocks_by_rank[rank].add(key[2:5])
                    require(key not in rows,'duplicate consumer row')
                    rows[key] = (int(a[4]),float(a[5])) if tag=='R' else tuple(map(float.fromhex,a[size:]))
                else:
                    require(tag=='U','unknown case L record')
        require(headers=={'I','Q'},'missing rank headers')
    require(set(points)==set(CELLS) and metadata is not None,'unavailable or incomplete case L')
    require(set().union(*blocks_by_rank.values())==BLOCKS and
            sum(map(len,blocks_by_rank.values()))==8,'invalid physical owner decomposition')
    if len(paths)==2:
        require(all(len(blocks)==4 and len({block[2] for block in blocks})==1
                    for blocks in blocks_by_rank.values()),'two-rank run is missing the z=4 rank face')
    require(all(math.isfinite(v) for values in [*points.values(),*rows.values(),metadata] for v in values),'nonfinite records')
    return metadata, points, blocks_by_rank, rows


def relative(value, oracle, operations=20):
    return abs(F(value)-oracle)<=gamma(operations)*abs(oracle)


def check_inputs(cfg, points, p):
    si, doubled, field, e, speed, dt, q_si, m_si, q_code, m_code, q_g, m_g = cfg
    require(si in (0,1) and doubled in (0,1),'invalid case label')
    names = ('field','e','speed','dt','q_code','m_code','q_gauss','m_gauss')
    values = (field,e,speed,dt,q_code,m_code,q_g,m_g)
    require(all(relative(value,p[key]) for key,value in zip(names,values)) and
            relative(q_si,Q_SI) and relative(m_si,M_SI),'input unit scales differ from declared physical deck')
    for (x,y,z), state in points.items():
        require(len(state)==9,'invalid marker state size')
        v,mu,w,ux,uy,uz,px,py,pz = state
        require(relative(v,p['v_parallel'][x]) and relative(mu,p['mu']) and w==p['w']
                and ux==uz==0 and relative(uy,-p['drift']) and (px,py,pz)==(x+0.5,y+0.5,z+0.5),
                'loaded marker differs from the sine lattice')


def score(run, baseline=None, layout=None, omit_moving_current=False, physical_unit=None):
    cfg, points, owners, rows = parse(run)
    require(physical_unit is None or physical_unit==('si' if cfg[0] else 'norm'),
            'configured units differ from the witness records')
    require(bool(cfg[1])==(baseline is not None),'case-L weight doubling requires a matching unscaled run')
    require(len(owners)==1 or layout is not None or omit_moving_current,
            'case L requires a matching one-rank run')
    p = input_parameters(*cfg[:2])
    check_inputs(cfg,points,p)
    moments, curl_v, j_hat, bounds = independent(p)
    require(bounds['nonzero_face_ratio'] >= 1e-2,'unresolvable moving current at the rank face')
    require(max(bounds[k] for k in ('moment_relative','moving_curl_relative','total_current_relative',
                                     'layout_total_relative'))<=SUPPORT, 'case-L a-priori support is insufficient')
    origins = {b:rank for rank, blocks in owners.items() for b in blocks}
    for orig, rank in origins.items():
        for tag, offsets in [('L',range(-1,5)),('K',range(5))]:
            require(all((tag,rank,*orig,*[a+b for a,b in zip(orig,idx)]) in rows
                        for idx in product(offsets,repeat=3)),'missing block replica record')
    n_corners = [key for key in rows if key[0]=='R']
    require(len(n_corners)==3*N**3 and {tuple(key[2:]) for key in n_corners}==
            {(*cell,d) for cell in CELLS for d in range(3)},'missing or repeated solver rows')
    scale = bounds['current_support_floor']
    mmu = max(abs(m[0]) for m in moments); mv = max(abs(m[1]) for m in moments)
    error = defaultdict(float)
    face_ranks = defaultdict(set)
    for key, data in rows.items():
        tag, rank, *idx = key
        if tag=='L':
            require(len(data)==12 and data[:6]==(0,0,cfg[2],0,0,cfg[2]),'corrupt ordered magnetic buffers')
            mu, moving = moments[idx[3]%N]
            error['M_mu'] = max(error['M_mu'],math.dist(data[6:9],(0,0,mu))/mmu)
            error['M_v'] = max(error['M_v'],math.dist(data[9:12],(0,moving,0))/mv)
        elif tag=='K':
            require(len(data)==15 and data[12:]==(cfg[3],0,0),'the explicit deposit did not snapshot E^n')
            target = tuple(idx[3:]); x = target[0]%N
            moving = curl_v[x]
            stored = data[9:12]
            # The negative control changes only the observed total storage.
            # The same independent oracle and original pass limits still apply.
            if omit_moving_current:
                stored = tuple(a-b for a,b in zip(stored,data[6:9]))
            for name, actual, reference in (
                    ('curl_sum',data[:3],(0,0,moving)), ('curl_v',data[6:9],(0,0,moving)),
                    ('J_hat_from_split',tuple(a-b for a,b in zip(stored,data[:3])),(0,0,j_hat[x])),
                    ('CornerJ',stored,(0,0,moving+j_hat[x]))):
                error[name] = max(error[name],math.dist(actual,reference)/scale)
            error['curl_mu_absolute'] = max(error['curl_mu_absolute'],math.hypot(*data[3:6]))
            if target[2]==4 and x in (0,4):
                face_ranks[mod(target)].add(rank)
        else:
            x,_,_,d = idx
            expectation = j_hat[x]+curl_v[x] if d==2 else F(0)
            require(data[0]==1,'invalid solver current source multiplicity')
            error['solver_current'] = max(error['solver_current'],abs(data[1]-expectation)/scale)
    require(len(owners)==1 or (len(face_ranks)==16 and all(len(r)==2 for r in face_ranks.values())),
            'rank-face moving-current signal is missing')
    if baseline is not None:
        base_cfg, _, _, before = parse(baseline)
        require(cfg[1]==1 and base_cfg[1]==0 and cfg[:1]+cfg[2:]==base_cfg[:1]+base_cfg[2:]
                and before.keys()==rows.keys(),'incompatible exact-doubling baseline')
        count = mismatches = 0
        for key, values in rows.items():
            first,last = {'L':(6,12),'K':(0,12),'R':(1,2)}[key[0]]
            for a,b in zip(values[first:last],before[key][first:last]):
                count += 1
                mismatches += struct.pack('d',a)!=struct.pack('d',2*b)
        error['bitwise_doubled_components'] = count
        error['bitwise_doubling_mismatches'] = mismatches
    if layout is not None:
        base_cfg, _, base_owners, before = parse(layout)
        require(cfg==base_cfg and len(base_owners)==1 and len(owners)==2,'wrong layout comparator')
        for key, values in rows.items():
            original = before[(key[0],0,*key[2:])]
            if key[0]=='L':
                error['layout_M_mu'] = max(error['layout_M_mu'],math.dist(values[6:9],original[6:9])/mmu)
                error['layout_M_v'] = max(error['layout_M_v'],math.dist(values[9:12],original[9:12])/mv)
            if key[0]=='K':
                error['layout_CornerJ'] = max(error['layout_CornerJ'],math.dist(values[9:12],original[9:12])/scale)
            if key[0]=='R':
                error['layout_solver_current'] = max(error['layout_solver_current'],abs(values[1]-original[1])/scale)
    gated = ('M_mu','M_v','curl_sum','curl_v','J_hat_from_split','CornerJ','solver_current',
             'layout_M_mu','layout_M_v','layout_CornerJ','layout_solver_current')
    passed = (all(error[k]<=LIMIT for k in gated if k in error) and
              error['curl_mu_absolute']<=bounds['intrinsic_curl_absolute'] and
              error.get('bitwise_doubling_mismatches',0)==0)
    return {'status':'PASS' if passed else 'FAIL','errors':dict(error),'support':bounds,
            'control_omitted_moving_current':omit_moving_current,
            'rank_face_signal_corners':len(face_ranks) if len(owners)==2 else 0}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run',type=Path,nargs='?')
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--baseline',type=Path)
    parser.add_argument('--layout',type=Path)
    parser.add_argument('--physical-unit',choices=('norm','si'))
    parser.add_argument('--omit-moving-current-control',action='store_true')
    args = parser.parse_args()
    try:
        if args.run is None:
            result = {unit:dict(independent(p)[3],Omega_h_over_c=float(p['alpha']),
                                rho_over_h=float(1/(4096*p['alpha']))) for unit,si in (('norm',False),('si',True))
                      for p in (input_parameters(si,False),)}
        else:
            result = score(args.run,args.baseline,args.layout,args.omit_moving_current_control,args.physical_unit)
    except (OSError,ValueError,KeyError,IndexError,ArithmeticError) as exc:
        result = {'status':'ERROR','reason':str(exc)}
    args.out.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    raise SystemExit({'PASS':0,'FAIL':1,'ERROR':2}[result.get('status','PASS')])


if __name__=='__main__':
    main()
