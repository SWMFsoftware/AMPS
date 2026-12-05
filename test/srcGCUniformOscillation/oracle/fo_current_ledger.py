"""Replay the NORM full-orbit two-push charge and signed-energy ledgers.

Frame n contains v^n, X^(n+1/2), E^n and B^n. The solve indexed n advances
frame n-1 to n. The stored E_theta in frame n belongs to that solve. All
per-corner currents below are reconstructed from marker records, independently
of the C++ current preparation, MPI halo and row numbering.
"""
import argparse
import itertools
import json
from pathlib import Path

import numpy as np

from application_screen import write_json
from sw1_continuity import div
from solver_config import cold_expected, check_receipts

SHAPE = (16, 32, 32)  # arrays use z,y,x; particle vectors use x,y,z
SIZE = int(np.prod(SHAPE))
UNIT = np.finfo(float).eps / 2
LONG = np.longdouble
PI = LONG(np.pi)  # AMPS stores Pi as a binary64 constant


def amplitude(values):
    return float(np.max(np.abs(values)))


def enclosure(operations, magnitude):
    """gamma_n forward bound for products, sums and final comparisons."""
    return float(operations * UNIT / (1 - operations * UNIT) * magnitude)


def owner_rows(path, name, step, ranks, columns):
    pieces = []
    for rank in range(ranks):
        rows = np.fromfile(path / f'{name}-{step}-{rank}.bin', dtype='=f8').reshape(-1, columns)
        if not np.isfinite(rows).all():
            raise ValueError(f'nonfinite {name} frame {step}, rank {rank}')
        pieces.append(rows)
    rows = np.concatenate(pieces)
    ids = rows[:, 0]
    if np.any(ids != ids.astype(int)) or np.any((ids < 0) | (ids >= SIZE)):
        raise ValueError('invalid periodic owner key')
    if name == 'grid':
        key, expected = ids, SIZE
    else:
        width = 2 if name == 'markers' else 3
        comp = rows[:, 1]
        if np.any(comp != comp.astype(int)) or np.any((comp < 0) | (comp >= width)):
            raise ValueError('invalid component or species')
        key = ids * width + comp
        expected = SIZE * width if name == 'solve' else None
    order = np.argsort(key)
    if np.any(np.diff(key[order]) == 0) or (expected and len(rows) != expected):
        raise ValueError(f'duplicate or missing {name} rows')
    return rows[order]


class CIC:
    """Tensor-product, periodic linear weights; offset 0 on corners, 1/2 on centres."""
    def __init__(self, positions, offset=0):
        u = positions - offset
        lo = np.floor(u).astype(int)
        f = u - lo
        self.stencil = []
        for delta in itertools.product((0, 1), repeat=3):
            key = ((lo + delta) % np.array(SHAPE[::-1])).T
            flat = np.ravel_multi_index(tuple(key[::-1]), SHAPE)
            self.stencil.append((flat, np.prod(np.where(delta, f, 1-f), axis=1)))

    def deposit(self, values):
        values = values.reshape(len(values), -1)
        result = np.zeros((SIZE, values.shape[1]))
        for key, w in self.stencil:
            for d in range(values.shape[1]):
                result[:, d] += np.bincount(key, weights=w*values[:, d], minlength=SIZE)
        return result.reshape((*SHAPE, -1))

    def gather(self, field):
        field = field.reshape(SIZE, -1)
        return sum(w[:, None]*field[key] for key, w in self.stencil)


def smooth(field, steps):
    # The product of the periodic binomial polynomials in each direction;
    # unique owner arrays avoid all production halo and stride-relay paths.
    for stride in steps:
        for axis in range(3):
            field = (np.roll(field, stride, axis)+2*field+np.roll(field, -stride, axis))/4
    return field


def curl(field, forward):
    """Corner -> centre uses forward faces; its volume adjoint uses backward faces."""
    shift = -1 if forward else 1
    def diff(d, component):
        f = field[..., component]
        for a in range(3):
            if a != d:
                f = (f + np.roll(f, shift, axis=2-a))/2
        return -shift*(np.roll(f, shift, axis=2-d)-f)
    return np.stack([diff((i+1)%3, (i+2)%3) - diff((i+2)%3, (i+1)%3)
                     for i in range(3)], axis=-1)


def currents(markers, after, units, b, e_mid, e_old, increment, dt, arm):
    """Reconstruct Jhat+ME from the rotation and from the actual push separately."""
    s = markers[:, 1].astype(int)
    q, m = units[:, 0][s], units[:, 1][s]
    w = markers[:, 2]*markers[:, 3]
    corner = CIC(markers[:, 4:7])
    t = (q*dt/(2*m))[:, None]*CIC(markers[:, 4:7], .5).gather(b)
    def rotated(v):
        return (v + np.cross(v, t) + t*(t*v).sum(axis=1)[:, None])/(1+(t*t).sum(axis=1)[:, None])
    def charge_scatter(v):
        return corner.deposit((q*w)[:, None]*v)
    def implicit(e):
        return charge_scatter(rotated((q*dt/(2*m))[:, None]*corner.gather(e)))
    v = markers[:, 7:10]
    jhat = charge_scatter(rotated(v))
    velmid = (after[:, 7:10]+v)/2
    push = [corner.deposit(((s == a)*q*w)[:, None]*velmid) for a in range(2)]
    delta = np.zeros_like(jhat)
    if arm == 'advective':
        mass = corner.deposit(m*w)
        momentum = corner.deposit((m*w)[:, None]*v)
        mask = mass > 0
        raw = np.divide(momentum, mass, out=np.zeros_like(momentum), where=mask)
        strides = (1, 2, 1, 2, 1)
        support = smooth(mask.astype(float), strides)
        bulk = np.divide(smooth(raw, strides), support, out=np.zeros_like(raw), where=support > 0)
        peculiar = jhat - charge_scatter(rotated(corner.gather(bulk)))
        delta = np.where(support > 0, smooth(peculiar, (1,))-peculiar, 0)
    # A rounded (Jhat + correction) - Jhat can contain error even when
    # the mathematical correction is zero. The upstream sums include the
    # individual signed species BEFORE cancellation, and the rotated v and
    # U terms BEFORE the motional response. A nonnegative binomial filter
    # and trilinear gather are contractions in the sup norm; alpha has
    # 2-norm <=1 and each supported U is a convex mean of occupied v.
    # Therefore |P_g| <= 2 vmax D_g[|Q|], componentwise, and S P - P
    # has the following absolute-input majorant on active rows.
    abs_charge = corner.deposit(abs(q*w))
    source_magnitude = 2*np.linalg.norm(v,axis=-1).max()*(abs_charge+smooth(abs_charge,(1,)))
    return push, jhat+implicit(e_mid), jhat+implicit(e_old)+delta, implicit(increment), delta, source_magnitude


def parameters(path):
    lines = (path/'run.log').read_text().splitlines()
    tag, = [l.split() for l in lines if l.startswith('FO_LEDGER_V1 ')]
    _, arm, shape, frame, level, control, r, dt, *units = tag
    works = [l.split() for l in lines if l.startswith('FO_LEDGER_WORK ')]
    if [int(w[1]) for w in works] != [1, 2]:
        raise ValueError('requires two completed production pushes')
    return arm, shape, frame, int(level), control, int(r), float(dt), np.array(units,float).reshape(2,2), [LONG(w[2]) for w in works]


def analyze(path, current_file=None):
    arm, shape, frame, level, control, ranks, dt, units, reported = parameters(path)
    if (arm not in ('advective','laboratory') or shape not in ('taper','full') or frame not in ('rest','moving')
            or control not in ('axial','work') or ranks not in (1,4) or dt != .25 or level not in (-2,0,2)
            or np.any(abs(units/np.array([[-1.,1.],[1.,25.]])-1)>8*UNIT)):
        raise ValueError('unsupported fixture receipt')
    expected = json.loads((path/'manifest.json').read_text())
    if (int((path/'exit').read_text()) != 0 or
            (arm,shape,frame,level,control,ranks) != tuple(expected[k] for k in
            ('arm','shape','frame','level','control','ranks'))):
        raise ValueError('linked process or requested case disagrees with the fixture receipt')
    receipt, = check_receipts(path/'run.log',[cold_expected(arm,1)])
    metrics = []
    def check(name, value, bound):
        if not np.isfinite([value,bound]).all() or bound < 0:
            raise ValueError(f'invalid {name} metric')
        metrics.append(dict(name=name, value=float(value), limit=float(bound), status='PASS' if value<=bound else 'FAIL'))
    def dot(a,b):
        return np.sum(np.asarray(a,dtype=LONG)*b, dtype=LONG)
    g, p, rho, audits = [], [], [], []
    eps = level/128.
    wave_axis = int(control=='work')
    # The four-rank taper must actually exercise the interface. Determine
    # ownership from the files written by each process, independently of
    # the ordering used when gathering fields for the numerical replay.
    owner=np.full(SIZE,-1)
    for rank in range(ranks):
        ids=np.fromfile(path/f'grid-0-{rank}.bin').reshape(-1,11)[:,0].astype(int)
        owner[ids]=rank
    owner=owner.reshape(SHAPE)
    crossings=int(np.sum(owner[...,15]!=owner[...,16]))
    if ranks==4 and shape=='taper' and crossings==0:
        raise ValueError('four-rank taper did not cross a rank interface')
    for n in range(3):
        grid = owner_rows(path,'grid',n,ranks,11)[:,1:].reshape((*SHAPE,10))
        marks = owner_rows(path,'markers',n,ranks,10)
        s = marks[:,1].astype(int)
        ijk = np.array(np.unravel_index(marks[:,0].astype(int),SHAPE)).T[:,::-1]
        if n == 0:
            ids = np.arange(SIZE)
            x = ids % 32
            active = np.ones(SIZE,bool) if shape=='full' else (x!=15)&(x!=16)
            if not np.array_equal(marks[:,0],np.repeat(ids[active],2)):
                raise ValueError('incorrect initial marker coverage')
            t = np.ones(32) if shape=='full' else np.minimum(1,np.minimum(abs(np.arange(32)-15),abs(np.arange(32)-16))/4)
            wave = np.cos(2*np.pi*(np.arange(32)+.5)/32)
            corr = t[ijk[:,0]]*(1+(2*s-1)*eps*(wave[ijk[:,wave_axis]]-sum(t*wave)/sum(t)))
            check('launch weight',amplitude(marks[:,3]-corr),enclosure(64,1))
            check('launch base weight',amplitude(marks[:,2]-1/16),0)
            check('launch position',amplitude(marks[:,4:7]-ijk-.5),0)
            check('launch velocity',amplitude(marks[:,7:]-np.array([1/16 if frame=='moving' else 0,0,0])),0)
        else:
            if not np.array_equal(p[0][:,:4], marks[:,:4]):
                raise ValueError('marker identity or weight changed')
            # AMPS stores X at half steps: X^(n+1/2)=X^(n-1/2)+dt*v^n.
            check(f'push position {n}',amplitude(marks[:,4:7]-p[-1][:,4:7]-dt*marks[:,7:]),enclosure(4,32))
        qw = units[s,0]*marks[:,2]*marks[:,3]
        charge = CIC(marks[:,4:7],.5).deposit(qw)[...,0]
        density = amplitude(CIC(marks[:,4:7],.5).deposit(abs(qw)))
        check(f'production centre charge {n}',amplitude(charge-grid[...,0]),enclosure(96,density))
        if n==0:
            at_integer = marks[:,4:7]-dt/2*marks[:,7:]
            initial = CIC(at_integer,.5).deposit(qw)[...,0]
            check('discrete launch Gauss',amplitude(div(grid[...,1:4],1)-4*PI*initial),enclosure(128,4*PI*density))
        rho.append(charge); g.append(grid); p.append(marks)

    fault_signal = []
    measured_current = []
    for n in (1,2):
        step_checks = len(metrics)
        solved=owner_rows(path,'solve',n,ranks,6)[:,2:].reshape((*SHAPE,3,4))
        x, rhs, r, rerr = np.moveaxis(solved,-1,0)
        rhsnorm=np.sqrt(dot(rhs,rhs))
        upper=np.sqrt(dot(abs(r)+rerr,abs(r)+rerr))*(1+8*np.finfo(LONG).eps*3*SIZE)
        check(f'solve {n}',upper/rhsnorm if rhsnorm else upper,1e-12 if rhsnorm else 0.)
        e0,b0,e1,b1,em=(g[n-1][...,1:4],g[n-1][...,4:7],g[n][...,1:4],g[n][...,4:7],g[n][...,7:10])
        jp, lab, used_old, mx, dj, source_magnitude=currents(p[n-1],p[n],units,b0,em,e0,x,dt,arm)
        jm=jp[0]+jp[1]+dj
        # Independent RHS for the electric increment: charge/current units
        # are Gaussian; beta=4*pi*theta*dt, h=c=1, corrCoeff=0.
        half=dt/2
        vacuum=half*curl(b0,False)-half**2*curl(curl(e0,True),False)
        beta=4*PI*half
        source_scale = amplitude(jp[0])+amplitude(jp[1])+amplitude(dj)+amplitude(used_old)
        source_bound=enclosure(512,source_scale + amplitude(e0)*dt*density)
        check(f'midpoint particle current {n}',amplitude(lab-jp[0]-jp[1]),source_bound)
        # The support samples used for the vacuum curl and curl-curl can
        # cancel large backgrounds. Include those individual field scales.
        rhs_bound=enclosure(512,half*amplitude(b0)+half**2*amplitude(e0)+beta*source_scale)
        check(f'assembled RHS {n}',amplitude(rhs-vacuum+beta*used_old),rhs_bound)
        # Check the assembled matrix on the actual returned increment. Mx is
        # a fresh particle gather/rotation/scatter, and includes all periodic
        # columns. A transverse mass-column error can escape a divergence test.
        ax=x+half**2*curl(curl(x,True),False)+beta*mx
        check(f'assembled matrix action {n}',amplitude((rhs.astype(LONG)-r)-ax),
              enclosure(512,amplitude(rhs)+amplitude(x)*(1+12*half**2)+beta*amplitude(mx))+amplitude(rerr))
        # Recover J(E_old+x) from the actual assembled b and Ax with the
        # vacuum pieces removed. This uses the ORIGINAL 3-D rows and every
        # physical corner. It is the field used by the unpreconditioned solve.
        # The stored midpoint field can differ from E_old+x by rounding.
        explicit_and_old_mass=(vacuum-rhs)/beta
        increment_mass=((rhs.astype(LONG)-r)-x-half**2*curl(curl(x,True),False))/beta
        actual=explicit_and_old_mass+increment_mass
        # Keep the two independently observed contributions explicit in the
        # results. Compare against the particle current before storing it.
        check(f'Maxwell current vs push and correction {n}',amplitude(actual-jm),
              source_bound+(rhs_bound+enclosure(512,amplitude(x)*(1+12*half**2)))/beta)
        if current_file is not None:
            measured_current.append(np.asarray(actual,dtype=float))
        sE=(e1.astype(LONG)-e0)-2*x.astype(LONG)
        sB=(b1.astype(LONG)-b0)+dt*curl(em.astype(LONG),True)
        # Use differences of squares in extended precision. Taking total
        # energies in binary64 loses a small work signal in the uniform B0.
        dfield=(dot(e1.astype(LONG)-e0,e1.astype(LONG)+e0)+dot(b1.astype(LONG)-b0,b1.astype(LONG)+b0))/(8*PI)
        mass=units[p[n][:,1].astype(int),1]*p[n][:,2]*p[n][:,3]
        va=p[n-1][:,7:].astype(LONG); vb=p[n][:,7:].astype(LONG)
        particle_energy=mass[:,None]*(vb-va)*(va+vb)/2
        species_energy=[np.sum(particle_energy[p[n][:,1]==a],dtype=LONG) for a in range(2)]
        kinetic=sum(species_energy)
        work=-dt*dot(em,dj)
        # Vacuum midpoint energy multiplies the field residual by Etheta/(4pi).
        # sB measures just the Faraday storage/update remainder. (Ebar-Etheta)
        # accounts for using the arithmetic integer-field midpoint in d|E|².
        bm=(b0.astype(LONG)+b1)/2; eb=(e0.astype(LONG)+e1)/2
        storage=(dot(em,sE)+dot(bm,sB)+dot(eb-em,e1.astype(LONG)-e0))/(4*PI)
        lin=-2*dot(em,r)/(4*PI)
        # The remaining assembly, gather and push roundoff propagates from
        # individual work summands. Include the rounding of v_new, computed
        # as 2*vbar-v_old, and the B correction in the midpoint Ampere curl.
        workscale=(dt*sum(dot(abs(em),abs(j)) for j in jp)+dot(mass[:,None],(abs(va)+abs(vb))**2)
                   +dt*dot(abs(em),abs(dj))+dt*dot(abs(em),abs(bm))/(4*PI))
        energy_bound=enclosure(512,workscale)+2*dot(abs(em),rerr)/(4*PI)
        # Zero-drift neutral controls with exact zero electric/velocity field
        # have a zero bound and must close exactly.
        check(f'energy balance {n}',abs(dfield+kinetic-work-storage-lin),energy_bound)
        work_input=dt*dot(abs(em),source_magnitude)
        work_bound=enclosure(512,work_input) if arm=='advective' else 0.
        check(f'production signed work {n}',abs(work-reported[n-1]),work_bound)
        step=dict(step=n,particle_energy_change=float(kinetic),species_kinetic_change=list(map(float,species_energy)),
                  species_midpoint_work=[float(dt*dot(em,j)) for j in jp],field_energy_change=float(dfield),
                  signed_work=float(work),solver_work=float(lin),storage_work=float(storage))
        if n==2:
            # Pair the SECOND solve with the displacement across BOTH pushes.
            # Evaluate R with production charge; independently scatter particle
            # charge and currents in D, so closure tests the actual deposition.
            R1=div(e1.astype(LONG),1)-2*PI*(g[2][...,0]+g[1][...,0])
            R0=div(e0.astype(LONG),1)-2*PI*(g[1][...,0]+g[0][...,0])
            dc=(rho[2]-rho[0])/2+dt*div(jm,1)
            balance=R1-R0+4*PI*dc+2*div(r,1)-div(sE,1)
            charge_bound=enclosure(512,4*PI*(density+dt*source_scale)+amplitude(e0)+amplitude(b0))
            check('two-push Gauss identity',amplitude(balance),charge_bound)
            species_defect=[]
            for a in range(2):
                def species_charge(index):
                    marked=p[index][p[index][:,1]==a]
                    return CIC(marked[:,4:7],.5).deposit(units[a,0]*marked[:,2]*marked[:,3])[...,0]
                defect=(species_charge(2)-species_charge(0))/2+dt*div(jp[a],1)
                species_defect.append(amplitude(defect))
            step.update(continuity_defect=amplitude(dc),species_continuity_max=species_defect,
                        current_correction_divergence=amplitude(dt*div(dj,1)),gauss_change=amplitude(R1-R0),
                        solve_divergence=amplitude(2*div(r,1)),storage_divergence=amplitude(div(sE,1)))
        # Faults replay the very same assembly and energy metrics, changing
        # just the sign of work or the explicit part of the Maxwell source.
        fault_signal.append((amplitude(rhs-vacuum+beta*(used_old-dj))/rhs_bound if rhs_bound else 0,
                             float(abs(dfield+kinetic+work-storage-lin)/energy_bound) if energy_bound else 0))
        # Archive the component profiles at each field step for the independent
        # physical transport comparison. Transverse averaging is solely for
        # the profile; all checks above score every physical node.
        step['corner_current_profile']=np.mean(jm,axis=(0,2) if wave_axis else (0,1)).tolist()
        step['checks']=metrics[step_checks:]
        audits.append(step)
    if control=='work' and arm=='advective':
        for i,name in enumerate(('omitted source correction','reversed current work')):
            ratio=max(v[i] for v in fault_signal)
            metrics.append(dict(name=name,observed_over_limit=float(ratio),status='PASS' if ratio>1 else 'ERROR'))
    if current_file is not None:
        with current_file.open('xb') as stream:
            np.savez_compressed(stream, current=np.stack(measured_current))
    statuses={m['status'] for m in metrics}
    return dict(cumulative_signed_work=sum(s['signed_work'] for s in audits),receipt=receipt,
                taper_interface_owner_changes=crossings,
                status='ERROR' if 'ERROR' in statuses else 'FAIL' if 'FAIL' in statuses else 'PASS',
                arm=arm,shape=shape,frame=frame,level=level,control=control,ranks=ranks,
                metrics=metrics,steps=audits)


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('directory',type=Path)
    cli.add_argument('--out',type=Path,help='fresh result path for independent replay')
    cli.add_argument('--currents',type=Path,help='write every field-visible current for both physical comparisons')
    args=cli.parse_args()
    try:
        result=analyze(args.directory,args.currents)
    except (ValueError,OSError,IndexError,KeyError,FloatingPointError) as exc:
        result=dict(status='ERROR',reason=str(exc))
    write_json(args.out or args.directory/'ledger.json',result)
    print(args.directory.name,result['status'],result.get('reason',''))
    return int(result['status']!='PASS')


if __name__=='__main__':
    raise SystemExit(main())
