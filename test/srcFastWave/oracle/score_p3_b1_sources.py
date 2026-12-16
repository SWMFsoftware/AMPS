#!/usr/bin/env python3
"""Rebuild source and staggered charge ledgers for compact W2 AMPS runs.

Both particle inventories are redeposited on scalar master hats using
the independently checked geometry from W1. A same-step identity is
linked to the preceding post-source inventory. The signed difference
between the laboratory and consumed gradient currents is accumulated
on fixed free master rows. Keep the boundary flux diagnostic separate
from the weak reaction at the prescribed scalar trace.

Paths are straight flights with the velocity returned by the laboratory
mover. Exits come from the first physical-wall intersection. An admitted
inlet marker begins on the wall and lands inside after its sampled age.
Neither ownership changes nor failed inlet draws count as charge sources.
All quantities in the ledger are integrated Gaussian NORM charge unless
explicitly labelled instantaneous gradient current.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy import linalg as la

from p3_bounded_drift import reconstruct
from score_p3_b1_loaded import (BOX_HALF, CompactModel, FOUR_PI,
                               file_hash, load_receipt, require,
                               skew_right, vector)

GAMMA=1/2
U=2.**-53
ACTION_LIMIT=1e-11
SOURCE_LIMIT=2e-12
INVENTORY_KEYS=('START','END')
EVENT_KEYS=('INLET','RIM','EXIT')


def read_rank(path, ranks, dt, lines=None):
    """Decode one immutable source/particles stream, preserving integer IDs."""
    history={}
    started=False
    for line in path.read_text().splitlines() if lines is None else lines:
        tag,*columns=line.split()
        if tag=='META':
            require(not started and len(columns)>=3,'duplicate or missing source META')
            nr=int(columns[0])
            step_size=float(columns[1])
            gamma=float(columns[2])
            require(nr==ranks and step_size==dt and gamma==GAMMA,'source epoch receipt mismatch')
            require(not columns[3:] or columns[3:]==['duplicate-initial'],
                    'unsupported initial half-position history')
            started=True
            continue
        require(started and tag in INVENTORY_KEYS+EVENT_KEYS+('STEP',),f'unexpected source row {tag}')
        if tag=='STEP':
            require(len(columns)==1 and int(columns[0])>0,'invalid empty-region step')
            history.setdefault(int(columns[0]),{t:{} for t in INVENTORY_KEYS+EVENT_KEYS})
            continue
        step,key=int(columns[0]),int(columns[1])
        require(step>0 and key>=0,'invalid step/particle key')
        record=history.setdefault(step,{t:{} for t in INVENTORY_KEYS+EVENT_KEYS})
        require(key not in record[tag],f'duplicate rank-local {tag} ID {key}')
        if tag in INVENTORY_KEYS:
            leaf=int(columns[2])
            q,*x=vector(columns[3:],4,tag)
            require(q!=0 and leaf>=0,'invalid represented particle')
            record[tag][key]=dict(leaf=leaf,q=q,x=np.asarray(x))
        else:
            numeric=vector(columns[2:],11,tag)
            q=numeric[0]
            position,endpoint,velocity=numeric[1:10].reshape(3,3)
            age=numeric[-1]
            require(q!=0 and 0<=age<=dt,'invalid charged path')
            record[tag][key]=dict(q=q,x=position,end=endpoint,v=velocity,age=age)
    require(started,'source metadata absent')
    return history


def merge(paths,ranks,dt):
    """Merge each physical ID and ensure an authored stream for empty ranks."""
    require(len(paths)==ranks,'missing rank source file')
    expect=range(ranks)
    supplied=[int(p.stem.split('-')[-1]) for p in paths]
    require(sorted(supplied)==list(expect),'duplicate or invalid source rank')
    history={}
    for p in paths:
        for step,one in read_rank(p,ranks,dt).items():
            dst=history.setdefault(step,{tag:{} for tag in one})
            for tag,records in one.items():
                require(not dst[tag].keys() & records.keys(),f'duplicate global {tag} ID')
                dst[tag].update(records)
    return history


def load_ledger(path,ranks,dt,side=32,count=8):
    result={}
    step=None
    meta=False
    for line in path.read_text().splitlines():
        tag,*args=line.split()
        if tag=='STEP':
            require(len(args)==1,'bad ledger epoch')
            step=int(args[0])
            require(step==len(result)+1,'bad ledger sequence')
            result[step]={}
        elif tag=='META':
            require(not meta and step is None and len(args)==4 and
                    int(args[0])==ranks and float(args[1])==dt and float(args[2])==GAMMA
                    and args[3]=='duplicate-initial','ledger clock or origin mismatch')
            meta=True
        elif tag=='CHART':
            require(step is None and len(args)==2 and float(args[0])==side and int(args[1])==count,
                    'ledger physical side or coarse cell count differs')
        else:
            require(step is not None and tag not in result[step],'bad ledger row')
            result[step][tag]=vector(args,len(args),tag)
    require(meta,'missing ledger clock')
    return result


def inside(position):
    return bool(np.all(abs(position)<=BOX_HALF))


def first_exit(position, velocity, dt):
    """Compute the earliest intersection with the bounding cube.

    Simultaneous intersections retain a deterministic x,y,z tie order.
    Internal block boundaries are irrelevant since the mover uses the
    same constant post-push velocity in each crossed leaf.
    """
    hits=[]
    for direction in range(3):
        u=velocity[direction]
        if u==0:
            continue
        side=1 if u>0 else -1
        wall=side*BOX_HALF
        time=(wall-position[direction])/u
        if 0<=time<=dt:
            hits.append((time,direction,side))
    require(hits,'unmatched outgoing particle did not reach a physical wall')
    time,direction,side=min(hits)
    point=position+time*velocity
    point[direction]=side*BOX_HALF
    require(inside(point),'computed exit outside the wall')
    return point,time,(direction,side)


def compare_particle(need, actual, position_factor=1.):
    require(abs(need['q']-actual['q'])<=SOURCE_LIMIT*abs(need['q']),
            'represented particle charge changed')
    require(la.norm(need['x']-actual['x']) <= 128*U*BOX_HALF*position_factor,
            'particle physical endpoint changed')


def charge(model, population):
    """Deposit linked endpoints once in extended accumulation precision."""
    q=np.zeros(model.mesh.ns,dtype=np.longdouble)
    for p in population.values():
        leaf=model.leaf_at(p['x'])
        require(leaf==p['leaf'],'wrong source or endpoint owner leaf')
        hats,_=model.mesh.evaluate(leaf,p['x'])
        q+=hats.astype(np.longdouble)*np.longdouble(p['q'])
    return q


def charge_path(model, begin, end, q):
    """Independent scalar line integral on fixed segment subintervals."""
    _, integral=model.mesh.path(begin,end)
    return integral.astype(np.longdouble)*np.longdouble(q)


def verify_events(model, source, particles, dt):
    """Reconstruct population balance, owner movement, and event flux."""
    begin,end,inlet,rim,exits=(source[k] for k in INVENTORY_KEYS+EVENT_KEYS)
    current={p['marker']:p for p in particles}
    require(current.keys()==begin.keys(),'source start IDs do not match field launch IDs')
    require(not inlet.keys() & begin.keys(),'inlet ID already existed')
    require(not inlet.keys() & rim.keys(),'draw both admitted and lost at the rim')
    require(set(end)-set(begin)==set(inlet),'inserted marker coverage differs from INLET')
    flux=np.zeros(model.mesh.ns,dtype=np.longdouble)
    admitted=exited=lost=0
    wall_charge=np.zeros((6,),dtype=np.longdouble)
    incoming_charge=outgoing_charge=rim_charge=0.
    for key,p in current.items():
        compare_particle(dict(q=p['charge'],x=p['x']),begin[key])
        require(p['leaf']==begin[key]['leaf'],'launch ownership receipt differs from current receipt')
        expected=p['x']+dt*p['v1']
        if key in end:
            compare_particle(dict(q=p['charge'],x=expected),end[key])
            flux+=charge_path(model,p['x'],end[key]['x'],p['charge'])
        else:
            at,age,(axis,side)=first_exit(p['x'],p['v1'],dt)
            if key in exits:
                actual=exits[key]
                compare_particle(dict(q=p['charge'],x=p['x']),actual)
                require(la.norm(actual['end']-at)<128*U*BOX_HALF and
                        abs(actual['age']-age)<128*U*dt,'mismatched exit receipt')
            flux+=charge_path(model,p['x'],at,p['charge'])
            # The physical crossing takes wall-supported charge out of
            # the closed domain; the scalar gradient line integral ends
            # at the contact. Keep the two terms in separate ledgers.
            weight,_=model.mesh.evaluate(model.leaf_at(at),at)
            flux-=np.longdouble(p['charge'])*weight.astype(np.longdouble)
            wall_charge[2*axis+(side>0)]-=np.longdouble(p['charge'])
            outgoing_charge+=p['charge']
            exited+=1
    require(exits.keys()<=begin.keys()-end.keys(),'exit record refers to a surviving or unknown marker')
    for tag,draws in (('INLET',inlet),('RIM',rim)):
        for key,ev in draws.items():
            x,v,endpoint,q,age=[ev[t] for t in ('x','v','end','q','age')]
            require(x[0]==BOX_HALF and abs(x[1])<BOX_HALF and abs(x[2])<BOX_HALF
                    and v[0]<0,'inlet sample origin or direction outside declared face')
            require(la.norm(x+age*v-endpoint)<128*U*BOX_HALF,'inlet age/endpoint mismatch')
            if tag=='RIM':
                require(not inside(endpoint) and key not in end,'rim event accepted or interior')
                lost+=1
                rim_charge+=q
                continue
            require(inside(endpoint),'inlet escaped before insertion')
            compare_particle(dict(q=q,x=endpoint),end[key])
            w,_=model.mesh.evaluate(model.leaf_at(x),x)
            flux+=np.longdouble(q)*w.astype(np.longdouble)+charge_path(model,x,endpoint,q)
            incoming_charge+=q
            wall_charge[1]+=np.longdouble(q)
            admitted+=1
    return dict(flux=flux,wall_charge=np.asarray(wall_charge,float),
                admitted=admitted,escaped=exited,rim=lost,incoming_charge=incoming_charge,
                outgoing_charge=outgoing_charge,rim_charge=rim_charge)


def check_vector(name, obs, target, gross, report, tol=ACTION_LIMIT):
    require(obs.shape==target.shape,f'{name}: row census')
    # Gross absolute accumulated charge is meaningful even on rows
    # where signed plasma and event terms nearly cancel.
    difference=float(np.max(abs(obs-target),initial=0))
    if difference>tol*gross:
        report.setdefault('failed',[]).append(name)
    report[name]=max(report.get(name,0.),difference)
    return difference


class ChargeLedger:
    def __init__(self, model):
        self.model=model
        self.free=model.mesh.free_s
        self.wall=~self.free
        # Integrate constrained potential wall columns against exactly
        # the same independently evaluated Q1/grad trial basis used by
        # the compact checker. Keep the constant lift contribution here;
        # only the free trace has zero boundary integral identically.
        n,g,_,w,_=model.mesh.assemble(3)
        grad_wall=g[:,self.wall]
        trial=np.r_[1/model.root,np.ones(model.ng)]
        from scipy.sparse import hstack
        basis=hstack((n[:,model.mesh.wind_free],g[:,self.free]),format='csr')
        self.react_shape=(grad_wall.T @ basis.multiply(w[:,None])).toarray()*trial[None,:]
        self.react_lift=np.column_stack([grad_wall.T @ (w*np.tile(np.eye(3)[i],len(w)//3))
                                         for i in range(3)])

    def echarge(self, z):
        return -(self.model.mass @ z)[self.model.nv:].astype(np.longdouble)/FOUR_PI

    def reaction(self,z,lift,qbar):
        return -(self.react_shape @ z+self.react_lift @ lift)/FOUR_PI-qbar[self.wall]

    def score(self,head,pushes,source,ledger,enclosure=None):
        require(set(source)<=set(ledger)==set(range(1,len(pushes)+1)),'missing step snapshots')
        m=self.model
        z0,b0=head['E0'],head['B0']
        dt,mode=head['dt'],head['mode']
        guide,lift=head['GUIDE'],head['LIFT']
        wind=head.get('WIND',np.cross(lift,guide)/float(guide @ guide))
        prev = charge(m,source[1]['START'])
        r_old=self.echarge(z0)-prev[self.free]
        t_old=r_old.copy()
        previous_delta=np.zeros_like(r_old)
        omission=np.zeros_like(r_old)
        omission_scale=0.
        cumulative_omission_error=np.zeros(m.ng,dtype=np.longdouble)
        free_mass=abs(m.mass[m.nv:])
        clock_enclosures={name:[] for name in ('R','T','O','R_abserr','O_abserr')}
        prior_end=None
        prior_velocity=None
        report=[]
        for push in pushes:
            k=push['step']
            # Each rank emits one row per real marker or event, so the
            # empty-box histories need not supply blank START and END
            # lines. The complete step in the field/charge receipt and
            # the separate rank file census still have to be present.
            # If a live owner or source disappeared, the history ID and
            # scheduled-case coverage comparisons below detect it.
            frozen=source.get(k,{tag:{} for tag in INVENTORY_KEYS+EVENT_KEYS})
            q0=charge(m,frozen['START'])
            if prior_end is not None:
                require(prior_end.keys()==frozen['START'].keys(),'post history lost or duplicated marker')
                for key, p in prior_end.items():
                    compare_particle(p,frozen['START'][key])
            q1=charge(m,frozen['END'])
            zm,z1,b1,j,j_lab=(push[key] for key in ('MID','E','B','J','JLAB'))
            gross=sum(abs(p['q']) for type_ in INVENTORY_KEYS for p in frozen[type_].values())
            gross+=sum(abs(p['q']) for p in frozen['INLET'].values())
            rec=dict(step=k)
            check_vector('history_epoch',q0,prev,gross,rec)
            flows=verify_events(m,frozen,push['particles'],dt)
            check_vector('particle_inventory',q1-q0,flows.pop('flux'),gross,rec,SOURCE_LIMIT)
            rec.update(flows)
            current = np.zeros(m.nd,dtype=np.longdouble)
            laboratory = current.copy()
            if prior_velocity is not None:
                require(prior_velocity.keys()=={p['marker'] for p in push['particles']},
                        'physical particle IDs differ at next launch')
                for p in push['particles']:
                    check_vector('source_next_velocity',p['v0'],prior_velocity[p['marker']],
                                 max(1/8,la.norm(p['v0'])),rec)
            next_velocity={p['marker']:p['v1'] for p in push['particles']
                           if p['marker'] in frozen['END']}
            next_velocity.update({key:ev['v'] for key,ev in frozen['INLET'].items()})
            prior_velocity=next_velocity
            mover_energy=0.
            lift_work=0.
            drift_work=0.
            gross_energy=0.
            gradient_current_scale=np.zeros(m.ng,dtype=np.longdouble)
            old=m.old_field(b0,guide)
            relative=mode in ('relative','split')
            drift=reconstruct(m.mesh,BOX_HALF,push['particles'],old,wind) if relative else None
            for p in push['particles']:
                basis,w=m.basis(p)
                charge_=np.longdouble(p['charge'])
                e=lift+basis @ zm
                a=dt*p['q']/(2*p['mass'])
                rotation=la.solve(np.eye(3)-a*skew_right(w@old),np.eye(3))
                center=rotation @ (p['v0']+a*e)
                shift=rotation @ (w@drift['velocity']+a*(w@drift['motional'])) if relative else np.zeros(3)
                test=basis.astype(np.longdouble)
                laboratory+=charge_*(center@test)
                shift_current=charge_*(shift@test) if relative else np.zeros(m.nd)
                if mode=='split':
                    shift_current[m.nv:]=0
                current+=charge_*(center@test)-shift_current
                if mode=='relative':
                    # Use absolute velocity terms before subtracting lab
                    # and consumed currents. A small cumulative O may
                    # reflect cancellation of many much larger terms.
                    grad=abs(test[:,m.nv:])
                    vz=abs(p['v0'])+abs(center)+2*abs(shift)+abs(a*e)
                    gradient_current_scale+=abs(charge_)*(vz @ grad)
                mass=p['mass']*(p['charge']/p['q'])
                mover_energy+=.5*mass*float((p['v1']-p['v0']) @ (p['v1']+p['v0']))
                gross_energy+=mass*float(p['v0']@p['v0']+p['v1']@p['v1'])
                lift_work+=dt*p['charge']*float(lift@((p['v1']+p['v0'])/2))
                drift_work+=dt*float(zm@shift_current)
                check_vector('old_B',p['b'],w@old,la.norm(w@old),rec)
                check_vector('midpoint_E',p['e'],e,la.norm(e),rec)
                # Use the actual pre/post phase of the physical mover.
                check_vector('rotation',p['v1'],2*center-p['v0'],max(1/8,la.norm(center)),rec)
                check_vector('shift',p['shift'],shift,max(1/8,la.norm(shift)),rec)
            check_vector('consumed_current',j,current,gross/dt,rec)
            check_vector('laboratory_current',j_lab,laboratory,gross/dt,rec)
            residual_work_scale=abs(mover_energy)+abs(lift_work)+abs(drift_work)
            particle_residual=mover_energy-dt*float(zm@current)-lift_work-drift_work
            particle_bound=2e-11*(residual_work_scale+dt*abs(float(zm@current)))+128*U*gross_energy
            rec['particle_work']=particle_residual
            rec['particle_work_bound']=particle_bound
            if abs(particle_residual)>particle_bound:
                rec.setdefault('failed',[]).append('particle_work')
            mass_diff=m.mass @ (z1-z0)
            curl_term=dt*m.curl.T @ ((b0+b1)/2)
            ampere_full=mass_diff-curl_term+FOUR_PI*dt*current
            ampere_projected=m.null @ (m.null.T @ ampere_full)
            # Charge can remain after the last marker escapes. Its
            # nearly static field then subtracts two sizable Mz terms
            # in the uneliminated row. Normalize by the gross terms
            # before subtracting, not by the tiny remaining advance.
            field_scale=(la.norm(m.mass@z0)+la.norm(m.mass@z1)+la.norm(curl_term)
                         +FOUR_PI*dt*la.norm(current))
            check_vector('ampere_free_space',ampere_projected,np.zeros(m.nd),field_scale,rec)
            # All remaining clock calculations take only the gradient
            # rows, where the multiplier/curl contributions vanish.
            current=current[m.nv:]
            laboratory=laboratory[m.nv:]
            o=dt*(laboratory-current)
            omission+=o
            omission_scale+=float(np.sum(abs(o)))
            qbar=(1-GAMMA)*prev+GAMMA*q1
            qe=self.echarge(z1)
            r=qe-qbar[self.free]
            equation_scale=gross+float(np.sum(abs(qe)))+float(np.sum(abs(r_old)))+omission_scale
            adjusted=r+omission
            delta=(q1-q0)[self.free]
            defect=GAMMA*delta+(1-GAMMA)*previous_delta-dt*current
            # The free-gradient curl vanishes. For that subspace the
            # entire uneliminated Ampère row is MΔz+4πΔt j. Compute
            # explicitly from fields and independently replayed current.
            ampere=(m.mass @ (z1-z0))[m.nv:]+FOUR_PI*dt*current
            check_vector('ampere_gradient',ampere,np.zeros(m.ng),FOUR_PI*equation_scale,rec)
            faraday = b1-b0+dt*m.curl@zm
            check_vector('faraday',faraday,np.zeros_like(b1),
                         max(float(np.max(abs(b0),initial=0)),float(np.max(abs(b1),initial=0)),
                             FOUR_PI*gross),rec)
            check_vector('raw_recurrence',r-r_old,-defect-ampere/FOUR_PI,equation_scale,rec)
            check_vector('adjusted_recurrence',adjusted-t_old,-(defect-o)-ampere/FOUR_PI,equation_scale,rec)
            reaction=np.zeros(m.mesh.ns,dtype=np.longdouble)
            reaction[self.wall]=self.reaction(z1,lift,qbar)
            targets=dict(QFREE=q1[self.free],O=omission,R=r,T=adjusted,DELTA=delta,JG=current,
                         JLABG=laboratory,REACT=reaction,DEFECT=defect)
            if enclosure is not None:
                # Bound roundoff against contribution sums, including
                # the previous signed omission accumulated independently
                # at every push. Record the native/oracle discrepancy
                # as an additional enclosure term. These are compact
                # diagnostic arithmetic budgets, never a wind admission.
                op_count=256+24*len(push['particles'])
                local_bound=op_count*U/(1-op_count*U)
                dot_bound=(m.nd+32)*U/(1-(m.nd+32)*U)
                e_error=dot_bound*(free_mass @ abs(z1))/FOUR_PI
                r_error=e_error+local_bound*gross+abs(ledger[k]['R']-r)
                cumulative_omission_error+=dt*local_bound*gradient_current_scale
                cumulative_omission_error+=np.finfo(np.longdouble).eps*abs(omission)
                o_error=cumulative_omission_error+abs(ledger[k]['O']-omission)
                for field,value in zip(clock_enclosures,(r,adjusted,omission,r_error,o_error)):
                    clock_enclosures[field].append(value.copy())
            for tag,target in targets.items():
                require(tag in ledger[k],f'missing {tag}')
                check_vector(tag,ledger[k][tag],target,gross/dt if tag in ('JG','JLABG')
                             else max(equation_scale,float(np.max(abs(target),initial=0))) if tag=='REACT'
                             else equation_scale if tag in ('O','R','T','DEFECT') else gross,rec)
            r_old,t_old,previous_delta,prev,prior_end=r,adjusted,delta,q1,frozen['END']
            z0,b0=z1,b1
            rec.update(wall_charge=rec['wall_charge'].tolist(),
                       raw_max=float(np.max(abs(r),initial=0)),
                       adjusted_max=float(np.max(abs(adjusted),initial=0)),
                       omitted_max=float(np.max(abs(omission),initial=0)),
                       physical_defect_max=float(np.max(abs(defect-o),initial=0)))
            report.append(rec)
        if enclosure is not None:
            enclosure.update({name:np.asarray(data) for name,data in clock_enclosures.items()})
            enclosure.update(xyz=m.mesh.xyz[self.free],volume=m.lump[self.free],
                             push=np.arange(1,len(pushes)+1,dtype=int),
                             layout=np.array('compact-diagnostic'))
        return dict(status='FAIL' if any('failed' in r for r in report) else 'PASS',
                    steps=report,geometry='fixed bounded compact',gamma=GAMMA)


SOURCE_CASES=dict(zip(('no-source','inflow','reverse-escape','corner-rim'),
                      ((0,0,0),(2,0,0),(0,1,0),(0,0,2))))


def score_case(run, case, cache):
    h=run/'b1-loaded.tsv'
    chart=run/'b1-chart.tsv'
    ledger=run/'b1-ledger.tsv'
    head,pushes=load_receipt(h,case.get('steps',9),allow_empty=True)
    for field in ('method','ranks','dt','mode'):
        require(field not in case or case[field]==head[field],f'wrong receipt {field}')
    paths=sorted(run.glob('b1-sources-*.tsv'))
    chart_id=file_hash(chart)
    if chart_id not in cache:
        cache[chart_id]=ChargeLedger(CompactModel(chart))
    enclosing={} if case.get('enclosure') is not None else None
    result=cache[chart_id].score(head,pushes,merge(paths,head['ranks'],head['dt']),
                                load_ledger(ledger,head['ranks'],head['dt']),enclosure=enclosing)
    if case.get('scenario'):
        want=SOURCE_CASES[case['scenario']]
        achieved=tuple(sum(r[key] for r in result['steps']) for key in ('admitted','escaped','rim'))
        result.update(card=case['scenario'],planned_sources=want,actual_sources=achieved)
        if achieved!=want:
            result.update(status='FAIL', source_coverage='wrong event counts')
    result['raw_hashes']={f.name:file_hash(f) for f in (h,chart,ledger,*paths)}
    if enclosing is not None and result['status']=='PASS':
        destination=case['enclosure']
        meta=dict(verifier_sha256=file_hash(Path(__file__)),raw_hashes=result['raw_hashes'],
                  numerical_scope='compact-diagnostic',method=head['method'],
                  current=head['mode'],ranks=head['ranks'],dt=head['dt'],
                  physical_side=32,coarse_count=8,correction='OFF',gamma=GAMMA,
                  case=case.get('scenario'),acceptance_scope='signed rows and source audit')
        enclosing['provenance']=np.array(json.dumps(meta,sort_keys=True))
        with destination.open('xb') as out:
            np.savez_compressed(out,**enclosing)
        result.update(enclosure=str(destination),enclosure_sha256=file_hash(destination))
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run',type=Path)
    parser.add_argument('--steps',type=int,default=9)
    parser.add_argument('--case',choices=SOURCE_CASES)
    parser.add_argument('--campaign',action='store_true')
    parser.add_argument('--write-enclosure',type=Path,
                        help='new NPZ with independent compact-only raw/adjusted charge intervals')

    parser.add_argument('--available',action='store_true',
                        help='withhold cases whose linked status has not yet been published')
    args=parser.parse_args()
    errors=(OSError,ValueError,ArithmeticError,KeyError)
    if args.campaign:
        if args.write_enclosure:
            parser.error('--write-enclosure requires an individual run')
        counts={label:0 for label in ('PASS','FAIL','ERROR','SKIPPED')}
        result={}
        cache={}
        cards=json.loads((args.run/'source-cases.json').read_text())
        for card in cards:
            c=card['name']
            folder=args.run/'sources'/c
            if args.available and not (folder/'status').is_file():
                record=dict(status='SKIPPED',reason='linked receipt has not closed')
            else:
                try:
                    require((folder/'status').read_text().strip()=='0','linked executable unsuccessful')
                    record=score_case(folder,card,cache)
                except errors as error:
                    record=dict(status='ERROR',reason=str(error))
            counts[record['status']]+=1
            result[c]=record
        print(json.dumps(dict(counts=counts,cases=result),indent=2,allow_nan=False))
        return 2 if counts['ERROR'] else int(counts['FAIL']>0)
    try:
        result=score_case(args.run,dict(scenario=args.case,steps=args.steps,enclosure=args.write_enclosure),{})
    except errors as error:
        result=dict(status='ERROR',reason=str(error))
    print(json.dumps(result,indent=2,allow_nan=False))
    return {'PASS':0,'FAIL':1,'ERROR':2}[result['status']]


if __name__=='__main__':
    raise SystemExit(main())
