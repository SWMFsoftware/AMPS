#!/usr/bin/env python3
"""Sparse, independent signed-charge audit for a bounded AMR wind prefix.

This checker reads the side-four physical chart and the source-enabled
loaded solver receipt. It forms all Q1/gradient element and particle
actions from the physical geometry, avoiding dense field arrays or a
second field factorization. The unconstrained vector Ampère component
includes the wall/gradient-space constraint reaction. A full decision
requires a separately certified projection/true solve and precision
enclosures as well as the complete supplied history.
"""
import argparse
import hashlib
from itertools import chain, product
import json
import math
import mmap
from pathlib import Path
import shlex
import sys
import time

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import lsmr, splu

from p3_bounded_drift import smooth
from p3_b1_forms import fold, tensor_blocks
from p3_enriched_nodal import CORNERS, Mesh
from p3_s0a_score import SEEDS
from score_p3_b1_loaded import (CONVERSION_ALLOWANCE, FOUR_PI, file_hash,
                               load_receipt, rebuild_trace, require)
from score_p3_b1_sources import EVENT_KEYS, INVENTORY_KEYS, read_rank

HALF=2.
SIDE=2*HALF
EPS=np.finfo(float).eps
SOURCE_TOL=2e-12
WIND_TOL=2e-11


def record_array(records,key,shape=3):
    values=[p[key] for p in records]
    return np.asarray(values,dtype=float).reshape(-1,shape) if shape else np.asarray(values,dtype=float)


def maxabs(x):
    return float(np.max(abs(x),initial=0.))


def check(rec,key,actual,expected,scale,limit):
    difference=maxabs(actual-expected)
    rec[key]=difference
    rec[key+'_scale']=scale
    if difference>scale*limit:
        rec.setdefault('failed',[]).append(key)


class SparseMesh:
    """Read only geometry, then rebuild all scalar traces and sparse forms."""
    def __init__(self,path,count,half=HALF):
        self.half=half
        self.coarse_count=count
        master,leaves,trace,curl=[],[],[],[]
        for line in path.read_text().splitlines():
            tag,*vals=line.split()
            if tag=='N':
                master.append(tuple(map(float,vals)))
            elif tag=='L':
                leaves.append(tuple(map(float,vals)))
            elif tag in ('P','C'):
                row,col,weight=vals
                (trace if tag=='P' else curl).append((int(row),int(col),float(weight)))
            else:
                raise ValueError(f'unknown chart record {tag}')
        require(len(master)>0 and len(leaves)>0,'empty wind chart')
        self.ns,self.nc=len(master),len(leaves)
        self.xyz=np.asarray(master)[:,:3]*(half/count)
        self.d=np.repeat(np.asarray(master)[:,3],3)
        self.lower=np.asarray(leaves)[:,:3]*(half/count)
        self.h=np.asarray(leaves)[:,3]*(half/count)
        self.v=self.h**3
        self.trace=Mesh.mat(trace,(8*self.nc,self.ns))
        self.lump=rebuild_trace(self,half=half,dense_corners=False)
        self.free=np.all(abs(self.xyz)<half,axis=1)
        self.nv=int(self.free.sum())*3
        count_fine=np.all(abs(self.lower+self.h[:,None]/2)<half/2,axis=1)
        has_two_level=self.h.max()!=self.h.min()
        if has_two_level:
            require(np.array_equal(self.h,np.where(count_fine,half/count,2*half/count)),
                    'unexpected wind refinement footprint')
        self.pitch=float(self.h.min())
        side=round(2*half/self.pitch)
        lookup=np.zeros((side,side,side),dtype=int)
        for i,(lo,width) in enumerate(zip(self.lower,self.h)):
            a=(np.rint((lo+half)/self.pitch)).astype(int)
            k=round(width/self.pitch)
            lookup[a[0]:a[0]+k,a[1]:a[1]+k,a[2]:a[2]+k]=i
        self.lookup=lookup
        # On the unit cube exact tensor-product integrals are independent
        # of the C++ Gauss factorization. One spatial derivative removes
        # a factor of h from the h^3 Jacobian.
        mass,stiff,mixed=tensor_blocks()
        self.mass=fold(self.trace,mass,self.v)
        self.stiff=fold(self.trace,stiff,self.h)
        self.mixed=[fold(self.trace,block,self.h**2) for block in mixed]
        self.grad_mean=[sparse.kron(sparse.diags(.25/self.h),
                                  2*CORNERS[:,d]-1,format='csr')@self.trace for d in range(3)]
        # Independently compare every old-B/field curl data row, including
        # hanging contributions. The production data is used only here.
        k=[sparse.kron(self.grad_mean[d],np.eye(3)[[component]],format='csr')
           for d,component in product(range(3),range(3))]
        rebuilt=(sparse.kron(k[1*3+2]-k[2*3+1],np.eye(3)[:,[0]],format='csr')
                +sparse.kron(k[2*3+0]-k[0*3+2],np.eye(3)[:,[1]],format='csr')
                +sparse.kron(k[0*3+1]-k[1*3+0],np.eye(3)[:,[2]],format='csr'))
        expected=Mesh.mat(curl,(3*self.nc,3*self.ns))
        require(maxabs((rebuilt-expected).data)<=1e-12,'independent wind curl differs from chart')
        self.curl=sparse.diags(np.repeat(np.sqrt(self.v),3))@rebuilt[:,np.repeat(self.free,3)]
        self.curl=self.curl@sparse.diags(np.repeat(1/np.sqrt(self.lump[self.free]),3))
        root=np.sqrt(self.lump[self.free])
        inside=np.all((self.lower>-half) & (self.lower+self.h[:,None]<half),axis=1)
        self.hdiv=sum(sparse.kron(g[:,self.free]@sparse.diags(1/root),
                                 np.eye(3)[[i]],format='csr') for i,g in enumerate(self.grad_mean))[inside]
        self.md=np.r_[np.repeat(self.mass.diagonal()[self.free]/self.lump[self.free],3),
                       self.stiff.diagonal()[self.free]]
        self.curl_error=maxabs((rebuilt-expected).data)
        self.nd=self.nv+int(self.free.sum())
        self.project_cache=None

    def shape(self,position,leaf=None):
        require(np.all(np.isfinite(position)) and np.all(abs(position)<=self.half),
                'point outside source chart')
        index=np.floor((position+self.half)/self.pitch).astype(int)
        ix=np.minimum(index,len(self.lookup)-1)
        address=self.lookup[ix[:,0],ix[:,1],ix[:,2]]
        if leaf is not None:
            require(np.array_equal(address,leaf),'wind marker owner differs from half-open geometry')
        f=(position-self.lower[address])/self.h[address,None]
        weights=np.where(CORNERS,f[:,None,:],1-f[:,None,:])
        hat=weights.prod(axis=2)
        grad=np.stack([(2*CORNERS[:,d]-1)*weights[:,:,(d+1)%3]*weights[:,:,(d+2)%3]
                       /self.h[address,None] for d in range(3)],axis=2)
        return address,hat,grad

    def apply_mass(self,z,lift=None,absolute=False):
        p=np.zeros(self.ns)
        u=np.zeros((self.ns,3))
        p[self.free]=z[self.nv:]
        u[self.free]=z[:self.nv].reshape(-1,3)/np.sqrt(self.lump[self.free,None])
        result=[]
        mass_op,stiff_op,mixed=(abs(self.mass),abs(self.stiff),[abs(a) for a in self.mixed]) if absolute             else (self.mass,self.stiff,self.mixed)
        if absolute:
            p,u=abs(p),abs(u)
            lift=None if lift is None else abs(lift)
        q=stiff_op @ p
        for d,op in enumerate(mixed):
            v=mass_op@u[:,d]+op@p
            q+=op.T@u[:,d]
            if lift is not None:
                q+=op.T @ np.full(self.ns,lift[d])
            result.append(v[self.free]/np.sqrt(self.lump[self.free]))
        return np.r_[np.column_stack(result).ravel(),q[self.free]],q

    def project(self,row):
        # Use the original unshifted constraint span and check it after
        # projecting. The compact trace can contain redundant rows.
        # A failed factorization therefore falls back to the rectangular
        # least-squares problem, instead of regularizing H silently.
        v=row[:self.nv]
        if self.project_cache is None:
            try:
                self.project_cache=splu((self.hdiv @ self.hdiv.T).tocsc())
            except RuntimeError:
                self.project_cache=False
        if self.project_cache:
            multiplier=self.project_cache.solve(self.hdiv@v)
            projected=v-self.hdiv.T@multiplier
            evidence=dict(method='unshifted-sparse-lu')
        else:
            coef=lsmr(self.hdiv.T,v,atol=1e-13,btol=1e-13,maxiter=1500)
            projected=v-self.hdiv.T@coef[0]
            evidence=dict(method='rectangular-lsmr',iterations=coef[2],stop=coef[1])
        evidence['constraint_normal_residual']=float(np.linalg.norm(self.hdiv@projected))
        return np.r_[projected,row[self.nv:]],evidence

    def node_samples(self, values):
        return (self.trace@values).reshape(self.nc,8,-1)

    def deposit(self,leaf,entries):
        # Bincount accumulates per physical cell corner first, then
        # the exact constrained transpose merges all shared masters.
        slot=(8*leaf[:,None]+np.arange(8)).ravel()
        corner=np.bincount(slot,weights=entries.ravel(),minlength=8*self.nc)
        return self.trace.T@corner

    def charge(self,records,absolute=False):
        records=list(records.values())
        pos=record_array(records,'x')
        leaf,hat,_=self.shape(pos,np.asarray([r['leaf'] for r in records],dtype=int))
        q=record_array(records,'q',0)
        return self.deposit(leaf,hat*(abs(q) if absolute else q)[:,None])

    def old_b(self, b, guide):
        physical=b.reshape(-1,3)/np.sqrt(self.v)[:,None]
        return (self.trace.T@np.repeat(self.v[:,None]*physical/8,8,axis=0))/self.lump[:,None]+guide

    def old_drift(self, leaf, hat, mass, velocity, field, exterior):
        nm=self.deposit(leaf,hat*mass[:,None])
        np_=np.column_stack([self.deposit(leaf,hat*(mass*velocity[:,d])[:,None]) for d in range(3)])
        require(np.all(nm>=0),'negative nodal mass')
        raw=np.divide(np_,nm[:,None],where=nm[:,None]>0,out=np.zeros_like(np_))
        base_h=float(self.h.max())
        x=np.arange(-self.half,self.half+base_h,base_h)
        nodes=dict(zip(map(tuple,self.xyz),raw))
        lattice=tuple(product(x,repeat=3))
        coarse0=np.asarray([nodes[p] for p in lattice]).reshape(*(len(x),)*3,3)
        coarse,_=smooth(x,coarse0,exterior)
        lookup=dict(zip(lattice,coarse.reshape(-1,3)))
        if self.h.max()!=self.h.min():
            from scipy.interpolate import RegularGridInterpolator
            fine_x=np.arange(-self.half/2,self.half/2+self.pitch,self.pitch)
            fine_ids=np.flatnonzero(self.h<base_h)
            samples=self.node_samples(raw)[fine_ids].reshape(-1,3)
            points=(self.lower[fine_ids,None,:]+self.pitch*CORNERS).reshape(-1,3)
            lattice_f=tuple(product(fine_x,repeat=3))
            fine_dict=dict(zip(map(tuple,points),samples))
            require(set(fine_dict)==set(lattice_f),'invalid centered fine chart')
            fine0=np.asarray([fine_dict[p] for p in lattice_f]).reshape(*(len(fine_x),)*3,3)
            fine,_=smooth(fine_x,fine0,exterior,RegularGridInterpolator((x,)*3,coarse))
            fine_lookup=dict(zip(lattice_f,fine.reshape(-1,3)))
            drift=np.array([fine_lookup[tuple(p)] if max(abs(p))<self.half/2 else lookup[tuple(p)]
                            for p in self.xyz])
        else:
            drift=np.asarray([lookup[tuple(p)] for p in self.xyz])
        return drift,-np.cross(drift,field)


def rotate(v,a,b):
    """Solve the independent midpoint Lorentz equation in batched 3x3 systems."""
    t=a[:,None]*b
    matrices=np.broadcast_to(np.eye(3),(len(t),3,3)).copy()
    for i in range(3):
        j,k=(i+1)%3,(i+2)%3
        matrices[:,i,j]=-t[:,k]
        matrices[:,i,k]=t[:,j]
    return np.linalg.solve(matrices,v[:,:,None])[:,:,0]


def audit_sources(source, particles, dt, q0, q1, mesh, record):
    """Check every ID, ballistic endpoint and admitted/escaped amount."""
    begin,end,inlets,rims=(source[k] for k in ('START','END','INLET','RIM'))
    pw={p['marker']:p for p in particles}
    have=set(pw)
    escaped=have-end.keys()
    require(have==begin.keys() and end.keys()-have==inlets.keys(),'wind source ID census mismatch')
    require(not rims.keys() & (inlets.keys()|end.keys()|have),'rim event in live inventory')
    # Use vector rather than repeated interpolation of the full segment.
    # For a continuous scalar Q1 hat the signed line integral equals the
    # endpoint difference, including all hanging faces. Geometric paths
    # are audited before this weak endpoint conservation check.
    ids=list(pw)
    start=np.array([begin[id_]['x'] for id_ in ids]).reshape(-1,3)
    launch=record_array(particles,'x')
    charge0=np.array([begin[id_]['q'] for id_ in ids])
    trueq=record_array(particles,'charge',0)
    require(maxabs(start-launch)<=128*EPS*mesh.half and maxabs(charge0-trueq)<=SOURCE_TOL*maxabs(trueq),
            'incompatible source launch snapshot')
    vel=record_array(particles,'v1')
    target=launch+dt*vel
    survivor=np.array([k in end for k in ids],dtype=bool)
    expected=np.array([end[k]['x'] for k in ids if k in end]).reshape(-1,3)
    require(maxabs(expected-target[survivor])<=128*EPS*mesh.half,'wind ballistic flight endpoint mismatch')
    survivor_q=np.array([end[k]['q'] for k in ids if k in end])
    require(maxabs(survivor_q-trueq[survivor])<=SOURCE_TOL*maxabs(trueq),'wind changed marker weight')
    require(np.all(np.max(abs(target[~survivor]),axis=1,initial=0)>=mesh.half-128*EPS*mesh.half),
            'lost interior wind marker')
    for tag,draws in (('INLET',inlets),('RIM',rims)):
        for k,ev in draws.items():
            x,finish,velocity,Q,age=(ev[t] for t in ('x','end','v','q','age'))
            require(x[0]==mesh.half and maxabs(x[1:])<mesh.half and velocity[0]<0
                    and maxabs(x+age*velocity-finish)<=128*EPS*mesh.half,'invalid wind arrival geometry')
            if tag=='RIM':
                require(maxabs(finish[1:])>=mesh.half,'rim drop inside domain')
            else:
                require(maxabs(finish-end[k]['x'])<=128*EPS*mesh.half and
                        abs(Q-end[k]['q'])<=SOURCE_TOL*abs(Q),'lost/changed delivered inlet')
    provided=sum(ev['q'] for ev in inlets.values())
    left=sum(pw[k]['charge'] for k in escaped)
    expected_ledger=provided-left
    # Match signed inventory directly from owner charges in extended
    # precision so a small transfer is not judged against the much
    # larger population-transport scale.
    direct_start=np.sum([np.longdouble(p['q']) for p in begin.values()],dtype=np.longdouble)
    direct_end=np.sum([np.longdouble(p['q']) for p in end.values()],dtype=np.longdouble)
    direct_in=np.sum([np.longdouble(p['q']) for p in inlets.values()],dtype=np.longdouble)
    direct_out=np.sum([np.longdouble(pw[k]['charge']) for k in escaped],dtype=np.longdouble)
    transfer_scale=sum(abs(p['q']) for p in inlets.values())+sum(abs(pw[k]['charge']) for k in escaped)
    check(record,'signed_event_inventory',direct_end-direct_start,direct_in-direct_out,
          transfer_scale,SOURCE_TOL)
    scale=sum(abs(q) for q in trueq)+sum(abs(ev['q']) for ev in inlets.values())
    check(record,'signed_source',np.sum(q1)-np.sum(q0),expected_ledger,scale,SOURCE_TOL)
    record.update(admitted=len(inlets),escaped=len(escaped),rim=len(rims),incoming_charge=provided,
                  incoming_by_sign=[sum(abs(e['q']) for e in inlets.values() if e['q']*sign>0) for sign in (-1,1)],
                  outgoing_charge=left,launch_count=len(particles))
    after={k:pw[k]['v1'] for k in end.keys() & have}
    after.update({k:e['v'] for k,e in inlets.items()})
    return scale,after


class WindMoments:
    """Recompute the regional moment receipt from the completed owner ledger."""

    def __init__(self, mesh):
        center=mesh.lower+mesh.h[:,None]/2
        extent=np.max(abs(center),axis=1)
        self.membership=(np.ones(mesh.nc,dtype=bool),
                         (extent>=.75)&(extent<1.)&(center[:,0]==extent),
                         extent<.75)
        self.volume=[np.sum(mesh.v[mask],dtype=np.longdouble) for mask in self.membership]

    def complete(self, mesh, owners, velocities):
        # Species follows signed represented charge. The persistent inlet
        # bit belongs to the owner ID and survives both MPI and AMR exchange.
        ids=list(owners)
        endpoints=np.array([owners[i]['x'] for i in ids]).reshape(-1,3)
        leaf,_,_=mesh.shape(endpoints)
        q=np.array([owners[i]['q'] for i in ids],dtype=np.longdouble)
        velocity=np.array([velocities[i] for i in ids],dtype=np.longdouble).reshape(-1,3)
        cohort=(np.asarray(ids,dtype=np.uint64)&np.uint64(1<<62))!=0
        charge_weight=abs(q)
        weighted=charge_weight[:,None]*velocity
        speed_square=charge_weight*np.sum(velocity**2,axis=1,dtype=np.longdouble)
        result=[]
        for region,mask in enumerate(self.membership):
            local=mask[leaf]
            for c in (0,1):
                for s in (0,1):
                    chosen=local&(cohort==c)&((q>0)==s)
                    momentum=np.sum(weighted[chosen],axis=0,dtype=np.longdouble)
                    absolute=np.sum(abs(weighted[chosen]),axis=0,dtype=np.longdouble)
                    result.append([self.volume[region],chosen.sum(),
                                   np.sum(charge_weight[chosen],dtype=np.longdouble),*momentum,
                                   np.sum(speed_square[chosen],dtype=np.longdouble),*absolute])
        # Use decimal strings to preserve the long-double arithmetic
        # evidence across a JSON read/write on the same host.
        return [[str(value) for value in row] for row in result]


SOURCE_OWNER=np.dtype([('step','i4'),('id','u8'),('leaf','i4'),('q','f8'),('x','f8',(3,))])
LOADED_MARKER=np.dtype([('id','u8'),('leaf','i8'),('data','f8',(21,))])


def source_frame(path,header,chunk,k,ranks,dt):
    # Load fixed-width owner rows in batches, preserving the authoring
    # rank's exact unsigned particle IDs. An ID rounded through float64
    # could alias a rim draw or a later rank exchange.
    owners={key:[] for key in INVENTORY_KEYS}
    events=[]
    for line in chunk:
        tag,_,body=line.partition(' ')
        if tag in owners:
            owners[tag].append(body)
        else:
            events.append(line)
    merged=read_rank(path,ranks,dt,chain((header,),events)).get(
        k,{tag:{} for tag in INVENTORY_KEYS+EVENT_KEYS})
    for tag,lines in owners.items():
        if not lines:
            continue
        a=np.loadtxt(lines,dtype=SOURCE_OWNER,ndmin=1)
        need=(np.all(a['step']==k) and np.all(a['leaf']>=0) and
              np.all(np.isfinite(a['q'])&(a['q']!=0)) and np.all(np.isfinite(a['x'])))
        require(need,'malformed source inventory')
        rows={int(id_):dict(leaf=int(leaf),q=q,x=x)
              for id_,leaf,q,x in zip(a['id'],a['leaf'],a['q'],a['x'])}
        require(len(rows)==len(a),'duplicate rank-local owner ID')
        merged[tag]=rows
    return merged


def field_frame(path,header,part,k):
    """Bulk-read a closed particle record and validate its immutable IDs."""
    particle=[]
    text=[]
    for line in part:
        if line.startswith('P '):
            particle.append(line[2:])
        else:
            text.append(line)
    head,steps=load_receipt(path,1,allow_empty=True,wind=True,
                            lines=chain(header,text),first_step=k)
    step=steps[0]
    if particle:
        a=np.loadtxt(particle,dtype=LOADED_MARKER,ndmin=1)
        records=a['data']
        q,mass,represented=records[:,:3].T
        require(np.all(a['leaf']>=0) and np.all(np.isfinite(records)) and
                np.all(abs(abs(q)-1.)<=CONVERSION_ALLOWANCE) and
                np.all(abs(mass/np.where(q<0,1/16,1)-1.)<=CONVERSION_ALLOWANCE) and
                np.all(q*represented>0) and len(np.unique(a['id']))==len(a),
                'invalid or duplicate wind marker')
        components=records[:,3:].reshape(-1,6,3)
        step['particles']=[dict(marker=int(marker),leaf=int(leaf),q=q_,mass=m,charge=Q,
                                x=v[0],v0=v[1],b=v[2],shift=v[3],e=v[4],v1=v[5])
                           for marker,leaf,q_,m,Q,v in zip(a['id'],a['leaf'],q,mass,
                                                         represented,components)]
    return head,step

def source_stream(path,ranks,dt,status=None):
    """Read successive completed rank snapshots without retaining history."""
    stream=complete_lines(path,status)
    header=next(stream,'')
    require(header.startswith('META '),'missing rank ledger header')
    stage=None
    chunk=[]
    for line in stream:
        step=int(line.split(maxsplit=2)[1])
        if stage is not None and step!=stage:
            require(step>stage,'source pushes out of order')
            yield stage,source_frame(path,header,chunk,stage,ranks,dt)
            chunk=[]
        stage=step
        chunk.append(line)
    if stage is not None:
        yield stage,source_frame(path,header,chunk,stage,ranks,dt)


class Sources:
    """Synchronize physical source receipts across ranks and the field clock."""
    def __init__(self,paths,ranks,dt,status=None):
        require(len(paths)==ranks and sorted(int(p.stem.split('-')[-1]) for p in paths)
                ==list(range(ranks)),'missing rank source file')
        self.streams=[source_stream(p,ranks,dt,status) for p in paths]
        self.get_next=[next(s,None) for s in self.streams]

    def step(self,k):
        result={tag:{} for tag in INVENTORY_KEYS+EVENT_KEYS}
        for i,state in enumerate(self.get_next):
            if state is None:
                continue
            step,record=state
            require(step>=k,'misaligned source history')
            if step==k:
                self.get_next[i]=next(self.streams[i],None)
                for tag,rows in record.items():
                    require(not result[tag].keys() & rows.keys(),'duplicate owner or source ID')
                    result[tag].update(rows)
        return result


def complete_lines(path,status=None):
    """Read a growing receipt without treating its current length as EOF.

    A bounded poll only follows the explicitly requested launch. A
    partially written final line is never interpreted as scientific
    evidence. Read past present EOF until the producer's status file is
    closed. A failed producer cannot yield a completed decision.
    """
    if status is not None:
        until=time.monotonic()+3000.
        while not path.is_file() and not status.is_file():
            require(time.monotonic()<until,'time limit while waiting for wind receipt')
            time.sleep(.25)
    with path.open('rb') as stream:
        idle_deadline=None
        while True:
            offset=stream.tell() if status is not None else 0
            line=stream.readline()
            if line.endswith(b'\n'):
                idle_deadline=None
                yield line.decode('ascii')
                continue
            if status is None:
                if line:
                    yield line.decode('ascii')
                break
            if status.is_file():
                stats=status.read_text().strip()
                if stats:
                    require(stats=='0',f'linked wind executable returned {stats}')
                    require(not line,'truncated linked record')
                    break
            if idle_deadline is None:
                idle_deadline=time.monotonic()+300.
            require(time.monotonic()<idle_deadline,'stalled wind receipt without a terminal status')
            stream.seek(offset)
            time.sleep(.25)


def field_stream(path,expected,status=None,closed_prefix=False):
    """Yield one fully framed physical launch/mover snapshot at a time."""
    header=[]
    part=[]
    k=0
    for line in complete_lines(path,status):
        if line.startswith('STEP '):
            if part:
                k+=1
                yield field_frame(path,header,part,k)
                if closed_prefix and k==expected:
                    return
            part=[line]
        elif part:
            part.append(line)
        else:
            header.append(line)
    require(bool(part),'missing field pushes')
    k+=1
    yield field_frame(path,header,part,k)
    require(k==expected,'field history length differs from card')


def ledger_stream(path,ranks,dt,side,count,status=None):
    """Check the ledger clock and emit each closed sequence of row arrays."""
    frame=None
    k=0
    got_meta=False
    for line in complete_lines(path,status):
        tag,*data=line.split()
        if tag=='META':
            require(not got_meta and k==0 and len(data)==4 and
                    int(data[0])==ranks and float(data[1])==dt and
                    float(data[2])==.5 and data[3]=='duplicate-initial',
                    'incorrect wind root-ledger clock')
            got_meta=True
        elif tag=='CHART':
            require(k==0 and len(data)==2 and float(data[0])==side and int(data[1])==count,
                    'incorrect wind root-ledger physical scale')
        elif tag=='STEP':
            require(got_meta and len(data)==1 and int(data[0])==k+1,'row frame skipped/repeated')
            if frame is not None:
                yield k,frame
            k+=1
            frame={}
        else:
            require(frame is not None and tag not in frame,'misframed root-ledger row')
            frame[tag]=np.asarray(data,dtype=float)
            require(np.all(np.isfinite(frame[tag])),'nonfinite root-ledger row')
    if frame is not None:
        yield k,frame


def read_wind_card(run,count,steps,head,closed_prefix=False):
    """Require the frozen wind deck, population and remapped seeds."""
    cmd=shlex.split((run/'command.txt').read_text())
    n,declared,seconds,population,driver=cmd[-5:]
    require(int(n)==count and (int(declared)>steps if closed_prefix else int(declared)==steps)
            and float(seconds)==.1
            and population in ('original','fine') and '--bounded-wind' in cmd,
            'wind card command mismatch')
    seed=int(driver)
    choices={8054:8054,**{value:label for label,value in SEEDS.items()}}
    require(seed in choices,'undeclared wind seed')
    require(head['mode']=='relative' and head['ranks']==4,'wrong W3a wind current or layout')
    variant='absent'
    with (run/'run.log').open() as log:
        for line in log:
            if line.startswith('S0A_OPTIONS '):
                options=dict(word.split('=',1) for word in line.split()[1:])
                variant=options['mode']
                require(int(options['wind_seed'])==seed,'wind seed readback mismatch')
                break
            if line.startswith('WIND_CONFIGURATION '):
                break
    return dict(seed_label=choices[seed],driver_seed=seed,population=population,
                configuration_command=cmd,solver=head['method'],source_variant=variant)


def prefix_identity(path, markers):
    """Hash exactly the closed frames, even if the producer keeps appending."""
    with path.open('rb') as stream, mmap.mmap(stream.fileno(),0,access=mmap.ACCESS_READ) as contents:
        boundaries=[index+1 for marker in markers if (index:=contents.find(marker))>=0]
        require(bool(boundaries),f'no later frame seals the prefix of {path.name}')
        end=min(boundaries)
        view=memoryview(contents)
        try:
            return hashlib.sha256(view[:end]).hexdigest(),end
        finally:
            view.release()


def physical_supply(records,dt):
    """Compare each complete 1 s bin to the prescribed incoming flux."""
    n0=35.3987853357466
    drift=.1
    sigmas=(.0296727031,.007418175775)
    flux=np.array([n0*SIDE**2*(drift*.5*(1+math.erf(drift/(math.sqrt(2)*s)))+
                        s/math.sqrt(2*math.pi)*math.exp(-.5*(drift/s)**2)) for s in sigmas])
    supplied=np.ones(len(records),bool)
    last_low=np.zeros(2,dtype=bool)
    for lo in range(0,len(records)-9,10):
        delivered=np.sum([r['incoming_by_sign'] for r in records[lo:lo+10]],axis=0)
        low=delivered<.1*flux*(10*dt)
        if np.any(low & last_low):
            supplied[max(0,lo-10):]=False
            break
        last_low=low
    return supplied


def score(run,count,steps,project=False,side=SIDE,enclosure=None,follow=False,moments=False,
          closed_prefix=False,checkpoint=None):
    chart,loaded,ledger=(run/name for name in ('b1-chart.tsv','b1-loaded.tsv','b1-ledger.tsv'))
    status=(run/'status') if follow else None
    all_pushes=field_stream(loaded,steps,status,closed_prefix)
    head,first=next(all_pushes)
    paths=sorted(run.glob('b1-sources-*.tsv'))
    dt,ranks,mode=(head[k] for k in ('dt','ranks','mode'))
    sources=Sources(paths,ranks,dt,status)
    ledgers=ledger_stream(ledger,ranks,dt,side,count,status)
    mesh=SparseMesh(chart,count,side/2)
    moment_audit=WindMoments(mesh) if moments else None
    require(mesh.nv==head['nv'],'wind free-vector census differs')
    guide,lift=head['GUIDE'],head['LIFT']
    wind=np.cross(lift,guide)/float(guide@guide)
    old_z,old_m=head['E0'],head['B0']
    first_sources=sources.step(1)
    all_q=mesh.charge(first_sources['START'])
    _,long=mesh.apply_mass(old_z,lift)
    r_old=-long[mesh.free]/FOUR_PI-all_q[mesh.free]
    old_delta=np.zeros_like(r_old)
    total_omission=np.zeros_like(r_old)
    old_velocity=None
    records=[]
    if enclosure is not None:
        require(side==SIDE and project,'wind row enclosure needs the projected source-audited wind')
        config=read_wind_card(run,count,steps,head,closed_prefix)
        enclosures={k:[] for k in ('R','T','O','R_abserr','O_abserr')}
        previous_q_scale=mesh.charge(first_sources['START'],absolute=True)
        omission_bound=np.zeros_like(total_omission)
    for _,push in chain(((head,first),),all_pushes):
        k=push['step']
        k_ledger,logged=next(ledgers,(None,None))
        require(k_ledger==k,'wind root ledger and field steps differ')
        zm,z1,b1,j,jlab=(push[t] for t in ('MID','E','B','J','JLAB'))
        src=first_sources if k==1 else sources.step(k)
        rec=dict(step=k)
        p=push['particles']
        q_start=mesh.charge(src['START'])
        q_finish=mesh.charge(src['END'])
        scale,new_velocity=audit_sources(src,p,dt,q_start,q_finish,mesh,rec)
        if moment_audit is not None:
            rec['completed_owner_moments']=moment_audit.complete(mesh,src['END'],new_velocity)
        check(rec,'independent_source_epoch',q_start,all_q,scale,SOURCE_TOL)
        if old_velocity is not None:
            require(old_velocity.keys()==src['START'].keys(),'owner IDs after source changed before next deposit')
            expected=np.array([old_velocity[r['marker']] for r in p]).reshape(-1,3)
            observed=record_array(p,'v0')
            check(rec,'inlet_next_launch_velocity',observed,expected,maxabs(expected),SOURCE_TOL)
        launch=record_array(p,'x')
        ids=np.asarray([pp['leaf'] for pp in p],dtype=int)
        leaf,hat,grad=mesh.shape(launch,ids)
        old_field=mesh.old_b(old_m,guide)
        gathered_b=np.einsum('ij,ijk->ik',hat,mesh.node_samples(old_field)[leaf])
        velocities=record_array(p,'v0')
        q,pq,mass=(record_array(p,t,0) for t in ('q','charge','mass'))
        a=.5*dt*q/mass
        unodal=np.zeros((mesh.ns,3))
        unodal[mesh.free]=zm[:mesh.nv].reshape(-1,3)/np.sqrt(mesh.lump[mesh.free,None])
        phi=np.zeros(mesh.ns)
        phi[mesh.free]=zm[mesh.nv:]
        e=lift+np.einsum('ij,ijk->ik',hat,mesh.node_samples(unodal)[leaf])
        e+=np.einsum('ij,ijk->ik',mesh.node_samples(phi[:,None])[leaf,:,0],grad)
        vb=rotate(velocities+a[:,None]*e,a,gathered_b)
        shift=np.zeros_like(vb)
        if mode in ('relative','split'):
            drift,motive=mesh.old_drift(leaf,hat,mass*pq/q,velocities,old_field,wind)
            u=np.einsum('ij,ijk->ik',hat,mesh.node_samples(drift)[leaf])
            motional=np.einsum('ij,ijk->ik',hat,mesh.node_samples(motive)[leaf])
            shift=rotate(u+a[:,None]*motional,a,gathered_b)
        check(rec,'gather_B',record_array(p,'b'),gathered_b,maxabs(gathered_b),WIND_TOL)
        check(rec,'gather_E',record_array(p,'e'),e,maxabs(e),WIND_TOL)
        check(rec,'velocity',record_array(p,'v1'),2*vb-velocities,maxabs(velocities),WIND_TOL)
        check(rec,'relative_shift',record_array(p,'shift'),shift,maxabs(wind),WIND_TOL)

        def currents(v,current_gradient):
            return np.r_[np.column_stack([mesh.deposit(leaf,hat*(pq*v[:,d])[:,None])[mesh.free]
                                          /np.sqrt(mesh.lump[mesh.free]) for d in range(3)]).ravel(),
                         mesh.deposit(leaf,np.einsum('ijk,ik->ij',grad,pq[:,None]*current_gradient))[mesh.free]]
        physical=currents(vb,vb)
        used=currents(vb-shift,vb-shift if mode=='relative' else vb)
        j_scale=max(maxabs(physical),maxabs(used),maxabs(j),maxabs(jlab))
        check(rec,'current_lab',jlab,physical,j_scale,WIND_TOL)
        check(rec,'current_used',j,used,j_scale,WIND_TOL)

        free_lab,free_used=physical[mesh.nv:],used[mesh.nv:]
        omission=dt*(free_lab-free_used)
        total_omission+=omission
        qbar=(all_q+q_finish)/2
        _,charge_e=mesh.apply_mass(z1,lift)
        q_e=-charge_e/FOUR_PI
        raw=q_e[mesh.free]-qbar[mesh.free]
        delta=(q_finish-all_q)[mesh.free]
        defect=(old_delta+delta)/2-dt*free_used
        adjusted=raw+total_omission
        reaction=np.where(mesh.free,0.,q_e-qbar)
        for tag,wanted in dict(QFREE=q_finish[mesh.free],R=raw,T=adjusted,O=total_omission,DELTA=delta,
                               JG=free_used,JLABG=free_lab,DEFECT=defect,REACT=reaction).items():
            # Normalize independently rebuilt rows to physical gross
            # represented charge and current. Scalar root residuals
            # can nearly cancel even in a nonzero wind.
            check(rec,'signed_'+tag,logged[tag],wanted,
                  max(maxabs(wanted),j_scale if tag in ('JG','JLABG') else scale),WIND_TOL)
        m0,_=mesh.apply_mass(old_z)
        m1,_=mesh.apply_mass(z1)
        curl_vec=dt*mesh.curl.T@((b1+old_m)/2)
        curl_back=np.r_[curl_vec,np.zeros(mesh.nd-mesh.nv)]
        ampere=m1-m0-curl_back+FOUR_PI*dt*used
        faraday=b1-old_m+dt*mesh.curl@zm[:mesh.nv]
        mscale=max(maxabs(m0),maxabs(m1),FOUR_PI*dt*j_scale)
        check(rec,'ampere_scalar',ampere[mesh.nv:],np.zeros(len(free_used)),mscale,WIND_TOL)
        check(rec,'faraday',faraday,np.zeros(len(b1)),max(maxabs(old_m),maxabs(b1)),WIND_TOL)
        check(rec,'constraint',mesh.hdiv@zm[:mesh.nv],np.zeros(mesh.hdiv.shape[0]),
              maxabs(abs(mesh.hdiv)@abs(zm[:mesh.nv])),1e-11)
        check(rec,'charge_recurrence',raw-r_old,-defect-ampere[mesh.nv:]/FOUR_PI,scale,WIND_TOL)
        work_change=(float((z1+old_z)@(m1-m0))+float((b1+old_m)@(b1-old_m)))/(2*FOUR_PI)
        work_current=dt*float(zm@used)
        work_residual=float(zm@ampere+(b1+old_m)@faraday/2)/FOUR_PI
        check(rec,'field_work',work_change+work_current,work_residual,
              abs(work_change)+abs(work_current)+abs(work_residual),WIND_TOL)
        # Difference of squares uses the actual mover's endpoints. The
        # physical electric field includes the lift and never removes the
        # comoving shift. Thus field work, lift work and omitted current
        # work must add up to the kinetic change of the launched markers.
        observed=record_array(p,'v1')
        midpoint_velocity=(observed+velocities)/2
        represented_mass=mass*pq/q
        kinetic_terms=represented_mass*np.einsum('ij,ij->i',observed-velocities,midpoint_velocity)
        lift_work=dt*float(np.sum(pq*(midpoint_velocity@lift)))
        shift_work=dt*float(zm@(physical-used))
        delta_kinetic=float(np.sum(kinetic_terms,dtype=np.longdouble))
        gross_work=dt*float(np.sum(abs(pq)*np.einsum('ij,ij->i',abs(midpoint_velocity),abs(e))))
        kinetic_rounding=128*(EPS/2)*float(np.sum(
            represented_mass*np.einsum('ij,ij->i',observed,observed)
            +represented_mass*np.einsum('ij,ij->i',velocities,velocities)))
        work_scale=abs(delta_kinetic)+abs(work_current)+abs(lift_work)+abs(shift_work)+gross_work
        defect_kinetic=abs(delta_kinetic-work_current-lift_work-shift_work)
        rec.update(particle_work=defect_kinetic,particle_work_scale=work_scale,
                   particle_work_storage_enclosure=kinetic_rounding)
        if defect_kinetic>WIND_TOL*work_scale+kinetic_rounding:
            rec.setdefault('failed',[]).append('particle_work')
        if project:
            # Independently rebuild the reduced predictor and its RHS
            # using the same launch data as the reported midpoint. The
            # base current omits the response to the perturbation field.
            vbase=rotate(velocities+a[:,None]*lift,a,gathered_b)
            j0=currents(vbase-shift,vbase-shift if mode=='relative' else vbase)
            s=.5*dt
            curl0=np.r_[mesh.curl.T@old_m,np.zeros(mesh.nd-mesh.nv)]
            curl2=np.r_[mesh.curl.T@(mesh.curl@zm[:mesh.nv]),np.zeros(mesh.nd-mesh.nv)]
            midmass,_=mesh.apply_mass(zm)
            force=m0+s*curl0-FOUR_PI*s*j0
            reduced=midmass-m0-s*curl0+s*s*curl2+FOUR_PI*s*used
            true,info=mesh.project(reduced)
            reference,ref_info=mesh.project(force)
            mag=float(np.linalg.norm(true/np.sqrt(mesh.md)))
            factor=float(np.linalg.norm(reference/np.sqrt(mesh.md)))
            relative=mag/factor if factor else None
            rec['vector_projection_diagnostic']=dict(info,scaled_norm=mag,
                    scaled_rhs=factor,relative=relative,
                    rhs_projection_normal_residual=ref_info['constraint_normal_residual'])
            projection_scale=float(np.linalg.norm(abs(mesh.hdiv)@abs(reduced[:mesh.nv])))
            rhs_projection_scale=float(np.linalg.norm(abs(mesh.hdiv)@abs(force[:mesh.nv])))
            rec['vector_projection_diagnostic']['normal_bound_fraction']=(
                info['constraint_normal_residual']/(1e-11*projection_scale) if projection_scale else 0.)
            rec['vector_projection_diagnostic']['rhs_normal_bound_fraction']=(
                ref_info['constraint_normal_residual']/(1e-11*rhs_projection_scale) if rhs_projection_scale else 0.)
            if enclosure is not None:
                conditions=(relative is not None and relative<=1e-10 and
                            rec['vector_projection_diagnostic']['normal_bound_fraction']<=1 and
                            rec['vector_projection_diagnostic']['rhs_normal_bound_fraction']<=1 and
                            info['method']=='unshifted-sparse-lu')
                if not conditions:
                    rec.setdefault('failed',[]).append('projected_midpoint')
        if enclosure is not None:
            q_scale=mesh.charge(src['END'],absolute=True)
            _,e_scale=mesh.apply_mass(z1,lift,absolute=True)
            # Each master is accumulated through corner stencils. The
            # maximum leaf census bounds the deposits feeding one
            # master. The extra terms account for linear algebra,
            # old-B reconstruction and each of the 15 drift sweeps.
            max_local=int(np.max(np.bincount(leaf,minlength=mesh.nc),initial=0))
            operations=2048+128*max_local
            arithmetic=operations*(EPS/2)/(1-operations*(EPS/2))
            speed_scale=abs(vb)+abs(shift)+abs(a[:,None]*e)
            local_abs=mesh.deposit(leaf,np.einsum('ijk,ik->ij',abs(grad),abs(pq[:,None])*speed_scale))[mesh.free]
            omission_bound+=dt*(arithmetic*local_abs+abs(logged['JG']-free_used)+
                                 abs(logged['JLABG']-free_lab))
            omission_bound+=EPS*abs(total_omission)
            rho_scale=(previous_q_scale+q_scale)/2
            raw_bound=arithmetic*(e_scale[mesh.free]/FOUR_PI+rho_scale[mesh.free])+abs(logged['R']-raw)
            total_bound=omission_bound+abs(logged['O']-total_omission)
            for tag,arr in dict(R=raw,T=adjusted,O=total_omission,R_abserr=raw_bound,O_abserr=total_bound).items():
                enclosures[tag].append(arr.copy())
            previous_q_scale=q_scale
        r_old,all_q,old_delta,old_z,old_m,old_velocity=raw,q_finish,delta,z1,b1,new_velocity
        records.append(rec)
        if follow:
            print(f'Independent wind audit closed push {k}/{steps}',file=sys.stderr,flush=True)
        if checkpoint is not None and k==checkpoint[0]:
            path=checkpoint[1]
            report=wind_packet(records,mesh,side,(chart,loaded,ledger,*paths),
                               (path.with_suffix('.npz'),enclosures,config,dt,ranks),True)
            with path.with_suffix('.json').open('x') as receipt:
                json.dump(report,receipt,indent=2,allow_nan=False)
    require(len(records)==steps,'incomplete field window')
    if not closed_prefix:
        require(not any(sources.get_next),'extra source pushes beyond field history')
        require(next(ledgers,None) is None,'extra root-ledger steps beyond field history')
    certificate=(enclosure,enclosures,config,dt,ranks) if enclosure is not None else None
    return wind_packet(records,mesh,side,(chart,loaded,ledger,*paths),certificate,closed_prefix)


def wind_packet(records,mesh,side,files,certificate,closed_prefix):
    """Write an enclosure for only the frames covered by this audit."""
    chart,loaded,ledger,*paths=files
    state='FAIL' if any(r.get('failed') for r in records) else 'PASS'
    raw_hashes={chart.name:file_hash(chart)}
    byte_counts={}
    if closed_prefix:
        # Source tags precede the step number. A later START normally
        # seals the rank frame, but an empty rank may first write an
        # arrival or END. Find the earliest actual next frame boundary.
        following=str(len(records)+1).encode('ascii')
        boundaries=[(loaded,(b'\nSTEP '+following+b' ',)),
                    (ledger,(b'\nSTEP '+following+b'\n',))]
        tags=[tag.encode('ascii') for tag in (*INVENTORY_KEYS,*EVENT_KEYS)]
        boundaries.extend((path,tuple(b'\n'+tag+b' '+following+b' ' for tag in tags))
                          for path in paths)
        for path,markers in boundaries:
            raw_hashes[path.name],byte_counts[path.name]=prefix_identity(path,markers)
    else:
        raw_hashes.update({p.name:file_hash(p) for p in (loaded,ledger,*paths)})
    report=dict(status=state,scope='wind prefix independent row and source audit',
                physical_side=side,qualification='SKIPPED',missing='full supplied decision window',
                curl_export_check=mesh.curl_error,free_rows=int(mesh.free.sum()),steps=records,
                raw_hashes=raw_hashes)
    if closed_prefix:
        report['raw_prefix_bytes']=byte_counts
    if certificate is not None and state=='PASS':
        enclosure,enclosures,config,dt,ranks=certificate
        provenance=dict(config,physical_side=side,numerical_scope='fixed-amr-wind',correction='OFF',
                        current='relative',gamma=.5,coarse_count=mesh.coarse_count,ranks=ranks,dt=dt,
                        verifier_sha256=file_hash(Path(__file__)),raw_hashes=raw_hashes)
        if closed_prefix:
            provenance['raw_prefix_bytes']=byte_counts
        arrays=dict(enclosures,xyz=mesh.xyz[mesh.free],volume=mesh.lump[mesh.free],
                    push=np.arange(1,len(records)+1,dtype=int),provenance=np.array(json.dumps(provenance)),
                    supplied=physical_supply(records,dt),scheduled=np.ones(len(records),bool))
        with enclosure.open('xb') as out:
            np.savez_compressed(out,**arrays)
        report.update(enclosure=str(enclosure),enclosure_sha256=file_hash(enclosure),
                      coverage='signed-linked-wind-per-push')
    elif certificate is None:
        report['missing']='certified projected true residual and full supplied window'
    return report


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run',type=Path)
    parser.add_argument('--coarse-count',type=int,default=16)
    parser.add_argument('--steps',type=int,default=2)
    parser.add_argument('--side',type=int,default=4)
    parser.add_argument('--project',action='store_true')
    parser.add_argument('--write-enclosure',type=Path)
    parser.add_argument('--owner-moments',action='store_true',
                        help='reduce completed physical owners and their independently checked velocities')
    parser.add_argument('--closed-prefix',action='store_true',
                        help='certify a prefix sealed by later frames from the same declared run')
    parser.add_argument('--checkpoint',nargs=2,metavar=('PUSH','PATH'),
                        help='write an additional sealed JSON and NPZ window')
    parser.add_argument('--follow',action='store_true',
                        help='stream already closed pushes while the named launch runs')
    args=parser.parse_args()
    try:
        checkpoint=(int(args.checkpoint[0]),Path(args.checkpoint[1])) if args.checkpoint else None
        if checkpoint is not None:
            require(args.follow and args.write_enclosure is not None and 0<checkpoint[0]<args.steps,
                    'checkpoint needs a longer numbered trajectory in follow mode')
        result=score(args.run,args.coarse_count,args.steps,args.project or args.write_enclosure is not None,
                     args.side,args.write_enclosure,args.follow,args.owner_moments,args.closed_prefix,
                     checkpoint)
    except OSError as error:
        result=dict(status='SKIPPED',reason=str(error))
    except (ValueError,KeyError,ArithmeticError,np.linalg.LinAlgError) as error:
        result=dict(status='ERROR',reason=str(error))
    print(json.dumps(result,indent=2,allow_nan=False))
    return {'PASS':0,'SKIPPED':0,'FAIL':1,'ERROR':2}[result['status']]


if __name__=='__main__':
    raise SystemExit(main())
