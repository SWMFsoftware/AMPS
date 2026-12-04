"""Two-push, per-species Gauss ledger on the periodic NORM SW-1 mesh."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from application_screen import read_packet, write_json
from sw1_grid_work import PeriodicProjection, transform


def div(field,h):
    """Corner to centre divergence: positive-face minus negative-face flux / h."""
    total=np.zeros(field.shape[:-1],dtype=field.dtype)
    for d in range(3):
        f=field[...,d]
        for a in ((d+1)%3,(d+2)%3):
            f=(f+np.roll(f,-1,axis=2-a))/2
        total+=(np.roll(f,-1,axis=2-d)-f)/h
    return total


def amplitude(x):
    return float(np.max(np.abs(x)))


def scalar_product(a,b):
    return float(np.sum(a*b,dtype=np.longdouble))


def analyze(path):
    manifest=json.loads((path/"run_manifest.json").read_text())
    _,cfg=read_packet(path/"predictions.json",manifest["case"])
    intrinsic=json.loads((path/"intrinsic.json").read_text())
    if intrinsic.get("diagnostic_status")!="PASS":
        raise ValueError("requires independent completed-step intrinsic audit")
    lines=(path/"stdout.log").read_text().splitlines()
    setup,=[np.array(s.split()[1:],float) for s in lines if s.startswith("APP_SETUP ")]
    nx,ny,nz=map(int,setup[:3]); size=nx*ny*nz
    h,dt,n0,b0=setup[5:9]
    last=intrinsic["last_completed_step"]
    if last<2:
        raise ValueError("fewer than two completed pushes")
    fp=path/"sw1-continuity.bin"
    with fp.open("rb") as stream:
        header=stream.read(12)
    order={b'\x04\x03\x02\x01':'<',b'\x01\x02\x03\x04':'>'}.get(header[:4])
    if not order or tuple(np.frombuffer(header,order+"u4")[1:])!=(1,24):
        raise ValueError("unrecognized continuity grid layout")
    shape=(last+1,nz,ny,nx)
    if fp.stat().st_size!=12+math.prod(shape)*24*8:
        raise ValueError("incomplete continuity history")
    rows=np.memmap(fp,dtype=order+"f8",mode="r",offset=12,shape=(*shape,24))
    force=np.memmap(path/"sw1-work-grid.bin",dtype=order+"f8",mode="r",offset=4,shape=(*shape,13))
    op=PeriodicProjection((nx,ny,nz),h)
    filtered=manifest.get("filter")=="full-periodic"
    def visible(vector):
        if not filtered:
            return vector
        return np.fft.ifftn(transform(vector)*op.gain[...,None],axes=(0,1,2)).real

    # Predeclared absolute scales include the species charge density even
    # when the total is zero, and both extensive species current scales.
    # 8192 eps covers local double deposition/assembly and MPI sums on
    # this mesh (16 markers per species per cell), plus differentiation.
    unit=8192*np.finfo(float).eps
    density=n0*abs(setup[10])
    weights={int(v[1]):float(v[3]) for v in map(str.split,lines) if v and v[0]=="SW1_INTRINSIC"}
    initial_T=intrinsic["temperatures"][0]["intrinsic"]
    # Count coordinates adjacent to a physical wrap. The four groups are
    # disjoint: interior, face only, edge only and box corner. Reporting them
    # separately catches a one-axis folding fix that misses simultaneous wraps.
    zz,yy,xx=np.ogrid[:nz,:ny,:nx]
    wrap_count=((xx==0)|(xx==nx-1)).astype(int)+((yy==0)|(yy==ny-1))+((zz==0)|(zz==nz-1))
    groups={name:wrap_count==index for index,name in enumerate(("interior","face","edge","corner"))}
    history=[]
    failures=[]
    def check(label,error,bound):
        if not math.isfinite(error) or error>bound:
            failures.append(dict(step=n,check=label,error=error,bound=bound))
    for n in range(last+1):
        r=rows[n]
        if not np.all(np.isfinite(r)):
            raise ValueError(f"non-finite frame {n}")
        charge_difference=r[...,0]+r[...,1]-r[...,23]
        charge_error=amplitude(charge_difference)
        check("species versus production charge",charge_error,unit*(density+amplitude(r[...,:2])))
        if n==0:
            continue
        je,ji,jm,j=[r[...,d:d+3] for d in (2,5,8,11)]
        current_error=amplitude(je+ji+jm-j)
        jscale=density*(setup[15]+abs(setup[14]))+sum(amplitude(a) for a in (je,ji,jm,j))
        check("particle versus assembled current",current_error,unit*jscale)
        curl_div=amplitude(div(jm,h))
        check("divergence of magnetization curl",curl_div,unit*jscale/h)
        entry=dict(step=n,charge_max_error=charge_error,current_max_error=current_error,
                   magnetization_divergence_max=curl_div)
        entry["charge_max_error_by_region"]={name:amplitude(charge_difference[mask])
                                             for name,mask in groups.items() if np.any(mask)}
        history.append(entry)
        # The initial fixture uses q0 as its startup centred charge. At
        # later steps the two successive field states each average their
        # bracketing half-level charges. Midpoint interpolation gives 1:2:1.
        p=rows[n-1]
        z=rows[max(n-2,0)]
        centered=(r[...,:2].sum(axis=-1)+2*p[...,:2].sum(axis=-1)+z[...,:2].sum(axis=-1))/4
        gain=op.gain[...,None] if filtered else 1.
        charge_field=op.charge_field(transform(centered))
        moments=intrinsic["temperatures"]
        mean=(moments[n]["mean_v_parallel"]+moments[n-1]["mean_v_parallel"])/2
        effort=force[n,...,3:6]-mean*force[n,...,:3]
        charge_work=2*dt*np.real(np.conj(transform(effort))*gain*charge_field).sum()/(weights[n]*size)
        entry["independent_charge_work_over_T0"]=float(charge_work/initial_T)
        if n==1:
            continue
        # rho_s[n] samples the committed particles at X^(n+1/2).
        # The change between two integer-time centred charges uses TWO
        # pushes; J is the solve paired to transition n-1 -> n.
        jev,jiv=visible(je+jm),visible(ji)
        de=(r[...,0]-z[...,0])/2+dt*div(jev,h)
        di=(r[...,1]-z[...,1])/2+dt*div(jiv,h)
        R=div(r[...,20:23],h)-2*np.pi*(r[...,23]+p[...,23])
        prev=div(p[...,20:23],h)-2*np.pi*(p[...,23]+z[...,23])
        # theta=1/2, E_conv=1. Store both terms with their physical sign.
        # Extended precision for the two subtractions isolates the two
        # field-buffer roundings from the much larger field increments.
        delta=r[...,20:23].astype(np.longdouble)-p[...,20:23]
        storage=div(delta-2*r[...,14:17].astype(np.longdouble),h)
        solver=-2*div(r[...,17:20],h)
        defect=de+di
        mismatch=R-prev+4*np.pi*defect-solver-storage
        err=amplitude(mismatch)
        scale=4*np.pi*(density+dt*jscale/h)+(b0+amplitude(r[...,20:23]))/h
        check("Gauss identity with production charge",err,unit*scale)
        # Report a second identity on the independently scattered physical
        # charge. This diagnoses whether charge aggregation or the field
        # step causes the mismatch, without changing the production check.
        discrepancy=lambda a:a[...,23]-a[...,:2].sum(axis=-1)
        corrected=mismatch+2*np.pi*(discrepancy(r)-discrepancy(z))
        physical_error=amplitude(corrected)
        check("Gauss identity with independent charge",physical_error,unit*scale)
        entry["ledger_independent_charge_error"]=physical_error
        # Offline minimum-norm delta J: div delta J = -D_range/dt.
        # Its signed work is the energy payment that an actual conserving
        # field/particle implementation would have to book. The periodic
        # range excludes both the uniform and checkerboard-null charges.
        dJ=np.fft.ifftn(op.charge_field(transform(-defect/(4*np.pi*dt))),axes=(0,1,2)).real
        dhat=transform(defect)
        outside=np.fft.ifftn(dhat*~op.regular).real
        if amplitude(defect+dt*div(dJ,h)-outside)>unit*scale:
            raise ValueError(f"minimum-norm diagnostic failed at step {n}")
        # Integral of delta J vanishes, so the uniform E0 work is zero.
        entry.update(electron_continuity_max=amplitude(de),ion_continuity_max=amplitude(di),
                     charge_null_max=amplitude(outside),gauss_change_max=amplitude(R-prev),
                     storage_div_max=amplitude(storage),solver_div_max=amplitude(solver),
                     ledger_max_error=err,ledger_bound=unit*scale,
                     offline_added_work=dt*h**3*scalar_product(dJ,force[n,...,6:9]))
    return dict(status="FAIL" if failures else "PASS",failures=failures,frame=cfg["frame"],filtered=filtered,history=history,
                runtime_status=intrinsic["runtime_status"])


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("directory",type=Path)
    cli.add_argument("--out",type=Path,required=True)
    args=cli.parse_args()
    try:
        result=analyze(args.directory)
    except (ValueError,KeyError,OSError,IndexError) as exc:
        result=dict(status="ERROR",reason=str(exc))
    write_json(args.out,result)
    raise SystemExit(int(result["status"]!="PASS"))
