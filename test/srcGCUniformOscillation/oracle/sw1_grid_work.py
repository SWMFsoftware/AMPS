"""Resolve signed SW-1 parallel-temperature transfer over the whole periodic mesh."""
import argparse
import json
import math
from pathlib import Path

import numpy as np

from application_screen import read_packet, write_json
from sw1_intrinsic import score as score_intrinsic

NAMES = ("uniform", "curl_null", "longitudinal", "transverse")


class PeriodicProjection:
    """FFT layout is z,y,x with corner x fastest. Vector components are x,y,z."""

    def __init__(self, shape, h):
        n = np.array(shape)
        kz, ky, kx = np.meshgrid(*(np.rint(np.fft.fftfreq(i)*i).astype(int) for i in n[::-1]),
                                  indexing="ij")
        index = np.stack((kx,ky,kz),axis=-1)
        angle = np.pi*index/n
        c = np.cos(angle)
        # cos(pi/2) is exactly zero on this mesh; rounding it before the
        # tests would misclassify Nyquist edges as invertible.
        nyquist = 2*np.abs(index)==n
        c[nyquist]=0.
        self.d=2/h*np.sin(angle)*np.roll(c,1,axis=-1)*np.roll(c,-1,axis=-1)
        self.mean=np.all(index==0,axis=-1)
        self.null=nyquist.sum(axis=-1)>=2
        self.regular=~(self.mean|self.null)
        self.inv=np.zeros(self.mean.shape)
        self.inv[self.regular]=1/np.sum(self.d[self.regular]**2,axis=-1)
        # A=div maps a corner field into the cell at i+1/2. Both arrays
        # are indexed by i on disk; the raw transform thus needs this phase.
        self.center_phase=np.exp(1j*angle.sum(axis=-1))
        s=np.prod(c*c,axis=-1)
        self.gain=2*s-s*s

    def split(self,e):
        """Hermitian projectors after common lattice alignment, including exact kernel."""
        longitudinal=self.d*(np.sum(self.d*e,axis=-1)*self.inv)[...,None]
        return dict(zip(NAMES,(self.mean[...,None]*e,self.null[...,None]*e,longitudinal,
                                self.regular[...,None]*e-longitudinal)))

    def charge_field(self,rho):
        """Minimum-norm corner field satisfying the range part of div_h E=4*pi*rho."""
        coeff=-1j*np.conj(self.center_phase)*self.inv*(4*np.pi*rho)
        return self.d*coeff[...,None]


def transform(a):
    return np.fft.fftn(a,axes=(0,1,2))


def require_close(a,b,scale,label):
    if not np.isfinite(a) or not np.isfinite(b) or abs(a-b)>4096*np.finfo(float).eps*scale:
        raise ValueError(f"{label}: {a} versus {b} at absolute scale {scale}")


def analyze(path):
    receipt=json.loads((path/"run_manifest.json").read_text())
    _, config=read_packet(path/"predictions.json",receipt["case"])
    if receipt.get("diagnostics",{}).get("AMPS_SCREEN_WORK_GRID")!="1":
        raise ValueError("no grid-work request in receipt")
    intrinsic=score_intrinsic(path)
    lines=(path/"stdout.log").read_text().splitlines()
    setup, = [np.array(s.split()[1:],float) for s in lines if s.startswith("APP_SETUP ")]
    shape=tuple(setup[:3].astype(int)); size=math.prod(shape)
    h,dt=setup[5:7]
    last=intrinsic["last_completed_step"]
    pop = [float(s.split()[3]) for s in lines if s.startswith("SW1_INTRINSIC ")]
    direct={int(a[1]):np.array(a[2:],float) for a in map(str.split,lines)
            if a and a[0]=="SW1_PARALLEL_WORK"}
    fp=path/"sw1-work-grid.bin"
    with fp.open("rb") as f:
        marker=f.read(4)
    order={b'\x04\x03\x02\x01':'<',b'\x01\x02\x03\x04':'>'}.get(marker)
    if order is None or fp.stat().st_size!=4+(last+1)*size*13*8:
        raise ValueError("invalid grid header, partial frame, or wrong frame count")
    rows=np.memmap(fp,dtype=order+"f8",mode="r",offset=4,shape=(last+1,*shape[::-1],13))
    if not np.all(np.isfinite(rows[0])) or np.any(rows[0,...,:6]):
        raise ValueError("invalid initial witness")
    op=PeriodicProjection(shape,h)
    filtered=receipt.get("filter")=="full-periodic"
    gain=op.gain[...,None] if filtered else 1.
    initial=intrinsic["temperatures"][0]["intrinsic"]
    history=[]
    for n in range(1,last+1):
        r=rows[n]
        if not np.all(np.isfinite(r)):
            raise ValueError(f"nonfinite grid at step {n}")
        mid=(intrinsic["temperatures"][n]["mean_v_parallel"]+intrinsic["temperatures"][n-1]["mean_v_parallel"])/2
        current=r[...,3:6]-mid*r[...,:3]
        effort=transform(r[...,6:9])
        parts=op.split(effort)
        # Parseval for the unnormalized forward FFT: one 1/N. Currents
        # here carry physical particle weights. No extra cell volume.
        test=np.conj(transform(current))*gain
        def work(field):
            return float((test*field).real.sum()*2*dt/(pop[n]*size))
        contribution={key:work(val) for key,val in parts.items()}
        # Compare to the independent direct particle impulse and thermal
        # work. A planted missing F remains visible even if the four FFT
        # projectors add to identity.
        impulse=float((np.conj(transform(r[...,:3]))*gain*effort).real.sum()*dt/size)
        require_close(impulse,direct[n][1],setup[12]*pop[n]*setup[15]+abs(impulse),"force impulse")
        thermal=intrinsic["temperatures"][n]["temperature_change_by_force"]["fluctuating_parallel_electric"]
        scale=initial+2*dt*np.sum(np.abs(test*effort))/(size*pop[n])
        require_close(sum(contribution.values()),thermal,scale,"particle versus grid work")
        # Split E_L on the TWO successive integer-time states. Each rho
        # column already averages its bracketing committed half-levels.
        # Account explicitly for rounding in the stored midpoint E.
        rho=transform((r[...,12]+rows[n-1,...,12])/2)
        charge=op.charge_field(rho)
        midpoint_end=transform((r[...,9:12]+rows[n-1,...,9:12])/2)
        endpoint_long=op.split(midpoint_end)["longitudinal"]
        gauss=dict(charge_supported=work(charge),defect=work(endpoint_long-charge),
                   midpoint_storage=work(parts["longitudinal"]-endpoint_long))
        require_close(sum(gauss.values()),contribution["longitudinal"],scale+sum(map(abs,gauss.values())),"Gauss components")
        if filtered:
            gauss["smoothed_charge_supported"]=work(charge*gain)
            gauss["smoothed_charge_defect"]=work(endpoint_long-charge*gain)
        history.append(dict(step=n,temperature_work=contribution,longitudinal_work=gauss))
    return dict(status="PASS",runtime_status=intrinsic["runtime_status"],initial_temperature=initial,
                filter=receipt.get("filter","off"),steps=history,case=config["frame"],
                null_mode_count=int(op.null.sum()),regular_mode_count=int(op.regular.sum()))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory",type=Path)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    try:
        result=analyze(args.directory)
    except (ValueError,KeyError,OSError,IndexError) as exc:
        result=dict(status="ERROR",reason=str(exc))
    write_json(args.out,result)
    raise SystemExit(int(result["status"]!="PASS"))
