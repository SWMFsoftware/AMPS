"""Score receipts and common physical regions of the fixed-AMR lunar pilots."""

import argparse
import json
from pathlib import Path

import numpy as np


N0 = 35.3987853357466
H = .125
MARKER_WEIGHT = N0*H**3/8
GUIDE_CODE = 1.5e-9*108432391.293784
SPEED_KM_S = 3000.


def require(condition, message):
    if not condition:
        raise ValueError(message)


def records(log, key):
    rows = [row.split()[1:] for row in log.splitlines() if row.startswith(key+" ")]
    return rows


def fields(path, step, scale, fine_population):
    raw = np.concatenate([np.loadtxt(path/f"cells-{step}-r{rank}.tsv", ndmin=2)
                          for rank in range(4)])
    ijk = np.lexsort((raw[:,2],raw[:,1],raw[:,0]))
    raw = raw[ijk]
    centres, width = raw[:,:3], raw[:,25]
    coarse = .25*(np.indices((16*scale,)*3).reshape(3,-1).T+.5)-2*scale
    fine = H*(np.indices((16,)*3).reshape(3,-1).T+.5)-1
    coarse = coarse[np.max(abs(coarse),axis=1)>=1.]
    expected = np.r_[np.c_[coarse,np.full(len(coarse),.25)],np.c_[fine,np.full(len(fine),H)]]
    sorted_expected = expected[np.lexsort((expected[:,2],expected[:,1],expected[:,0]))]
    require(raw.shape==(len(expected),26) and np.isfinite(raw).all(), "invalid leaf census")
    require(np.array_equal(raw[:,[0,1,2,25]],sorted_expected), "physical mesh mismatch")
    if fine_population:
        require(np.allclose(raw[:,[3,11]],MARKER_WEIGHT*raw[:,[10,18]],rtol=2e-13,atol=0.),
                "represented marker weight changed")
    return centres,width,raw


def statistics(raw,width,mask):
    require(np.any(mask), "empty geometric probe region")
    selected = raw[mask]
    vol = width[mask]**3
    magnetic = selected[:,19:22]*1.5/GUIDE_CODE - np.array([0.,1.5,0.])
    mass = selected[:,[3,11]].sum(axis=0)
    moments = np.stack((selected[:,4:7].sum(axis=0),selected[:,12:15].sum(axis=0)))
    with np.errstate(invalid="ignore",divide="ignore"):
        velocity = np.divide(moments[:,0],mass,out=np.zeros(2),where=mass>0)
        means = np.divide(moments,mass[:,None],out=np.zeros((2,3)),where=mass[:,None]>0)
        mass_second = [selected[:,[7,8,9]].sum(),selected[:,[15,16,17]].sum()]
        velocity_variance = np.divide(mass_second,mass,out=np.zeros(2),where=mass>0) - np.sum(means**2,axis=1)
    # Both charge signs use Gaussian NORM velocities. Report temperatures
    # as the one-axis variance relative to the initial thermal loading.
    density = mass/(N0*vol.sum())
    sigma = np.array([.0296727031,.007418175775])
    return dict(magnetic_rms_nt=float(np.sqrt(np.average(np.sum(magnetic**2,axis=1),weights=vol))),
                density_e_i=density.tolist(),
                speed_e_i_km_s=(velocity*SPEED_KM_S).tolist(),
                temperature_ratio_e_i=(velocity_variance/(3*sigma**2)).tolist(),
                markers_e_i=selected[:,[10,18]].sum(axis=0).astype(int).tolist())


def summarize(x,width,raw):
    radial = np.linalg.norm(x[:,1:],axis=1)
    regions = dict(upstream=(x[:,0]>.625)&(x[:,0]<1.)&(radial<.375),
                   wake=(x[:,0]<-.625)&(x[:,0]>-1.)&(radial<.375),
                   flank=(abs(x[:,0])<.75)&(radial>.625)&(radial<.875))
    return {key:statistics(raw,width,mask) for key,mask in regions.items()}


def case(path, steps, boundary):
    log_name=path/"run.log"
    if not log_name.is_file():
        return dict(status="QUEUED")
    log = log_name.read_text(errors="replace")
    method = "WIND_NATIVE_AMR_SOLVE" if path.name.startswith("native") else "WIND_NODAL_SOLVE"
    rows = records(log,method)
    exit_file = path/"exit.status"
    if not exit_file.is_file():
        return dict(status="RUNNING", completed_steps=max((int(r[0]) for r in rows),default=0))
    if exit_file.read_text().strip()!="0":
        return dict(status="ERROR", process_exit=exit_file.read_text().strip(), completed_steps=len(rows))
    try:
        a = np.asarray(rows,dtype=float)
        require(a.shape==(steps,11 if method=="WIND_NATIVE_AMR_SOLVE" else 6) and
                np.isfinite(a).all() and np.array_equal(a[:,0],np.arange(1,steps+1)), "invalid solver receipt")
        require(a[:,1].max()<=1e-10 and abs(a[:,3:5]).max()<=2e-11, "solver residual or work gate")
        scale = int(path.name[-1]) if boundary else 1
        stages = (0,10,steps) if boundary else (0,steps)
        snapshots = [fields(path,step,scale,not boundary) for step in stages]
        results = {step:summarize(*data) for step,data in zip(stages,snapshots)}
        result = dict(status="PASS",completed_steps=steps,seconds=.1*steps,
                      max_field_residual=float(a[:,1].max()), snapshots=results)
        if path.name.endswith("mixed-body"):
            hits = np.asarray(records(log,"WIND_SPHERE_STEP"),dtype=float)
            require(hits.shape==(steps+1,6) and np.isfinite(hits).all() and
                    np.array_equal(hits[:,0],np.arange(steps+1)), "incomplete absorption receipt")
            require(np.all(np.diff(hits[:,1:3],axis=0)>=0), "absorbed counts decreased")
            require(np.allclose(hits[:,3:5],hits[:,1:3]*[-MARKER_WEIGHT,MARKER_WEIGHT],
                                atol=0,rtol=2e-13), "represented charge disagrees with hit counts")
            gross = abs(hits[:,3:5]).sum(axis=1)
            mismatch = abs(hits[:,5]-hits[:,3:5].sum(axis=1))
            require(np.all(mismatch <= 130*np.finfo(float).eps*gross), "retained charge mismatch")
            inside = np.asarray(records(log,"WIND_SPHERE_ANALYTIC_INTERIOR"),dtype=int)
            require(np.array_equal(inside,[[0,0,0],[steps,0,0]]), "analytic interior contains markers")
            result.update(absorbed_e_i=hits[-1,1:3].astype(int).tolist(),
                          retained_charge=float(hits[-1,5]), maximum_charge_mismatch=float(max(mismatch)))
        # These rows are used for the initial-state common-volume match.
        return result,snapshots[0]
    except (OSError,ValueError,IndexError) as exc:
        return dict(status="FAIL" if isinstance(exc,ValueError) else "ERROR",message=str(exc))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=["absorber","boundary"])
    parser.add_argument("campaign",type=Path)
    parser.add_argument("--steps",type=int)
    args=parser.parse_args()
    boundary=args.mode=="boundary"
    horizon=args.steps or (20 if boundary else 1000)
    arms=["box-1","box-2"] if boundary else ["mixed-body","mixed-wind"]
    scores={}
    initial={}
    for method in ("native","nodal"):
        for arm in arms:
            name=method+"-"+arm
            score=case(args.campaign/name,horizon,boundary)
            if isinstance(score,tuple):
                scores[name],initial[name]=score
            else:
                scores[name]=score
    box_qualification={}
    if boundary:
        for method in ("native","nodal"):
            small,large=method+"-box-1",method+"-box-2"
            if small not in initial or large not in initial:
                continue
            xs,_,state=initial[small]
            xb,_,outer=initial[large]
            common=outer[np.max(abs(xb),axis=1)<2.]
            require(np.array_equal(xs,common[:,:3]),"common volume grid mismatch")
            np.testing.assert_allclose(state,common,atol=2e-12,rtol=2e-12)
            diff={}
            final=scores[large]["snapshots"][horizon]
            for region,stats in scores[small]["snapshots"][horizon].items():
                diff[region]={key:(np.asarray(final[region][key])-value).tolist()
                              for key,value in stats.items()}
            box_qualification[method]=dict(common_launch="PASS",common_cells=len(state),
                    max_launch_diff=float(abs(state-common).max()),final_large_minus_small=diff)
    print(json.dumps(dict(cases=scores,box_comparisons=box_qualification), indent=2,allow_nan=False))
    raise SystemExit(any(s["status"] in ("ERROR","FAIL") for s in scores.values()))


if __name__=="__main__":
    main()
