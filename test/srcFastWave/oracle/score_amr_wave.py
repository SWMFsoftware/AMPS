#!/usr/bin/env python3
"""Check transactions and compare the AMR wave with its independent reference.

Short histories are development controls. A formal verdict additionally
needs the frozen finite-amplitude, residual and observer budgets of the
proposal. Every run retains the probe histories for that later comparison.
"""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.signal import hilbert

from amr_nodal import linear_history, slab_control, slab_history, startup_moments, uniform_control
from score_analytic_wave import continuum, metrics
from amr_packet import packet_observations, planted_control


def history_path(path):
    combined = path.with_name("fw-amr.jsonl")
    return combined if combined.is_file() else path


def read_log(path,prefix=None):
    meta, rows = [], []
    with history_path(path).open() as log:
        for line in log:
            if line.startswith("FW_AMR_RUN "):
                meta.append(json.loads(line.split(" ", 1)[1]))
            if line.startswith("FW_AMR "):
                rows.append(json.loads(line.split(" ", 1)[1]))
                if prefix is not None and rows[-1]["step"]==prefix:
                    break
    if len(meta)==1 and prefix is not None and 0<prefix<=meta[0]["steps"]:
        meta[0] = dict(meta[0],requested_steps=meta[0]["steps"],steps=prefix)
    if len(meta) != 1 or [r["step"] for r in rows] != list(range(meta[0]["steps"]+1)):
        raise ValueError("incomplete or duplicate AMR receipt/history")
    for row in rows:
        if any(not np.all(np.isfinite(value)) for value in row.values()):
            raise ValueError("nonfinite AMR diagnostic")
    if np.asarray([r["probes"] for r in rows]).shape != (len(rows),len(meta[0]["probes"]),6):
        raise ValueError("unexpected field-channel or probe count")
    return meta[0], rows


def complex_history(history):
    # Positive time frequencies from Hilbert have the opposite sign to
    # exp(i k x - i omega t). Keep the transform fixed and linear across
    # AMPS and reference, with the same sampling and whole record.
    return hilbert(history, axis=0).conj()



def probe_windows(meta):
    """Full box and period windows, or the fixed first-arrival slab windows."""
    n = meta["steps"]
    per = meta["per"]
    if not meta["packet"]:
        yield "full",0,n+1,slice(None)
        for begin in range(0,n-per+1,per):
            yield f"period {begin//per+1}",begin,begin+per+1,slice(None)
        return
    group_speed = 1. if meta["vacuum"] else .152978
    for p, names in enumerate((("incident",256,"entrance",512),
                                ("inside",512,"exit",768),
                                ("downstream",896,"wrap",896))):
        for name, centre in zip(names[::2],names[1::2]):
            begin = int(np.ceil((centre-160)/(group_speed*meta["dt"])))
            end = int(np.floor((centre+160)/(group_speed*meta["dt"])))+1
            if end<=n+1:
                yield name,begin,end,slice(p,p+1)

def direction_fit(trace, template, impedance, mask):
    """Fit forward/backward B to signed E/B templates on a shared window."""
    # A pair of columns differs even for equal phases and arrival times.
    # This operation must receive numerical, stagger-aware impedances
    # from the matched uniform references before it scores a packet.
    columns = np.c_[template[0]/impedance[0],-template[1]/impedance[1]]
    columns = np.vstack((columns[mask],np.array(template).T[mask]))
    data = np.r_[trace[mask,0],trace[mask,1]]
    result, _, rank, singular = np.linalg.lstsq(columns,data,rcond=None)
    if rank != 2:
        raise ValueError("dependent directional templates")
    return result, singular[0]/singular[-1]


def observer_controls():
    x = np.linspace(-160,160,125)
    envelope = np.cos(np.pi*x/1024)**20
    template = [envelope*np.exp(-2j*np.pi*x/32)]*2
    mask = abs(x) < 160
    error, bad = 0., 0.
    for reflected in (0j,.005,-.005j,.015*np.exp(.6j),-.015*np.exp(.4j)):
        target = np.array([np.exp(.11j),reflected])
        field = np.column_stack([template[0]*(target[0]-target[1])/6.48,
                                 template[1]*(target[0]+target[1])])
        got, condition = direction_fit(field,template,[6.48]*2,mask)
        error = max(error,np.max(abs(got-target)))
        wrong, _ = direction_fit(field,template,[6.48*1.01]*2,mask)
        bad = max(bad,abs(wrong[1]-target[1]))
    # Preserve both broad physical limits while planting resolvable
    # implementation errors. Carrier phase and reflection are complex.
    phase_fault = .001
    implementation_history_error = abs(np.exp(1j*phase_fault)-1)
    expected_r = .002j
    measured_r = .0025j
    reflected_error = abs(measured_r-expected_r)
    # Exercise the same gate evaluator as the run scorer. These bounds
    # belong to the planted control only. The linked case must supply
    # its frozen per-probe and per-interface budgets.
    run = {"packet": True}
    probes = [[128.,0.,0.]]
    packet = dict(entrance_amplitude=abs(expected_r),exit_amplitude=abs(measured_r),
                  transmission_carrier=[1.,0.],continuum_transmission_phase_error=phase_fault)
    planted = dict(run=run,probes=probes,checks={},packet=packet,
                   predicted_packet=packet,transmission_phase_error=phase_fault,
                   interface_carrier_error=[0.,reflected_error],
                   history_windows=[dict(window="planted",first=0,last=1,
                                         per_probe_channel=[[implementation_history_error]*6])])
    budget = dict(run=run,probes=probes,windows={"planted":[0,1]},
                  complex_probe_limits={"planted":[[1e-5]*6]},
                  reflection_uncertainty=[0.,0.],coefficient_limits=[1e-5,1e-5],
                  transmission_amplitude_uncertainty=0.,transmission_phase_uncertainty=0.)
    gates = frozen_checks(planted,budget)["frozen_budget_checks"]
    broad_pass = all(gates[key] for key in ("entrance_amplitude_physical",
                    "exit_amplitude_physical","transmission_phase_discrete","transmission_phase_continuum"))
    tight_fail = not gates["planted"] and not gates["exit_amplitude_coefficient"]
    passed = error<1e-13 and bad>.002 and broad_pass and tight_fail
    return dict(max_error=error,bad_impedance_error=bad,condition=condition,
                small_phase_fault_history_error=implementation_history_error,
                small_reflection_fault_error=reflected_error,
                planted_broad_gates_pass=broad_pass,planted_implementation_gates_fail=tight_fail,
                status="PASS" if passed else "FAIL")


def score(path, reference=False, sensitivity=False, prefix=None, finite=False):
    meta, rows = read_log(path,prefix)
    a = abs(meta["amplitude"])
    period = meta["dt"]*meta["per"]
    history = np.array([r["probes"] for r in rows])
    checks = {"solve_residual_readback": bool(max(r["residual"] for r in rows)<=meta["target"])}
    result = dict(run={k:v for k,v in meta.items() if k!="probes"},probes=meta["probes"],checks=checks,
                  max_iterations=max(r["iterations"] for r in rows),
                  max_restarts=max(r["restarts"] for r in rows))
    if not meta["vacuum"]:
        with history_path(path).open() as log:
            startup = [json.loads(line.split(" ",1)[1]) for line in log if line.startswith("FW_AMR_START ")]
        if startup:
            if len(startup)!=1:
                raise ValueError("duplicate startup moment")
            saved = np.array(startup[0]).reshape(2,4,2)
            difference = abs(saved[...,0]+1j*saved[...,1]-startup_moments(meta))
            # A stored label displacement can lose an ulp at the largest
            # x, so compare absolute errors after scaling by physical volume.
            scale = np.prod(meta["periods"])*max(meta["periods"])
            result["max_startup_moment_error_over_volume"] = float(np.max(difference)/np.prod(meta["periods"]))
            checks["startup_moments"] = bool(np.max(difference)<=32*np.finfo(float).eps*scale)
    if not a:
        checks["stationary_fields"] = bool(np.max(abs(history))<=1e-13*abs(meta["guide"]))
        checks["stationary_particles"] = bool(max(r["kinetic"] for r in rows)==0.)
    else:
        defects = [sum(abs(r[k]) for k in ("field_defect","particle_defect","residual_work")) /
                   rows[0]["W0"] for r in rows[1:]]
        result["max_work_defect_in_wave_units"] = max(defects)
        checks["wave_work_step"] = max(defects)<=.001/meta["per"]
        checks["wave_work_period"] = all(sum(defects[start:start+meta["per"]])<=.001
             for start in range(0,len(defects),meta["per"]))
    if reference:
        if meta["method"]!="composite-nodal" or not a:
            raise ValueError("nonzero composite-nodal launch required for this reference")
        ref, residual = slab_history(meta) if meta["packet"] else linear_history(meta)
        _, w, _, b, _ = continuum()
        normalization = abs(meta["guide"])*a*np.array([1/b[2]]*3+[1.]*3)
        error = complex_history(history-ref)/normalization
        result["max_probe_history_error"] = float(np.max(abs(error)))
        result["probe_history_error_by_channel"] = np.max(abs(error),axis=(0,1)).tolist()
        result["reference_max_residual"] = residual
        result["history_windows"] = [
            dict(window=name,first=begin,last=end-1,
                 max_error=float(np.max(abs(error[begin:end,probes]))),
                 per_probe_channel=np.max(abs(error[begin:end,probes]),axis=0).tolist())
            for name,begin,end,probes in probe_windows(meta)
        ]
        # Reuse the uniform screening ceiling for development only.
        # Formal AMR scoring will read per-window propagated bounds.
        checks["development_history_ceiling"] = result["max_probe_history_error"]<=1e-5
        if finite:
            finite_ref, finite_residual = linear_history(meta,finite_amplitude=True)
            result["finite_amplitude_reference_residual"] = finite_residual
            result["finite_amplitude_discrepancy"] = float(np.max(abs(complex_history(finite_ref-ref)/normalization)))
            result["finite_amplitude_history_error"] = float(np.max(abs(complex_history(history-finite_ref)/normalization)))
            checks["finite_amplitude_development_ceiling"] = result["finite_amplitude_history_error"]<=1e-5
        if sensitivity:
            for fault in ("fine-response","hanging-transpose"):
                changed, _ = (slab_history(meta,fault) if meta["packet"] else linear_history(meta,fault))
                signal = float(np.max(abs(complex_history(ref-changed)/normalization)))
                result[f"{fault}_fault_signal"] = signal
                checks[f"{fault}_fault_detected"] = signal>1e-5
        if meta["packet"] and len(result["history_windows"])==6:
            result["packet"] = packet_observations(meta,history)
            result["predicted_packet"] = packet_observations(meta,ref)
            result["interface_carrier_error"] = [
                abs(complex(*a)-complex(*p)) for a,p in
                zip(result["packet"]["reflected_carriers"],
                    result["predicted_packet"]["reflected_carriers"])
            ]
            a,p = (complex(*result[k]["transmission_carrier"]) for k in ("packet","predicted_packet"))
            result["transmission_phase_error"] = float(np.angle(a*p.conjugate()))
        if not meta["packet"] and meta["steps"] >= meta["per"]:
            # The two fixed sample lines across all three probe planes.
            # Record the fits against both physical and mixed predictions.
            result["fits"] = []
            e_ref,b_ref = continuum()[2:4]
            signed_k = -2*np.pi/32 if meta.get("reverse") else 2*np.pi/32
            if meta.get("reverse"):
                e_ref,b_ref = continuum(signed_k)[2:4]
            fits = {}
            for p,(x,y,z) in enumerate(meta["probes"]):
                if (y,z) not in ((7.375,3.375),(1.375,1.375)):
                    continue
                fitted = complex_history(history[:,p,:])
                predicted = complex_history(ref[:,p,:])
                # Avoid the FFT period-end seam in the diagnostic fits.
                use = slice(meta["per"]//4,-meta["per"]//4)
                fit = metrics(fitted[use][:,[1,5]],predicted[use][:,[1,5]],meta["dt"],w,period)
                ey,ex = fitted[use,1],fitted[use,0]
                ex_over_ey = np.vdot(ey,ex)/np.vdot(ey,ey)
                fit["relative_ex_ey_error"] = float(abs(ex_over_ey-e_ref[0])/abs(e_ref[0]))
                fit["relative_bz_ey_error"] = float(abs(complex(*fit["bz_ey"])-b_ref[2])/abs(b_ref[2]))
                result["fits"].append(dict(probe=[x,y,z],**fit))
                fits[x,y,z] = fitted[use][:,[1,5]]
            result["corridor_phase_errors_rad"] = []
            for y,z in ((7.375,3.375),(1.375,1.375)):
                l,r = fits[15.375,y,z],fits[48.375,y,z]
                ratio = (l.conj()*r).sum(axis=0)*np.exp(-1j*signed_k*33.)
                result["corridor_phase_errors_rad"].append(dict(y=y,z=z,phase=np.angle(ratio).tolist()))
    result["formal_status"] = "SKIPPED"
    result["status"] = "PASS" if all(checks.values()) else "FAIL"
    return result




def frozen_checks(result, budget):
    """Apply declared per-window tolerances when a complete budget is supplied."""
    if budget["run"]!=result["run"]:
        raise ValueError("frozen budget does not match the run receipt")
    windows = result["history_windows"]
    if budget["probes"]!=result["probes"]:
        raise ValueError("frozen budget does not match the probe coordinates or order")
    observed_windows = {w["window"]:[w["first"],w["last"]] for w in windows}
    if budget["windows"]!=observed_windows:
        raise ValueError("frozen budget does not match the observed sample windows")
    limits = budget["complex_probe_limits"]
    if set(limits)!={w["window"] for w in windows}:
        raise ValueError("budget needs a history bound for every scored window")
    gates = {}
    for window in windows:
        label = window["window"]
        error = np.array(window["per_probe_channel"])
        allowed = np.array(limits[label])
        if allowed.shape!=error.shape or not np.all(np.isfinite(allowed) & (allowed>0)):
            raise ValueError("invalid per-probe history bounds")
        gates[label] = bool(np.all(error<=allowed))
    if result["run"]["packet"]:
        run = result["packet"]
        prediction = result["predicted_packet"]
        ur, br = (np.asarray(budget[name]) for name in ("reflection_uncertainty","coefficient_limits"))
        if any(x.shape!=(2,) or not np.all((x>=0) & (x<=.002)) for x in (ur,br)):
            raise ValueError("reflection uncertainty/limit exceeds 0.2 percentage points")
        for i,name in enumerate(("entrance_amplitude","exit_amplitude")):
            gates[name+"_physical"] = bool(run[name]+ur[i]<=.01 and prediction[name]<=.00333)
            gates[name+"_coefficient"] = bool(result["interface_carrier_error"][i]<=br[i])
        amplitude, phase = (float(budget[f"transmission_{key}_uncertainty"]) for key in ("amplitude","phase"))
        if not np.isfinite(amplitude) or not np.isfinite(phase) or min(amplitude,phase)<0:
            raise ValueError("invalid transmission uncertainty")
        transmission = abs(complex(*run["transmission_carrier"]))
        gates["transmission_amplitude"] = abs(transmission-1)+amplitude<=.02
        gates["transmission_phase_discrete"] = abs(result["transmission_phase_error"])+phase<=.15
        gates["transmission_phase_continuum"] = abs(run["continuum_transmission_phase_error"])+phase<=.15
    else:
        if not result.get("fits"):
            raise ValueError("a physical box verdict needs a complete period")
        gates["phase_speed"] = all(max(abs(f["frequency_0"]),abs(f["frequency_1"]))<=.005
                                    for f in result["fits"])
        gates["polarization"] = all(max(f["relative_ex_ey_error"],f["relative_bz_ey_error"])<=.01
                                    for f in result["fits"])
    result["frozen_budget_checks"] = gates
    run_checks = {k:v for k,v in result["checks"].items() if k!="development_history_ceiling"}
    result["frozen_budget_status"] = "PASS" if all(gates.values()) and all(run_checks.values()) else "FAIL"
    return result

def signed_control(positive, negative, half, reference=False, prefix=None):
    """Check amplitude scaling with identical time measures on all three arms."""
    mp, rp = read_log(positive,prefix)
    mn, rn = read_log(negative,prefix)
    mh, rh = read_log(half,prefix)
    for key in mp:
        if key not in ("amplitude","requested_steps") and (mp[key]!=mn[key] or mp[key]!=mh[key]):
            raise ValueError(f"amplitude controls disagree in {key}")
    if mp["amplitude"]<=0 or mn["amplitude"]!=-mp["amplitude"] or mh["amplitude"]!=mp["amplitude"]/2:
        raise ValueError("expected +A, -A and +A/2")
    p,n,h = (np.array([r["probes"] for r in rows]) for rows in (rp,rn,rh))
    _, _, _, ratio, _ = continuum()
    unit = abs(mp["guide"]*mp["amplitude"])*np.array([1/ratio[2]]*3+[1.]*3)
    odd,even = (p-n)/2,(p+n)/2
    # If even/A is the quadratic field contribution to the full run,
    # 2Y(A/2) - odd(A) equals even(A)/2 to leading order.
    scale = np.max(abs(complex_history(even)/unit))
    remainder = np.max(abs(complex_history(2*h-odd-even/2)/unit))
    relative = remainder/max(scale,np.finfo(float).tiny)
    result = dict(even_part=scale,half_amplitude_quadratic_remainder=remainder,
                  relative_remainder=relative)
    passed = relative<=.05
    if reference:
        if mp["method"]!="composite-nodal":
            raise ValueError("the signed reference is composite nodal")
        ref, residual = linear_history(mp)
        odd_error = np.max(abs(complex_history(odd-ref)/unit))
        result.update(odd_reference_error=odd_error,reference_max_residual=residual)
        passed &= odd_error<=1e-5
    result["status"] = "PASS" if passed else "FAIL"
    return result

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("log",type=Path,nargs="?")
    parser.add_argument("--reference",action="store_true")
    parser.add_argument("--budget",type=Path,help="preregistered history, reflection and phase bounds")
    parser.add_argument("--prefix",type=int,help="score a completed prefix of a development run")
    parser.add_argument("--sensitivity",action="store_true")
    parser.add_argument("--finite-amplitude",action="store_true")
    parser.add_argument("--observer-controls",action="store_true")
    parser.add_argument("--reference-control",action="store_true")
    parser.add_argument("--packet-control",action="store_true")
    parser.add_argument("--slab-control",action="store_true")
    parser.add_argument("--signed",type=Path,nargs=3,metavar=("POS","NEG","HALF"))
    args = parser.parse_args()
    if args.budget and (not args.reference or args.prefix or args.signed or not args.log):
        parser.error("--budget requires one complete log scored with --reference")
    if args.observer_controls:
        result = observer_controls()
    elif args.reference_control:
        result = uniform_control()
    elif args.packet_control:
        result = planted_control()
    else:
        if args.log is None and args.signed is None:
            parser.error("provide a log or the three signed-control logs")
        if (args.sensitivity or args.finite_amplitude) and not args.reference:
            parser.error("--sensitivity and --finite-amplitude require --reference")
        try:
            if args.signed:
                result = signed_control(*args.signed,reference=args.reference,prefix=args.prefix)
            elif args.slab_control:
                meta, _ = read_log(args.log)
                if not meta["packet"] or not meta["amplitude"]:
                    raise ValueError("slab control needs a nonzero slab receipt")
                result = slab_control(meta)
            else:
                result = score(args.log,args.reference,args.sensitivity,args.prefix,args.finite_amplitude)
                if args.budget:
                    result = frozen_checks(result,json.loads(args.budget.read_text()))
        except (ValueError,OSError,KeyError,RuntimeError) as error:
            result = dict(status="ERROR",detail=str(error))
    print(json.dumps(result,indent=2,default=lambda value:value.item()))
    return {"PASS":0,"FAIL":1,"ERROR":2}[result.get("frozen_budget_status",result["status"])]


if __name__=="__main__":
    raise SystemExit(main())
