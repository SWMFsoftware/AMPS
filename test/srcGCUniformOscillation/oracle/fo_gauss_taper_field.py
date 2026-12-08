"""Verify a paired periodic midpoint-Gauss field projection intervention."""
import argparse
import json
from pathlib import Path

import numpy as np

from fo_gauss_ampere import COLUMNS, FIRST, H, LAST, N, NSTEPS, TRACE, VOLUME, check_pilot_replay
from fo_gauss_linear_audit import fields, moment_rows
from fo_gauss_support import checksum, require
from fo_gauss_taper_paths import ENDPOINT, anchor, records


FIELD = np.dtype([("step", "=u8"), ("value", "=f8", (N, N, N, 16))])
AXES = (1, 2, 3)  # z, y, x after the frame index


def max_abs(a):
    return float(np.max(np.abs(a)))


def summarize(values):
    a = np.asarray(values)
    return {"first": float(a[1]), "last": float(a[-1]), "max_abs": max_abs(a),
            "peak_at": int(np.argmax(np.abs(a)))}


def rms(a):
    return np.sqrt(np.mean(a*a, axis=(1, 2, 3)))


def spectral_projection(g):
    # Forward corner differences followed by the two transverse corner
    # averages give the *unscaled* periodic symbol for D=h div_h. The three
    # least-norm coefficients are -conj(d_j) ghat / sum_l |d_l|². Integer
    # mode indices select the exact Nyquist and mean nulls. This avoids
    # dividing by the trigonometric roundoff at a transverse π mode.
    waves = np.meshgrid(*([np.arange(N)]*3), indexing="ij")[::-1]
    phase = [np.exp(2j*np.pi*w/N) for w in waves]
    for w, p in zip(waves, phase):
        p[w == N//2] = -1.
    d = np.stack([(phase[j]-1.)*(1.+phase[(j+1)%3])*(1.+phase[(j+2)%3])/4.
                  for j in range(3)], axis=-1)
    design = np.sum(abs(d)**2, axis=-1)
    null = (sum(w == N//2 for w in waves) >= 2) | (sum(w for w in waves) == 0)
    require(np.array_equal(null, design == 0.), "spectral null mask disagreement")
    ghat = np.fft.fftn(g, axes=AXES)
    coefficient = np.divide(-ghat, design, out=np.zeros_like(ghat), where=~null)
    delta = np.fft.ifftn(coefficient[..., None]*d.conj(), axes=AXES).real
    remain = np.fft.ifftn(ghat*null, axes=AXES).real
    return d, delta, remain


def verify_arm(case, projected):
    lines = (case/"run.log").read_text().splitlines()
    projections = list(fields(lines, "FO_GAUSS_FIELD_PROJECTION"))
    require([int(r["step"]) for r in projections] == list(range(NSTEPS+1)) and
            all(r["mode"] == ("projected" if projected else "native") for r in projections),
            "incomplete or wrong field projection receipts")
    (solves,) = tuple(fields(lines, "FO_GAUSS_PILOT_SOLVES"))
    require(int(solves["solves"]) == NSTEPS and int(solves["nonfinite"]) == 0 and
            int(solves["not_converged"]) == 0 and float(solves["tolerance"]) == 1e-6 and
            0. <= float(solves["relative_residual"]) <= 1e-6,"native ECSIM solve failed")
    require(any("zero=pass constant_checkerboard=pass" in line for line in lines),
            "missing zero/checkerboard kernel guard")
    vals = records(case/"taper-field-projection.bin", FIELD, 0, NSTEPS)["value"]
    endpoints = records(case/"taper-endpoints.bin", ENDPOINT, 0, NSTEPS)
    s, q, positions, velocity, _, roster = anchor(endpoints)
    ampere = records(case/"gauss-ampere.bin", TRACE, 1, NSTEPS)["rows"]
    oldq,newq,beforeD,afterD = np.moveaxis(vals[...,:4],-1,0)
    before,after,magnetic,mid = (vals[...,j:j+3] for j in (4,7,10,13))
    require(max_abs(VOLUME*newq-endpoints["charge"]) <= 2e-13 and
            np.array_equal(oldq[1:],newq[:-1]), "charge history is not paired with the actual positions")
    charge = 2*np.pi*H*(oldq+newq)
    g0 = H*beforeD-charge
    g1 = H*afterD-charge
    d, delta, remain = spectral_projection(g0)
    tolerance = 2e-13*max(1., max_abs(before), max_abs(g0))
    delta_stored = after-before
    dhat = np.fft.fftn(delta_stored, axes=AXES)
    projected_curl = []
    for j in (0,1,2):
        u,v = (j+1)%3,(j+2)%3
        # With uniform periodic corner inputs the native Faraday curl
        # uses the same staggered derivative per vector component.
        term = d[...,u]*dhat[...,v]-d[...,v]*dhat[...,u]
        projected_curl.append(max_abs(np.fft.ifftn(term, axes=AXES))/H)
    divergence = []
    for E,D in ((before,beforeD),(after,afterD)):
        expected = np.fft.ifftn(np.sum(d*np.fft.fftn(E, axes=AXES),axis=-1),axes=AXES)
        divergence.append(max_abs(expected.real-H*D))
    require(max(divergence+projected_curl) <= tolerance, "periodic curl/div operator mismatch")
    delta_error = max_abs(delta_stored-delta) if projected else max_abs(delta_stored)
    post_error = max_abs(g1-remain) if projected else max_abs(g1-g0)
    require(max(delta_error,post_error) <= tolerance, "projection disagrees with independent FFT")
    stale = [float(p["stale"]) for p in projections]
    sign_error = max_abs(g0+(g0-remain)-remain)
    if projected:
        require(stale[1] > 100*tolerance and sign_error > 100*tolerance,
                "wrong sign or stale corner control was not resolved")
    else:
        require(max_abs(stale) == 0., "native replay recorded a field intervention")
    require(max_abs(g0[0]) == 0. and max_abs(delta_stored[0]) == 0.,
            "initial loaded state is not an exact no-op")

    # Use the actual original two-face observer at BeforeSolve and
    # AfterUpdate, not the arrays the diagnostic writes.
    face = [FIRST,LAST]
    actual_old = ampere[..., COLUMNS.index("old_e")].transpose(0,2,3,1)
    actual_new = ampere[..., COLUMNS.index("new_e")].transpose(0,2,3,1)
    actual_mid = ampere[..., COLUMNS.index("stored_theta_e")].transpose(0,2,3,1)
    next_error = max_abs(actual_old-after[:-1,...,face,0])
    previous_error = max_abs(actual_new-before[1:,...,face,0])
    midpoint_error = max_abs(actual_mid-mid[1:,...,face,0])
    require(max(next_error,previous_error,midpoint_error) <= tolerance,
            "actual solver face did not consume published integer E")

    # The impulse ledger independently differences squared stored fields
    # and checks against its bilinear form. The total-energy remainder
    # is a diagnostic since the normal solver has a finite solve tolerance.
    def field_energy(values):
        x=np.asarray(values,dtype=np.longdouble)
        return VOLUME*np.sum(x*x,axis=(1,2,3,4),dtype=np.longdouble)/(8*np.pi)

    impulse = np.array([np.longdouble(p["impulse"]) for p in projections])
    pre_ue,post_ue = field_energy(before),field_energy(after)
    b_energy = field_energy(magnetic)
    velocity2 = np.einsum("...j,...j->...",velocity,velocity)
    species_energy = [np.sum(velocity2[:,s==j]*abs(q[s==j])*m/2,
                             axis=1,dtype=np.longdouble) for j,m in enumerate((1.,25.))]
    total_energy = post_ue+b_energy+sum(species_energy)
    require(max_abs(post_ue-pre_ue-impulse) <= tolerance,"stored-field energy impulse mismatch")
    remainder = total_energy-total_energy[0]-np.cumsum(impulse)
    moments = list(moment_rows(lines))
    require([int(x["step"]) for x in moments] == list(range(NSTEPS+1)),"missing species moment frame")
    gamma_gauss = g1/H-4*np.pi*.01*(newq-oldq)
    moment_error = max(
        max_abs(rms(g1/H)*np.sqrt((N*H)**3)-[m["Rhalf"] for m in moments]),
        max_abs(rms(gamma_gauss)*np.sqrt((N*H)**3)-[m["Rgamma"] for m in moments]),
    )
    for sp in (0,1):
        marker_velocity = velocity[:,s==sp]
        w = abs(q[s==sp])
        means = np.sum(marker_velocity*w[None,:,None],axis=1)/np.sum(w)
        variance = np.sum(np.einsum("...j,...j->...",marker_velocity-means[:,None,:],
                                    marker_velocity-means[:,None,:])*w[None,:],axis=1)/(3*np.sum(w))
        expected = [np.full(NSTEPS+1,np.sum(w)),*means.T,variance]
        for k, values in zip(("W","ux","uy","uz","variance"),expected):
            moment_error = max(moment_error,max_abs(values-[m[f"s{sp}_{k}"] for m in moments]))
    require(moment_error <= tolerance,"printed charge or particle moment differs from independent trace")
    native_face = H**2*np.sum(before[...,face,0],axis=(1,2),dtype=np.longdouble)
    projected_face = H**2*np.sum(after[...,face,0],axis=(1,2),dtype=np.longdouble)
    info = {
        "gauss_half_pre_rms": summarize(rms(g0)/H),
        "gauss_half_post_rms": summarize(rms(g1)/H),
        "gauss_gamma_051_post_rms": summarize(rms(gamma_gauss)),
        "gauss_gamma_051_pre_rms": summarize(rms(g0/H-4*np.pi*.01*(newq-oldq))),
        "maximum_field_increment": max_abs(delta_stored),
        "first_increment": max_abs(delta_stored[1]),
        "spectral_field_increment_error": delta_error,
        "field_visible_residual_error": post_error,
        "production_divergence_error": max(divergence),
        "curl_of_longitudinal_impulse_error": max(projected_curl),
        "omitted_publish_control": max_abs(stale),
        "wrong_sign_control": sign_error if projected else None,
        "next_solve_old_face_error": next_error,
        "current_step_preprojection_face_error": previous_error,
        "midpoint_face_error": midpoint_error,
        "maximum_relative_native_solve_residual": float(solves["relative_residual"]),
        "independent_moment_error": moment_error,
        "energy_impulse": summarize(impulse),
        "cumulative_energy_impulse": summarize(np.cumsum(impulse)),
        "energy_impulse_quadratic_error": max_abs(post_ue-pre_ue-impulse),
        "total_energy_ledger_remainder": summarize(remainder),
        "pre_electric_energy": summarize(pre_ue),
        "post_electric_energy": summarize(post_ue),
        "magnetic_energy": summarize(b_energy),
        "electron_kinetic_energy": summarize(species_energy[0]),
        "ion_kinetic_energy": summarize(species_energy[1]),
        "face_flux_pre_4": summarize(native_face[:,0]),
        "face_flux_pre_4p5": summarize(native_face[:,1]),
        "face_flux_post_4": summarize(projected_face[:,0]),
        "face_flux_post_4p5": summarize(projected_face[:,1]),
        "initial_flux_change_4": float(projected_face[1,0]-native_face[1,0]),
        "initial_flux_change_4p5": float(projected_face[1,1]-native_face[1,1]),
        "excluded_plane_flux_difference_pre": summarize(native_face[:,1]-native_face[:,0]),
        "excluded_plane_flux_difference_post": summarize(projected_face[:,1]-projected_face[:,0]),
        "species_moments": {k: summarize([v[k] for v in moments])
                            for k in moments[0] if k.startswith(("s0_","s1_"))},
        "four_rank_roster":roster,
    }
    return info, vals, positions, velocity, lines, moments


def score(packet, archive):
    native,field0,x0,v0,lines0,moments0 = verify_arm(packet/"native", False)
    projected,field1,x1,v1,_,moments1 = verify_arm(packet/"projected", True)
    replay = check_pilot_replay(packet/"native",archive,lines0,False)
    require(replay["pass_"],"native does not reproduce the previously archived taper")
    require(np.array_equal(field0[:2,...,:3],field1[:2,...,:3]) and
            np.array_equal(field0[:2,...,4:7],field1[:2,...,4:7]) and
            np.array_equal(x0[:2],x1[:2]) and np.array_equal(v0[:2],v1[:2]),
            "first linked projection starts from mismatched fields, charge, or particles")
    return {
        "status":"PASS","native_128_step_replay":replay,"native":native,"projected":projected,
        "paired_delta": {
            k:summarize([b[k]-a[k] for a,b in zip(moments0,moments1)])
            for k in moments0[0] if k.startswith(("s0_","s1_"))
        },
        "paired_velocity_difference": summarize(np.max(abs(v1-v0),axis=(1,2))),
        "particle_correction_efficacy":"SKIPPED",
        "sha256": {f"{arm}/{file}":checksum(packet/arm/file) for arm in ("native","projected")
                   for file in ("gauss-ampere.bin","taper-endpoints.bin","taper-field-projection.bin",
                                "manifest.json","run.log")}
    }


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("packet",type=Path)
    parser.add_argument("archived_off",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    result=score(args.packet,args.archived_off)
    with args.output.open("x") as f:
        json.dump(result,f,indent=2,allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    main()
