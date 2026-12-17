"""Forward-project conditional shock electron densities into Wind/WAVES."""

import argparse
from collections import Counter, defaultdict
import csv
from datetime import datetime, timedelta
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from prepare_event import digest, utc


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
MANIFEST = HERE/"bastille_radio_density_v1.json"
C_M_S = 299792458.0
ALPHA_KG = 6.6446573357e-27
PROTON_KG = 1.67262192369e-27
SOLAR_RADIUS_M = 695700000.0
SECOND_BURST = (14*3600,14*3600+600)


def plasma_frequency_Hz(ne_cm3, harmonic):
    """Cold-electron plasma frequency with density input in cm⁻³."""
    if not (0 < ne_cm3 < math.inf and harmonic in (1,2)):
        raise ValueError("plasma frequency needs positive density and h=1 or 2")
    return 8980.0*harmonic*math.sqrt(ne_cm3)


def density_from_mass(rho, alpha_per_proton):
    """Invert the deck's fully ionized proton-alpha mass density [kg/m³]."""
    if not (0 < rho < math.inf and 0 <= alpha_per_proton < math.inf):
        raise ValueError("invalid deck mass density or composition")
    return rho*(1+2*alpha_per_proton)/(PROTON_KG+alpha_per_proton*ALPHA_KG)/1e6


def reception_bounds(source_s, patch_m, earth_position, wind_offset_m):
    """Geometric vacuum arrival proxy, keeping Wind parallax uncertain.

    Earth's position is a function of receive time, in the same HCI
    basis as the source patch [m]. Wind's geocentric displacement
    bounds the path difference by the triangle inequality. Any extra
    plasma propagation or ambiguity in the optical source epoch must
    be assessed separately.
    """
    patch_m=np.array(patch_m, dtype=float)
    if (patch_m.shape!=(3,) or not np.all(np.isfinite(patch_m)) or
            not math.isfinite(source_s) or not 0<=wind_offset_m<math.inf):
        raise ValueError("invalid patch, epoch or observer displacement")
    times=[]
    # Apply both path bounds inside the receive-time equation. Simply
    # adding the geocentric flight time after solving at Earth would
    # miss the smaller change due to observer motion inside the bracket.
    for offset in (-wind_offset_m,wind_offset_m):
        point=source_s
        for _ in range(8):
            distance=float(np.linalg.norm(earth_position(point)-patch_m))
            candidate=source_s+max(0.,distance+offset)/C_M_S
            if abs(candidate-point)<1e-8:
                times.append(candidate)
                break
            point=candidate
        else:
            raise ValueError("Earth receive-time solve did not converge")
    return tuple(times)


def drift_envelope(before_frequency,after_frequency,before_reception,after_reception):
    """Secant bounds from endpoint envelopes, permitting either patch.

    No interpolated radii or frequency tracks are used. Because the
    sides and harmonics remain fixed, a wholly negative interval is
    compatible with decreasing frequency under that density history.
    """
    intervals=(after_reception[0]-before_reception[1],
               after_reception[1]-before_reception[0])
    if intervals[0]<=0:
        return None
    changes=(after_frequency[0]-before_frequency[1],
             after_frequency[1]-before_frequency[0])
    slopes=[df/dt for df in changes for dt in intervals]
    return min(slopes),max(slopes)


def receiver_coverage(clock, freq, sample_counts, f_range, rx_range, step_s):
    """Count sampled frequency centres inside an explicit interval.

    Predicted frequency and time ranges describe a union envelope over
    candidate patches. A contained bin does not assert that their same
    patch emitted, or that an accepted solar radio signal was present.
    Receiver gaps are never bridged by nearest-channel extrapolation.
    """
    index = np.flatnonzero((freq>=f_range[0])&(freq<=f_range[1]))
    low, high = rx_range
    bins = np.arange(sample_counts.shape[1])*step_s+clock
    selected = (bins <= high) & (bins+step_s > low)
    if high>=SECOND_BURST[0] and low<SECOND_BURST[1]:
        return "separate_reported_burst_window",0
    if not np.any(selected):
        return "time_uncovered",0
    if not len(index):
        return "no_measured_frequency_center_in_range",0
    used = int(np.count_nonzero(sample_counts[index][:,selected]))
    return ("sampled_centers" if used else "no_valid_sample"),used


def check_pin(item):
    path = (ROOT/item["path"]).resolve()
    if digest(path)!=item["sha256"]:
        raise ValueError(f"pinned bytes changed for {path}")
    return path


def orbit_function(path, rotation, origin):
    """Read geometric JPL Earth ephemeris Cartesian vectors, km→m."""
    raw = path.read_text().split("$$SOE",1)[1].split("$$EOE",1)[0]
    if path.read_text().split("$$SOE",1)[0].find("ICRF")<0:
        raise ValueError("Earth vectors need their ICRF metadata")
    times, locations = [], []
    for row in csv.reader(raw.splitlines()):
        if not row:
            continue
        epoch=datetime.strptime(row[1].strip(),"A.D. %Y-%b-%d %H:%M:%S.%f")
        times.append((epoch-origin).total_seconds())
        locations.append(rotation @ (1000*np.array(list(map(float,row[2:5])))))
    locations=np.array(locations)
    if not np.all(np.diff(times)>0):
        raise ValueError("non-increasing Earth ephemeris")
    def at(time):
        if not times[0]<=time<=times[-1]:
            raise ValueError("receive geometry is outside pinned Earth ephemeris")
        return np.array([np.interp(time,times,locations[:,i]) for i in range(3)])
    return at


def wind_geocentric_bound(path, metadata):
    meta=json.loads(metadata.read_text())
    field=next(p for p in meta["parameters"] if p["name"]=="PGSE")
    if field["units"]!="Re (1min)" or "6378km" not in field["description"]:
        raise ValueError("Wind geocentric scale mismatch")
    # There are isolated July 15 fill records. The requested comparison
    # uses only July 14 and its receive-time bracket remains within this
    # date. Preserve the restriction instead of imputing missing vectors.
    day = "2000-07-14"
    rows=[row for row in csv.reader(path.read_text().splitlines()) if row[0].startswith(day)]
    if (len(rows)!=1440 or any((utc(b[0])-utc(a[0])).total_seconds()!=60
                               for a,b in zip(rows,rows[1:]))):
        raise ValueError("Wind geocentric day has missing positions")
    xyz=np.array([[float(v) for v in row[1:]] for row in rows])
    good=np.all((xyz!=float(field["fill"]))&np.isfinite(xyz),axis=1)
    if not np.all(good):
        raise ValueError("cannot bracket Wind displacement across ephemeris gaps")
    # The largest archived distance in the two-day window supplies a
    # conservative event-wide bound. No GSE vector is rotated into HCI.
    return float(np.max(np.linalg.norm(xyz,axis=1))*6_378_000)


def composition(path):
    """Require the archive's declared mass convention, not fitted electron factors."""
    fields={}
    for line in path.read_text().splitlines():
        line=line.strip()
        if line.startswith("plasma.") and "=" in line:
            key,value = line.split("=",1)
            fields[key.strip()]=value.strip()
    if fields.get("plasma.include_electron_mass")!="false":
        raise ValueError("archive mass convention is missing or unsupported")
    return float(fields["plasma.alpha_to_proton_number_ratio"])


def archive_patches(pins, verified):
    for item in pins["archived_surfaces"]:
        scenario=item["case"]
        alpha=composition(verified[item["deck"]])
        for sheet in item["samples"]:
            counts=Counter()
            supported=[]
            with verified[sheet["source"]].open(newline="") as stream:
                for data in csv.DictReader(stream):
                    status=data["status"]
                    counts[status]+=1
                    t=float(data["time_s"])
                    if abs(t-sheet["epoch_s_from_0955"])>1e-7:
                        raise ValueError("surface sheet changed epoch")
                    if status!="solved-fast-shock" or data["downstream_valid"]!="true":
                        continue
                    rho1,rho2,compression = (float(data[key]) for key in
                            ("rho1_kg_m3","rho2_kg_m3","compression"))
                    if not compression>1 or not math.isclose(rho2/rho1,compression,rel_tol=1e-10):
                        raise ValueError("archived compressive jump is inconsistent")
                    supported.append((data["stable_id"],[float(data[k]) for k in ("x_m","y_m","z_m")],
                                      density_from_mass(rho1,alpha),density_from_mass(rho2,alpha),
                                      float(data["curved_area_m2"])))
            yield {"scenario":scenario,"epoch_s_from_0955":sheet["epoch_s_from_0955"],
                   "source":sheet["source"],"scope":"archived_LASCO_cap", "states":dict(counts)},supported


def piston_patches(path,piston_sha,archive_origin):
    if digest(path)!=piston_sha:
        raise ValueError("piston shock readback hash mismatch")
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            t=(utc(row["epoch_solar_utc"])-archive_origin).total_seconds()
            density_scale=float(row["density_scale"])
            if not (0<density_scale<math.inf):
                raise ValueError("piston density scale must be finite and positive")
            group={"scenario":f"{row['scenario']}_n{row['resolution_cells']}_scale{density_scale:.17g}",
                   "epoch_s_from_0955":t,"source":path.name,
                   "density_scale":density_scale,
                   "scope":"conditional_B_radial_piston_apex", "states":{row["status"]:1}}
            if row["status"]!="conditional-single-fast":
                if row["upstream_ne_cm3"] or row["compressed_ne_cm3"]:
                    raise ValueError("unsupported piston epoch provides nonempty emission density")
                yield group,[]
                continue
            n1,n2,r=(float(row[k]) for k in ("upstream_ne_cm3","compressed_ne_cm3","compression"))
            x=[float(row[key]) for key in ("hci_x_m","hci_y_m","hci_z_m")]
            # Stream B assumes ideal gamma=5/3. A numerical compression
            # above its strong gas-shock ceiling does not supply the
            # downstream electron density for the radio screen.
            if not (0<n1<n2<math.inf and 1<r<=4 and math.isclose(n2/n1,r,rel_tol=1e-10)):
                raise ValueError("piston exported inconsistent electron compression")
            yield group,[("apex",x,n1,n2,None)]


def preview(path, spectra, bins_s, plotted):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    from matplotlib.lines import Line2D

    colors={("upstream",1):"#52d6ff",("upstream",2):"#55e5ad",
            ("compressed",1):"#ffb454",("compressed",2):"#ff77b2"}
    fig, axes=plt.subplots(3,1,figsize=(11,8),sharex=True,constrained_layout=True)
    for ax,receiver in zip(axes,("RAD2","RAD1","TNR")):
        frequencies=spectra[receiver+"_frequency_Hz"]/1000
        values=spectra[receiver+"_median_relative_dB"]
        # Each column covers its exact display interval. Geometric
        # midpoints between measured channel centers draw rectangular
        # cells on a log-frequency axis without numerically filling any
        # sample gaps. The y-cell extent is a display convention and
        # does not enter receiver support or imply a physical bandwidth.
        log_f=np.log(frequencies)
        edges=np.r_[log_f[0]-(log_f[1]-log_f[0])/2,
                    (log_f[:-1]+log_f[1:])/2,
                    log_f[-1]+(log_f[-1]-log_f[-2])/2]
        clock=np.r_[bins_s,bins_s[-1]+(bins_s[1]-bins_s[0])]/3600
        image=ax.pcolormesh(clock,np.exp(edges),np.ma.masked_invalid(values),shading="flat",
                            cmap="magma",vmin=0,vmax=30,rasterized=True)
        ax.set_ylabel(receiver+" [kHz]")
        ax.set_yscale("log")
        ax.set_ylim(frequencies[0]*.96,frequencies[-1]*1.045)
        ax.axvspan(*(x/3600 for x in SECOND_BURST),color="#6cc6a5",alpha=.25)
        for (scope,epoch,side,h), entries in plotted.items():
            # Show the complete envelope over conditional scenarios,
            # with no lines bridging unavailable model snapshots.
            low=min(v["frequency_low_Hz"] for v in entries)/1000
            high=max(v["frequency_high_Hz"] for v in entries)/1000
            x=((min(v["rx_low_s"] for v in entries)+max(v["rx_high_s"] for v in entries))/
               (2*3600))
            color=colors[side,h]
            if scope=="archived_LASCO_cap":
                ax.plot([x,x],[low,high],color=color,lw=1.75,alpha=.85,zorder=9,
                        linestyle="--" if h==2 else "-")
                # A small endpoint marker distinguishes the sides if
                # the bands overlap on the same minute coordinate.
                ax.scatter([x],[low],color=color,s=11,zorder=8)
            else:
                ax.scatter([x,x],[low,high],color=color,s=9,marker="D",zorder=8)
    axes[-1].set_xlim(10.4,14.28)
    axes[-1].set_xlabel("14 July 2000, Wind reception UTC")
    tick_positions=np.arange(10.5,14.1,.5)
    axes[-1].set_xticks(tick_positions)
    axes[-1].set_xticklabels([f"{int(t):02d}:{int(round((t-int(t))*60)):02d}" for t in tick_positions])
    fig.colorbar(image,ax=list(axes),label="Relative to receiver background [dB]",pad=.02)
    handles=[Line2D([0],[0],color=color,label=f"{side}, {'F' if h==1 else 'H'}",
                    linestyle="--" if h==2 else "-") for (side,h),color in colors.items()]
    axes[0].legend(handles=handles,loc="upper right",ncol=4,fontsize=8)
    models=("Bars span modeled fast patches. Diamonds mark radial-piston samples."
            if any(scope!="archived_LASCO_cap" for scope,*_ in plotted)
            else "Bars span modeled fast patches.")
    fig.suptitle("Wind/WAVES and conditional plasma-frequency envelopes\n"
                 +models+" Green marks the reported second burst.")
    fig.savefig(path,dpi=150)
    plt.close(fig)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("--piston",type=Path)
    parser.add_argument("--piston-sha256")
    parser.add_argument("--plot",action="store_true")
    args=parser.parse_args()
    if bool(args.piston)!=bool(args.piston_sha256) or args.output.exists():
        parser.error("piston requires a hash and output must be a new path")
    pins=json.loads(MANIFEST.read_text())
    verified={key:check_pin(item) for key,item in pins["files"].items()}
    orbit=json.loads(verified["fitted_hci_basis"].read_text())
    archive_origin=utc(orbit["reference_utc"])
    wind_receipt=json.loads(verified["wind_radio_receipt"].read_text())
    # The receiver receipt serializes complete nanoseconds. The display
    # epoch is an exact UTC day boundary; require no rounding here.
    receive_label=wind_receipt["receive_clock_utc"]
    if not receive_label.endswith(".000000000Z"):
        raise ValueError("display origin must be an exact UTC second")
    origin=utc(receive_label.replace(".000000000Z","Z"))
    dt=wind_receipt["display_bin_s"]
    if wind_receipt["table_sha256"]["wind-waves-coverage.npz"]!=digest(verified["wind_spectra"]):
        raise ValueError("receiver arrays mismatch measurement receipt")
    rotate=np.array(orbit["rotation_hci_from_icrf"])
    if rotate.shape!=(3,3) or not np.allclose(rotate @ rotate.T,np.eye(3),atol=1e-12,rtol=0):
        raise ValueError("invalid archived HCI basis")
    earth=orbit_function(verified["earth_ephemeris_vector"],rotate,archive_origin)
    wind_bound=wind_geocentric_bound(verified["wind_ephemeris_geocentric"],
                                     verified["wind_ephemeris_metadata"])
    branches= list(archive_patches(pins,verified))
    if args.piston:
        branches.extend(piston_patches(args.piston,args.piston_sha256,archive_origin))
    scopes=Counter()
    rows, groups = [], []
    plotted=defaultdict(list)
    spectra=np.load(verified["wind_spectra"],allow_pickle=False)
    clock_offset_s=(archive_origin-origin).total_seconds()
    for group, patches in branches:
        scope=group["scope"]
        t=group["epoch_s_from_0955"]
        groups.append({**group,"accepted_fast_patches":len(patches)})
        scopes[scope]+=len(patches)
        if not patches:
            continue
        delays=[]
        for stable_id,x,n1,n2,area in patches:
            recv=reception_bounds(t,x,earth,wind_bound)
            delays.append(tuple(q+clock_offset_s for q in recv))
        rx_range=(min(r[0] for r in delays),max(r[1] for r in delays))
        if not 0 <= rx_range[0] <= rx_range[1] < 86400:
            raise ValueError("candidate leaves the supported July 14 Wind clock")
        for side,densities in (("upstream",[row[2] for row in patches]),
                               ("compressed",[row[3] for row in patches])):
            for h in (1,2):
                f_range=tuple(plasma_frequency_Hz(n,h) for n in (min(densities),max(densities)))
                row={"scenario":group["scenario"],"scope":scope,
                     "density_scale":group.get("density_scale"),
                     "epoch_solar_utc":(archive_origin+timedelta(seconds=t)).isoformat()+"Z",
                     "source":group["source"],"accepted_fast_patches":len(patches),
                     "side":side,"harmonic":h,"density_low_cm3":min(densities),
                     "density_high_cm3":max(densities),"frequency_low_Hz":f_range[0],
                     "frequency_high_Hz":f_range[1],"rx_low_s":rx_range[0],
                     "rx_high_s":rx_range[1],
                     "patch_radius_low_Rs":min(np.linalg.norm(row[1]) for row in patches)/SOLAR_RADIUS_M,
                     "patch_radius_high_Rs":max(np.linalg.norm(row[1]) for row in patches)/SOLAR_RADIUS_M}
                for mode in ("RAD2","RAD1","TNR"):
                    status,n=receiver_coverage(0,spectra[mode+"_frequency_Hz"],
                                spectra[mode+"_sample_count"],f_range,rx_range,dt)
                    row[mode+"_support"]=status
                    row[mode+"_sampled_frequency_time_cells"]=n
                rows.append(row)
                plotted[(scope,t,side,h)].append(row)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    # Never link two snapshots across a missing state. In particular,
    # the archive ends after its three covered knots with no late arc.
    series=defaultdict(list)
    for row in rows:
        series[(row["scope"],row["scenario"],row["side"],row["harmonic"])].append(row)
    drifts=[]
    grouped_states=defaultdict(list)
    for state in groups:
        grouped_states[state["scope"],state["scenario"]].append(state)
    for (scope,scenario,side,h),history in series.items():
        expected=sorted(grouped_states[scope,scenario],key=lambda row:row["epoch_s_from_0955"])
        values={utc(r["epoch_solar_utc"]):r for r in history}
        if len(values)!=len(history):
            raise ValueError("duplicate scenario, resolution and density-scale epoch")
        for earlier,later in zip(expected,expected[1:]):
            a,b=(values.get(archive_origin+timedelta(seconds=x["epoch_s_from_0955"]))
                 for x in (earlier,later))
            if a is None or b is None:
                continue
            secular=drift_envelope(
                (a["frequency_low_Hz"],a["frequency_high_Hz"]),
                (b["frequency_low_Hz"],b["frequency_high_Hz"]),
                (a["rx_low_s"],a["rx_high_s"]),(b["rx_low_s"],b["rx_high_s"]))
            if secular is not None:
                drifts.append(dict(scope=scope,scenario=scenario,side=side,harmonic=h,
                                  from_solar_utc=a["epoch_solar_utc"],to_solar_utc=b["epoch_solar_utc"],
                                  minimum_Hz_s=secular[0],maximum_Hz_s=secular[1]))
    with TemporaryDirectory(dir=args.output.parent,prefix=".radio-density-") as work:
        out=Path(work)/"complete"
        out.mkdir()
        with (out/"frequency-brackets.csv").open("w",newline="") as stream:
            w=csv.DictWriter(stream,fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        with (out/"endpoint-drift-brackets.csv").open("w",newline="") as stream:
            w=csv.DictWriter(stream,fieldnames=list(drifts[0]))
            w.writeheader()
            w.writerows(drifts)
        if args.plot:
            preview(out/"wind-shock-frequency-brackets.png",spectra,
                    np.arange(spectra["RAD2_sample_count"].shape[1])*dt,plotted)
        report={"schema":"bastille-radio-density-v1", "physical_admission":"SKIP",
                "scope":"Conditional frequency coverage; no lane selection or radio fit",
                "radio_clock_utc":wind_receipt["receive_clock_utc"],
                "wind_position_support_reception_utc":"2000-07-14",
                "wind_geocentric_bound_m":wind_bound,"max_geocentric_clock_bracket_s":wind_bound/C_M_S,
                "accepted_patch_counts":dict(scopes),"modeled_envelopes":len(rows),
                "frequency_table_sha256":digest(out/"frequency-brackets.csv"),
                "endpoint_drift_rows":len(drifts),
                "endpoint_drift_strictly_decreasing":sum(row["maximum_Hz_s"]<0 for row in drifts),
                "endpoint_drift_sha256":digest(out/"endpoint-drift-brackets.csv"),
                "input_manifest_sha256":digest(MANIFEST),"generator_sha256":digest(Path(__file__)),
                "piston_sha256":args.piston_sha256, "snapshot_support":groups,
                "sources_commitment":{key:item["sha256"] for key,item in pins["files"].items()},
                "warnings":["Vacuum path proxy. Unmodeled plasma group delay and uncertainty in LASCO emission epochs.",
                            "Frequency-center overlap excludes unsampled bins and is not emission identification.",
                            "Second burst is excluded from primary overlap. No model has a scored match."]}
        (out/"receipt.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
        out.rename(args.output)


if __name__=="__main__":
    main()
