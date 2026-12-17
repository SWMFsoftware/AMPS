"""Exercise the spacecraft reconstruction and the linked Bastille tube pilot."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import math
from pathlib import Path
import os
import subprocess
import time

from run_beyond_1au import CONTINUATION, Case, verify, write_inputs
from run_tube_pilot import (CLOCK, DESIGN, DESIGN_SHA, END_S, FIELD_SHA, HERE, ROOT,
                            build, digest, load_history, seal, utc)


EXTERIOR_COUNTS = (56, 113, 227)


def check_exposures(path, stop):
    """Recount UTC coverage and nonnegative spectra without production code."""
    intervals = {}
    with path.open(newline="") as stream:
        for record in csv.DictReader(stream):
            start, end, coverage, low, high, intensity = (
                float(record[key]) for key in ("start_s", "stop_s", "covered_s",
                                               "T_low_MeV", "T_high_MeV", "j_per_cm2_s_sr_MeV"))
            # The deck starts at 10:45:48 UTC. Neither the 48 s before
            # the deck nor the period after the end adds exposure time.
            if end-start != 300 or (end-252) % 300 or not (0 < low < high and
                    math.isfinite(intensity) and intensity >= 0):
                raise ValueError(f"invalid observer row in {path}")
            if abs(coverage-(min(stop,end)-max(0,start))) > 5.e-10:
                raise ValueError(f"incorrect observer time coverage in {path}")
            spectrum = intervals.setdefault(start, [])
            if spectrum and spectrum[-1][1] != low:
                raise ValueError(f"non-contiguous observer energy bins in {path}")
            spectrum.append((low, high, intensity))
    if set(intervals) != set(range(-48, stop, 300)):
        raise ValueError(f"missing UTC exposures in {path}")
    edges = [[(lo,hi) for lo,hi,_ in bins] for bins in intervals.values()]
    if any(b!=edges[0] for b in edges[1:]) or not any(
            j>0 for bins in intervals.values() for _,_,j in bins):
        raise ValueError(f"missing observer signal or changing energy grid in {path}")
    # The complete exposures through 11:10 UTC belong to the empty
    # pre-injection interval of this sealed deck. Times before the deck
    # starts are represented by the separate coverage count.
    if any(j!=0 for t,bins in intervals.items() if t+300 <= 1452
           for _,_,j in bins):
        raise ValueError(f"unexpected pre-source signal in {path}")
    return len(intervals),len(edges[0])


def trial(executable, root, design, stop, momentum_resolution, count):
    path = root/(f"exterior-{count}" if count else "legacy")
    inputs = seal(path,("nominal",1,False),stop,1,momentum_resolution,design,False)
    if count:
        config = path/"observer.txt"
        config.write_text(f"c7-v1 {count}\n")
        inputs[config.name] = digest(config)
    cmd = list(map(str,(executable,path,path/"parameters.txt",path/"history.csv",path/"spectra.csv",
                        path/"hourly.csv")))
    start = time.monotonic()
    with (path/"process.log").open("w") as log:
        log.write(json.dumps(cmd)+"\n")
        log.flush()
        subprocess.run(cmd,cwd=ROOT,stdout=log,stderr=subprocess.STDOUT,check=True)
    elapsed = time.monotonic()-start
    rows = load_history(path/"history.csv",stop)
    residual = max(abs(row[key]) for row in rows for key in ("number_residual","energy_residual"))
    if residual>1.e-8:
        raise ValueError(f"{path} changed the particle or energy conservation ledger")
    summary = {"status":"PASS","clock_utc":CLOCK.isoformat()+"Z","wall_s":elapsed,
               "inputs_sha256":inputs,"exterior_cells":count or 56,
               "number_energy_residual":residual,"ledger_tolerance":1.e-8,
               **{file+"_sha256":digest(path/(file+".csv")) for file in ("history","spectra","hourly")}}
    if count:
        filename = path/"observer-exposures.csv"
        exposures,bins = check_exposures(filename,stop)
        summary.update(observer_exposures_sha256=digest(filename), exposures=exposures, energy_bins=bins)
        # Independently count crossings in the geometric outer grid.
        # The detector is fixed at radius 1 AU. The normalized logarithmic
        # coordinate times count selects its current mesh interval.
        au=149597870700.
        prior=None
        changes=[]
        for row in rows:
            r=row["R_m"]
            exponent=math.log((au-r)/2.e8)/math.log((2*au-r)/2.e8)
            cell=math.floor(exponent*count)
            if prior is not None and prior!=cell:
                changes.append([row["stop_s"],max(prior,cell)/count])
            prior=cell
        summary["exterior_face_changes"]=changes
    (path/"observer-receipt.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
    return path.name,summary


def passage_trial(executable, root, design, continued, observe):
    """Run the same radial transport through event crossing on each arm."""
    path = root / ("passage-observer" if observe else "passage-legacy")
    case = Case("radial-1au-crossing", broad=False)
    stop = END_S + 300
    inputs = write_inputs(path, case, stop, continued, design, "smoke")
    if observe:
        # Match the original 56 exterior cells on both arms so a change in
        # the transport output cannot hide in a grid refinement difference.
        config = path / "observer.txt"
        config.write_text("c7-v2 56\n")
        inputs[config.name] = digest(config)
    cmd = list(map(str, (executable, path, path/"parameters.txt", path/"history.csv",
                         path/"spectra.csv", path/"hourly.csv", "--beyond-1au")))
    start = time.monotonic()
    with (path/"process.log").open("w") as log:
        log.write(json.dumps(cmd)+"\n")
        log.flush()
        subprocess.run(cmd,cwd=ROOT,stdout=log,stderr=subprocess.STDOUT,check=True)
    receipt = verify(path, case, stop)
    if receipt["status"] != "PASS" or receipt["test_particle_screen"] != "PASS":
        raise ValueError(f"unqualified continuation {path}")
    receipt.update(inputs_sha256=inputs, wall_s=time.monotonic()-start)
    if observe:
        file = path / "observer-exposures.csv"
        exposures, bins = check_exposures(file, stop)
        # The modeled front reaches 1 AU at 14:37 UTC. Independently cut
        # the 300 s exposure at that known epoch. Both sides must contribute
        # on the same original 14:35–14:40 time bin.
        crosses = []
        residual = 0.
        with file.open(newline="") as stream:
            for row in csv.DictReader(stream):
                a, b, t, mean, up, down, left, right = (
                    float(row[key]) for key in (
                        "start_s","stop_s","covered_s","j_per_cm2_s_sr_MeV",
                        "upstream_covered_s","downstream_covered_s",
                        "upstream_fluence_per_cm2_sr_MeV","downstream_fluence_per_cm2_sr_MeV"))
                expected_up = max(0., min(b, END_S)-max(a,0.))
                expected_down = max(0., min(b, stop)-max(a,END_S))
                if (abs(up-expected_up)>1.e-8 or abs(down-expected_down)>1.e-8
                        or min(left, right)<0 or (up==0 and left!=0) or (down==0 and right!=0)):
                    raise ValueError(f"the exposure used the wrong shock side at elapsed {a}")
                residual = max(residual, abs(left+right-t*mean)/max(t*mean,1.e-300))
                if a < END_S < b:
                    crosses.append((left, right))
        if residual>1.e-12 or len(crosses)!=bins or not any(a>0 and b>0 for a,b in crosses):
            raise ValueError("missing independent shock-side fluences or inconsistent total intensity")
        receipt.update(observer_exposures_sha256=digest(file), exposures=exposures, energy_bins=bins,
                       fluence_partition_relative_error=residual, fluence_partition_tolerance=1.e-12,
                       crossing_window_utc=["2000-07-15T14:35:00Z","2000-07-15T14:40:00Z"],
                       crossing_upstream_s=120., crossing_downstream_s=180.)
    (path/"observer-receipt.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    return path.name, receipt


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("--early",action="store_true",help="extend the historical conditional deck through July 14 18:00 UTC")
    args=parser.parse_args()
    root=args.output.resolve()
    root.mkdir(parents=True)
    design=json.loads(DESIGN.read_text())
    if (digest(DESIGN)!=DESIGN_SHA or digest(HERE/"analytic_quadrupole.csv")!=FIELD_SHA
            or digest(HERE/"conditional.event")!=design["pilot_background_only"]["input_sha256"]):
        raise ValueError("modified pilot design or field")
    compiler=os.getenv("CXX","g++")
    sources = ("check_spacecraft_observer.cpp", "check_curved_spacecraft_observer.cpp")
    # The curved fixture isolates the observation operator from unknown
    # spacecraft connectivity. The linked historical runs below verify
    # that sharing the reconstruction leaves the existing solver intact.
    start=time.monotonic()
    component_times={}
    with (root/"observer-build.log").open("w") as log:
        for source in sources:
            target=root/Path(source).stem
            cmd=[compiler,"-O2","-g","-std=c++17","-Wall","-Wextra","-Wpedantic","-Werror",
                 HERE/source,"-o",target]
            log.write(json.dumps(list(map(str,cmd)))+"\n")
            log.flush()
            begin_build=time.monotonic()
            subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True)
            begin_case=time.monotonic()
            subprocess.run([target],check=True)
            component_times[source]={"build_wall_s":begin_case-begin_build,
                                     "case_wall_s":time.monotonic()-begin_case}
    executable=build(root)
    stop=int((utc("2000-07-14T18:00:00Z")-CLOCK).total_seconds()) if args.early else 3600
    with ThreadPoolExecutor(max_workers=4) as pool:
        cases=dict(pool.map(lambda count:trial(executable,root,design,stop,64 if args.early else 16,count),
                             (0,*EXTERIOR_COUNTS)))
    legacy,nominal=cases["legacy"],cases["exterior-56"]
    if any(legacy[key]!=nominal[key] for key in ("history_sha256","spectra_sha256","hourly_sha256")):
        raise ValueError("C7 sampling changed legacy results on the same mesh")
    print(f"[BDAY-O04] PASS byte-identical legacy fields on 56 cells; {nominal['exposures']} native exposures")
    if any(math.gcd(a,b)!=1 for i,a in enumerate(EXTERIOR_COUNTS) for b in EXTERIOR_COUNTS[i+1:]):
        raise ValueError("refinement reuses exterior interior faces")
    if args.early and any(not cases[f"exterior-{n}"]["exterior_face_changes"]
                          for n in EXTERIOR_COUNTS):
        raise ValueError("early sensitivity did not cross an outer-grid face")
    print("[BDAY-O05] PASS non-nested 56/113/227 exterior meshes, all conservation ledgers checked")
    continued=json.loads(CONTINUATION.read_text())
    if digest(DESIGN)!=continued["inherited_pilot"]["sha256"]:
        raise ValueError("modified continuation predecessor")
    with ThreadPoolExecutor(max_workers=2) as pool:
        passage=dict(pool.map(lambda enabled:passage_trial(executable,root,design,continued,enabled),
                              (False, True)))
    if passage["passage-legacy"]["outcomes_sha256"] != passage["passage-observer"]["outcomes_sha256"]:
        raise ValueError("shock crossing observer changed transport or cohort outputs")
    print("[BDAY-O07] PASS linked through-1-AU exposure with 120 s upstream and 180 s downstream; "
          "legacy transport and cohort outputs byte-identical")
    result={"scope":"historical-clock radial virtual observer, prescribed Parker pilot through shock passage",
            "observational_status":"SKIP","clock_utc":CLOCK.isoformat()+"Z","wall_s":time.monotonic()-start,
            "observer_components":component_times,
            "executable_sha256":digest(executable),"cases":{**cases,**passage},
            "continuation_input_sha256":digest(CONTINUATION),
            "source_sha256": {p:digest(HERE/p) for p in ("tube_pilot.cpp","spacecraft_observer.h",
                                                        "curved_spacecraft_observer.h",*sources,
                                                        Path(__file__).name)}}
    (root/"results.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
