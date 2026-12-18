#!/usr/bin/env python3
"""Prepare and launch the four matched fixed-AMR lunar wake runs."""

import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time

from verify_pilot import add_settings, digest, replace_setting, require


STREAMS = {
    "A": ("native-constrained-amr", True, 8),
    "B": ("composite-nodal", True, 8),
    "C": ("native-constrained-amr", False, 8),
    "D": ("native-constrained-amr", True, 16),
}
RANKS = 4
STORAGE = """
#begin bounded_openmp: ecsim
mode = reference
deposit = serial
operator = serial
mover = blocks
diagnostics = summary
shape = compact
curl = packed
#end bounded_openmp
"""


def timestamp():
    return datetime.now(timezone.utc).isoformat()


def write_json(path, record):
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(record, indent=2, allow_nan=False)+"\n")
    temporary.replace(path)


def select_cores():
    cores = {}
    for cpu in sorted(os.sched_getaffinity(0)):
        topology = Path(f"/sys/devices/system/cpu/cpu{cpu}/topology")
        identity = tuple((topology/key).read_text().strip()
                         for key in ("physical_package_id", "core_id"))
        cores.setdefault(identity, cpu)
    require(len(cores)>=RANKS*len(STREAMS), "campaign needs 16 available physical cores")
    return list(cores.values())[:RANKS*len(STREAMS)]


def prepare(build, template, output, steps, sample_every):
    require(0 < sample_every <= steps, "sample cadence must be within the run")
    project = Path(__file__).resolve().parents[2]
    revision = subprocess.check_output(["git","rev-parse","HEAD"],cwd=project,text=True).strip()
    require((build/"source-revision").read_text().strip()==revision,
            "build and project revisions differ")
    for line in (build/"source-overlay.sha256").read_text().splitlines():
        expected, relpath = line.split(maxsplit=1)
        if relpath!="input/moon-plasma.in":
            require(digest(project/relpath)==expected, f"build source differs at {relpath}")
    exe_hash = digest(build/"amps")
    require(exe_hash==(build/"amps.sha256").read_text().split()[0], "executable hash differs")
    base = template.read_text()
    benchmark = {
        "base_cells":"16", "box_width_km":"13584", "refined_width_km":"6792",
        "radius_km":"1737.4", "step_s":"0.1", "wind_km_s":"-300 0 0",
        "imf_nt":"0 1.5 0", "seed":"8054", "density_cm3":"0.00020027698558307638",
        "electron_temperature_k":"60000", "ion_temperature_k":"60000",
        "ion_electron_mass_ratio":"16", "light_speed_km_s":"3000",
        "max_iter_per_call":"60", "max_restarts":"4",
    }
    for key,value in benchmark.items():
        require(replace_setting(base,key,value).splitlines()==base.splitlines(),
                f"campaign expects the standard {key} setting")
    cpus = select_cores()
    output.mkdir()
    shutil.copy2(build/"amps",output/"amps")
    shutil.copy2(template,output/"template.in")
    for name in ("source-overlay.sha256", "source-revision", "moon-plasma.input.Assembled"):
        shutil.copy2(build/name,output/name)
    common = {
        "created_at_utc":timestamp(), "source_revision":revision, "build_directory":str(build),
        "executable_sha256":exe_hash, "template_sha256":digest(template), "steps":steps,
        "sample_every":sample_every, "dt_s":0.1, "ranks":RANKS, "threads":1,
        "seed":8054, "box_width_m":13584000., "refined_width_m":6792000.,
        "lunar_radius_m":1737400., "density_m3":0.00020027698558307638*1e6,
        "wind_speed_m_s":300000., "ambient_B_T":[0.,1.5e-9,0.],
        "observation_inputs":[], "streams":list(STREAMS),
    }
    for index,(name,(method,body,ppc)) in enumerate(STREAMS.items()):
        directory = output/name
        directory.mkdir()
        deck = base
        settings = {"steps":steps,"sample_every":sample_every,"method":method,
                    "body":"on" if body else "off","markers_per_fine_cell":ppc}
        for key,value in settings.items():
            deck = replace_setting(deck,key,value)
        if method=="composite-nodal":
            deck = re.sub(r"#begin native_source: ecsim\n.*?#end native_source\n","",deck,flags=re.S)
        if not body:
            deck = re.sub(r"#begin material: sphere\n.*?#end material\n","",deck,flags=re.S)
        deck = add_settings(deck,"field_boundary = characteristic\nreservoir_faces = all\n"
                            "sample_planes = on\nhistogram_max_km_s = 1000")
        path = directory/"run.in"
        path.write_text(deck+STORAGE)
        ranks = cpus[index*RANKS:(index+1)*RANKS]
        command = ["taskset","--cpu-list",",".join(map(str,ranks)),"mpiexec","-n",str(RANKS),
                   "--bind-to","none","../amps","-i","run.in"]
        write_json(directory/"run_manifest.json",{
            "stream":name, "method":method, "body":body, "markers_per_fine_cell":ppc,
            "ranks":RANKS, "cpus":ranks, "command":command, "input_sha256":digest(path),
            "observation_inputs":[], "source_revision":revision, "executable_sha256":exe_hash,
        })
    write_json(output/"campaign.json",common)


def run(output):
    common = json.loads((output/"campaign.json").read_text())
    require(digest(output/"amps")==common["executable_sha256"], "campaign executable hash differs")
    cases = {}
    for name in common["streams"]:
        directory = output/name
        run_manifest = json.loads((directory/"run_manifest.json").read_text())
        require(digest(directory/"run.in")==run_manifest["input_sha256"],
                f"{name} input hash differs")
        cases[name] = run_manifest
    with (output/"launch-started").open("x") as marker:
        marker.write(timestamp()+"\n")
    environment = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    jobs = {}
    for name,run_manifest in cases.items():
        directory = output/name
        started_at = timestamp()
        start = time.monotonic()
        try:
            with (directory/"stdout.log").open("x") as log:
                job = subprocess.Popen(run_manifest["command"],cwd=directory,env=environment,
                                       stdout=log,stderr=subprocess.STDOUT)
        except OSError as error:
            write_json(directory/"exit.json",{"error":str(error),"finished_at_utc":timestamp()})
        else:
            jobs[name] = (job,start)
            write_json(directory/"launch.json",{"pid":job.pid,"started_at_utc":started_at})
    while jobs:
        for name,(job,start) in list(jobs.items()):
            returncode = job.poll()
            if returncode is not None:
                write_json(output/name/"exit.json",{
                    "returncode":returncode,"wall_seconds":time.monotonic()-start,
                    "finished_at_utc":timestamp()})
                del jobs[name]
        if jobs:
            time.sleep(1)
    analyzer = Path(__file__).with_name("analyze_wake_campaign.py")
    return subprocess.run([sys.executable,"-B",str(analyzer),str(output)]).returncode


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action",required=True)
    setup = commands.add_parser("prepare")
    setup.add_argument("build",type=Path)
    setup.add_argument("template",type=Path)
    setup.add_argument("output",type=Path)
    setup.add_argument("--steps",type=int,default=1800)
    setup.add_argument("--sample-every",type=int,default=20)
    launch = commands.add_parser("run")
    launch.add_argument("output",type=Path)
    args = parser.parse_args()
    try:
        if args.action=="prepare":
            prepare(args.build.resolve(),args.template.resolve(),args.output.resolve(),args.steps,args.sample_every)
            return 0
        return run(args.output.resolve())
    except (OSError,ValueError) as error:
        parser.exit(2,f"{error}\n")


if __name__=="__main__":
    raise SystemExit(main())
