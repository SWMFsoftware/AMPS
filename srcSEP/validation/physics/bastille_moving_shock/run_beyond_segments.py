"""Checkpoint, resume and assemble a Bastille continuation on UTC hour cuts."""

import argparse
import json
from pathlib import Path
import shutil
import subprocess
import time

from run_beyond_1au import CONTINUATION, DESIGN, cases, verify, write_inputs
from run_tube_pilot import CLOCK, build, digest, utc


def load(path):
    return json.loads(path.read_text())


def get_bounds(args):
    start = (utc(args.start)-CLOCK).total_seconds() if args.start else 0.
    end = (utc(args.end)-CLOCK).total_seconds() if args.end else 0.
    return start,end


def run_segment(args):
    design, inherited=load(CONTINUATION),load(DESIGN)
    if digest(DESIGN)!=design["inherited_pilot"]["sha256"]:
        raise ValueError("inherited design changed")
    case=next(c for c in cases("campaign") if c.name==args.case)
    start,end=get_bounds(args)
    stop=(utc(design["front"]["end_utc"])-CLOCK).total_seconds()
    if bool(start)!=bool(args.previous):
        raise ValueError("a resumed segment requires the previous completed segment")
    folder=args.output.resolve()
    exe=args.executable.resolve()
    prepared=write_inputs(folder,case,stop,design,inherited,"campaign")
    parameters=folder/"continuation.txt"
    parameters.write_text(parameters.read_text().strip()+f" {start} {end}\n")
    inputs={k:v for k,v in prepared.items() if k!="continuation.txt"}
    incoming=None
    executable_hash=digest(exe)
    if start:
        prior=load(args.previous/"segment.json")
        checkpoint=args.previous/"restart-out.txt"
        incoming=digest(checkpoint)
        if (prior["end"]!=start or prior["status"]!="PASS" or
                prior["restart_out_sha256"]!=incoming or prior["executable_sha256"]!=executable_hash or
                base_operands(folder)!=base_operands(args.previous)):
            raise ValueError("restart inputs do not match the preceding accepted segment")
        shutil.copyfile(checkpoint,folder/"restart-in.txt")
    cmd=[exe,folder,folder/"parameters.txt",folder/"history.csv",folder/"spectra.csv",
         folder/"hourly.csv","--beyond-1au"]
    begin=time.monotonic()
    with (folder/"process.log").open("w") as log:
        log.write(json.dumps(list(map(str,cmd)))+"\n")
        log.flush()
        process=subprocess.run(cmd,stdout=log,stderr=log)
    result=dict(start=start,end=end or stop,status="PASS" if process.returncode==0 else "ERROR",
                wall_s=time.monotonic()-begin,returncode=process.returncode,executable_sha256=executable_hash,
                restart_in_sha256=incoming,continuation_sha256=digest(parameters),inputs_sha256=inputs,
                restart_out_sha256=digest(folder/"restart-out.txt") if end and not process.returncode else None)
    (folder/"segment.json").write_text(json.dumps(result,indent=2)+"\n")
    print(f"{folder.name} {result['status']} in {result['wall_s']:.0f} s",flush=True)
    return process.returncode


def base_operands(folder):
    # Only the final two continuation fields vary between processes. Hash
    # all other inputs before trusting a checkpoint on a different run.
    fields=(folder/"continuation.txt").read_text().split()
    if len(fields)!=14:
        raise ValueError("missing segment bounds in the continuation deck")
    return (fields[:-2],*[digest(folder/p) for p in
                          ("conditional.event","analytic_quadrupole.csv","parameters.txt")])


def joined_outputs(out, segments):
    # Segment accumulators are empty at the cut. Concatenate accepted rows
    # directly and refuse different column layouts before scoring.
    names=("history.csv","spectra.csv","hourly.csv","cohorts.csv","cohort-hourly.csv")
    for name in names:
        with (out/name).open("wb") as stream:
            header=None
            for directory in segments:
                with (directory/name).open("rb") as rows:
                    first=rows.readline()
                    if header is None:
                        header=first
                        stream.write(header)
                    elif header!=first:
                        raise ValueError(f"different segment headers for {name}")
                    shutil.copyfileobj(rows,stream)
    return names


def assemble(args):
    parts=[(p,load(p/"segment.json")) for p in args.segments]
    end,previous_hash=0.,None
    digests={r["executable_sha256"] for _,r in parts}
    if len(digests)!=1:
        raise ValueError("segmented run used different executables")
    for directory,part in parts:
        if (part["start"]!=end or part["status"]!="PASS" or part["restart_in_sha256"]!=previous_hash or
                digest(directory/"continuation.txt")!=part["continuation_sha256"] or
                base_operands(directory)!=base_operands(parts[0][0])):
            raise ValueError("segments are inconsistent or discontinuous")
        end,previous_hash=part["end"],part["restart_out_sha256"]
        if previous_hash and digest(directory/"restart-out.txt")!=previous_hash:
            raise ValueError("segment restart output changed")
    if previous_hash is not None:
        raise ValueError("final segment must reach the campaign stop")
    # Each segment is written with the same CSV schema and closes on an
    # accepted step and a full hour. Stream the exact accepted records into
    # the final history without averaging, interpolation or reset rows.
    out=args.output
    out.mkdir()
    joined_outputs(out,[p for p,_ in parts])
    for name in ("crossing.csv","conditional.event","analytic_quadrupole.csv","parameters.txt"):
        shutil.copyfile(parts[0][0]/name,out/name)
    case=next(c for c in cases("campaign") if c.name==args.case)
    result=verify(out,case,end)
    result.update(configuration=vars(case),segments=[str(p) for p,_ in parts],
                  segment_receipts_sha256=[digest(p/"segment.json") for p,_ in parts])
    (out/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(f"assembled {args.case} {result['status']}")
    return 0 if result["status"]=="PASS" else 1


def smoke(args):
    out=args.output.resolve()
    out.mkdir(parents=True)
    exe=args.executable.resolve() if args.executable else build(out)
    design,inherited=load(CONTINUATION),load(DESIGN)
    case=next(c for c in cases("smoke") if c.name=="thin-parker-audit")
    # Put the split at the first complete output boundary after crossing.
    # Run a complete hour on the restored state so a dropped cohort or
    # double-counted fluence cannot hide in the initial restart record.
    pivot=(utc("2000-07-15T15:00:00Z")-CLOCK).total_seconds()
    stop=pivot+3600
    direct,first,second,combined=[out/p for p in ("direct","first","second","joined")]
    for folder,start,end in ((direct,0.,0.),(first,0.,pivot),(second,pivot,0.)):
        write_inputs(folder,case,stop,design,inherited,"smoke")
        params=folder/"continuation.txt"
        params.write_text(params.read_text().strip()+f" {start} {end}\n")
        if start:
            shutil.copyfile(first/"restart-out.txt",folder/"restart-in.txt")
        command=[exe,folder,folder/"parameters.txt",folder/"history.csv",
                 folder/"spectra.csv",folder/"hourly.csv","--beyond-1au"]
        with (folder/"process.log").open("w") as log:
            subprocess.run(command,stdout=log,stderr=log,check=True)
    combined.mkdir()
    filenames=joined_outputs(combined,(first,second))
    for name in filenames:
        if digest(combined/name)!=digest(direct/name):
            raise ValueError(f"restart changed {name}")
    if digest(first/"crossing.csv")!=digest(direct/"crossing.csv"):
        raise ValueError("segmented run changed the crossing checkpoint")
    check=verify(direct,case,stop)
    if check["status"]!="PASS":
        raise ValueError("uninterrupted continuation failed its cohort ledger")
    (out/"result.json").write_text(json.dumps(dict(status="PASS",stop_s=stop,split_s=pivot,
        bitwise_files=list(filenames),checkpoint_sha256=digest(first/"restart-out.txt"),
        direct=check),indent=2)+"\n")
    print("[BDAY-T04] PASS active continuation checkpoint and UTC-hour restart")
    return 0


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    sub=parser.add_subparsers(dest="command",required=True)
    run=sub.add_parser("run",help="run one segment with the production tube driver")
    run.add_argument("output",type=Path)
    run.add_argument("--executable",type=Path,required=True)
    run.add_argument("--case",default="broad-parker-refined")
    run.add_argument("--start")
    run.add_argument("--end")
    run.add_argument("--previous",type=Path)
    joined=sub.add_parser("assemble",help="verify and join completed segments for one full history")
    joined.add_argument("output",type=Path)
    joined.add_argument("segments",type=Path,nargs="+")
    joined.add_argument("--case",default="broad-parker-refined")
    test=sub.add_parser("smoke")
    test.add_argument("output",type=Path)
    test.add_argument("--executable",type=Path)
    args=parser.parse_args()
    return {"run":run_segment,"assemble":assemble,"smoke":smoke}[args.command](args)


if __name__ == "__main__":
    raise SystemExit(main())
