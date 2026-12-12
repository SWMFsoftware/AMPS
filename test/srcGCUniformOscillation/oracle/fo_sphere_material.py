#!/usr/bin/env python3
"""Check one production step after actual SW-1 input parsing and material dispatch.

The exact reference for the explicit unity/absorb input is the same initial
value problem with an omitted block. Read the canonical physical records from
the K1 diagnostic so equality includes particle states and both field levels.
The ambipolar contact algorithm has an independent charge/flux test card.
"""
import argparse
import json
import os
from pathlib import Path
import subprocess

from fo_ecsim_restart import run, read, compare

HEADER = "#begin material: sphere\n"
FOOTER = "#end material\n"
TAG = "ECSIM_SPHERE_MATERIAL_V1 "
INVALID = "relative_permittivity must be one positive finite dimensionless number"
CONTRAST = "ECSIM_SPHERE_MATERIAL_UNSUPPORTED_NONUNITY"


def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("binary", type=Path)
    args.add_argument("output", type=Path)
    args.add_argument("--old-checkpoint", type=Path, help="pre-material bounded one-rank K1 checkpoint at completed step 3")
    options = args.parse_args()
    binary = options.binary.resolve()
    root = options.output.resolve()
    root.mkdir()
    result = {}
    named = ("#begin application: sw1\nbody = sphere\n#begin case: requested\n"
             "#begin field_solver: ecsim\nfilter = off\n#end field_solver\n"
             + HEADER + "relative_permittivity = 1\nparticle_boundary = absorb\n" + FOOTER +
             "#end case\n#end application\n")
    cases = [
        ("baseline", None, None, "absorb", 1),
        ("empty", HEADER+FOOTER, None, "absorb", 1),
        ("direct-unity", HEADER+"relative_permittivity = 1.0\n"+FOOTER, None, "absorb", 1),
        ("named-unity", named, None, "absorb", 1),
        ("four-rank-baseline", None, None, "absorb", 4),
        ("four-rank-unity", named, None, "absorb", 4),
        ("four-rank-ambipolar", HEADER+"particle_boundary = ambipolar\n"+FOOTER, None, "ambipolar", 4),
        ("named-no-body", named.replace("body = sphere", "body = none"), "sphere material requires body = sphere", "", 1),
    ]
    for name, value, error in (("zero","0",INVALID),("negative","-1",INVALID),("nan","NaN",INVALID),
                               ("infinity","inf",INVALID),("trailing-unit","1 F/m",INVALID),
                               ("contrast","2",CONTRAST),("one-ulp-contrast","1.0000000000000002",CONTRAST)):
        cases.append((name,HEADER+"relative_permittivity = "+value+"\n"+FOOTER,error,"",1))
    for name,body,error in (
        ("misspelled","relative_permttivity = 1","unknown sphere material key"),
        ("duplicate","relative_permittivity = 2\nrelative_permittivity = 1","duplicate key"),
        ("unknown-boundary","particle_boundary = specular","particle_boundary must be absorb, ambipolar, or reflect")):
        cases.append((name,HEADER+body+"\n"+FOOTER,error,"",1))
    for name, document, error, policy, ranks in cases:
        work=root/name
        try:
            cli=[]
            if document is not None:
                deck=root/(name+".in")
                deck.write_text(document)
                cli=["-i",deck]
                if document.startswith("#begin application"):
                    cli+=["-case","requested"]
            log=run(binary,work,ranks,1,cli,error)
            records=[json.loads(row[len(TAG):]) for row in log.splitlines() if row.startswith(TAG)]
            if error:
                if records or "K1_SETUP 1 " in log:
                    raise AssertionError("refused material produced a solve or successful material receipt")
            else:
                expected={"relative_permittivity":1,"units":"dimensionless",
                          "operator":"homogeneous-maxwell","particle_boundary":policy}
                if records!=[expected]:
                    raise AssertionError(f"material receipt mismatch: {records}")
                if policy=="absorb" and name not in ("baseline","four-rank-baseline"):
                    reference=root/("baseline" if ranks==1 else "four-rank-baseline")
                    for key in ("fields","corners","markers"):
                        compare(read(work,key,1,ranks),read(reference,key,1,ranks),exact=True)
            result[name]={"status":"PASS","ranks":ranks}
        except (ValueError,RuntimeError,AssertionError,OSError,subprocess.TimeoutExpired) as problem:
            result[name]={"status":"FAIL" if isinstance(problem,AssertionError) else "ERROR","reason":str(problem)}
        print(name,result[name],flush=True)
    # The charge/impact driver owns a material-only input reader. Exercise
    # its collective parse separately from the normal SW-1 document and
    # require the physical signed-transfer test to complete with unity.
    for name,file_name,error in (("charge-reader-valid","direct-unity.in",None),
                                 ("charge-reader-invalid","negative.in","ECSIM_SPHERE_MATERIAL_INVALID_INPUT"),
                                 ("charge-reader-contrast","contrast.in",CONTRAST)):
        work=root/name
        work.mkdir()
        try:
            with (work/"run.log").open("w") as stream:
                process=subprocess.run(["mpiexec","-n","1",str(binary),"--fo-body-charge","ion","store",
                                        "-i",str(root/file_name)],cwd=work,stdout=stream,stderr=subprocess.STDOUT,
                                       timeout=240,env={**os.environ,"OMP_NUM_THREADS":"1"})
            log=(work/"run.log").read_text()
            if error:
                if error not in log or "FO_INSULATING_BODY_V1" in log or TAG in log:
                    raise AssertionError("charge driver failed to refuse the requested material")
            else:
                if process.returncode:
                    raise RuntimeError("charge reader test did not complete")
                records=[json.loads(row[len(TAG):]) for row in log.splitlines() if row.startswith(TAG)]
                verified=[row for row in log.splitlines() if row.startswith("FO_INSULATING_BODY_V1")]
                if (len(records)!=1 or records[0].get("relative_permittivity")!=1 or
                    len(verified)!=1 or not verified[0].endswith(" PASS")):
                    raise AssertionError("charge reader failed to qualify its unity setting and actual transfer")
            result[name]={"status":"PASS","ranks":1}
        except (ValueError,RuntimeError,AssertionError,OSError,subprocess.TimeoutExpired) as problem:
            result[name]={"status":"FAIL" if isinstance(problem,AssertionError) else "ERROR","reason":str(problem)}
        print(name,result[name],flush=True)
    # Both material variants must be bound to the pair manifest before
    # native records are read. A different per-cell admission law would
    # reinterpret the owner's persisted history on the next sweep.
    for variant,other in (("absorb","ambipolar"),("ambipolar","absorb")):
        key=f"restart-{variant}"
        try:
            deck=root/("direct-unity.in" if variant=="absorb" else "four-rank-ambipolar.in")
            wrong=root/("direct-unity.in" if other=="absorb" else "four-rank-ambipolar.in")
            writer=root/(key+"-writer")
            generation=writer/"pair"
            run(binary,writer,1,3,["-i",deck,"--ecsim-checkpoint",generation])
            whole=root/(key+"-whole")
            resumed=root/(key+"-resumed")
            run(binary,whole,1,4,["-i",deck])
            run(binary,resumed,1,4,["-i",deck,"--ecsim-resume",generation])
            for kind in ("fields","corners","markers"):
                compare(read(writer,kind,3,1),read(resumed,kind,3,1),exact=True)
                compare(read(whole,kind,4,1),read(resumed,kind,4,1))
            run(binary,root/(key+"-wrong"),1,4,["-i",wrong,"--ecsim-resume",generation],
                "ECSIM_RESTART_INCOMPATIBLE_DESCRIPTOR")
            result[key]={"status":"PASS","ranks":1}
        except (ValueError,RuntimeError,AssertionError,OSError,subprocess.TimeoutExpired) as problem:
            result[key]={"status":"FAIL" if isinstance(problem,AssertionError) else "ERROR","reason":str(problem)}
        print(key,result[key],flush=True)
    if options.old_checkpoint:
        key="restart-pre-material-default"
        try:
            old=options.old_checkpoint.resolve()
            target=root/key
            # The pre-material fixture inherited a 200-column GMRES cap.
            # Current defaults are hashed differently. Use the actual
            # historical cap for both trajectories so a material test
            # changes only the presence of the material block.
            legacy=root/"historical-solver.in"
            legacy.write_text("#begin linear_solver: ecsim\nmax_iter_per_call = 200\n#end linear_solver\n")
            cli=["-i",legacy]
            whole=root/(key+"-whole")
            run(binary,whole,1,4,cli)
            run(binary,target,1,4,cli+["--ecsim-resume",old])
            for kind in ("fields","corners","markers"):
                compare(read(old.parent,kind,3,1),read(target,kind,3,1),exact=True)
                compare(read(whole,kind,4,1),read(target,kind,4,1))
            result[key]={"status":"PASS","ranks":1}
        except (ValueError,RuntimeError,AssertionError,OSError,subprocess.TimeoutExpired) as problem:
            result[key]={"status":"FAIL" if isinstance(problem,AssertionError) else "ERROR","reason":str(problem)}
        print(key,result[key],flush=True)

    # Exercise the SW-1 named-case broadcast and the native manifest.
    # Keep geometry distinct from particle disposition, so the failed
    # restore changes just the contact algorithm with the same record size.
    key="restart-endpoint-geometry"
    try:
        deck=root/"named-endpoint.in"
        deck.write_text(named.replace("particle_boundary = absorb\n",
                                      "particle_boundary = absorb\nparticle_geometry = endpoint\n"))
        cli=["-i",deck,"-case","requested"]
        writer=root/(key+"-writer")
        generation=writer/"pair"
        log=run(binary,writer,4,3,cli+["--ecsim-checkpoint",generation])
        records=[json.loads(row[len(TAG):]) for row in log.splitlines() if row.startswith(TAG)]
        if len(records)!=1 or records[0].get("particle_geometry")!="endpoint":
            raise AssertionError("named-case MPI broadcast did not select endpoint geometry")
        whole=root/(key+"-whole")
        resumed=root/(key+"-resumed")
        run(binary,whole,4,4,cli)
        run(binary,resumed,4,4,cli+["--ecsim-resume",generation])
        for kind in ("fields","corners","markers"):
            compare(read(writer,kind,3,4),read(resumed,kind,3,4),exact=True)
            compare(read(whole,kind,4,4),read(resumed,kind,4,4))
        run(binary,root/(key+"-wrong"),4,4,
            ["-i",root/"named-unity.in","-case","requested","--ecsim-resume",generation],
            "ECSIM_RESTART_INCOMPATIBLE_DESCRIPTOR")
        result[key]={"status":"PASS","ranks":4}
    except (ValueError,RuntimeError,AssertionError,OSError,subprocess.TimeoutExpired) as problem:
        result[key]={"status":"FAIL" if isinstance(problem,AssertionError) else "ERROR","reason":str(problem)}
    print(key,result[key],flush=True)
    (root/"summary.json").write_text(json.dumps(result,indent=2)+"\n")
    return int(any(entry["status"]!="PASS" for entry in result.values()))


if __name__=="__main__":
    raise SystemExit(main())
