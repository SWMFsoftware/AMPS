"""C3 configure-time refusal controls. Run only in a dedicated AMPS checkout.

The caller supplies an independently prepared private tree and a new results
directory. Each variant runs the real Perl configure path, first pinning its
deck in a fresh manifest. No source file in the caller's checkout is edited.
Configure the private tree with the same compiler and installed SHARE
headers as the frozen positive build. Pass that build's actual compile log
as the third argument. The source template must have the frozen SHA-256.
"""
import argparse
from collections import namedtuple
import hashlib
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys

BASE_SHA = "0537030bf21801d4b8007200e5f30bc43fb8fc1d14279c948e16e0e014696340"
OWNER = "test/srcGCUniformOscillation"
Case = namedtuple("Case","name add expected")


def refusal_at_directive(log, diagnostic, filename, number):
    """Match the diagnostic and location together on the refusal line."""
    site=f"{filename}:{number}"
    matches=[line for line in log.splitlines() if diagnostic in line and site in line]
    if diagnostic.startswith("unknown define"):
        matches=[line for line in matches if "(general, " in line]
    return bool(matches)


def check_presence_at_consumer(tree, case, expected, build_log):
    """Preprocess exactly up to the actual driver guard, with its build flags.

    The omitted switch on the pure-orbit deck deliberately chooses a driver
    for GC-capable builds. Compiling the rest would fail a different guard.
    Taking the prefix at the original #ifdef proves the actual decision there.
    """
    lines=[l for l in Path(build_log).read_text().splitlines()
           if l.startswith("mpicxx ") and " -c " in l and "main.cpp -o main.o" in l]
    if not lines: raise ValueError("missing driver compiler command")
    args=shlex.split(lines[0])
    old=next(Path(a[2:]).parents[1] for a in args if a.startswith("-I") and a.endswith("/build/main"))
    prefix=[]
    # Reuse include order, language dialect and preprocessor -D/-U options.
    # Absolute paths into the frozen build are rebased to this case so that
    # its own generated driver headers decide the branch. Keeping the old
    # include paths would silently test the positive build in both cases.
    i=1
    while i<len(args):
        arg=args[i]
        if arg in ("-D","-U"):
            prefix.extend(args[i:i+2]);i+=2;continue
        if arg.startswith("-I"):
            path=Path(arg[2:])
            if old in path.parents:
                path=tree/path.relative_to(old)
            prefix.append("-I"+str(path))
        elif arg.startswith(("-D","-U","-std=")):
            prefix.append(arg)
        i+=1
    source=(tree/"build/main/main.cpp").read_text()
    before,sep,_=source.partition("#ifdef AMPS_SW1_PURE_ORBIT")
    if not sep: raise ValueError("missing actual presence-flag consumer")
    probe=case/"presence-consumer.cpp"
    probe.write_text(before+sep+"\n#define C3_BRANCH_AT_CONSUMER 1\n#else\n#define C3_BRANCH_AT_CONSUMER 0\n#endif\n")
    cm=[args[0],*prefix,"-E","-dM",str(probe)]
    (case/"consumer-command.json").write_text(json.dumps(cm)+"\n")
    result=subprocess.run(cm,cwd=tree/"build/main",stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
    (case/"consumer-preprocess.log").write_text(result.stderr)
    witness=[l for l in result.stdout.splitlines() if l.startswith("#define C3_BRANCH_AT_CONSUMER ")]
    (case/"consumer-result.json").write_text(json.dumps(dict(expected=expected,witness=witness,exit=result.returncode))+"\n")
    if result.returncode or witness!=[f"#define C3_BRANCH_AT_CONSUMER {int(expected)}"]:
        raise ValueError("wrong or unobservable flag at actual consumer")


def main(tree,out,build_log):
    tree=tree.resolve()
    out=out.resolve()
    out.mkdir()
    control=(tree/"input/test/fo-application-screen-norm.input").read_bytes()
    if hashlib.sha256(control).hexdigest()!=BASE_SHA:
        raise ValueError("C3 requires the exact frozen input deck")
    cases=[
        Case("frozen-deck","",None),
        Case("suffix","define _PIC_ECSIM_COMOVING_CURREN_ 1","unknown define for selected build: _PIC_ECSIM_COMOVING_CURREN_"),
        Case("prefix","define _PIC_ECISM_COMOVING_CURRENT_ 1","unknown define for selected build: _PIC_ECISM_COMOVING_CURRENT_"),
        Case("field-typo","define _PIC_FIELD_SOLVER_B_MOD_ 1","unknown define for selected build: _PIC_FIELD_SOLVER_B_MOD_"),
        Case("wrong-driver","define _GCV01_AMR_MODE_ 1","unknown define for selected build: _GCV01_AMR_MODE_"),
        Case("right-target","defineLocation(pic/picGlobal.dfn) _PIC_ECSIM_COMOVING_CURRENT_ _PIC_MODE_OFF_",None),
        Case("wrong-target","defineLocation(meshAMR/meshAMRdef.h) _PIC_ECSIM_COMOVING_CURRENT_ 0",
             "unknown define in target file meshAMR/meshAMRdef.h: _PIC_ECSIM_COMOVING_CURRENT_"),
        Case("forbidden-mesh","define _TEST_MESH_MODE_ _NONUNIFORM_MESH_","forbidden compat-only value"),
        Case("presence-omitted","",None)]
    rows=[]
    for c in cases:
        # Inject a single fault into the same #General block in each case.
        # A different deck hash is expected for a negative control and is
        # pinned before the Perl parser runs, independently of its verdict.
        case=out/c.name
        case.mkdir()
        body=control.decode().replace("#endGeneral", c.add+"\n#endGeneral") if c.add else control.decode()
        if c.name=="presence-omitted":
            body=body.replace("  define AMPS_SW1_PURE_ORBIT 1","")
        deck=case/"deck.input"
        deck.write_text(body)
        manifest=case/"manifest.json"
        manifest.write_text(json.dumps(dict(version=1,project=OWNER,
                             input_sha256=hashlib.sha256(deck.read_bytes()).hexdigest()))+"\n")
        # Config.pl stores the active root-level deck in .amps.conf. Replace
        # that private copy with the captured, hashed variant. The source
        # template in input/test remains the pristine frozen control.
        active=tree/"fo-application-screen-norm.input"
        shutil.copyfile(deck,active)
        with (case/"configure.log").open("w") as log:
            rc=subprocess.run(["./ampsConfig.pl","-input",active.name,"-no-compile"],cwd=tree,
                    stdout=log,stderr=subprocess.STDOUT,
                    env=dict(os.environ,AMPS_STRICT_DEFINE_MANIFEST=str(manifest))).returncode
        text=(case/"configure.log").read_text(errors="replace")
        # A misspelled option that is actually accepted is a failed guard.
        # An unrelated nonzero exit is a setup/runtime error and supplies no
        # evidence for the guard. Keep those outcomes separate in the packet.
        if c.expected is None:
            status="PASS" if rc==0 else "ERROR"
        elif rc==0:
            status="FAIL"
        else:
            # Require the diagnostic at the inserted directive. The parser
            # also prints the deck name during normal startup, so looking
            # for the name anywhere in stdout would not identify the site.
            lineno=body.splitlines().index(c.add)+1
            status="PASS" if refusal_at_directive(text,c.expected,active.name,lineno) else "ERROR"
        if rc==0:
            shutil.copyfile(tree/"build/define-registry.json",case/"define-registry.json")
            shutil.copyfile(tree/"build/define-registry-check.h",case/"define-registry-check.h")
            if c.name=="presence-omitted":
                header=(tree/"build/pic/picGlobal.dfn").read_text()
                proof=(case/"define-registry-check.h").read_text()
                if "define AMPS_SW1_PURE_ORBIT" in header or "unexpected presence flag AMPS_SW1_PURE_ORBIT" not in proof:
                    status="FAIL"
            if c.name in ("frozen-deck","presence-omitted"):
                check_presence_at_consumer(tree,case,c.name=="frozen-deck",build_log)
        rows.append(dict(case=c.name,status=status,configure_exit=rc,
                         diagnostic=c.expected))
        print(c.name,rows[-1]["status"],flush=True)
        (out/"results.json").write_text(json.dumps(rows,indent=2)+"\n")
    return int(any(row["status"]!="PASS" for row in rows))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("private_tree",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("build_log",type=Path,help="log of the strict frozen driver build, for its exact compiler flags")
    args=parser.parse_args()
    sys.exit(main(args.private_tree,args.output,args.build_log))
