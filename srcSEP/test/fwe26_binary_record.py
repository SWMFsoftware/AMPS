"""Record the precise linked FWE26 build and verify its local prerequisites.

Read the compiler-generated dependency graph, including transitive project
headers, and hash both its inputs and the objects linked into this executable.
"""
import hashlib
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys

ROOT=Path(__file__).resolve().parents[2]

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    binary,mode,compiler,compile_flags,link_flags,*objects=sys.argv[1:]
    binary=Path(binary).resolve()
    files={Path(__file__).resolve(),ROOT/"srcSEP/test/fwe26_cases.mk",ROOT/"srcSEP/test/fwe29_cases.mk"}
    object_hashes={}
    for operand in objects:
        obj=Path(operand).resolve()
        dep=obj.with_suffix(".d").read_text().replace("\\\n"," ")
        sources=[(ROOT/token).resolve() for token in dep.splitlines()[0].split(":",1)[1].split()]
        if any(path.stat().st_mtime_ns>obj.stat().st_mtime_ns for path in sources):
            raise ValueError("source newer than its compiled object: "+obj.name)
        files.update(sources)
        object_hashes[obj.name]=digest(obj)
    executable=Path(shutil.which(shlex.split(compiler)[0])).resolve()
    record=dict(binary_sha256=digest(binary),layout=mode,compiler=compiler,
                compiler_sha256=digest(executable),
                compiler_version=subprocess.check_output([*shlex.split(compiler),"--version"],text=True).splitlines()[0],
                compile_flags=compile_flags,link_flags=link_flags,object_sha256=object_hashes,
                source_sha256={str(p.relative_to(ROOT)):digest(p) for p in sorted(files)})
    partial=binary.with_suffix(".build.partial")
    partial.write_text(json.dumps(record,sort_keys=True,indent=2)+"\n")
    os.replace(partial,binary.with_suffix(".build.json"))

if __name__=="__main__":
    main()
