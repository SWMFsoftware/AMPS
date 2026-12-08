#!/usr/bin/env python3
"""Rebuild the exact independently qualified F2 sampler from repository history.

A5.9 qualified the implementation between two commits. The later committed
revision also changed the unrelated X1 bitwise replay (encoded WKB edges,
branch-slot/component labels). Restore only those X1 fragments in the newer
snapshot. All three archived source hashes and the linked binary must match.
The generated files live in the requested evidence directory; the working
tree and production build remain untouched.
"""
import argparse
import hashlib
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[2]
BEFORE = "b80ad710202ffe020461329070de6c6501cc031b"
AFTER = "618c4ae8e7151be36b5bc6f74ae2a6e2d40fa4eb"
EXPECTED = {
    "sep_finite_wave_a5_simulator.h": "234610792296534a063414c85196777ff40a8da2e51c99696718f31c8915b676",
    "sep_finite_wave_a5_simulator.cpp": "65e5fbaab5da1871be0f6cb9a1bc0ee6485f24e000c2f95ee55208e400eba96d",
    "a5_reference_samples.cpp": "ab4eb10152a8536fd50da6e3a047f0761d7f9490f211bd8ed58bff85d3ea75a3",
}
BINARY = "30e82f0fd21d81a2ff3b66c9bd1dd5823380b367c6939604ebfe322a00422faa"


def read(rev, path):
    return subprocess.check_output(["git", "show", rev + ":" + path], cwd=ROOT).decode()


def portion(text, start, end):
    i = text.index(start)
    return text[i:text.index(end, i)]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("--cxx", default="g++")
    out = p.parse_args()
    out.output.mkdir(parents=True, exist_ok=False)
    for name, expected in EXPECTED.items():
        path = "srcSEP/" + ("test/" if name=="a5_reference_samples.cpp" else "util/") + name
        text = read(AFTER, path)
        if name.endswith("simulator.h"):
            old = read(BEFORE, path)
            start, end = "struct X1Event {", "struct X1Sequence {"
            text = text.replace(portion(text,start,end), portion(old,start,end))
        if name.endswith("simulator.cpp"):
            old = read(BEFORE, path)
            # The initial X1 spectrum formerly used the direct physical
            # endpoints; F2 has always used its own MakeSetup spectrum.
            end = "  auto upper = lower;"
            text = text.replace(portion(text, "  // X1's material WKB grid", end),
                                portion(old, "  const RateSpectrum lower", end))
            # X1 formerly labeled the total branch budget "bin". Neither
            # the X1 trace nor its struct is called by the F2 simulator.
            start, end = "      event.branchSlot =", "      const double wait ="
            text = text.replace(portion(text,start,end),portion(old,"      event.bin =",end))
            text = text.replace("2 * event.branchSlot", "2 * event.bin")
        if hashlib.sha256(text.encode()).hexdigest() != expected:
            raise ValueError("historical source identity differs: "+name)
        (out.output/name).write_text(text)
    subprocess.run([out.cxx,"-std=c++11","-Wall","-Wextra","-Wpedantic","-Werror","-O3",
                    "sep_finite_wave_a5_simulator.cpp","a5_reference_samples.cpp","-o","simulator"],
                   cwd=out.output,check=True)
    actual = hashlib.sha256((out.output/"simulator").read_bytes()).hexdigest()
    if actual != BINARY:
        raise ValueError("compiler/build differs from the qualified executable: "+actual)
    print("PASS", actual, out.output/"simulator")


if __name__=="__main__":
    main()
