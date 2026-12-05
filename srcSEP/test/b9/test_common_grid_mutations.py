"""Compile three stationary scattering defects and identify their first failing physics assertion."""
import argparse
import os
from pathlib import Path
import subprocess


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("packet", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    src = Path(__file__).resolve().parents[2]
    common = src.parent/"src/models/sep_common"
    original = (src/"util/sep_two_frame_energy_grid.cpp").read_text()
    # Each mutation changes the candidate algorithm while leaving the compiled
    # measurement, keyed input and C++ test assertions untouched. The terminal
    # residence on a censored path has zero marks but generally nonzero power.
    faults = (
        ("clock", "link.conductancePerJ/here.measure*state->waves",
         "link.conductancePerJ*state->waves", "right-endpoint graph clock and keyed stream"),
        ("empty-bin", "if (branch[j]==0) return Status::Error", "if (branch[j]<0) return Status::Error",
         "powered mark crossed an exact spectral hole"),
        ("final-residence", "residence*power[side]", "(particle.depth<exposure ? residence : 0)*power[side]",
         "independent per-branch censored magnetic power"),
    )
    compiler = os.environ.get("CXX", "c++")
    flags = [compiler,"-std=c++11","-Wall","-Wextra","-Werror","-pedantic","-O2",
             "-I"+str(src/"util"),"-I"+str(common)]
    fixed = [src/"util/sep_b8_legacy_rates.cpp",common/"sep_transport_common.cpp",
             src/"test/b9/solar_orbiter_common_grid.cpp"]
    objects = []
    for source in fixed:
        obj = out/(source.stem+".o")
        subprocess.run([*flags,"-c",source,"-o",obj],check=True)
        objects.append(obj)
    for name, before, after, detector in faults:
        if original.count(before)!=1:
            raise ValueError("production mutation location changed: "+name)
        changed = out/(name+".cpp")
        changed.write_text(original.replace(before,after))
        executable = out/name
        subprocess.run([*flags,changed,*objects,"-o",executable],check=True)
        result = subprocess.run([executable,"--self-test"], input=args.packet.read_text(),
                                text=True,capture_output=True)
        (out/(name+".log")).write_text(result.stdout+result.stderr)
        if result.returncode!=1 or result.stderr.strip()!=detector:
            raise ArithmeticError(f"{name} expected {detector!r}, got {result.returncode} {result.stderr!r}")
        print(f"PASS SO common-grid planted {name}")


if __name__=="__main__":
    main()
