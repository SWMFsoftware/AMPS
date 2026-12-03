"""Build strict/sanitized RC witnesses and plant a selection fault."""

import os
from pathlib import Path
import subprocess
import sys
import tempfile


SEP = Path(__file__).resolve().parents[1]
CORE = SEP / "util/sep_resonant_collision.cpp"


def build_and_run(directory, core, mode):
    binary = directory / mode
    flags = ["-std=c++11", "-Wall", "-Wextra", "-Wpedantic", "-Werror", "-O1", "-g"]
    if mode == "sanitized":
        flags += ["-fsanitize=address,undefined", "-fno-omit-frame-pointer", "-no-pie"]
    command = [os.environ.get("CXX", "c++"), *flags, "-I"+str(SEP.parent),
               "-I"+str(SEP / "util"), str(core),
               str(SEP.parent / "src/models/sep_common/sep_transport_common.cpp"),
               str(SEP / "test/test_b12_resonance.cpp"), "-o", str(binary)]
    subprocess.run(command, check=True)
    return subprocess.run([str(binary)], stdout=subprocess.PIPE, text=True,
                          env={**os.environ, "ASAN_OPTIONS": "detect_leaks=0",
                               "UBSAN_OPTIONS": "halt_on_error=1"})


def main():
    with tempfile.TemporaryDirectory(prefix="srcsep-b12-resonance-") as temporary:
        directory = Path(temporary)
        source = CORE.read_text()
        anchor = "?Helicity::Right:Helicity::Left;"
        if source.count(anchor) != 1:
            print("ERROR B12 rc-swap compilation anchor differs")
            return 1
        mutant = directory / CORE.name
        mutant.write_text(source.replace(anchor, "?Helicity::Left:Helicity::Right;"))
        passes = []
        for mode, core, code, answer in (("strict", CORE, 0, "PASS"), ("sanitized", CORE, 0, "PASS"),
                                          ("swap", mutant, 1, "FAIL")):
            try:
                run = build_and_run(directory, core, mode)
                pass_case = run.returncode == code and run.stdout.splitlines() == [
                    f"{answer} branch=-1", f"{answer} branch=1"]
                if not pass_case:
                    print(f"{mode} exit={run.returncode} expected={code}\n{run.stdout}", file=sys.stderr)
            except (OSError, subprocess.CalledProcessError) as error:
                print(error, file=sys.stderr)
                pass_case = False
            print(f"{'PASS' if pass_case else 'ERROR'} B12 rc-{mode}", flush=True)
            passes.append(pass_case)
        return int(not all(passes))


if __name__ == "__main__":
    sys.exit(main())
