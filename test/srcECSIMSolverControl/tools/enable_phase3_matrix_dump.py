#!/usr/bin/env python3
"""Add the development-only dump to a private, clean copy of the GCV-11 driver."""
import argparse
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("private_tree", type=Path)
    tree = parser.parse_args().private_tree.resolve()
    app = Path("test/srcECSIMSolverControl")
    here = Path(__file__).resolve().parent
    driver = tree / app / "main.cpp"
    installed = here.parent / "main.cpp"
    if driver.samefile(installed):
        parser.error("use a private copy of the source, outside this checkout")
    if driver.read_bytes() != installed.read_bytes():
        parser.error("the private driver must match the GCV-11 source in this checkout")
    source = driver.read_text()
    anchor = "  void AnalyseSolve(int n) {\n    BuildLocalSystem();\n"
    if source.count(anchor) != 1:
        parser.error("cannot identify the GCV-11 post-solve readout")
    # Inline the small overlay so the normal AMPS application staging only
    # needs its usual main.cpp. The frozen driver and runner stay untouched.
    overlay = (here / "phase3_matrix_dump.inc").read_text()
    driver.write_text(source.replace(anchor, overlay + "\n" + anchor + "    WritePhase3Matrix(n);\n"))


if __name__ == "__main__":
    main()
