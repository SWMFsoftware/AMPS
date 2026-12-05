#!/usr/bin/env python3
"""Encode the reviewed G4 binary64 SI inputs used by the assembled C++ chronology."""
import argparse
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
FIXTURE = HERE / "a5_g4_fixture.json"
TARGET = HERE.parents[1] / "test" / "sep_a5_g4_deck.h"


def render():
    doc = json.loads(FIXTURE.read_text())
    sha = hashlib.sha256(FIXTURE.read_bytes()).hexdigest()
    lines = ["// Generated from a5_g4_fixture.json by emit_a5_g4_deck.py.",
             "#ifndef SEP_A5_G4_DECK_INPUTS_H", "#define SEP_A5_G4_DECK_INPUTS_H",
             "namespace G4Physical {", f'constexpr char Sha256[]="{sha}";']
    for key, value in doc["constants"].items():
        lines.append(f"constexpr double {key}={value:.17g};")
    for name, case in doc["fixtures"].items():
        prefix = "Pair" if name == "G4-2" else "Single"
        for key in ("pitch_step", "horizon_s", "expansion_per_s"):
            lines.append(f"constexpr double {prefix}_{key}={case[key]:.17g};")
        for key in ("initial_plus_minus_magnetic_J", "k_edges_per_m", "initial_p_parallel_perp_kg_m_s"):
            vec=case[key]
            if isinstance(vec[0],list):
                vec=[value for row in vec for value in row]
            numbers=",".join(format(v,".17g") for v in vec)
            lines.append(f"constexpr double {prefix}_{key}[]={{{numbers}}};")
    return "\n".join(lines+["}","#endif",""])


if __name__=="__main__":
    choices=argparse.ArgumentParser(description=__doc__)
    choices.add_argument("--check",action="store_true")
    if choices.parse_args().check:
        if TARGET.read_text()!=render():
            raise SystemExit("stale compiled G4 deck")
    else:
        TARGET.write_text(render())
