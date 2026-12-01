#!/usr/bin/env python3
"""Write the collision table of the i3_nife model (all 21 pairs of H2O, CO, FECO5, NICO4, FE, NI).

Pairs among H2O and CO keep the I3 laws (the values the I3 completion database assigns):
  H2O-H2O  1.66e-19 m^2 (T/300 K)^-0.6, 50-300 K   Crifo (1989), reproduced in Combi (1996)
  H2O-CO   3.2e-19 m^2                              Combi (1996), Fougere (2014) Table 2.1
  CO-CO    3.2e-19 m^2                              Combi (1996), Fougere (2014) Table 2.1
Every pair with a metal species is a hard sphere with the Lorentz rule d_ij = (d_i + d_j)/2, sigma = pi d_ij^2
(the I3 estimate tier), diameters (user decision 2026-11-30):
  H2O 2.605 A, CO 3.65 A   CHEMKIN transport database (Ansys Chemkin Input Manual, Table 5.1), as I3
  FECO5 6.0 A, FE 4.3 A    Lennard-Jones sigma of Rumminger, Reinelt, Babushok & Linteris (1999), Combust. Flame
                           116:207, Table 2 ("Estimated Transport Properties for Iron-Containing Species")
  NICO4 6.0 A, NI 4.3 A    no published value; set equal to Fe(CO)5 and Fe by analogy (Alvarez 2013 van der Waals
                           radii: Fe 2.44 A, Ni 2.40 A)
--scale f multiplies the four metal-species diameters by f (bracketing runs x0.7 and x1.3).

    python3 srcHartley2/i3/nife/tools/make_collision_table.py                 # reference/nife_collisions.csv
    python3 srcHartley2/i3/nife/tools/make_collision_table.py --scale 0.7 --out FILE
"""
from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
DEFAULT_OUT = HERE.parent / "reference" / "nife_collisions.csv"
SPECIES = ("H2O", "CO", "FECO5", "NICO4", "FE", "NI")
CHEMKIN = "CHEMKIN Table 5.1"
RUMMINGER = "Rumminger et al. 1999 Combust. Flame 116:207 Table 2 (estimate)"
ANALOGY = "set equal to the Fe species by analogy (no published value)"
DIAMETER_A = {"H2O": (2.605, CHEMKIN), "CO": (3.65, CHEMKIN),
              "FECO5": (6.0, RUMMINGER), "FE": (4.3, RUMMINGER),
              "NICO4": (6.0, ANALOGY), "NI": (4.3, ANALOGY)}
METALS = ("FECO5", "NICO4", "FE", "NI")
FIXED = {
    ("H2O", "H2O"): ("TEMPERATURE_POWER", "1.66e-19", "300", "-0.6", "50", "300",
                     "Crifo (1989) reproduced in Combi (1996) hard-sphere table; as I3"),
    ("H2O", "CO"): ("CONSTANT", "3.2e-19", "", "", "", "",
                    "Combi (1996) reproduced in Fougere (2014) Table 2.1; as I3"),
    ("CO", "CO"): ("CONSTANT", "3.2e-19", "", "", "", "",
                   "Combi (1996) reproduced in Fougere (2014) Table 2.1; as I3"),
}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--scale", type=float, default=1.0, help="factor on the four metal-species diameters")
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = ap.parse_args()
    if args.scale != 1.0 and args.out.resolve() == DEFAULT_OUT.resolve():
        raise SystemExit("a scaled (sensitivity) table must not replace the reference table: use --out")
    rows = []
    for i, a in enumerate(SPECIES):
        for b in SPECIES[i:]:
            if (a, b) in FIXED:
                law, s, tref, expo, tmin, tmax, src = FIXED[(a, b)]
            else:
                da, sa = DIAMETER_A[a]
                db, sb = DIAMETER_A[b]
                if a in METALS:
                    da *= args.scale
                if b in METALS:
                    db *= args.scale
                d = 0.5 * (da + db)
                law, tref, expo, tmin, tmax = "CONSTANT", "", "", "", ""
                s = f"{math.pi * d * d * 1e-20:.4e}"
                scale_note = f"; metal diameters x{args.scale:g} (sensitivity)" if args.scale != 1.0 else ""
                src = (f"hard sphere, Lorentz mixing d=({da:.4g}+{db:.4g})/2 A: {a} {sa}; {b} {sb}{scale_note}")
            rows.append({"species0": a, "species1": b, "law": law, "sigma_ref_m2": s, "tref_k": tref,
                         "exponent": expo, "tmin_k": tmin, "tmax_k": tmax, "source": src})
    with args.out.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {args.out} ({len(rows)} pairs)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
