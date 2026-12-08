#!/usr/bin/env python3
"""Freeze FWE29's perpendicular-expansion transfer operators independently of AMPS.

This calculation is conditional on the actual pre-material magnetic energies.
That lets it test the exact donor selection even just after a forced collision.
No observed WKB flux, material step or collision result is used to size a bound.
"""
import argparse
from decimal import Decimal as D, localcontext
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
INPUT = HERE / "a5_g4_fixture.json"
HEADER = HERE.parents[1] / "test/fwe29_expansion_reference.h"
INPUT_SHA = "4e038021058af81be59682be92a3ceee0cc1725969abf5289325421fd6d9504e"


def generate():
    raw = INPUT.read_bytes()
    if hashlib.sha256(raw).hexdigest() != INPUT_SHA:
        raise ValueError("FWE29 G4 input differs from the reviewed binary64 deck")
    deck = json.loads(raw)
    fields = deck["fixtures"]["G4"]
    c = deck["constants"]
    horizon = fields["horizon_s"]
    rate = D.from_float(fields["expansion_per_s"])
    par, perp = map(D.from_float, fields["initial_p_parallel_perp_kg_m_s"][0])
    field0, va0, volume0 = (D.from_float(c[k]) for k in ("B0_T", "alfven0_m_s", "volume0_m3"))
    rows = []
    material = []
    # Use the binary64 API epochs before converting to 80 decimal digits.
    # The second half is integrated from its actual representable midpoint.
    step = horizon / 4
    begin = 0.
    for _ in range(4):
        mid, end = begin + step/2, begin + step
        for t0, t1 in ((begin, mid), (mid, end)):
            s, ts, dt = D.from_float(t0), D.from_float(t1), D.from_float(t1-t0)
            # A=A0 exp(2Ht), vA=vA0 exp(-Ht), so the incoming wave sweeps
            # Q=A0 vA0 exp(H t0) expm1(H dt)/H cubic metres. Each branch
            # has one incoming cap and one outgoing cap with the same |Q|.
            # Q/V0 multiplies the immutable initial bin, Q/V(t0) the old bin.
            supply = va0 / D("2e8") * (rate*s).exp() * ((rate*dt).exp()-1)/rate
            outgoing = supply * (-2*rate*s).exp()
            rows.append([ts, (-rate*dt).exp(), supply, outgoing, (2*rate*dt).exp()-1,
                         volume0*(2*rate*ts).exp(), field0*(-2*rate*ts).exp(), va0*(-rate*ts).exp()])
        begin = end
    # Analytic characteristics: p_parallel(t)=p_parallel(0),
    # p_perp(t)=p_perp(0) exp(-H t). Separately integrate the specified
    # two midpoint substeps in (ln p,mu), dlnp/dt=-H(1-mu²),
    # dmu/dt=H mu(1-mu²), so local truncation and binary64 roundoff
    # are distinct. Errors are relative to the exact components.
    for n in (4, 8, 16, 32):
        tau = D.from_float(horizon/n/2)
        p = (par**2+perp**2).sqrt()
        mu = par/p
        for _ in range(2):
            half = tau/2
            m = mu + half*rate*mu*(1-mu**2)/2
            p *= (-half*rate*(1-m**2)).exp()
            mu += half*rate*m*(1-m**2)
        errors = [abs(p*mu/par-1), abs(p*(1-mu**2).sqrt()/(perp*(-rate*tau).exp())-1)]
        material.append(errors)
    def array(values):
        return "{"+", ".join(format(x, ".24e")+"L" for x in values)+"}"
    return """// Generated independently by validation/physics/fwe29_expansion_reference.py.
// SI half-step response coefficients for the accepted G4 fixture. No engine samples enter.
#ifndef SRCSEP_FWE29_EXPANSION_REFERENCE_H
#define SRCSEP_FWE29_EXPANSION_REFERENCE_H
namespace FWE29ExpansionReference {
struct Cut { long double epochS, compression, incoming, outgoing, lateral, volume, field, alfven; };
static constexpr Cut cuts[] = {
""" + ",\n".join("  "+array(r) for r in rows) + """
};
static constexpr long double mapError[4][2] = {
""" + ",\n".join("  "+array(r) for r in material) + """
};
}
#endif
"""


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="refuse stale coefficients without writing")
    args = parser.parse_args()
    with localcontext() as ctx:
        ctx.prec = 80
        result = generate()
    if args.check:
        if HEADER.read_text() != result:
            raise SystemExit("stale FWE29 expansion reference header")
    else:
        HEADER.write_text(result)
    print(hashlib.sha256(result.encode()).hexdigest(), HEADER.name)
