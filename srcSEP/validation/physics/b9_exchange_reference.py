#!/usr/bin/env python3
"""Independent high-precision reference for the B9 single-recipient transaction."""

import argparse
from decimal import Decimal as D, localcontext
import hashlib
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent


def run():
    b6 = json.loads((HERE / "b6_legacy_fixture.json").read_text())
    slab = json.loads((HERE / "b6_legacy_slab_fixture.json").read_text())
    fixture = json.loads((HERE / "b9_exchange_fixture.json").read_text())
    m, q = (D(slab["physical_proton"][key]) for key in ("mass_kg", "charge_c"))
    c, mu0 = (D(b6["constants_si"][key]) for key in ("c_m_per_s", "mu0_h_per_m"))
    B, n = (D(b6["cell"][key]) for key in ("field_t", "number_density_per_m3"))
    v = D(fixture["primed_speed_m_per_s"])
    va = B / (mu0*n*m).sqrt()
    ga = 1/(1-(va/c)**2).sqrt()
    gp = 1/(1-(v/c)**2).sqrt()
    momentum, energy = gp*m*v, gp*m*c*c
    a = ga*q*B/momentum
    weight, wave, amount, pitch = (D(fixture[k]) for k in (
        "represented_count", "magnetic_seed_j", "feasible_total_transfer_j", "starting_pitch_magnitude"))
    limits = tuple(map(D,slab["band_per_m"]))
    b9bin = fixture["resolved_bin"]
    grid = b6["legacy_grid"]
    spacing = (D(grid["max_k_per_m"])/D(grid["min_k_per_m"])).ln()/(grid["centers"]-1)
    edges = tuple(D(grid["min_k_per_m"])*((D(j)-D("0.5"))*spacing).exp() for j in (b9bin,b9bin+1))
    assert edges[0] < a/pitch < edges[1]

    def encode(mub, branch, orient):
        # The laboratory energy and parallel momentum come from the exact
        # four-vector boost, then divide by E/c² to obtain stored velocities.
        e = ga*(energy+va*momentum*mub)
        p = ga*(momentum*mub+va*energy/c**2)
        return [D.from_float(float(branch*orient*p*c*c/e)),
                D.from_float(float(momentum*(1-mub*mub).sqrt()*c*c/e))]

    rows = []
    for bin_index, band in ((-1,limits),(b9bin,edges)):
        for hemisphere in (-1,1):
            absolute = (a/band[1], min(D(1),a/band[0]))
            lower, upper = absolute if hemisphere==1 else (-absolute[1],-absolute[0])
            initial = hemisphere*pitch
            slope = weight*ga*va*momentum
            growth = slope*(initial-lower)
            damping = min(2*wave,slope*(upper-initial))
            assert amount < min(growth,damping)
            for branch in (-1,1):
                for orient in (-1,1):
                    before = encode(initial,branch,orient)
                    for transfer in (-amount,D(0),amount):
                        target = initial-transfer/slope
                        rows.append(dict(bin=bin_index, branch=branch, orientation=orient, before=before,
                                         after=encode(target,branch,orient), request=transfer, pitch=target,
                                         growth_capacity=growth,damping_capacity=damping,wave=wave,
                                         wave_after=wave+transfer/2,weight=weight))
    inputs = (Path(__file__), HERE/"b9_exchange_fixture.json", HERE/"b6_legacy_fixture.json",
              HERE/"b6_legacy_slab_fixture.json")
    return dict(schema=1, inputs={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs},
                plasma=[B,n*m,m,q,mu0,c], velocity_bound=fixture["maximum_oracle_velocity_error_m_per_s"],
                pitch_bound=fixture["maximum_oracle_pitch_error"],
                capacity_bound=fixture["maximum_oracle_capacity_error_j"], cases=rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command",choices=("generate","verify","packet"))
    parser.add_argument("--receipt",type=Path,default=HERE/"b9_exchange_reference.json")
    args=parser.parse_args()
    with localcontext() as ctx:
        ctx.prec=55
        result=run()
    content=json.dumps(result,default=str,indent=2)+"\n"
    if args.command=="generate":
        with args.receipt.open("x") as stream:
            stream.write(content)
        return
    if args.receipt.read_text()!=content:
        raise SystemExit("B9 independent exchange receipt no longer matches its inputs")
    if args.command=="verify":
        print("PASS B9 independent exchange receipt and input hashes")
        return
    print(*result["plasma"],result["velocity_bound"],result["pitch_bound"],
          result["capacity_bound"],len(result["cases"]))
    for row in result["cases"]:
        print(row["bin"],row["branch"],row["orientation"],*row["before"],*row["after"],row["request"],
              row["pitch"],row["growth_capacity"],row["damping_capacity"],row["wave"],row["wave_after"],
              row["weight"])


if __name__=="__main__":
    main()
