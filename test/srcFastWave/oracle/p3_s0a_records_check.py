#!/usr/bin/env python3
"""Planted tuple and SI-reducer controls for the S0a numerical records."""
import json
from pathlib import Path
import tempfile

import numpy as np

import p3_s0a_records as records
from p3_s0a_score import CHECKS, METRICS, SEEDS, digest


def line(*parts):
    return " ".join(map(str,parts))+"\n"


def fixture(directory, continual):
    directory.mkdir()
    launch=[]
    for species in range(2):
        for octant in range(8):
            x=tuple(.125*((octant>>d)&1) for d in range(3))
            v=(-.1,.25*octant,0.)
            donor=7-octant if continual and octant in (0,7) else octant
            launch.append(line("LAUNCH",species,octant,.25,0.,0.,0.,.25,*x,*v,-.1,.25*donor,0.))
    raw_inlet=[]
    source=[]
    velocity=[(-1.,.25,0.),(-2.,-.25,0.),(-1.,0.,0.)]
    for step in range(1,11):
        for tile in range(3):
            v=velocity[tile]
            assigned=velocity[1-tile] if continual and tile<2 else v
            face=(4.,.0625 if tile==0 else 1.,2.)
            p=tuple(a+.5*b for a,b in zip(face,assigned))
            owner=-1 if p[1]<0. else 0
            raw_inlet.append(line("INLET",step,0,tile,0,.125,.5,*face,*v,*assigned,*p,owner))
            source.append(line("RIM" if owner<0 else "INLET",step,3*(step-1)+tile,-.125,
                               *(x-2. for x in face),*(x-2. for x in p),*assigned,.5))
    (directory/"s0a-tuples-r0.tsv").write_text("".join(launch+raw_inlet))
    (directory/"b1-sources-0.tsv").write_text("".join(source))
    (directory/"run.log").write_text("".join(line("S0A_DRAW_PAIRS",step,
        2 if continual else 0,2 if continual else 0) for step in range(1,11))+
        (line("S0A_PERTURBED_CYCLES",10,10) if continual else ""))


def moment_case(directory):
    log=directory/"run.log"
    rows=[line("S0A_OPTIONS","mode=off",f"wind_seed={SEEDS[4101]}")]
    for step in range(1,3):
        for region,volume in enumerate((64.,.8828125,3.375)):
            for cohort in range(2):
                for species in range(2):
                    # Two markers at v_x=-.1 +/- .01, each of weight one.
                    # The exact weighted region temperature uses .01^2.
                    rows.append(line("S0A_MOMENTS",step,region,cohort,species,volume,
                                     2,2.,-.2,0.,0.,.0202,.2,0.,0.))
    log.write_text("".join(rows))
    (directory/"b1-loaded.tsv").write_text("META composite 4 .08833922261484099 24000 2000 relative\n")
    cert=directory/"certificate.json"
    cert.write_text(json.dumps(dict(mode="OFF",seed=SEEDS[4101],log_sha256=digest(log),
        checks=dict.fromkeys(CHECKS,"PASS"),external_absolute_error={
            str(k):dict.fromkeys(METRICS,1e-10) for k in (1,2)})))
    profile=directory/"configuration.json"
    profile.write_text(json.dumps({"synthetic_fixture":True}))
    scored=records.reduce_moments(directory,cert,profile,"OFF")
    values=scored["samples"][0]["metrics"]
    assert values["box_ion_km_s"]==300.
    expected=records.TEMPERATURE_FACTOR*.0001
    assert np.isclose(values["box_ion_K"],expected,rtol=1e-12)
    assert np.isclose(values["collar_electron_K"],expected/16.,rtol=1e-12)
    assert np.isclose(values["collar_density_cm3"],16/(records.N0*.8828125),rtol=1e-12)
    print("PASS Gaussian NORM moment reduction, cohort combination, thermal mean removal and SI conversion")


def main():
    with tempfile.TemporaryDirectory(prefix="p3-s0a-records-") as name:
        directory=Path(name)
        off,changed=directory/"off",directory/"continual"
        fixture(off,False)
        fixture(changed,True)
        healthy=records.audit_null(off,changed,"C")
        assert healthy["linked_inlet_draws"]==30 and healthy["launch_pairs_altered"]==4
        assert sum(healthy["inlet_altered_by_push"].values())==20
        stale=changed/"b1-sources-0.tsv"
        stale.write_text(stale.read_text().replace("RIM","INLET",1))
        try:
            records.audit_null(off,changed,"C")
        except ValueError as exc:
            assert "linked event/owner ledger" in str(exc)
        else:
            raise AssertionError("erased rim event passed audit")
        print("PASS independent launch permutation, canonical inlet donor and stale rim fault")
        moment_case(directory)


if __name__=="__main__":
    main()
