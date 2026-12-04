"""Export signed temperature transfer for EVERY periodic SW-1 Fourier mode."""
import argparse
import json
from pathlib import Path

import numpy as np
from sw1_grid_work import PeriodicProjection, require_close, transform


def export(case,target):
    # The companion scorer has already verified the particle/grid adjoint
    # and the four signed totals. Retain individual modes without selecting
    # on measured power. k and -k each receive their own Parseval term.
    witness=json.loads((case/"grid.json").read_text())
    if witness["status"]!="PASS":
        raise ValueError("requires a successful grid-work audit")
    intrinsic=json.loads((case/"intrinsic.json").read_text())
    lines=(case/"stdout.log").read_text().splitlines()
    setup,=[np.array(s.split()[1:],float) for s in lines if s.startswith("APP_SETUP ")]
    pop=[float(s.split()[3]) for s in lines if s.startswith("SW1_INTRINSIC ")]
    shape=tuple(setup[:3].astype(int)); size=int(np.prod(shape))
    op=PeriodicProjection(shape,setup[5])
    path=case/"sw1-work-grid.bin"
    with path.open("rb") as f:
        order={b'\x04\x03\x02\x01':'<',b'\x01\x02\x03\x04':'>'}[f.read(4)]
    steps=len(witness["steps"])
    grid=np.memmap(path,mode="r",dtype=order+"f8",offset=4,shape=(steps+1,*shape[::-1],13))
    spectra={key:[] for key in ("longitudinal","transverse","uniform","curl_null")}
    gain=op.gain[...,None] if witness["filter"]=="full-periodic" else 1.
    for n,entry in enumerate(witness["steps"],1):
        v=intrinsic["temperatures"]
        mid=(v[n]["mean_v_parallel"]+v[n-1]["mean_v_parallel"])/2
        r=grid[n]
        current=np.conj(transform(r[...,3:6]-mid*r[...,:3]))*gain
        for key,component in op.split(transform(r[...,6:9])).items():
            spectrum=(current*component).real.sum(axis=-1)*2*setup[6]/(size*pop[n])
            require_close(spectrum.sum(),entry["temperature_work"][key],
                          witness["initial_temperature"]+np.abs(spectrum).sum(),"spectral work sum")
            spectra[key].append(spectrum)
    with target.open("xb") as output:
        np.savez_compressed(output,**spectra,integer_modes_x=np.fft.fftfreq(shape[0])*shape[0],
                            integer_modes_y=np.fft.fftfreq(shape[1])*shape[1],
                            integer_modes_z=np.fft.fftfreq(shape[2])*shape[2],
                            initial_temperature=witness["initial_temperature"])


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("case",type=Path)
    cli.add_argument("output",type=Path)
    args=cli.parse_args()
    export(args.case,args.output)
