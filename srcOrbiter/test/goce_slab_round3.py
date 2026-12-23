#!/usr/bin/env python3
"""Linked V6 mixture superposition and V7 finite-groove tests."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys

import goce_drifting_slab as slab
import goce_slab_single_species as single

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tool"))
import goce_convergence_inventory as inventory


V6_SPECIES = ("N2_NRLMSIS", "O_NRLMSIS", "HE_NRLMSIS")
V6_CPUS = tuple(range(10, 14))
V7_CPUS = (6, 7, 8, 9, 14, 15, 16, 17)


REPEAT_RECORDER = br'''namespace GoceV7Repeat {
  unsigned long long hits[2]={};
  long double rate[2][3]={};

  void Observe(long int particle,const double* bodyMomentumRate) {
    // The existing inventory mover marks an accepted first reflection
    // after returning from this callback. Thus a marked particle here
    // contributes to the second-or-later class, across move boundaries.
    const auto* data=PIC::ParticleBuffer::GetParticleDataPointer(particle);
    const unsigned row=(data[GoceConvergenceInventory::reflected_offset]!=0);
    ++hits[row];
    for (int i=0;i<3;++i) rate[row][i]+=bodyMomentumRate[i];
  }

  void Write(int window,long slots) {
    unsigned long long globalHits[2]={};
    long double globalRate[2][3]={};
    MPI_Reduce(hits,globalHits,2,MPI_UNSIGNED_LONG_LONG,MPI_SUM,0,MPI_GLOBAL_COMMUNICATOR);
    MPI_Reduce(rate,globalRate,6,MPI_LONG_DOUBLE,MPI_SUM,0,MPI_GLOBAL_COMMUNICATOR);
    if (PIC::ThisThread==0) {
      std::printf("GOCE_GROOVE_REPEAT {\"output_number\":%d,\"sample_slots\":%ld,\"first_hits\":%llu,\"repeat_hits\":%llu,"
                  "\"first_force_N\":[%.17Lg,%.17Lg,%.17Lg],\"repeat_force_N\":[%.17Lg,%.17Lg,%.17Lg]}\n",
                  window,slots,globalHits[0],globalHits[1],globalRate[0][0]/slots,globalRate[0][1]/slots,
                  globalRate[0][2]/slots,globalRate[1][0]/slots,globalRate[1][1]/slots,globalRate[1][2]/slots);
    }
    // Do not touch the production reductions, force buffers or RNG.
    memset(hits,0,sizeof(hits));
    memset(rate,0,sizeof(rate));
  }
}

'''


def instrument_repeat(tree):
    """Reuse the audited transport marker and read production impulse once."""
    inventory.instrument_sources(tree)
    main = tree / inventory.MAIN
    source = main.read_bytes()
    anchor = b"namespace DragCoefficientTest {\n"
    source = inventory.once(source, anchor, REPEAT_RECORDER+anchor)
    anchor = b"  Orbiter::Sampling::DragCoefficient::dpX[thread]+=dp[0];\n"
    main.write_bytes(inventory.once(source, anchor, b"  GoceV7Repeat::Observe(ptr,dp);\n"+anchor))
    sampler = tree / inventory.SAMPLING
    source = sampler.read_bytes()
    anchor = b"  if (PIC::ThisThread==0) printf(\"GOCE_CONVERGENCE_SAMPLE_COUNT %i %llu\\n\",nfile,mover_at_sample.Interactions);\n"
    source = inventory.once(source, anchor, anchor + b"  GoceV7Repeat::Write(nfile,PIC::LastSampleLength);\n")
    sampler.write_bytes(b"namespace GoceV7Repeat { void Write(int,long); }\n"+source)


def build(output, mixture_receipt, pure_receipt):
    """Build independent three-species and groove diagnostics trees."""
    output.mkdir(parents=True)
    job_specs = (("V6-mixture", mixture_receipt, "10-13"), ("V7-observer", pure_receipt, "14-17"))
    configurations = {}
    for mode, receipt_path, core in job_specs:
        receipt = json.loads(receipt_path.read_text())
        original = Path(receipt["executable"]).parent
        if slab.digest(original / "amps") != receipt["executable_sha256"]:
            raise ValueError(f"Archived source-build identity changed for {mode}")
        isolated = output / mode
        single.copy_source(original, isolated)
        if mode == "V6-mixture":
            for path in single.SOURCE_SETTINGS:
                item = isolated / path
                edit, replaced = re.subn(r"(?m)^SpeciesList=.+$", "SpeciesList="+",".join(V6_SPECIES), item.read_text())
                if replaced != 1 or "const (N2_NRLMSIS,N2_NRLMSIS)= 3.4E-19" not in edit or "  model = off" not in edit:
                    raise ValueError("Unexpected N500 mixture and disabled collision card")
                item.write_text(edit)
        else:
            instrument_repeat(isolated)
        command = ["taskset", "--cpu-list", core, "make", "-j4", "amps", "LINK_SWMF_SHARED_LIB=on"]
        configurations[mode] = dict(original=str(original), source_receipt=str(receipt_path),
                                    source_receipt_sha256=slab.digest(receipt_path), tree=str(isolated), command=command)
    slab.write_json(output / "build-plan.json", configurations)

    def compile_one(mode):
        conf = configurations[mode]
        tree = Path(conf["tree"])
        original = Path(conf["original"])
        with (output / f"build-{mode}.log").open("x") as log:
            subprocess.run(conf["command"], cwd=tree, stdout=log, stderr=subprocess.STDOUT, check=True)
        expected = V6_SPECIES if mode == "V6-mixture" else ("O_NRLMSIS",)
        compiled_species = (tree / "goce-flight.conf.Assembled.Species").read_text().split()
        if compiled_species != [str(len(expected)), *expected]:
            raise ValueError(f"Unexpected active species in {mode}: {compiled_species}")
        macros = (tree / "build/pic/picGlobal.dfn").read_text()
        if single.COLLISIONS_OFF not in macros or "AMPS_ORBITER_NORMAL_FLUX _PIC_MODE_ON_" not in macros:
            raise ValueError(f"Collisional or incorrect normal-flux settings in {mode}")
        same = ["general/rnd.h", "models/surface/Surface_particle_interaction.cpp", "models/surface/Surface_runtime_input.cpp",
                "main/ForceRecord.cpp", "main/OrbiterRuntimeInput.cpp", "main/NormalFlux.h"]
        if mode == "V6-mixture":
            same += [str(p.relative_to("build")) for p in inventory.GENERATED_PATHS.values()]
        for relative in same:
            if slab.digest(tree / "build" / relative) != slab.digest(original / "build" / relative):
                raise ValueError(f"Unexpected generated source change in {mode}: {relative}")
        if slab.digest(tree / "input/species.input") != slab.digest(slab.SPECIES):
            raise ValueError(f"The species mass source changed in {mode}")
        binary = tree / "amps"
        slab.write_json(output / f"build-{mode}.json", dict(conf, status="READY", species=expected,
                        config_sha256=slab.digest(tree / "goce-flight.conf"), executable=str(binary),
                        executable_sha256=slab.digest(binary), species_sha256=slab.digest(tree / "input/species.input"),
                        modified_diagnostic_sources={str(p):slab.digest(tree / p) for p in inventory.GENERATED_PATHS}
                        if mode == "V7-observer" else {}))
        print(mode, "READY", flush=True)

    with ThreadPoolExecutor(max_workers=len(job_specs)) as pool:
        list(pool.map(compile_one, configurations))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    make = commands.add_parser("build")
    make.add_argument("output", type=Path)
    make.add_argument("mixture_receipt", type=Path)
    make.add_argument("pure_receipt", type=Path)
    args = parser.parse_args()
    if args.action == "build":
        build(args.output.resolve(), args.mixture_receipt.resolve(), args.pure_receipt.resolve())
