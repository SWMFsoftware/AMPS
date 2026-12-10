#!/usr/bin/env python3
"""Plant wrong operations in temporary production or driver translation units for FWE29.

The readback and its 80-digit reference stay identical for the baseline and
every mutant. Link only the one changed object in place of the nominal one.
A missing anchored edit, build error or unrelated exception is never accepted.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import subprocess

TEST = Path(__file__).resolve().parent
SRC = TEST.parent
CHRON = TEST / "sep_a5_chronology.cpp"
MAP = TEST / "sep_a5_material_map.cpp"
WKB = SRC / "util/sep_polarized_wkb_transport.cpp"
FILES = (CHRON, MAP, TEST / "sep_a5_chronology_geometry.cpp",
         *(SRC / "util" / (name+".cpp") for name in (
           "sep_exact_nonnegative_sum", "sep_polarized_wave_state", "sep_finite_wave_a5_migration",
           "sep_finite_wave_a4_engine", "sep_finite_wave_jump", "sep_finite_wave_harness",
           "sep_finite_wave_reference", "sep_resonant_collision", "sep_polarized_wkb_transport",
           "sep_material_tube_kinematics", "sep_focused_transport_core")),
         SRC.parent / "src/models/sep_common/sep_transport_common.cpp")

# Reordering the interval is a real block-operator defect. Compress the old
# interior W first; its outgoing donor becomes f*W/V while the external incoming
# donor remains Wres/V0; then transport with no second compression. The work
# booked is (f-1)*W from the old interior. This conserves energy in the mutant
# and tests an order-sensitive wave value, even when the conservation test passes.
REVERSE = (
    ("static_cast<long double>(energy)/cell.volumeM3,&value,true",
     "std::exp(-theta/2)*static_cast<long double>(energy)/cell.volumeM3,&value,true"),
    ("static_cast<long double>(old.magneticEnergyJ[c][j])-outgoing",
     "std::exp(-0.5L*(input.integratedVelocityGradient[0]+input.integratedVelocityGradient[4]+"
     "input.integratedVelocityGradient[8]))*old.magneticEnergyJ[c][j]-outgoing"),
    ("static_cast<double>(theta),static_cast<double>(strain),", "0.0,static_cast<double>(strain),"),
    ("total.magneticCompressionWorkJ+=part.magneticCompressionWorkJ;",
     "total.magneticCompressionWorkJ+=std::expm1(-theta/2)*Sum(old.magneticEnergyJ[c]);"),
)
ENGINE = SRC / "util/sep_finite_wave_a4_engine.cpp"
MUTANTS = {
    # Projection is a read. Keeping the provisional discard on the no-op
    # path would pay the same nonzero L1-S tail while it is still in the bin.
    "discard-on-no-op": (ENGINE, "S", "no-op damaged two-limb budget", (
        ("for (auto& a : closed.discarded) a.clear();", "/* incorrectly retain projected tails */"),)),
    # Corrupt the C-stage account or the reset ledger *before* observation.
    # A single lowest integer limb is invisible in rounded SI diagnostics.
    "collision-books-escape": (CHRON, "P", "changed an exact escape account", (
        ("if(projection) {", "++s.account.lowerMagneticExact[0].words[0];\n  if(projection) {"),)),
    "stale-projected-ledger": (ENGINE, "P", "collision branch retained", (
        ("cell->ledger = Ledger();", "cell->ledger = Ledger();\n  cell->ledger.projectedMagneticChangeJ = closed.closedSubstep.projectedMagneticChangeJ;"),)),
    "K10-start-background": (CHRON, "P", "missed magnetic_T", (
        ("if(first && (state.deck.g4Control==G4Control::K10 || state.deck.g4Control==G4Control::K15))", "if(first)"),
        ("if(state.deck.g4Control==G4Control::K10) {", "if(first) {"))),
    "K11-stale-budget": (CHRON, "P", "missed reset_hi_J", (
        ("auto rebased=A4::Rebase(", "const auto staleBudgets=state.engines[i].budgets;\n    auto rebased=A4::Rebase("),
        ("if(!rebased.status.ok())return rebased;", "if(!rebased.status.ok())return rebased;\n    state.engines[i].budgets=staleBudgets;"))),
    "K13-double-payment": (CHRON, "PI", "outer total-energy ledger exceeds", (
        ("Add(w.totalBackgroundCompressionReceiptJ,l.compressionJ,l);",
         "Add(w.totalBackgroundCompressionReceiptJ+w.pressureWorkBoundaryOutJ,l.compressionJ,l);"),)),
    "wrong-divergence": (MAP, "P", "missed map_par_relative_error", (
        ("bg.velocityDivergencePerS = 2*ratePerS;", "bg.velocityDivergencePerS = -2*ratePerS;"),)),
    "reduced-mode": (MAP, "P", "missed map_par_relative_error", (
        ("bg.equationMode = T::FocusedEquationMode::FullGyrotropic;", "bg.equationMode = T::FocusedEquationMode::ReducedFieldAligned1D;"),)),
    "doubled-compression-exponent": (CHRON, "P", "missed wave_after_J", (
        ("(state.deck.g4Control==G4Control::DoubleCompression?4:2)*state.deck.tube.ratePerS*dt",
         "4*state.deck.tube.ratePerS*dt"),)),
    "spectral-before-transport": (WKB, "PI", "missed wave_after_J", REVERSE),
    # Apply the full material interval to the spectral-only P fixture
    # before its usual spectral call. At the first cut the cap donors are
    # equal, so the extra interval isolates double compression. Item 9
    # must detect the changed bin even when an individual WKB call balances.
    "both-WKB-entry-points-P": (CHRON, "P", "missed wave_after_J", (
        ("    const auto stage=WKB::PrepareSpectralWork(before->grid,c.magneticEnergyJ,c.alfvenSpeedMPerS,va,",
         """    WKB::Interval duplicate;
    duplicate.durationS=dt;duplicate.tubes={geom.tube};duplicate.target=target;
    duplicate.externalBefore=state.account;duplicate.geometryMode=WKB::GeometryMode::MaterialTube;
    duplicate.zeroExteriorSpectralIncoming=true;
    const auto first=WKB::PrepareInterval(*before,duplicate);
    if(!first.status.ok())return From(first.status);
    c.magneticEnergyJ=first.candidate.snapshot->cells[0].magneticEnergyJ;
    const auto stage=WKB::PrepareSpectralWork(before->grid,c.magneticEnergyJ,c.alfvenSpeedMPerS,va,"""),)),
    # Actually invoke both public preparation entry points. The duplicate
    # spectral half-step is published privately as an intermediate input to
    # the full interval, with its account legitimately rebound. This keeps
    # the mutant away from a stale-revision guard and makes the independent
    # wave readback discriminate double compression on the spatial path.
    "both-WKB-entry-points": (CHRON, "PI", "missed wave_after_J", (
        ("const auto stage=WKB::PrepareInterval(*before,interval);",
         """auto duplicate=before->cells;
    for(auto& c:duplicate) {
      const auto ray=WKB::PrepareSpectralWork(before->grid,c.magneticEnergyJ,c.alfvenSpeedMPerS,
          c.alfvenSpeedMPerS,2*state.deck.tube.ratePerS*dt,0,0);
      if(!ray.status.ok())return From(ray.status);
      c.magneticEnergyJ=ray.magneticEnergyAfterJ;
    }
    const auto staged=PW::PrepareEvolutionCandidate(*before,duplicate,Metadata(*before,begin,false));
    if(!staged.status.ok())return From(staged.status);
    interval.externalBefore.lastSnapshotIdentity=staged.snapshot->identity;
    const auto stage=WKB::PrepareInterval(*staged.snapshot,interval);"""),)),
}

DRIVER = r"""
#include <ios>
#include <iostream>
#include <stdexcept>
#include <string>
int RunFwe29ExpansionCase(bool,const std::string&);
int RunFwe29Supply(const std::string&);
int main(int argc,char** argv) {
  if(argc!=3)return 2;
  try{if(std::string(argv[1])=="S")return RunFwe29Supply(argv[2]);return RunFwe29ExpansionCase(std::string(argv[1])=="PI",argv[2]);}
  catch(const std::ios_base::failure& e){std::cerr<<"ERROR "<<e.what()<<'\n';return 2;}
  catch(const std::exception& e){std::cerr<<"FAIL "<<e.what()<<'\n';return 1;}
}
"""


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("objects",type=Path,help="strict or sanitized common FWE29 object directory")
    p.add_argument("output",type=Path,help="new artifact directory")
    p.add_argument("--sanitized",action="store_true")
    p.add_argument("--jobs",type=int,default=2)
    args=p.parse_args()
    root=args.output.resolve()
    root.mkdir(parents=True,exist_ok=False)
    common={s:args.objects.resolve()/(s.stem+".o") for s in FILES}
    flags=([os.environ.get("CXX","c++"),"-std=c++11","-Wall","-Wextra","-Wpedantic","-Werror",
            "-I"+str(SRC.parent),"-I"+str(TEST),"-I"+str(SRC/"util")]
           +(["-O1","-g","-fsanitize=address,undefined","-fno-sanitize-recover=all","-fno-omit-frame-pointer",
              "-fno-pie","-no-pie"] if args.sanitized else ["-O2"]))
    env=dict(os.environ, ASAN_OPTIONS="detect_leaks=0:halt_on_error=1",UBSAN_OPTIONS="halt_on_error=1")
    driver=root/"probe.cpp"
    driver.write_text(DRIVER)
    fixed=[]
    def command(argv,where,check=True):
        with (where/"commands.jsonl").open("a") as info:info.write(json.dumps(list(map(str,argv)))+"\n")
        with (where/"log.txt").open("a") as out:
            return subprocess.run(list(map(str,argv)),stdout=out,stderr=subprocess.STDOUT,env=env,check=check)
    for src in (driver,TEST/"fwe29_expansion.cpp",TEST/"fwe29_supply.cpp"):
        obj=root/(src.stem+".o");command(flags+["-c",src,"-o",obj],root);fixed.append(obj)
    baseline=root/"baseline";baseline.mkdir()
    binary=baseline/"probe"
    command(flags+[*fixed,*common.values(),"-o",binary],baseline)
    for case in ("P","PI","S"):command([binary,case,baseline],baseline)
    def try_fault(name):
        src,case,detector,edits=MUTANTS[name]
        d=root/name;d.mkdir();text=src.read_text()
        for old,new in edits:
            if text.count(old)!=1:raise ValueError(f"source anchor has changed: {name}: {old}")
            text=text.replace(old,new)
        modified=d/src.name;modified.write_text(text)
        exe=d/"probe"
        command(flags+[modified,*fixed,*(obj for key,obj in common.items() if key!=src),"-o",exe],d)
        ret=command([exe,case,d],d,False)
        message=(d/"log.txt").read_text().splitlines()[-1]
        measured=ret.returncode==1 and message.startswith("FAIL ") and detector in message
        return dict(name=name,case=case,detected=measured,expected=detector,message=message,
                    source_sha256=sha(src),mutant_sha256=sha(modified),binary_sha256=sha(exe))
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:rows=list(pool.map(try_fault,MUTANTS))
    status=all(row["detected"] for row in rows)
    (root/"results.json").write_text(json.dumps(dict(status="PASS" if status else "FAIL",cases=rows,
           baseline_sha256=sha(binary),objects={str(s):sha(o) for s,o in common.items()}),indent=2)+"\n")
    for r in rows:print("PASS" if r["detected"] else "FAIL",r["name"],r["message"])
    return 0 if status else 1


if __name__ == "__main__":
    raise SystemExit(main())
