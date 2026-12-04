"""Diagnose the instantaneous work of a quadrature shell on both native generators.

Supply an executable built from b9/solar_orbiter_slab_onset.cpp. The receipt
keeps t=0 generator work separate from the continuum boundary-current limit.
A t=0 discrepancy must be resolved separately from the finite-time 2% work
criterion. It is never converted into a successful regression baseline.
"""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"validation/physics"))
from solar_orbiter_qualification import controlled_deck, shell_onset, slab_particles


def measure(probe, speed_nodes, pitch_nodes, spacing, walls=False, *,
            prepared=1, beta=0., plus_fraction=.75, conditional_speed=False):
    deck = controlled_deck()
    mass = float(deck["physical_proton"]["mass_kg"])
    from solar_orbiter_shell_mesh import wall_quadrature
    shell = (wall_quadrature(speed_nodes,pitch_nodes,spacing,beta=beta,prepared=prepared,
                             conditional_speed=conditional_speed)
             if walls else slab_particles(speed_nodes,pitch_nodes,beta=beta,prepared=prepared))
    if conditional_speed:
        shell, log_weights = shell
    header = [deck["cell"]["field_t"], mass*float(deck["cell"]["number_density_per_m3"]),
              mass, deck["physical_proton"]["charge_c"], deck["permeability_H_per_m"],
              deck["light_speed_m_per_s"], spacing, plus_fraction, deck["cell"]["volume_m3"], len(shell)]
    packet = [" ".join(map(str,header))]
    if conditional_speed:
        packet.append(str(speed_nodes))
    for row in shell:
        packet.append(" ".join(str(row[key]) for key in
                      ("branch", "primed_momentum_kg_m_s", "pitch", "represented_count")) +
                      " "+str(row.get("wall_side",0))+
                      (" "+str(row["speed_index"]) if conditional_speed else ""))
    command = [str(probe), "--by-speed"] if conditional_speed else [str(probe)]
    run = subprocess.run(command, input="\n".join(packet)+"\n", text=True,
                         capture_output=True)
    if run.returncode:
        raise RuntimeError(f"slab generator exit {run.returncode} at speed order "
                           f"{speed_nodes} and h={spacing}: {run.stderr.strip()}")
    if not conditional_speed:
        return list(map(float, run.stdout.split()))
    # Arbitrary-range arithmetic retains the exponentially small but
    # positive speed tails. Each conditional distribution has the same
    # nominal 1/m³ density; normalize the full sum by sum_i exp(log w_i).
    import mpmath as mp
    with mp.workdps(50):
        powers = [list(map(mp.mpf, line.split())) for line in run.stdout.splitlines()]
        if len(powers)!=speed_nodes or any(len(pair)!=2 for pair in powers):
            raise ValueError("incomplete conditional generator output")
        weights = [mp.exp(float(log_weight)) for log_weight in log_weights]
        return [float(mp.fsum(w*pair[k] for w,pair in zip(weights,powers))/mp.fsum(weights))
                for k in range(2)]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("probe", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--refine-speed", action="store_true",
                        help="also vary speed quadrature at fixed finest pitch spacing")
    args = parser.parse_args()
    probe = args.probe.resolve()
    moments = shell_onset(.75,.2,order=1024,include_wall_diagnostic=True)
    reference = [row["continuum"] for row in moments]
    rows = []
    # Resolve quadrature separately from pitch-mesh bias. The literal rule
    # evaluates actual common phase nodes, including those off both lattices.
    for speed, pitch, spacing in ((16,32,.04),(32,64,.04),(32,64,.02),(32,64,.01)):
        measured = measure(probe,speed,pitch,spacing)
        rows.append(dict(speed_nodes=speed,pitch_nodes=pitch,spacing=spacing,
                         compiled_magnetic_J_per_s=measured,
                         wall_cell_pitch_gauss_order=12,
                         wall_fitted_J_per_s=measure(probe,speed,12,spacing,True),
                         absolute_error_J_per_s=[abs(a-b) for a,b in zip(measured,reference)]))
    # Diagnostic in onset-rate units, per branch and this non-null
    # preparation only. The proposal's 2% finite-time work gate still
    # requires the time-dependent moments and independent full-case scale.
    report = dict(scope="t=0 common off-grid shell, plasma time",
                  probe_sha256=hashlib.sha256(probe.read_bytes()).hexdigest(),
                  continuum_magnetic_J_per_s=reference, weak_form_decomposition= moments, refinements=rows)
    # Development gate for deterministic initial slopes. This does not
    # certify the separate finite-time 2% work criterion. Both branches
    # must distinguish a preparation that omits the reflecting-end mass.
    finest = rows[-1]
    limit = .02
    passed = all(abs(actual/target-1)<limit and abs(control/target-1)>limit
                 for actual, control, target in zip(finest["wall_fitted_J_per_s"],
                     finest["compiled_magnetic_J_per_s"], reference))
    # Reversing the preparation and both stores must interchange the
    # measured powers. A second preparation retains the even pitch term
    # beta*x². Its derivative changes the harmonic rates, so evaluate its
    # own continuum integral instead of imposing the linear-shell values.
    preparations = []
    for prepared, beta, fraction in ((-1, 0., .25), (1, .3, .75)):
        targets = shell_onset(fraction, .2, beta=beta, prepared=prepared, order=1024)
        actual = measure(probe,32,12,.01,True,prepared=prepared,beta=beta,plus_fraction=fraction)
        errors = [abs(a/b-1) for a,b in zip(actual,targets)]
        passed = passed and all(error < limit for error in errors)
        preparations.append(dict(prepared=prepared,beta=beta,plus_fraction=fraction,
                                 continuum_J_per_s=targets,wall_fitted_J_per_s=actual,
                                 relative_errors=errors))
    report["additional_preparations"] = preparations
    if args.refine_speed:
        # The positions of boosted resonance edges depend on wave speed.
        # Varying speed quadrature at fixed h diagnoses that integration
        # error without mistaking it for spatial pitch convergence. The
        # small rules may be non-monotone; no order is extrapolated here.
        # Record the distances to the separately integrated continuum. A
        # finite-time statistical qualification would need its own study.
        speed_study = []
        for order in (32, 64, 128, 1024):
            values = measure(probe,order,12,.01,True,conditional_speed=True)
            if order==32 and any(abs(a/b-1)>1e-12 for a,b in
                                 zip(values,finest["wall_fitted_J_per_s"])):
                raise ValueError("conditional speed reduction disagrees with direct physical counts")
            errors = [abs(value/target-1) for value,target in zip(values,reference)]
            speed_study.append(dict(speed_nodes=order,spacing=.01,pitch_gauss_order=12,
                                    wall_fitted_J_per_s=values,relative_onset_errors=errors))
        report["fixed_pitch_speed_refinement"] = speed_study
        passed = passed and all(err < limit for err in speed_study[-1]["relative_onset_errors"])
    report.update(status="PASS" if passed else "FAIL", relative_onset_limit=limit,
                  qualification_fixture_sha256=controlled_deck()["fixture_sha256"])
    with args.out.open("x") as out:
        json.dump(report,out,indent=2,allow_nan=False)
        out.write("\n")
    print(f"{report['status']} SolarOrbiter wall-fitted-onset")
    if not passed:
        raise SystemExit(1)
