"""Prepare the signed slab equilibrium for the existing independent domain studies.

The controlled slab uses the native proton charge, even though the default
warm-plasma study used a slightly different constant. Both tools get one
SI equilibrium with equal ion/electron density. The event uses separate
species/temperature evidence and cannot inherit these inputs.
"""
import argparse
import json
import math
from pathlib import Path

from solar_orbiter_qualification import PHYSICS, controlled_deck


def prepare(destination):
    deck = controlled_deck()
    equilibrium = json.loads((PHYSICS/"controlled_ep_maxwellian_baseline.json").read_bytes())
    equilibrium.update(provenance="Controlled SO-20220831 stationary slab, proposal section 5",
                       proton_density_m3=deck["cell"]["number_density_per_m3"],
                       electron_density_m3=deck["cell"]["number_density_per_m3"],
                       magnetic_field_t=deck["cell"]["field_t"],
                       proton_temperature_k=str(deck["ion_temperature_K"]),
                       electron_temperature_k=str(deck["electron_temperature_K"]),
                       proton_mass_kg=deck["physical_proton"]["mass_kg"],
                       charge_magnitude_c=deck["physical_proton"]["charge_c"],
                       context=dict(qualification_fixture_sha256=deck["fixture_sha256"],
                                    physical_production_qualified=False))
    dest = Path(destination)
    dest.mkdir(parents=True, exist_ok=False)
    def write(name, obj):
        (dest/name).write_text(json.dumps(obj, indent=2, allow_nan=False)+"\n")
    write("equilibrium.json", equilibrium)
    # Both endpoints and logarithmic midpoint for a dispersive screening
    # pilot. A pointwise screening result does not certify the whole band.
    kmin,kmax = map(float,deck["band_rad_per_m"])
    di = deck["upper_k_di"]/kmax
    write("kdi.json", [str(di*k) for k in (kmin, math.sqrt(kmin*kmax), kmax)])
    for branch in (-1, 1):
        for helicity in (-1, 1):
            controls = json.loads((PHYSICS/"controlled_finite_amplitude_pilot.json").read_bytes())
            # The orbit tool initializes a PLASMA-frame pitch and energy.
            # Select the permitted positive linear shell's interior pitch
            # x=0.5 in the firing frame. Boost both components consistently.
            v,c,va = deck["speed_m_per_s"],deck["light_speed_m_per_s"],deck["alfven_m_per_s"]
            x=.5
            common=1+va*v*x/c**2
            parallel=branch*(v*x+va)/common
            perpendicular=v*math.sqrt((1-x*x)*(1-(va/c)**2))/common
            speed=math.hypot(parallel,perpendicular)
            gamma=1/math.sqrt(1-(speed/c)**2)
            # Stable kinetic energy K=m v² gamma²/(1+gamma). The orbit
            # helper interprets its eV unit using the configured |q|.
            energy=float(equilibrium["proton_mass_kg"])*speed**2*gamma**2/(1+gamma)
            controls.update(provenance="Controlled slab midpoint-speed probe, x'=0.5, near-zero and slab amplitudes",
                            alfven_speed_source="alfven_ion_mps",
                            amplitudes_delta_b_over_b0=["0.0001",str(deck["deltaB_over_B"])])
            controls["probe"].update(kinetic_energy_ev=str(energy/float(equilibrium["charge_magnitude_c"])),
                                     mean_pitch=str(parallel/speed), branch=branch, helicity=helicity)
            write(f"orbit-{branch}-{helicity}.json", controls)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    prepare(parser.parse_args().destination)
