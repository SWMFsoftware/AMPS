#!/usr/bin/env python3
"""Reference calculations for the Pilinski and Walker oxygen coverage models.

The results contain either a SESAM energy coefficient or Walker endpoint
coefficients and a force-mixing weight. The caller supplies the atmospheric
state and surface particle mass. This tool runs without AMPS and does not
convert the coefficients to a per-impact wall law.
"""

import argparse
from dataclasses import dataclass
import json
import math
from pathlib import Path
from typing import Mapping


# SI physical constants. The public RSM branch below uses the rounded values
# embedded in that code to reproduce its endpoints and partial pressure.
BOLTZMANN_J_K = 1.380649e-23
ELEMENTARY_CHARGE_C = 1.602176634e-19
ATOMIC_MASS_UNIT_KG = 1.66053906660e-27
SPECIES_MASS_KG = {
    name: amu * ATOMIC_MASS_UNIT_KG
    for name, amu in {"H": 1.008, "He": 4.002602, "N": 14.007,
                      "N2": 28.014, "O": 15.999, "O2": 31.998}.items()
}
WALKER_RSM_MASS_KG = dict(zip(SPECIES_MASS_KG,
                             (1.674e-27, 6.646e-27, 2.326e-26,
                              4.652e-26, 2.657e-26, 5.314e-26)))

PILINSKI_SOURCE = "https://doi.org/10.2514/1.A32348"
MEHTA_SOURCE = "https://doi.org/10.1016/j.asr.2022.05.064"
WALKER_RSM_SOURCE = (
    "https://github.com/AndrewCWalker/rsm_tool_suite/blob/"
    "c3f49d51c66431af6371daf3633db5c84b34af90/RSM_Cd/src/RSM.c#L119-L215"
)

# Table C1 of Pilinski et al. (2013). The transition temperature shapes
# the empirical sticking curve. The actual neutral temperature enters
# the separate pressure calculation.
ADSORPTION_ENERGY_J = 5.7 * ELEMENTARY_CHARGE_C
TRANSITION_TEMPERATURE_K = 93.0
PA_PER_TORR = 133.322  # Unit conversion used in Mehta et al. (2023).
INITIAL_LANGMUIR_PA_INV = 5.0e6 / PA_PER_TORR
FINAL_LANGMUIR_PA_INV = 3.0e4 / PA_PER_TORR

MODELS = ("sesam-pilinski-2013", "walker-rsm-cll",
          "walker-mehta-dria", "walker-mehta-cll")


def require_nonnegative(name: str, value: float):
    if not math.isfinite(value) or value < 0.0:
        raise ValueError(f"{name} must be finite and nonnegative")


def langmuir_fraction(constant_pa_inv: float, pressure_pa: float) -> float:
    """Dimensionless covered fraction for the stated equilibrium isotherm."""
    require_nonnegative("Langmuir constant [1/Pa]", constant_pa_inv)
    require_nonnegative("oxygen pressure [Pa]", pressure_pa)
    product = constant_pa_inv * pressure_pa
    # The reciprocal form preserves the saturation limit if the product
    # exceeds the floating point range.
    return product / (1.0 + product) if product < 1.0 else 1.0 / (1.0 + 1.0 / product)


def oxygen_sticking_fraction(relative_speed_m_s: float) -> float:
    """Evaluate Pilinski Eqs. (22) and (26) using the Table C1 fit."""
    require_nonnegative("relative_speed_m_s", relative_speed_m_s)
    # In Eq. (26a), E/(k_B T_ad) = x^2 and E_ram/(k_B T_ad) = a^2.
    # After dE = 2 k_B T_ad x dx, integrate x exp(-(x-a)^2) from zero
    # to b for the numerator and infinity for the denominator. Grouping
    # the exponentials here keeps their exponents nonpositive.
    thermal_speed = math.sqrt(
        2.0 * BOLTZMANN_J_K * TRANSITION_TEMPERATURE_K / SPECIES_MASS_KG["O"]
    )
    a = relative_speed_m_s / thermal_speed
    b = math.sqrt(ADSORPTION_ENERGY_J / (BOLTZMANN_J_K * TRANSITION_TEMPERATURE_K))
    offset = b - a
    tail_at_zero = math.exp(-a * a)
    if offset < 0.0:
        # erf(offset) + erf(a) loses the small high-energy tail.
        erf_sum = math.erfc(-offset) - math.erfc(a)
    else:
        erf_sum = math.erf(offset) + math.erf(a)
    numerator = a * erf_sum + (tail_at_zero - math.exp(-offset * offset)) / math.sqrt(math.pi)
    denominator = a * (1.0 + math.erf(a)) + tail_at_zero / math.sqrt(math.pi)
    fraction = numerator / denominator
    if not 0.0 <= fraction <= 1.0:
        raise ValueError("sticking fraction outside [0, 1]")
    return fraction


def sesam_oxygen_pressure_pa(
    oxygen_number_density_m3: float, neutral_temperature_k: float, relative_speed_m_s: float,
) -> float:
    """Incoming momentum per sphere cross section. Pilinski Eq. (B1)."""
    require_nonnegative("oxygen_number_density_m3", oxygen_number_density_m3)
    require_nonnegative("relative_speed_m_s", relative_speed_m_s)
    require_nonnegative("neutral_temperature_k", neutral_temperature_k)
    if neutral_temperature_k == 0.0:
        raise ValueError("neutral_temperature_k must be positive")
    thermal_speed_squared = 2.0 * BOLTZMANN_J_K * neutral_temperature_k / SPECIES_MASS_KG["O"]
    speed_ratio = relative_speed_m_s / math.sqrt(thermal_speed_squared)
    if speed_ratio < 0.125:
        # Expand P/(rho c^2), with c^2 = 2 k_B T / m_O. Its odd series
        # is finite at zero. Terms through s^13 bound the truncation at
        # the switch below double precision. This avoids cancellation of
        # the individually singular erf and exp terms.
        s2 = speed_ratio * speed_ratio
        series = (8/3 + s2 * (8/15 + s2 * (-4/105 + s2 * (4/945 + s2 *
                  (-1/2079 + s2 * (1/19305 - s2/193050))))))
        pressure = (2.0 * oxygen_number_density_m3 * BOLTZMANN_J_K * neutral_temperature_k
                    * speed_ratio / math.sqrt(math.pi) * series)
    else:
        inv_s2 = (1.0 / speed_ratio) ** 2
        # Primary Pilinski Eq. (7) uses -1 in the erf numerator. Mehta
        # Eq. (18) prints +1, which makes the pressure diverge as s -> 0.
        # Its Eq. (19) divides by inverse thermal speed. Use the
        # dimensionless primary speed ratio and incoming momentum integral.
        factor = ((1.0 + inv_s2 - 0.25 * inv_s2 * inv_s2) * math.erf(speed_ratio)
                  + (1.0 + 0.5 * inv_s2) * math.exp(-speed_ratio * speed_ratio)
                  / (math.sqrt(math.pi) * speed_ratio))
        pressure = (oxygen_number_density_m3 * SPECIES_MASS_KG["O"]
                    * relative_speed_m_s * relative_speed_m_s * factor)
    require_nonnegative("SESAM oxygen pressure [Pa]", pressure)
    return pressure


def sesam_coverage(n_o_m3: float, temperature_k: float, speed_m_s: float) -> dict:
    """Oxygen-only Pilinski coverage diagnostic from an explicit upstream state.

    This calculation does not require substrate mass or a scattering law
    for any gas. The caller must retain the atmosphere provenance and label
    transfers to a different atmosphere model as sensitivities.
    """
    pressure = sesam_oxygen_pressure_pa(n_o_m3, temperature_k, speed_m_s)
    sticking = oxygen_sticking_fraction(speed_m_s)
    constant = sticking * INITIAL_LANGMUIR_PA_INV + FINAL_LANGMUIR_PA_INV
    return {"pressure_pa": pressure, "sticking_fraction": sticking,
            "langmuir_constant_pa_inv": constant,
            "covered_fraction": langmuir_fraction(constant, pressure)}


def walker_coverage(model: str, n_o_m3: float, temperature_k: float,
                    isotherm: str = "langmuir") -> dict:
    """Oxygen-only Walker weight for mixing two complete drag cases."""
    if model not in MODELS[1:]:
        raise ValueError(f"Unknown Walker model {model}")
    if isotherm != "langmuir" and (model != "walker-rsm-cll" or isotherm != "freundlich"):
        raise ValueError("Freundlich coverage is available only for walker-rsm-cll")
    require_nonnegative("oxygen_number_density_m3", n_o_m3)
    require_nonnegative("neutral_temperature_k", temperature_k)
    if temperature_k == 0.0:
        raise ValueError("neutral_temperature_k must be positive")
    k_b = 1.38e-23 if model == "walker-rsm-cll" else BOLTZMANN_J_K
    pressure = n_o_m3 * k_b * temperature_k
    require_nonnegative("Walker oxygen pressure [Pa]", pressure)
    result = {"pressure_pa": pressure, "isotherm": isotherm}
    if isotherm == "freundlich":
        # The public RSM implementation caps this empirical isotherm at
        # full coverage. The coefficient carries units Pa^(-exponent).
        coefficient, exponent = 2.35, 0.089
        result.update(freundlich_coefficient_pa_negative_exponent=coefficient,
                      freundlich_exponent=exponent,
                      covered_fraction=min(1.0, coefficient * pressure ** exponent))
    else:
        constant = 1.44e6 if model == "walker-mehta-dria" else 2.89e6
        result.update(langmuir_constant_pa_inv=constant,
                      covered_fraction=langmuir_fraction(constant, pressure))
    return result


def clean_goodman(gas_mass_kg: float, substrate_mass_kg: float, shape_factor: float) -> float:
    """Clean energy accommodation, with a surface particle mass in kg."""
    # Swapping heavy and light does not change mu/(1+mu)^2. Compute
    # with the smaller ratio to avoid overflow when squaring 1 + mu.
    ratio = min(gas_mass_kg, substrate_mass_kg) / max(gas_mass_kg, substrate_mass_kg)
    return shape_factor * ratio / (1.0 + ratio) ** 2


def mix_drag_area_m2(clean_m2: float, covered_m2: float, covered_fraction: float) -> float:
    """Mix two complete Walker endpoint runs using a common reference area."""
    require_nonnegative("clean drag area [m^2]", clean_m2)
    require_nonnegative("covered drag area [m^2]", covered_m2)
    if not 0.0 <= covered_fraction <= 1.0:
        raise ValueError("covered_fraction must be in [0, 1]")
    return (1.0 - covered_fraction) * clean_m2 + covered_fraction * covered_m2


@dataclass(frozen=True)
class ReferenceState:
    atmosphere: str
    neutral_temperature_k: float
    relative_speed_m_s: float
    number_density_m3: Mapping[str, float]
    substrate_mass_amu: float

    def validate(self):
        if self.atmosphere != "NRLMSISE-00":
            raise ValueError("The reference parameterization requires NRLMSISE-00")
        if set(self.number_density_m3) != set(SPECIES_MASS_KG):
            raise ValueError("Provide exactly the six reference species H, He, N, N2, O, O2")
        for name, value in self.number_density_m3.items():
            require_nonnegative(f"{name} density [m^-3]", value)
        require_nonnegative("neutral_temperature_k", self.neutral_temperature_k)
        require_nonnegative("relative_speed_m_s", self.relative_speed_m_s)
        require_nonnegative("substrate_mass_amu", self.substrate_mass_amu)
        if (self.neutral_temperature_k == 0.0 or self.substrate_mass_amu == 0.0
                or not any(self.number_density_m3.values())):
            raise ValueError("Temperature, substrate mass and total gas density must be positive")


def evaluate(model: str, state: ReferenceState, isotherm: str = "langmuir") -> dict:
    """Calculate the inputs to the selected literature model."""
    if model not in MODELS:
        raise ValueError(f"Unknown model {model}")
    if isotherm != "langmuir" and (model != "walker-rsm-cll" or isotherm != "freundlich"):
        raise ValueError("Freundlich coverage is available only for walker-rsm-cll")
    state.validate()
    n_o = state.number_density_m3["O"]
    t_n = state.neutral_temperature_k
    substrate_mass = state.substrate_mass_amu * ATOMIC_MASS_UNIT_KG
    rsm_branch = model == "walker-rsm-cll"
    species_mass = WALKER_RSM_MASS_KG if rsm_branch else SPECIES_MASS_KG
    density_sum = math.fsum(state.number_density_m3.values())
    gas_mass = math.fsum(state.number_density_m3[name] / density_sum * mass
                         for name, mass in species_mass.items())

    if model == "sesam-pilinski-2013":
        # Pilinski Eqs. (18)-(20) use a mixture mean mass and k_s=2.4
        # for a spherical surface. The published Table C1 case sets the
        # explicitly supplied substrate particle mass to 65 amu.
        oxygen = sesam_coverage(n_o, t_n, state.relative_speed_m_s)
        covered = oxygen["covered_fraction"]
        clean = clean_goodman(gas_mass, substrate_mass, 2.4)
        return {
            "model": model, "source": PILINSKI_SOURCE, **oxygen,
            "atmosphere": state.atmosphere,
            "substrate_mass_amu": state.substrate_mass_amu,
            "clean_energy_accommodation": clean,
            "effective_energy_accommodation": (1.0 - covered) * clean + covered,
            "energy_convention": "Pilinski Eq. (11), bulk incident kinetic temperature",
        }

    # Walker uses thermal O pressure and mixes drag coefficients after
    # evaluating both complete endpoint cases. The public 2014 RSM
    # application uses a mean gas mass and k_s=2.4. Mehta et al. (2023),
    # Table 2, use individual gas masses and k_s=3.
    dria = model == "walker-mehta-dria"
    result = {
        "model": model, "source": WALKER_RSM_SOURCE if rsm_branch else MEHTA_SOURCE,
        "atmosphere": state.atmosphere, "substrate_mass_amu": state.substrate_mass_amu,
        **walker_coverage(model, n_o, t_n, isotherm),
    }
    ratios = {"mixture": gas_mass} if rsm_branch else species_mass
    endpoints = {}
    for name, mass in ratios.items():
        clean = clean_goodman(mass, substrate_mass, 2.4 if rsm_branch else 3.0)
        # Both the pinned C code and Mehta Table 2 define this normal
        # limit explicitly for CLL. Keep it out of the DRIA calculation.
        if dria:
            endpoints[name] = {"clean_energy_accommodation": clean,
                               "covered_energy_accommodation": 1.0}
        else:
            endpoints[name] = {"clean_normal_energy_accommodation": max(0.0, 2.0*clean - 1.0),
                               "covered_normal_energy_accommodation": 1.0,
                               "tangential_momentum_accommodation": 1.0}
    result["endpoints"] = endpoints
    if dria:
        result["energy_convention"] = "Mehta Eq. (2), use RSM-DRIA endpoints"
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", choices=MODELS)
    parser.add_argument("state_json", type=Path, help="JSON fields matching ReferenceState")
    parser.add_argument("--isotherm", choices=("langmuir", "freundlich"), default="langmuir")
    args = parser.parse_args()
    try:
        result = evaluate(args.model, ReferenceState(**json.loads(args.state_json.read_text())),
                          args.isotherm)
        print(json.dumps(result, indent=2, allow_nan=False))
    except (OSError, ValueError, TypeError, OverflowError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
