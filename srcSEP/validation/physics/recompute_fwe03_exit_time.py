"""Recompute the FWE03 absolute exit-time reference with mpmath.

Run with python3 from the repository root. The C++ routine gate uses the
reviewed value from this script and has no mpmath dependency.
"""

import mpmath as mp


def backward_exit_time():
    # Approved RC/FCT proton fixture in SI. Boost plasma momentum along B
    # into the wave frame and use the right-handed, along-B occupied bin.
    mass, charge, light, speed, wave, field, mu0, weight, volume, pitch = map(mp.mpf, (
        "1.67262192369e-27", "1.602176634e-19", "299792458", "2e7", "4e5",
        "5e-9", "1.256637062e-6", "1e6", "1e6", "0.4"))
    left, start, right = map(mp.mpf, ("0.25", "0.5", "0.75"))
    gamma = 1 / mp.sqrt(1 - (wave / light)**2)
    particle_gamma = 1 / mp.sqrt(1 - (speed / light)**2)
    plasma_p = mass * speed * particle_gamma
    wave_p = mp.sqrt((gamma * (pitch * plasma_p - wave * mass * particle_gamma))**2
                     + plasma_p**2 * (1 - pitch**2))
    wave_energy = mp.sqrt((mass * light**2)**2 + (wave_p * light)**2)
    # Delta k = 7 k_star [m^-1], a = w Gamma u p'/2 [magnetic J],
    # J(zeta) = J0 + J1 zeta, and W(zeta) = a (right - zeta).
    width = 7 * abs(charge) * field * gamma / wave_p
    normalization = mp.pi * mu0 * charge**2 / (volume * width)
    constraint = weight * gamma * wave * wave_p / 2
    j0 = gamma**2 * wave_p * wave_energy / light**2
    j1 = gamma**2 * wave_p**2 * wave / light**2

    # Integrate (g T')' = -J/W once, with g = J d. Its primitive
    # F(z) = integral_left^z J/W gives T' = (C - F)/g. With T=0
    # at both stops, C = integral(F/g) / integral(1/g). T is in
    # plasma-frame seconds. This route uses no C++ Green integrand.
    def inverse_g(z):
        return z / (normalization * (1 - z**2))

    def primitive(z, log_ratio):
        return ((j0 + j1 * right) * log_ratio - j1 * (z - left)) / constraint

    def right_integrals(integrand):
        # Transform right-z = (right-start) exp(-t). The largest tail
        # behaves as t exp(-t); truncating at 200 is below the 70-digit
        # working accuracy for the declared finite fixture.
        def transformed(t):
            delta = (right - start) * mp.exp(-t)
            return integrand(t, right - delta) * delta

        return mp.quad(transformed, [0, 1, 4, 16, 64, 128, 200])

    resistance_left = mp.quad(inverse_g, [left, start])
    resistance = resistance_left + right_integrals(lambda t, z: inverse_g(z))
    forcing_left = mp.quad(lambda z: inverse_g(z) * primitive(
        z, mp.log((right - left) / (right - z))), [left, start])
    log_at_start = mp.log((right - left) / (right - start))
    forcing = forcing_left + right_integrals(
        lambda t, z: inverse_g(z) * primitive(z, t + log_at_start))
    return resistance_left / resistance, forcing * resistance_left / resistance - forcing_left


if __name__ == "__main__":
    with mp.workdps(70):
        probability, exit_time = backward_exit_time()
        print("Upper-hit probability =", mp.nstr(probability, 40))
        print("Mean exit time [s] =", mp.nstr(exit_time, 40))
