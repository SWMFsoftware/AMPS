"""Independent checks of the radial piston readback and jump residuals."""

from dataclasses import replace
import unittest

from shock_state_readback import (
    STENCILS, State, UnsupportedShock, balance, centroid_speed, local_limits,
)


class ShockStateReadback(unittest.TestCase):
    def setUp(self):
        self.radius = 1e10
        self.speed = 2.4e6
        self.gamma = 5/3
        self.mu0 = 1.25663706212e-6
        # Parallel gas shock at upstream Mach 3 and gamma 5/3.
        # Mass, momentum and specific enthalpy give rho2/rho1=3,
        # p2/p1=11 and the stated velocities in radial heliocentric SI.
        self.up = State(1e-17, 2.16e-6, 6e5, 1e-7)
        self.down = State(3e-17, 2.376e-5, 1.8e6, 1e-7)
        self.profile = []
        for j in range(-12, 12):
            a, b = 1+j*.025, 1+(j+1)*.025
            centroid = (3/4)*(b**4-a**4)/(b**3-a**3)
            norm = 3*(b-a)/(b**3-a**3)
            x = (a+b)/2-1
            exact = self.down if j < 0 else self.up
            # Manufactured smooth gradients outside one viscosity zone.
            # rho and p are analytically volume-averaged. The zone cells
            # are deliberately unusable to catch a stencil entering them.
            inside_zone = j in (-1, 0)
            self.profile.append({
                "left_face_m": a*self.radius, "right_face_m": b*self.radius,
                "center_m": centroid*self.radius,
                "region": ("compression" if inside_zone else "interior" if j < 0 else "ahead"),
                "rho_kg_m3": 0 if inside_zone else exact.density*norm*(1+.25*x),
                "pressure_pa": 0 if inside_zone else exact.pressure*norm*(1-.14*x),
                "velocity_m_s": exact.velocity+3e5*x,
                "br_t": exact.radial_field/centroid**2,
            })

    def test_gradient_and_known_jump(self):
        # The legacy six-cell means compare different physical radii and
        # exceed four despite a physical compression of exactly three.
        raw_down = sum(r["rho_kg_m3"] for r in self.profile[3:9])
        raw_up = sum(r["rho_kg_m3"] for r in self.profile[15:21])
        self.assertGreater(raw_down/raw_up, 4)
        for stencil in STENCILS:
            (up, _), (down, _) = local_limits(self.profile, self.radius, stencil)
            result = balance(up, down, self.speed, self.gamma, self.mu0)
            self.assertAlmostEqual(result["compression"], 3)
            self.assertAlmostEqual(result["ideal_gas_compression"], 3)
            self.assertTrue(result["parallel_fast_characteristics"])
            self.assertAlmostEqual(result["mass_implied_speed_m_s"]/self.speed, 1)
            for field in ("mass_flux", "normal_momentum_flux", "energy_flux", "normal_field"):
                self.assertAlmostEqual(result[field+"_relative_jump"], 0, delta=1e-12)

    def test_derived_speed_uses_only_centroid(self):
        # The nonuniform cuts stress both interior and endpoint
        # derivatives. The independent exact speed is u0+a*t.
        rows = [{"epoch_s": t, "detected_shock_m": 1e10+2e6*t+17*t*t/2,
                 "zone_count": 1} for t in (0, 53, 91, 166)]
        for i in (1, 2, 3):
            self.assertAlmostEqual(centroid_speed(rows, i, 120)[0], 2e6+17*rows[i]["epoch_s"])
        rows[2]["zone_count"] = 2
        with self.assertRaisesRegex(UnsupportedShock, "single compression"):
            centroid_speed(rows, 3, 120)

    def test_inconsistent_states_and_missing_stencil(self):
        # A perturbed pressure leaves the density ratio intact but
        # violates normal momentum and energy. Report it independently.
        result = balance(self.up, replace(self.down, pressure=1.2*self.down.pressure),
                         self.speed, self.gamma, self.mu0)
        self.assertAlmostEqual(result["compression"], 3)
        self.assertGreater(result["normal_momentum_flux_relative_jump"], .1)
        self.assertGreater(result["energy_flux_relative_jump"], .1)
        with self.assertRaisesRegex(UnsupportedShock, "radial boundary"):
            local_limits(self.profile[8:], self.radius, "separated")


if __name__ == "__main__":
    unittest.main()
