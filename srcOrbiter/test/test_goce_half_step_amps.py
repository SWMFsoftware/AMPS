"""Check the half-step sampling boundaries and isolated deck edit."""

import unittest

import goce_half_step_amps as half


class HalfStepSetupTests(unittest.TestCase):
    def test_exact_physical_sampling_boundaries(self):
        # The initial diagnostic records an empty slot before the mover.
        # All subsequent slot intervals are physical completed moves.
        boundaries = [48, 148, 348, 748, 1548, 3148, 5148, 7148, 9148, 11148]
        self.assertEqual(half.exposure(), boundaries)
        self.assertEqual(sum(half.HALF_SLOTS)-1, 11148)
        self.assertEqual(sum(half.HALF_SLOTS[:-3])-1, 5148)

    def test_deck_changes_only_numerical_controls_and_seed(self):
        old = "\n".join(("velocity_m_s = -5462, 624, 468", "temperature_k = 293",
                         "characteristic_speed_m_s = 8000", "seed = 2016220100",
                         "iterations = 5573", "model = cll"))
        new = half.edit_deck(old, 2016230100, 2016220100)
        self.assertEqual(new.splitlines(), [
            "velocity_m_s = -5462, 624, 468", "temperature_k = 293",
            "characteristic_speed_m_s = 16000", "seed = 2016230100",
            "iterations = 11147", "model = cll"])
        with self.assertRaisesRegex(ValueError, "unique"):
            half.edit_deck(old+"\niterations = 5573", 2016230100, 2016220100)


if __name__ == "__main__":
    unittest.main()
