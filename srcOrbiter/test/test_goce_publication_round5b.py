"""Analytic checks on the two-orbit force projections and contrast estimators."""
from datetime import datetime, timedelta, timezone
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tool"))
from goce_publication_round5b import (
    ARC_FIELDS, CASES, GASES, MODELS, changes, projections, summarize, time_weights,
)


class MechanismAnalysisTests(unittest.TestCase):
    def test_grf_projection_keeps_distinct_axes_and_facet_signs(self):
        # One oblique collision on a facet whose local normal is +x. The
        # flight tangent and incoming gas direction are deliberately oblique
        # to one another. Projecting both onto a common axis fails this test.
        normal = np.array([-3., 0., 0.])
        tangent = np.array([0., 4., 0.])
        flow = np.array([-.8, .6, 0.])
        along = np.array([1., 0., 0.])
        row = projections(normal + tangent, normal, tangent, flow, along, 2., 4.)
        self.assertAlmostEqual(row["normal_drag_area_m2"], .6)
        self.assertAlmostEqual(row["tangential_drag_area_m2"], .6)
        self.assertAlmostEqual(row["drag_area_m2"], 1.2)
        self.assertAlmostEqual(row["deceleration_um_s2"], 1.5e6)
        self.assertEqual(row["tangential_deceleration_um_s2"], 0.)
        with self.assertRaisesRegex(ValueError, "Cartesian"):
            projections(normal - tangent, normal, tangent, flow, along, 2., 4.)

    def test_weights_preserve_endpoints_and_reject_gaps(self):
        start = datetime(2013, 10, 28, 21, tzinfo=timezone.utc)
        times = [start + timedelta(seconds=k*100) for k in range(len(CASES))]
        weights = time_weights(times)
        self.assertAlmostEqual(weights[0], 1/98)
        self.assertAlmostEqual(weights[-1], 1/98)
        self.assertAlmostEqual(weights.sum(), 1)
        with self.assertRaisesRegex(ValueError, "Incomplete"):
            time_weights(times[:-1])
        times[12] += timedelta(seconds=1)
        with self.assertRaisesRegex(ValueError, "displaced"):
            time_weights(times)

    def test_midpoint_change_accounts_for_the_product_interaction_once(self):
        # At fixed composition and mass fraction one, a change in area is a
        # change in response alone. Both q and the area double simultaneously.
        records, gases = [], []
        for model in MODELS:
            for case, scale in zip(CASES, (1., 2.)):
                key = dict(model=model, case=case, utc=case)
                records.append(dict(**key, projected_area_m2=scale, drag_coefficient=3.,
                                    drag_area_m2=3.*scale, dynamic_pressure_Pa=4.*scale,
                                    drag_N=12.*scale**2))
                gases.append(dict(**key, species="O", mass_fraction=1.,
                                  drag_area_per_mass_fraction_m2=3.*scale))
        row = next(r for r in changes(records, gases) if r["case"] == CASES[1])
        self.assertEqual(row["pressure_term_N"], 18.)
        self.assertEqual(row["drag_area_term_N"], 18.)
        self.assertEqual(row["projected_area_term_m2"], 3.)
        self.assertEqual(row["mass_fraction_term_m2"], 0.)
        self.assertEqual(row["species_response_term_m2"], 3.)

    def test_arc_ratio_uses_time_weighted_means(self):
        # A nonconstant baseline distinguishes ratios of weighted means
        # from averages of ratios. The first endpoint gets half weight.
        records, gases = [], []
        start = datetime(2013, 10, 28, 21, tzinfo=timezone.utc)
        for model in MODELS:
            for i, case in enumerate(CASES):
                value = 2. + i + (10. if model == "diffuse" and i == 0 else 0.)
                utc = (start + timedelta(seconds=100*i)).isoformat()
                keys = dict(model=model, case=case, utc=utc)
                records.append(dict(**keys, **dict.fromkeys(ARC_FIELDS, value)))
                gases.extend(dict(**keys, species=gas, mass_fraction=1/len(GASES),
                                  **dict.fromkeys(ARC_FIELDS, value/len(GASES))) for gas in GASES)
        means, contrasts, _ = summarize(records, gases)
        self.assertEqual(len(contrasts), 15)
        self.assertAlmostEqual(means[0]["deceleration_um_s2"], 26.5)
        self.assertAlmostEqual(contrasts[0]["delta_deceleration_um_s2"], 10/98)
        self.assertAlmostEqual(contrasts[0]["delta_pct_deceleration_um_s2"], 1000/(98*26.5))
        self.assertEqual(contrasts[0]["max_delta_drag_area_m2"], 10.)
        with self.assertRaisesRegex(ValueError, "Unmatched"):
            summarize(records[:-1], gases)


if __name__ == "__main__":
    unittest.main()
