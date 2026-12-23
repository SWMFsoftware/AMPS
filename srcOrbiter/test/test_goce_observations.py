"""Algebraic and archive-parser controls for GOCE observation tooling."""

from dataclasses import replace
from decimal import Decimal
import hashlib
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tool"))
from goce_observations import trapezoid_weights
from goce_observation_metadata import adjacent, egg_provenance, level1_records, NS
from goce_observation_corrections import (Evidence, QualifiedEpoch, SignedTerm, TERMS,
                                         propagate_covariance, reduce_native, residual_covariance)


class ObservationTests(unittest.TestCase):
    def test_egg_provenance_stops_before_measurements(self):
        # The released header embeds dataset references. Access those
        # through the returned metadata, with the data block untouched.
        stream = iter(b"""<Earth_Explorer_File>
<Earth_Explorer_Header>
<Fixed_Header>
<File_Name>unit-control</File_Name><File_Type>EGG_NOM_1b</File_Type><File_Version>0001</File_Version>
</Fixed_Header>
<Variable_Header>
<MPH><Software_Ver>EGG_NOM/06.00</Software_Ver><Ref_Doc>format</Ref_Doc></MPH>
<SPH><Op_Mode>EGG Science</Op_Mode><L0_Proc_Flag>0</L0_Proc_Flag>
<List_of_DSDs><DSD><Data_Set_Name>Inverse_Calibration_Matrix_file</Data_Set_Name>
<Filename>unit-control-icm</Filename></DSD></List_of_DSDs></SPH>
</Variable_Header>
</Earth_Explorer_Header>
<Data_Block>
invalid xml &
""".splitlines())
        metadata, flags = egg_provenance(stream, "unit-control")
        self.assertEqual(metadata["operating_mode_header"], "EGG Science")
        self.assertEqual(metadata["source_datasets"],
                         [{"descriptor": "Inverse_Calibration_Matrix_file", "product": "unit-control-icm"}])
        self.assertEqual(flags, {"L0_Proc_Flag": ["0"]})
        self.assertEqual(next(stream), b"<Data_Block>")
        with self.assertRaisesRegex(ValueError, "Missing complete Earth Explorer header"):
            egg_provenance(iter([b"<Earth_Explorer_Header>", b"<Data_Block>"]), "unit-control")

    def test_native_quality_scanner_does_not_parse_ccd_payload(self):
        # This invalid XML inside CCD cannot be parsed as an acceleration or
        # as a full XML record. The timing-only scanner still reads the clock.
        stream = iter(b"""<EGG_CCD_1i>
<Tt_GPS unit="s">16.469307626</Tt_GPS>
<Acc_Ccm> deliberately invalid < & temperature
</EGG_CCD_1i>
<EGG_CTR_1i>
<Tt_GPS unit="s">16.469307626</Tt_GPS>
<DHS>1 1 1 1 1 1</DHS>
<DSS>1 1 2 1 1 1</DSS>
</EGG_CTR_1i>
""".splitlines())
        self.assertEqual(list(level1_records(stream,
                                             {"EGG_CCD_1i": (), "EGG_CTR_1i": ("DHS", "DSS")}, {})),
                         [("EGG_CCD_1i", 16 * NS + 469307626, {}),
                          ("EGG_CTR_1i", 16 * NS + 469307626,
                           {"DHS": "1 1 1 1 1 1", "DSS": "1 1 2 1 1 1"})])

    def test_gap_or_flagged_endpoint_prevents_integration(self):
        self.assertEqual(adjacent([0, 20 * NS], NS, 10 * NS), ())
        self.assertEqual(adjacent([0, NS, 2 * NS], NS, NS), (NS,))
        np.testing.assert_array_equal(
            trapezoid_weights(np.array([0, 1, 2, 4, 5]), 1,
                              np.array([True, True, False, True, True])),
            [0.5, 0.5, 0, 0.5, 0.5])

    def test_missing_calibration_returns_only_raw_signed_observable(self):
        raw = np.array([[-10, -11, -12], [0, 6, 0], [0, 0, 10]]) * 1e-6
        result = reduce_native(Decimal(1), raw, np.array([3, 4, 0]) / 5)
        np.testing.assert_allclose(result["raw_signed_along_m_s2"], [-1.2e-6, -2.4e-6])
        self.assertIsNone(result["drag_signed_along_m_s2"])
        self.assertEqual(result["drag_reduction"], "SKIPPED")

    def test_reduction_sign_alignment_and_provenance(self):
        # Algebraic unit control. These values are never flight input.
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "analytic-control"
            receipt = b"Unit control with known vector response"
            path.write_bytes(receipt)
            source = Evidence(path, hashlib.sha256(receipt).hexdigest(), "unit control")
            terms = {
                name: SignedTerm(np.zeros(shape), source, "inapplicable")
                for name, shape in TERMS.items()
            }
            terms["rotation_and_lever_arm"] = SignedTerm(np.eye(3) * 1e-6, source, "subtract")
            terms["direct_solar_pressure"] = SignedTerm([2e-6, 0, 0], source, "subtract")
            terms["earth_albedo"] = SignedTerm([0, 0, 0], source, "removed_in_source")
            inverse = np.array([[[2, 1, 0], [0, 1, 0], [0, 0, 1]]] * 3)
            bias = np.full((3, 3), 5e-6)
            ccd = np.array([[-10, -11, -12], [3, 6, 4], [0, 0, 10]]) * 1e-6 + bias
            gps = Decimal("154.5")
            package = QualifiedEpoch(gps, source, "acquisition", "0001", True, bias, inverse, terms)
            result = reduce_native(gps, ccd, [1, 0, 0], package)
            np.testing.assert_allclose(result["drag_signed_along_m_s2"], [-20e-6, -22e-6])
            with self.assertRaisesRegex(ValueError, "does not match"):
                reduce_native(gps + 1, ccd, [1, 0, 0], package)
            incomplete = dict(terms)
            del incomplete["propulsion"]
            with self.assertRaisesRegex(ValueError, "disposition"):
                reduce_native(gps, ccd, [1, 0, 0], replace(package, terms=incomplete))
            with self.assertRaisesRegex(ValueError, "Nonzero residual"):
                double_subtraction = dict(terms, earth_albedo=SignedTerm(
                    [0, 1e-6, 0], source, "removed_in_source"))
                reduce_native(gps, ccd, [1, 0, 0], replace(package, terms=double_subtraction))
            path.write_bytes(b"changed")
            with self.assertRaisesRegex(ValueError, "hash mismatch"):
                reduce_native(gps, ccd, [1, 0, 0], package)

    def test_shared_uncertainty_cancels_only_for_matching_sensitivities(self):
        # Covariance terms in arbitrary units for a mathematical unit control.
        covariance = [[4, 1, 0], [1, 9, 0], [0, 0, 16]]
        model = [[2, 0, 3], [2, 0, 3]]
        observed = [[0, 1, 3], [0, 2, 3]]
        np.testing.assert_array_equal(residual_covariance(model, observed, covariance),
                                      [[21, 28], [28, 44]])
        # A systematic common epoch error does not vanish on taking a mean.
        np.testing.assert_allclose(propagate_covariance([[0.5, 0.5]], [[9, 9], [9, 9]]), [[9]])
        with self.assertRaisesRegex(ValueError, "positive semidefinite"):
            propagate_covariance([[1, 1]], [[1e-30, 3e-15], [3e-15, 1]])
        with self.assertRaisesRegex(ValueError, "zero variance|Zero variance"):
            propagate_covariance([[1, 1]], [[0, 1], [1, 1]])


if __name__ == "__main__":
    unittest.main()
