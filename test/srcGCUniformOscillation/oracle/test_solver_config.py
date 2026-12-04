import json
import math
from pathlib import Path
import tempfile
import unittest

from solver_config import TAG, check_receipts, cold_expected


class SolverReceipt(unittest.TestCase):
    # Unit tests isolate failure classification from particle and solver
    # numerics. The linked guard suite repeats the field alterations on an
    # actual production receipt with the same independent A.1 expectations.
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.log=Path(self.temp.name)/"stdout.log"
        self.expected=cold_expected("laboratory",2)

    def write(self,*rows):
        self.log.write_text("".join(TAG+" "+json.dumps(row)+"\n" for row in rows))

    def test_all_fields(self):
        # Change one field per copy so the diagnostic identifies the precise
        # operator mismatch. The small positive grad-div coefficient and the
        # next binary64 after dt=1/4 catch an accidental tolerance comparison.
        self.write(self.expected)
        self.assertEqual(check_receipts(self.log,[self.expected]),[self.expected])
        changes=dict(step=2,mesh_generation=3,estimator="support-normalized",mask_policy="normalize-support",
                     magnetic_emf="limited",gauss_correction="on",theta=.7,corrCoeff=2**-40,
                     stencil=375,full_orbit_mover="Boris",mesh_type="non_uniform",b_location="corner",
                     time_step_mode="species-global",ecsim_assembly="LEGACY",unit_system="SI",
                     relativistic_push=True,coupler="FLUID",spatial_filter="full-periodic",
                     dt=math.nextafter(.25,1) if hasattr(math,"nextafter") else float.fromhex('0x1.0000000000001p-2'))
        for name,value in changes.items():
            with self.subTest(field=name):
                self.write(dict(self.expected,**{name:value}))
                with self.assertRaisesRegex(ValueError,"config_mismatch:"+name):
                    check_receipts(self.log,[self.expected])

    def test_missing_duplicate_and_bad_type(self):
        for rows in ([],[self.expected,self.expected],[dict(self.expected,step=True)],
                     [dict(self.expected,relativistic_push=0)],[dict(self.expected,dt=float("nan"))]):
            self.write(*rows)
            with self.assertRaises(ValueError):
                check_receipts(self.log,[self.expected])
        self.log.write_text(TAG+' {"dt":1,"dt":2}\n')
        with self.assertRaisesRegex(ValueError,"duplicate receipt key:dt"):
            check_receipts(self.log,[self.expected])

    def test_laboratory_receipt_and_mesh_change(self):
        # A second change record belongs to step 4. Absence of intermediate
        # records at steps 2 and 3 represents the unchanged configuration.
        self.write(self.expected)
        with self.assertRaisesRegex(ValueError,"config_mismatch:estimator"):
            check_receipts(self.log,[cold_expected("support-normalized",2)])
        second=dict(self.expected,step=4,mesh_generation=3,corrCoeff=0.25,stencil=375)
        self.write(self.expected,second)
        self.assertEqual(len(check_receipts(self.log,[self.expected,second])),2)
