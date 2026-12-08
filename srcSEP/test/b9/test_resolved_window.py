"""Verify refusal handling, cohort identity and count-trace readback assumptions."""
from pathlib import Path
import math
import tempfile
import unittest

import numpy as np

from audit_resolved_window import evaluate_arm, read_counts, summary, STEPS
from audit_resolved_growth_prefix import advance_blocks, kinetics


class FullWindowAudit(unittest.TestCase):
    def test_population_trace(self):
        # This unit fixture exercises the count codec only. There are sixteen
        # momenta and two reflecting hemispheres with one occupied node each.
        rows = [f'{i},{p},{mu},1' for i in range(STEPS+1)
                for p in range(1,17) for mu in (-.5,.5)]
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp)/'counts.csv'
            def read(records):
                path.write_text('cut,primed_momentum,pitch,physical_count\n'+'\n'.join(records))
                return read_counts(path)
            self.assertEqual(len(read(rows)),25)
            for fault in (rows[:-1],rows+[rows[0]],rows[:-1]+['24,16,0.5,2']):
                with self.assertRaises(ValueError):
                    read(fault)

    def test_frozen_generator_two_half_steps(self):
        # For fixed wave power exp(50 Q) exp(50 Q) = exp(100 Q).
        # Check both the endpoint counts and telescoping particle work;
        # the nonstationary initial state makes a hidden 100 s step visible.
        _,deck=kinetics.read_contract()
        edges,integrals=kinetics.grid(deck,128,32)
        p=deck.mass*2e6/math.sqrt(1-(2e6/deck.c)**2)
        key=(p,True)
        mesh={key:{.45:1.e12,.60:2.e12,.95:1.e12}}
        args=(integrals/integrals.sum(),deck,edges,integrals)
        full,work=advance_blocks(mesh,mesh,*args,host_s=100)
        half,w1=advance_blocks(mesh,mesh,*args,host_s=50)
        end,w2=advance_blocks(mesh,half,*args,host_s=50)
        self.assertGreater(abs(full[key][.60]-half[key][.60]),1.e6)
        np.testing.assert_allclose(list(end[key].values()),list(full[key].values()),rtol=3e-15)
        np.testing.assert_allclose(w1+w2,work,rtol=2e-13,atol=1e-23)

    def test_integrated_waves_redistribute_each_payment_over_fixed_shape(self):
        # Controlled mean-count history for a single hemisphere. The native
        # integrated owner sees only E_total. Every new interval must
        # redistribute that scalar over the original spectral fractions.
        _,deck=kinetics.read_contract()
        edges,integrals=kinetics.grid(deck,128,32)
        p=deck.mass*2e6/math.sqrt(1-(2e6/deck.c)**2)
        mesh={(p,True):{.45:1.e12,.60:2.e12,.95:1.e12}}
        fractions=integrals/integrals.sum()
        cuts=[mesh]
        totals=[]
        waves=[1.]
        for _ in range(STEPS):
            next_cut,work=advance_blocks(mesh,cuts[-1],waves[-1]*fractions,
                                         deck,edges,integrals)
            cuts.append(next_cut)
            totals.append(work.sum())
            waves.append(waves[-1]-work.sum()/2)
        self.assertGreater(abs(waves[-1]-waves[0]),1e-8)
        inputs=cuts,np.array(waves),totals,{}
        result=evaluate_arm(inputs,'live',(deck,edges,integrals),integrated=True)
        np.testing.assert_allclose(result['measured'],result['mean_field'],rtol=0,atol=3e-14)
        np.testing.assert_array_equal(result['conditioned'],result['mean_field'])
        # An integrated owner that records half of the intended payment
        # must fail its scalar ledger even when all counts stay intact.
        inputs[1][1]=(inputs[1][0]+inputs[1][1])/2
        with self.assertRaisesRegex(ValueError,'wrong bin payment'):
            evaluate_arm(inputs,'live',(deck,edges,integrals),integrated=True)

    def test_full_window_membership_and_paired_uncertainty(self):
        x=np.arange(8)
        with self.assertRaises(ValueError):
            summary(x[:-1])
        # A seed-independent contrast has zero sampling error even though
        # both arm values vary across seeds. Difference before reduction.
        self.assertEqual(summary((x+1)-x)['SE_J'],0.)


if __name__=='__main__':
    unittest.main()
