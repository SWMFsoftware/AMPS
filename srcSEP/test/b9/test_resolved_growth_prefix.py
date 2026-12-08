"""Check the bin diagnostic against an exactly solvable two-state pitch chain."""
import math
from pathlib import Path
import tempfile
import unittest
import numpy as np
from audit_resolved_growth_prefix import advance_blocks, kinetics
from run_b11_legacy_benchmark import magnetic_payments
from b11_benchmark_contract import Case


class PrefixWork(unittest.TestCase):
    def setUp(self):
        _, self.deck = kinetics.read_contract()
        d = self.deck
        self.p = 2e6*d.mass/math.sqrt(1-(2e6/d.c)**2)
        self.a,self.b = .60,.62
        self.key = self.p,True
        self.mesh = {self.key:{self.a:1e20,self.b:0.}}
        self.edges,self.integrals = kinetics.grid(d,128,32)
        self.seed = self.integrals/self.integrals.sum()
        self.k = d.gamma_a*d.charge*d.field/(self.p*(self.a+self.b)/2)
        self.bin = self.edges.searchsorted(self.k)-1

    def test_signed_crossing_localization(self):
        new = {self.key:{self.a:0.,self.b:1e20}}
        _,work = advance_blocks(self.mesh,self.mesh,self.seed,self.deck,self.edges,
                                self.integrals,observed=new)
        target = 1e20*self.deck.gamma_a*self.deck.alfven*self.p*(self.b-self.a)
        self.assertEqual(np.flatnonzero(work).tolist(),[self.bin])
        self.assertAlmostEqual(work[self.bin]/target,1)
        _,back = advance_blocks(self.mesh,new,self.seed,self.deck,self.edges,
                                self.integrals,observed=self.mesh)
        np.testing.assert_array_equal(work,-back)

    def test_planted_neighbor_bin_and_half_payment_are_rejected(self):
        # Keep the independently specified pitch trajectory fixed. Each fault
        # changes exactly one native-style output: its bin label or its debit.
        initial = {90010:dict(primed_momentum=self.p, weight=1e20)}
        case = Case('wave-number-resolved','feedback-growth',1,1,1,12,1)
        debit = -1e20*self.deck.gamma_a*self.deck.alfven*self.p*(self.b-self.a)/2
        with tempfile.TemporaryDirectory() as folder:
            def score(label, fraction):
                (Path(folder)/'b11-events-0.csv').write_text(
                    'interval,id,mu_from,mu_to,reported_bin\n'
                    f'1,90010,{self.a},{self.b},{label}\n')
                rows = {1:{self.bin:(1.,1.+fraction*debit)}}
                return magnetic_payments(Path(folder),case,initial,[dict(events=1)],rows,self.deck)
            score(self.bin,1.)
            with self.assertRaisesRegex(ValueError,'marked link bin'):
                score(self.bin+1,1.)
            with self.assertRaisesRegex(ValueError,'resonant-bin payment'):
                score(self.bin,.5)

    def test_exact_transition_probability(self):
        d=self.deck
        gp=math.hypot(1,self.p/(d.mass*d.c))
        speed=self.p/(gp*d.mass)
        h=self.b-self.a
        power=self.seed[self.bin]*kinetics.shape(d,self.k)/(self.integrals[self.bin]*d.volume)
        diffusion=(math.pi*d.omega*(1-((self.a+self.b)/2)**2)*self.k*power/
                   (2*gp*d.rho*d.alfven**2*d.gamma_a**2))
        # Both wall states have a half-link dual width. With one reversible
        # link the initially empty right state's probability has a closed form.
        rates=[2*diffusion/(h*h*d.gamma_a*(1+d.alfven*speed*x/d.c**2))
               for x in (self.a,self.b)]
        probability=rates[0]/sum(rates)*(-math.expm1(-100*sum(rates)))
        end,_=advance_blocks(self.mesh,self.mesh,self.seed,d,self.edges,self.integrals)
        self.assertAlmostEqual(end[self.key][self.b]/1e20,probability,places=13)


if __name__=='__main__':
    unittest.main()
