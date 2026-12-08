"""Finite-chain checks for independent replay and the all-path reserve."""

import io
import math
from pathlib import Path
import struct
from tempfile import TemporaryDirectory
import unittest

import numpy as np
from scipy.linalg import expm

from b11_conditional_replay import FrozenChain, directional_control, maximum_withdrawal_j
from b11_clock_window import MAGIC, cuts
from b11_frozen_shadow import key_state, simulate_frozen
from b11_refusal_envelope import bound_owner
from b11_resolved_diagnosis_summary import CUTS, reduce_window
from run_b11_resolved_diagnosis import CONFIG, completed_parent, file_digest, save


class ConditionalReplayTests(unittest.TestCase):
    def test_two_state_clock_and_wall(self):
        # q01=2/s, q10=1/s. The third state is an isolated resonance-gap
        # particle. A prescribed unit depth at node zero crosses at 0.5 s.
        chain = FrozenChain([1.,2.,1.],[2.,0.])
        coordinate = np.array([[0.],[1.],[10.]])
        state = [0,0,0,2]
        depth = [0,1,1.000001,1]
        answer = chain.changes(state,depth,0.5,coordinate)[:,0]
        np.testing.assert_allclose(answer,[2/3*(-np.expm1(-1.5)),1,0,0],atol=2e-15,rtol=0)
        np.testing.assert_allclose(chain.changes([0],[1],1,coordinate),
                                   [[2/3+np.exp(-1.5)/3]],atol=2e-15,rtol=0)

    def test_transition_matches_dense_exponential(self):
        # Unequal weights and asymmetric exit rates catch omitted time
        # change, wrong jump direction and an inverse similarity transform.
        chain = FrozenChain([0.5,1.,3.,2.],[0.25,2.,1.])
        generator = np.array([[-0.5,.5,0,0],[.25,-2.25,2,0],
                              [0,2/3,-1,1/3],[0,0,.5,-.5]])
        identity = np.eye(4)
        for dt in (1e-9,0.9,80.):
            p = identity+chain.changes(np.arange(4),np.zeros(4),dt,identity)
            np.testing.assert_allclose(p,expm(dt*generator),atol=8e-15,rtol=0)
            np.testing.assert_allclose(p.sum(axis=1),1,atol=3e-15,rtol=0)
            self.assertGreaterEqual(p.min(),-8e-15)
        after_first = np.array([.25,0,2.,0])/2.25 @ expm(.3*generator)
        np.testing.assert_allclose(chain.changes([1],[2.25*.6],.9,identity)[0]+identity[1],
                                   after_first,atol=3e-15,rtol=0)
        states, depths = np.array([0,1,1,3,2,3]), np.array([0,.1,0,20.,0,.04])
        weights = np.array([42.,6.,3.,1.25,.001,2.])
        expected = weights @ chain.changes(states,depths,.9,identity)
        np.testing.assert_allclose(chain.weighted_change(states,depths,.9,identity,weights),
                                   expected,atol=8e-15,rtol=0)

    def test_all_path_bound_respects_wall(self):
        # Each row gives the cumulative particle-work primitive in J per
        # unit represented weight. The middle disconnected gap cannot
        # charge either bin even when another component can reach it.
        work = np.array([[0.,0.],[2.,0.],[2.,0.],[2.,4.]])
        reserve = maximum_withdrawal_j(np.array([0,1,2,3]),np.array([2.,5.,3.,1.]),
                                       work,np.array([True,False,True]))
        np.testing.assert_array_equal(reserve,[2,6])

    def test_directional_fit_preserves_arm_diagnostics(self):
        # Beta is one by construction. A common arm error cancels in the
        # fitted directional contrast but must survive in both diagnostics.
        training = {1:[3,1,2,1],2:[5,1,2,1],3:[7,1,2,1]}
        evaluation = {4:[14,12,11,11],5:[16,12,11,11]}
        answer = directional_control(training,evaluation)
        self.assertAlmostEqual(answer["beta"],1)
        np.testing.assert_allclose(answer["mean_innovation_j"],[4,1])
        self.assertAlmostEqual(answer["adjusted_directional_sd_j"],0)
        self.assertAlmostEqual(answer["per_key"][4]["raw_live_j"],14)
        with self.assertRaises(ValueError):
            directional_control(training,{1:evaluation[4],5:evaluation[5]})

    def test_clock_window_rejects_partial_or_duplicate_cut(self):
        first = struct.pack("=QQQHd",0,17,1,3,0.)
        second = struct.pack("=QQQHd",1,17,1,4,1.5)
        receipt = MAGIC+first+second
        rows = list(cuts(io.BytesIO(receipt),1,1))
        self.assertEqual([(a.item(),b.item()) for a,b in rows],[(3,0.),(4,1.5)])
        for invalid in (receipt[:-1], MAGIC+first+first, receipt+b"x"):
            with self.assertRaises(ValueError):
                list(cuts(io.BytesIO(invalid),1,1))

    def test_frozen_shadow_reproducible_and_respects_wall(self):
        ids = np.arange(90010,94010,dtype=np.uint64)
        initial = np.zeros(len(ids),dtype=int)
        initial[-16:] = 2
        chain = FrozenChain([1.,2.,1.],[2.,0.])
        end = simulate_frozen(chain,initial,key_state(1111101,ids),0.5)
        np.testing.assert_array_equal(end,simulate_frozen(chain,initial,key_state(1111101,ids),0.5))
        np.testing.assert_array_equal(end[-16:],initial[-16:])
        probability = 2/3*(-math.expm1(-1.5))
        self.assertLess(abs(end[:-16].mean()-probability),0.04)

    def test_refusal_bound_contains_exact_rare_first_hit(self):
        # A single nearest-neighbor link has a known first crossing law.
        # Even if the particle later returns, the bound covers that earlier
        # threshold crossing. The test can detect counting only terminal
        # occupation or losing the positive jump in the exponent.
        blocks = [(np.array([2.]),np.array([1]), np.array([0.,1.]),
                   np.array([0.001,0.]),np.array([1.]))]
        truth = -math.expm1(-0.001*2)
        bound = bound_owner(0.75,2,blocks)
        self.assertGreaterEqual(bound,truth)
        self.assertLess(bound,0.06)

    def test_resolved_reduction_preserves_keys_and_signs(self):
        cases = [(sign,key,arm) for sign in ("growth","damping") for key in (1,2)
                 for arm in ("live","frozen")]
        reference = {f"{sign}-{arm}":{str(cut):{"nodal_J":0.,"BDF_J":0.} for cut in CUTS}
                     for sign,key,arm in cases}
        rows = []
        for sign,key,arm in cases:
            work = (1 if sign=="growth" else -1)*(key if arm=="live" else key/2)
            step = {"work_j":work,"conditional_work_j":0.75*work}
            rows.append(dict(sign=sign,seed=key,arm=arm,status="PASS",
                             history=[dict(step,cut=i) for i in range(1,97)]))
        manifest = dict(cases=cases,config=CONFIG)
        result = dict(results=rows,unlaunched=[])
        reduced = reduce_window(manifest,result,reference)
        self.assertEqual(reduced["declared_coordinates"],90)
        intervals = reduced["intervals"]
        self.assertEqual(intervals["growth-paired:innovation"]["mean_j"][-1],18.)
        self.assertEqual(intervals["frozen-odd:raw_minus_matched"]["mean_j"][-1],72.)
        self.assertEqual(intervals["frozen-even:raw_minus_matched"]["mean_j"][-1],0.)
        # Remove one frozen arm. Only its paired and symmetry samples shrink.
        result.update(results=rows[:-1],unlaunched=cases[-1:])
        reduced = reduce_window(manifest,result,reference)
        self.assertTrue(reduced["incomplete_or_censored"])
        self.assertEqual(reduced["intervals"]["damping-paired:innovation"]["keys"],[1])
        with self.assertRaises(ValueError):
            reduce_window(manifest,dict(result,unlaunched=[]),reference)

    def test_resolved_continuation_keeps_passes_and_retries_deadline_only(self):
        cases = [("growth",1,"live"),("growth",1,"frozen"),("damping",1,"live")]
        with TemporaryDirectory() as tmp:
            parent = Path(tmp)
            manifest = parent/"manifest.json"
            result = parent/"results.json"
            save(manifest,dict(cases=cases,config=CONFIG,executable_sha256="build",archive_sha256="archive",
                               jobs=8,layout="MPI-1/OMP-1"))
            rows = []
            for sign,key,arm in cases[:2]:
                trial = parent/f"{sign}-{key}-{arm}"
                trial.mkdir()
                request = trial/"request.txt"
                request.write_text(arm)
                row = dict(sign=sign,seed=key,arm=arm,request_sha256=file_digest(request))
                if arm=="live":
                    report = trial/"report/results.json"
                    tape = report.parent/"B11N01/replicate-0/b11-clock-window-v1.bin"
                    tape.parent.mkdir(parents=True)
                    tape.write_bytes(b"clock")
                    report.write_text("report")
                    row.update(status="PASS",native_report_sha256=file_digest(report),
                               clock_bytes=5,clock_sha256=file_digest(tape))
                else:
                    row.update(status="ERROR",reason="approved per-sign native deadline")
                    interrupted = trial/"trial.json"
                save(trial/"trial.json",row)
                rows.append(row)
            outcome = dict(results=rows,unlaunched=cases[2:],manifest_sha256=file_digest(manifest))
            save(result,outcome)
            retained,_ = completed_parent(parent,cases,"build","archive",8)
            self.assertEqual([(r["status"],r["arm"]) for r in retained],[("PASS","live")])
            with self.assertRaises(ValueError):
                completed_parent(parent,cases,"wrong build","archive",8)
            rows[-1]["reason"] = "unclassified native exit 1"
            save(interrupted,rows[-1])
            save(result,outcome)
            with self.assertRaises(ValueError):
                completed_parent(parent,cases,"build","archive",8)


if __name__ == "__main__":
    suite = unittest.defaultTestLoader.loadTestsFromTestCase(ConditionalReplayTests)
    success = unittest.TextTestRunner().run(suite).wasSuccessful()
    print(("PASS" if success else "FAIL")+" B11 conditional-chain")
    raise SystemExit(not success)
