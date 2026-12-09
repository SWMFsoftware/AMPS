"""Deterministic B9 replay, precision, refusal and manifest regressions."""

import math
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from scipy.linalg import expm

from b11_conditional_replay import FrozenChain
from b9_integrated_clock_preflight import initial_image
from b9_feedback_evidence import compact_work_rows, resolved_work_diagnostics, summarize_precision
from b9_scored_feedback import confidence, preparation_id, prepare, require_refusal_bound, score
from b11_benchmark_contract import digest
from run_b9_feedback_qualification import arm_timeout, publish, smoke_cases, smoke_keys, verify_identity
from b9_batch_reference import Panel, advance, draw_terminal, effective_times, split_harmonic_history, transition
from b9_refusal_bounds import extrema, independent_clock_guard, integrated_bound, resolved_bound


def scalar_panel(states=(0, 1), weights=(1., 1.), work=1., rate=.02):
    # One bin gives equal departure rates when the dual masses match.
    # Each upward mark consumes half its represented work from the owner.
    def generator(waves):
        return FrozenChain([1., 1.], [rate*waves[0]]), np.array([[0.], [work]])

    return Panel(np.arange(len(states)), np.array(states), np.array(weights), generator)


class FeedbackQualification(unittest.TestCase):
    def test_resolved_bias_separates_common_native_fault(self):
        # Identical signed native work offsets cancel in the paired
        # contrast. The per-arm native-minus-finite and innovation rows
        # must expose them. Work increments use represented joules.
        def arm(seed, name, increments, offsets):
            return dict(seed=seed, arm=name, history=[dict(cut=i, work_j=value+offset,
                        conditional_work_j=value) for i,(value,offset) in enumerate(zip(increments,offsets),1)])

        deterministic = {name:{"history":[{"work_j":0.}]*2} for name in ("live","frozen")}
        finite = [arm(seed,name,joules,[0.,0.]) for seed in (1,2)
                  for name,joules in (("live",[0.,1.]),("frozen",[0.,0.]))]
        native = [arm(seed,name,joules,[1e-12,2.]) for seed in (3,4)
                  for name,joules in (("live",[0.,1.]),("frozen",[0.,0.]))]
        report = resolved_work_diagnostics(deterministic,finite,native,2)["arms"]
        for name in ("live","frozen"):
            self.assertEqual(report[name]["native_innovation"]["first_excluded_cut"],2)
            np.testing.assert_allclose(report[name]["native_raw_minus_finite"]["mean_j"],[1e-12,2.],
                                       rtol=1e-12,atol=0.)
            self.assertEqual(report[name]["native_conditioned_minus_finite"]["mean_j"],[0.,0.])
        self.assertIsNone(report["paired"]["native_innovation"]["first_excluded_cut"])
        self.assertEqual(report["paired"]["finite_conditioned_minus_matched"]["mean_j"],[0.,1.])
        with self.assertRaisesRegex(ValueError,"overlap"):
            resolved_work_diagnostics(deterministic,finite,[arm(1,"frozen",[0.,0.],[0.,0.])],2)

    def test_resolved_compact_archive_uses_signed_interval_innovation(self):
        row = dict(status="PASS",case={"seed":4,"arm":"feedback-growth"},scores={
            "1":{"work_j":2.,"innovation_j":1.}, "2":{"work_j":1.,"innovation_j":1.5}})
        history = compact_work_rows([row],2)[0]["history"]
        self.assertEqual(history,[dict(work_j=2.,conditional_work_j=1.),
                                  dict(work_j=-1.,conditional_work_j=-1.5)])
        row["scores"]["3"] = row["scores"]["2"]
        with self.assertRaisesRegex(ValueError,"complete audited cut series"):
            compact_work_rows([row],2)

    def test_terminal_and_clock(self):
        chain = FrozenChain([1., 2., 4., 1.], [.8, 0., .6])
        generator = np.diag(-chain.rate)+np.diag(chain.right[:-1], 1)+np.diag(chain.left[1:], -1)
        for exposure in (0., 1e-9, .5, 60.):
            p = transition(chain, exposure)
            np.testing.assert_allclose(p, expm(exposure*generator), rtol=0, atol=2e-13)
            self.assertFalse(np.any(p[:2, 2:]))
        # The exact-cut mark fires. A shorter host cut must retain the
        # current node. This detects a strict wait<cut comparator.
        potential = np.arange(4.)[:, None]
        work = chain.changes(np.array([0, 0]), np.array([.4, .4]), .5, potential)
        np.testing.assert_allclose(work, 1., atol=0., rtol=0.)
        almost = chain.changes(np.array([0]), np.array([.4]), np.nextafter(.5, 0), potential)
        np.testing.assert_array_equal(almost, 0.)
        p = np.array([[.25, .75-2e-16, 0.], [.25, .75, 0.], [0., 0., 1.]])
        np.testing.assert_array_equal(draw_terminal(p, np.array([0, 2]), np.array([1-1e-16, .4])),
                                      [1, 2])

    def test_resolved_payments_and_refusal(self):
        # A one-bin owner with one upward marker, deterministic mean
        # replacement and two host batches has a closed form at each cut.
        panel = scalar_panel((0,), (1.,), work=.85)
        def exact(energy, old):
            probability = (1-math.exp(-2*.02*energy*100))/2
            return old*(1-probability)+(1-old)*probability

        first = exact(1., 0.)
        second = exact(1.-.85*first/2, first)
        row = advance([panel], [1.], [100., 100.])
        np.testing.assert_allclose([r["wave_j"][0] for r in row["history"]],
                                   [1.-.85*first/2, 1.-.85*second/2], rtol=0, atol=5e-15)
        # Seed cannot fund the final mark. Find a deterministic independent
        # draw which proposes it and verify no committed history survives.
        outcomes = [advance([panel], [.1], [1000.], key) for key in range(20)]
        lost = [result for result in outcomes if result["refusal"]]
        self.assertTrue(lost)
        self.assertEqual(lost[0]["history"], [])
        self.assertEqual(lost[0]["refusal"]["bin"], 0)
        self.assertAlmostEqual(lost[0]["refusal"]["proposed_j"], -.325)

        # Start at the lower node of each connected pitch interval. Each
        # harmonic starts at half a joule and can feed back at a different
        # rate when opposite intervals contain different represented mass.
        def two_harmonics(waves):
            return FrozenChain([1.]*4, [.02*waves[0], 0., .02*waves[0]]), np.array([[0.], [.25], [.25], [.5]])

        p = Panel(np.arange(2), np.array([0, 2]), np.array([1., 2.]), two_harmonics,
                  np.array([-.8, -.55, .55, .8]))
        coupled = advance([p], [1.], [10., 10.])
        separate = split_harmonic_history([p], [1.], [10., 10.])
        self.assertGreater(separate["max_mixture_imbalance"], 0.)
        work = sum(arm["history"][1]["work_j"] for arm in separate["histories"])
        self.assertNotAlmostEqual(work, coupled["history"][1]["work_j"], places=7)
        self.assertAlmostEqual(coupled["history"][0]["entry_power_by_bin_j_per_s"][0], .015)

    def test_effective_clock(self):
        panel = scalar_panel((0, 1), (3., 1.), work=.1)
        chain, work = panel.generator([1.])
        clocks = effective_times([(panel, chain, work)], [10., 20.], 1.)
        mean = .1*2*(1-math.exp(-.4))/2
        np.testing.assert_allclose(clocks, [10., 10.+20*(1-mean/2)], atol=5e-15, rtol=0.)

    def test_probability_bounds(self):
        # One depleted bin can refuse at its first upward mark. A tube
        # that cannot include that possible successor must be inconclusive.
        panel = scalar_panel((0,), (1.,))
        scarce = resolved_bound([panel], [.1], [1000.])
        self.assertIsNone(scarce["probability_upper"])
        self.assertEqual(scarce["limiting_bins"], [0])
        self.assertGreater((1-math.exp(-4))/2, .01)
        generous = resolved_bound([panel], [1.], [1., 10.])
        self.assertEqual(generous["covered_batches"], 2)
        self.assertLess(generous["probability_upper"], .01)
        # Balanced many-marker preparation has a rigorous independent
        # small tail even though not every individual path is affordable.
        many = scalar_panel((0,)*1024+(1,)*1024, (.008,)*2048, work=.5)
        chain, work = many.generator([1.])
        bound = integrated_bound([(many, chain, work)], 100., 1.)
        self.assertLess(bound["probability_upper"], .01)
        over_weight = scalar_panel((0,)*1024+(1,)*1024, (.08,)*2048, work=.5)
        chain, work = over_weight.generator([1.])
        weakened = integrated_bound([(over_weight, chain, work)], 100., 1.)
        self.assertGreater(weakened["probability_upper"], bound["probability_upper"])
        np.testing.assert_allclose(extrema(np.array([0., .1]), np.array([.4, .9]),
                                           1., np.array([0., 2.])), [1.2, 1.8], rtol=0, atol=1e-15)

    def test_integrated_native_clock_preflight(self):
        # On the 64-bit significand case every fresh lattice depth can
        # decrease 100 s at 0.512 s^-1. Binary64 cannot make that claim.
        # The positive carried tail must enter the IID bound, while a
        # native probability remains absent even for such a small tail.
        wide = independent_clock_guard(70920, 100, 24, .512, significand_bits=64)
        self.assertGreater(wide["fresh_wait_lower_s"], wide["host_wait_ulp_s"])
        self.assertLess(wide["iid_guard_probability_upper"], 1e-4)
        self.assertGreater(wide["iid_guard_probability_upper"], 1e-6)
        self.assertIsNone(wide["native_guard_probability_upper"])
        narrow = independent_clock_guard(70920, 100, 24, .512, significand_bits=53)
        self.assertFalse(narrow["fresh_wait_proven"])
        self.assertIsNone(narrow["iid_guard_probability_upper"])
        one = independent_clock_guard(70920, 100, 1, .512, significand_bits=64)
        self.assertEqual(one["carried_guard_probability_upper"], 0.)
        # Swapping complete final states leaves the frozen initialization
        # hash intact. A changed initial weight must change that hash.
        with tempfile.TemporaryDirectory() as output:
            image = Path(output)/"particles.csv"
            image.write_text("cut,id,weight\n0,1,2\n0,2,4\n1,1,4\n")
            baseline = initial_image(image)
            self.assertEqual(baseline["particles"], 2)
            image.write_text("cut,id,weight\n0,1,2\n0,2,4\n1,1,3\n")
            self.assertEqual(initial_image(image), baseline)
            image.write_text("cut,id,weight\n0,1,2\n0,2,5\n1,1,3\n")
            self.assertNotEqual(initial_image(image), baseline)

    def test_precision_and_exact_matrix(self):
        self.assertEqual(len(smoke_cases()), 80)
        self.assertEqual(len(smoke_keys()), 81)
        cases = []
        for branch in (-1, 1):
            for key in range(6):
                noise = key*.003
                cases.append(dict(branch=branch, key=key, arm_wall_s=[30.]*4, cuts={
                    "1": dict(raw=[noise]*4, adjusted=[0.]*4, reference=[0.]*4),
                    "24": dict(raw=[noise, noise+.00064, noise, noise+.00062],
                               adjusted=[0., .00064, 0., .00062],
                               reference=[0., .00064, 0., .00062])}))
        result = summarize_precision(cases, (1, 24))
        self.assertEqual(result["status"], "SIZING_ONLY")
        self.assertGreater(result["projected_integrated_raw_only_wall_s"], 7200)
        self.assertEqual(result["preparations"]["1"]["24"]["adjusted_arm_sd_j"][0], 0)
        c = dict(case=dict(model="integrated", branch=1, arm="feedback-growth"), status="PASS",
                 owner_images={"wave":"same", "particle":"same"})
        shifted = dict(c, owner_images={"wave":"changed", "particle":"same"})
        self.assertEqual(verify_identity([c, shifted])["status"], "FAIL")

    def test_signed_gate(self):
        # Tiny manifest exercise with fabricated software identities only.
        # No modeled output or measurements are admitted by this test.
        revision = "1"*40
        with tempfile.TemporaryDirectory() as temporary:
            folder = Path(temporary)
            executable = folder/"executable"
            executable.write_bytes(b"test build")
            freeze_path = folder/"freeze.json"
            contract = dict(representations=["integrated"], power=.9, family_alpha=.01,
                            complete_wall_s=2400, jobs=2, preparations={},
                            statistics="bonferroni-student-work-v1")
            for branch in (-1, 1):
                for sign in ("growth", "damping"):
                    name = preparation_id("integrated", branch, sign)
                    mesh = "test-mesh"
                    ref = folder/f"{name}.reference.json"
                    refuse = folder/f"{name}.refusal.json"
                    publish(ref, dict(preparation=name, mesh=mesh,
                                      work_j={"2":dict(live=.003, frozen=.002)}))
                    publish(refuse, dict(preparation=name, mesh=mesh, probability_upper=.001,
                                         scope="complete-native-live-window", alpha=.001,
                                         method="mathematical", probability_terms={
                                             "owner_energy":.0005, "native_bridge":.00025, "other_refusals":.00025},
                                         executable_sha256=digest(executable)))
                    contract["preparations"][name] = dict(model="integrated", branch=branch, sign=sign,
                        mesh=mesh, ranks=1, orientation=1, steps=24, representatives=15, step_s=100,
                        density_per_m3=250,
                        keys=[567, 568], development_keys=[123],
                        cuts={"2":dict(margin_j=dict(live=.00024, frozen=.00024),
                                       bias_j=dict(live=.00002, frozen=.00002), contrast_bias_j=.00002,
                                       innovation_allowance_j=dict(live=.0001, frozen=.0001))},
                        reference=dict(file=ref.name, sha256=digest(ref)),
                        refusal=dict(file=refuse.name, sha256=digest(refuse)))

            def freeze():
                manifest = folder/"contract.json"
                decision = folder/"decision.json"
                publish(manifest, contract)
                publish(decision, dict(owner="fixture", date="2000-01-01", status="approved",
                                       contract_sha256=digest(manifest)))
                publish(freeze_path, dict(schema="srcsep-b9-feedback-freeze-v1", build_revision=revision,
                                          executable_sha256=digest(executable), contract_file=manifest.name,
                                          source_sha256={"test-source":"fixture"},
                                          decision=dict(file=decision.name, sha256=digest(decision))))

            with patch("b9_scored_feedback.subprocess.run") as git, patch(
                    "b9_scored_feedback.source_identity", return_value={"test-source":"fixture"}):
                git.return_value.stdout = revision+"\n"
                freeze()
                spec = prepare(freeze_path, executable, revision)
                self.assertEqual(spec["campaign_refusal_upper"], .008)
                manifest = {field:spec[field] for field in
                            ("freeze_sha256", "executable_sha256", "build_revision")}
                cases = []
                for p in spec["config"]["preparations"].values():
                    for key in p["keys"]:
                        for arm, work in (("live", .003), ("frozen", .002)):
                            case = {k:p[k] for k in ("model", "branch", "ranks", "orientation",
                                                     "representatives")}
                            case.update(seed=key, arm="feedback-"+p["sign"]+("-frozen" if arm=="frozen" else ""))
                            cases.append(dict(status="PASS", mesh=p["mesh"], case=case,
                                              scores={"2":dict(work_j=work, innovation_j=0.)}))
                with patch("b9_scored_feedback.read_campaign", return_value=(manifest, cases)):
                    self.assertEqual(score(spec, folder)["status"], "PASS")
                    for case in cases[:4]:
                        case["scores"]["2"]["work_j"] += .0004
                    report = score(spec, folder)
                    self.assertEqual(report["status"], "FAIL")
                    self.assertTrue(all(row["status"]=="PASS" for row in report["coordinates"]
                                        if row["coordinate"]=="direction"))
                    cases[0].update(status="FAIL", outcome="budget-refusal")
                    self.assertEqual(score(spec, folder)["refused_windows"], 1)
                    cases.pop()
                    with self.assertRaisesRegex(ValueError, "missing signed"):
                        score(spec, folder)
                contract["complete_wall_s"] = 7201
                freeze()
                self.assertEqual(prepare(freeze_path, executable, revision)["measured_wall_s"], 7201)
                contract.pop("complete_wall_s")
                freeze()
                self.assertIsNone(prepare(freeze_path, executable, revision)["measured_wall_s"])
                contract["complete_wall_s"] = 200
                contract["preparations"][name]["development_keys"].append(567)
                freeze()
                with self.assertRaisesRegex(ValueError, "reused scored keys"):
                    prepare(freeze_path, executable, revision)
        # Common offsets remain visible in the raw observable even when
        # both arms would cancel them in the feedback contrast.
        self.assertGreater(confidence([.0002]*4, .01, .00001)[0], .00015)
        trials = [dict(key=k, refused=False) for k in range(666)]
        proof = dict(method="empirical", complete_trials=trials, alpha=.01/8, probability_upper=.01)
        require_refusal_bound(proof)
        with self.assertRaisesRegex(ValueError, "understates"):
            require_refusal_bound(dict(proof, complete_trials=trials[:-1]))
        # No implicit native process or campaign deadline applies to
        # qualification. Explicit smoke limits still terminate on time.
        self.assertIsNone(arm_timeout(None, None, 100000.))
        self.assertEqual(arm_timeout(None, 100020., 100000.), 20.)
        self.assertEqual(arm_timeout(10., 100020., 100000.), 10.)
        with self.assertRaises(TimeoutError):
            arm_timeout(10., 100000., 100000.)


def main():
    suite = unittest.defaultTestLoader.loadTestsFromTestCase(FeedbackQualification)
    names = tuple(case._testMethodName for case in suite)
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    failed = {case._testMethodName for case, _ in result.failures+result.errors}
    for name in names:
        print(("FAIL" if name in failed else "PASS")+" B9 qualification "+name)
    return int(not result.wasSuccessful())


if __name__ == "__main__":
    raise SystemExit(main())
