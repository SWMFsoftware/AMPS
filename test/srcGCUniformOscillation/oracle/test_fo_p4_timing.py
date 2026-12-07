"""Manufactured scoring controls, with no measured cluster timings."""

import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from application_screen import sha
from fo_p4_timing import NumericalMismatch, score
from run_fo_p4_cluster import assemble
from run_fo_p4_local_smoke import SOLVER as RUNTIME_SOLVER


PACKET = ('AS_PERIODIC_1 moving 45 1 32 101 0.015239900142573676 0.006095960057029471 '
          '0.05 0.04237248371256173 0.003459698807672241 0.0 0 0 32 1\n1 0 0\n')
SOLVER = dict(step=1, mesh_generation=1, estimator='local-smoothed', magnetic_emf='off',
              gauss_correction='off', theta=.5, corrCoeff=0, stencil=81,
              full_orbit_mover='Lapenta2017', mesh_type='uniform', b_location='center',
              time_step_mode='single-global', ecsim_assembly='NEW', unit_system='NORM',
              relativistic_push=False, coupler='off', spatial_filter='off')


def log_for(ranks, seconds):
    # Use a cold bulk drift plus a finite isotropic sample covariance. These
    # are synthetic values for a formatting and gate test, not evidence of
    # AMPS performance or physical validation.
    lines = [f'APP_SETUP 32 32 16 32 {ranks} 0.5 2.5 .0795 .006 .006 -1 1 .01 1 .05 .04 .003',
             'APP_LOAD 64 8192', 'SW1_ORBIT_MODEL Lapenta2017 0', 'APP_PROFILE_SETUP_V1 50',
             'ECSIM_SOLVER_CONFIG_V1 '+json.dumps(SOLVER)]
    for step in range(33):
        for species in (0, 1):
            lines.append(f'APP_MOMENTS {step} {species} 1048576 1 {-1+2*species}'
                         ' .05 0 0 .0029 .0004 .0004 .00165 0 0 0 0 0')
        if step:
            # Warm-up is large on both arms and must not bias the saving.
            lines.extend([f'APP_PROFILE_STEP_V1 {step} {10 if step <= 8 else seconds}',
                          f'APP_SOLVE {step} 50 1 3e-13 1 3e-13 0.1', f'APP_RESIDUAL {step} 4e-13',
                          f'ECSIM_COMOVING_WORK {step} 1e-6 {step*1e-6:.17g}'])
    return '\n'.join(lines+['APP_COMPLETE 32'])+'\n'


class PerformanceGateTest(unittest.TestCase):
    def setUp(self):
        self.dir = TemporaryDirectory()
        self.addCleanup(self.dir.cleanup)
        self.root = Path(self.dir.name)
        self.binaries = dict(baseline='a'*64, cached='c'*64)
        self.layouts = {'target':dict(allocation='target-job', placement=['n1:0', 'n2:0', 'n3:0', 'n4:0']),
                        'small':dict(allocation='small-job', placement=['n1:0'])}

    def populate(self, target=(.08,)*5, small=(0.,)*5):
        for name, saving in [('target', target), ('small', small)]:
            layout = self.layouts[name]
            for i in range(1, 6):
                for slot, arm in enumerate(('baseline', 'cached') if i % 2 else ('cached', 'baseline')):
                    path = self.root/name/f'pair-{i:02d}'/arm
                    path.mkdir(parents=True)
                    (path/'application-screen.params').write_text(PACKET)
                    log = path/'stdout.log'
                    log.write_text(log_for(len(layout['placement']), 2. if arm == 'baseline' else 2*(1-saving[i-1])))
                    start = 1000+i*1000+400*slot
                    self.write(path/'run.json', dict(layout, start=start, end=start+300, mpi_tracing=False,
                                                    binary_sha256=self.binaries[arm], returncode=0, stdout_sha256=sha(log)))
        self.write(self.root/'plan.json', dict(executables=self.binaries, input_sha256=sha(self.arm()/'application-screen.params'),
                                               estimator='local-smoothed', pairs=5, layouts=self.layouts))

    def arm(self):
        return self.root/'target/pair-01/cached'

    def populate_cluster(self):
        self.populate()
        full_plan = self.root/'plan.json'
        plan = json.loads(full_plan.read_text())
        full_plan.unlink()
        plan.pop('layouts')
        applied = ('ECSIM linear solver settings (non-default): Tol=1e-12 (runtime), '
                   'MaxIterPerCall=200 (runtime), MaxRestarts=3, Preconditioner=BlockJacobiMass, '
                   'ResidualPolicy=Error\n')
        for name, layout in self.layouts.items():
            for pair in (self.root/name).iterdir():
                # The assembler's completion witness is independent of
                # the scorer, which still reads every raw receipt.
                self.write(pair/'numerical.json', {})
                for path in (pair/'baseline', pair/'cached'):
                    (path/'solver.in').write_text(RUNTIME_SOLVER)
                    for rank, slot in enumerate(layout['placement']):
                        host, cpu = slot.split(':')
                        self.write(path/f'rank-{rank}.json', dict(host=host, cpus=[int(cpu)], rank=rank))
                    log, manifest = path/'stdout.log', path/'run.json'
                    with log.open('a') as stream:
                        stream.write(applied)
                    self.write(manifest, dict(json.loads(manifest.read_text()), stdout_sha256=sha(log)))
            self.write(self.root/name/'layout-plan.json', dict(plan, layout=layout, campaign='cluster-v1',
                       solver_sha256=sha(self.arm()/'solver.in'), source_revision='f'*40))

    @staticmethod
    def write(path, data):
        path.write_text(json.dumps(data)+'\n')

    def change_log(self, src, dst):
        path = self.arm()
        log = path/'stdout.log'
        old = log.read_text()
        self.assertIn(src, old)
        log.write_text(old.replace(src, dst, 1))
        manifest = json.loads((path/'run.json').read_text())
        self.write(path/'run.json', dict(manifest, stdout_sha256=sha(log)))

    def test_valid_pair_values_ignore_startup_and_warm_up(self):
        self.populate()
        result = score(self.root)
        self.assertEqual(result['status'], 'PASS')
        self.assertAlmostEqual(result['timing']['target']['mean_fraction'], .08)

    def test_truncated_receipt_has_no_speedup(self):
        self.populate()
        self.change_log('APP_PROFILE_STEP_V1 9 1.84\n', '')
        with patch('fo_p4_timing.interval', side_effect=AssertionError('timing must not run')):
            with self.assertRaisesRegex(ValueError, 'incomplete APP_PROFILE_STEP'):
                score(self.root)

    def test_work_mismatch_has_no_speedup(self):
        self.populate()
        self.change_log('ECSIM_COMOVING_WORK 7 1e-6 ', 'ECSIM_COMOVING_WORK 7 1e-4 ')
        with patch('fo_p4_timing.interval', side_effect=AssertionError('timing must not run')):
            with self.assertRaisesRegex(NumericalMismatch, 'signed work'):
                score(self.root)

    def test_particle_moment_mismatch_has_no_speedup(self):
        self.populate()
        self.change_log('APP_MOMENTS 9 0 1048576 1 -1 .05 ', 'APP_MOMENTS 9 0 1048576 1 -1 .0501 ')
        with patch('fo_p4_timing.interval', side_effect=AssertionError('timing must not run')):
            with self.assertRaisesRegex(NumericalMismatch, 'drift'):
                score(self.root)

    def test_independent_residual_failure_has_no_speedup(self):
        self.populate()
        self.change_log('APP_RESIDUAL 1 4e-13', 'APP_RESIDUAL 1 4e-12')
        with patch('fo_p4_timing.interval', side_effect=AssertionError('timing must not run')):
            with self.assertRaisesRegex(NumericalMismatch, 'independent solver residual'):
                score(self.root)

    def test_overlapping_arms_have_no_speedup(self):
        self.populate()
        manifest = self.arm()/'run.json'
        data = json.loads(manifest.read_text())
        self.write(manifest, dict(data, start=2300-1))
        with patch('fo_p4_timing.interval', side_effect=AssertionError('timing must not run')):
            with self.assertRaisesRegex(ValueError, 'overlapping arms'):
                score(self.root)

    def test_frozen_input_identity(self):
        self.populate()
        with (self.arm()/'application-screen.params').open('a') as stream:
            stream.write('0 1 0\n')
        with self.assertRaisesRegex(ValueError, 'input or stdout hash'):
            score(self.root)

    def test_resolved_small_layout_regression(self):
        self.populate(small=(-.03,)*5)
        self.assertEqual(score(self.root)['status'], 'FAIL')

    def test_target_confidence_bound_overlaps_the_gate(self):
        self.populate(target=(.04, .05, .06, .05, .055))
        result = score(self.root)
        self.assertEqual(result['status'], 'INCONCLUSIVE')
        self.assertLess(result['timing']['target']['lower95'], .05)
        self.assertGreater(result['timing']['target']['upper95'], .05)

    def test_cluster_assembles_and_scores_both_layouts(self):
        self.populate_cluster()
        assemble(self.root)
        self.assertEqual(score(self.root)['status'], 'PASS')

    def test_cluster_assembly_requires_every_pair(self):
        self.populate_cluster()
        (self.root/'small/pair-05/numerical.json').unlink()
        with self.assertRaisesRegex(ValueError, 'small pair 5 did not complete'):
            assemble(self.root)

    def test_cluster_assembly_refuses_mixed_layout_inputs(self):
        self.populate_cluster()
        plan = self.root/'small/layout-plan.json'
        self.write(plan, dict(json.loads(plan.read_text()), estimator='support-normalized'))
        with self.assertRaisesRegex(ValueError, 'layouts differ'):
            assemble(self.root)

    def test_cluster_checks_actual_rank_binding(self):
        self.populate_cluster()
        assemble(self.root)
        self.write(self.arm()/'rank-0.json', dict(host='n1', cpus=[1], rank=0))
        with patch('fo_p4_timing.interval', side_effect=AssertionError('timing must not run')):
            with self.assertRaisesRegex(ValueError, 'different recorded rank binding'):
                score(self.root)

    def test_cluster_checks_applied_solver_defaults(self):
        self.populate_cluster()
        assemble(self.root)
        self.change_log('MaxRestarts=3', 'MaxRestarts=0')
        with patch('fo_p4_timing.interval', side_effect=AssertionError('timing must not run')):
            with self.assertRaisesRegex(ValueError, 'different applied linear solver settings'):
                score(self.root)


if __name__ == '__main__':
    unittest.main()
