"""Numerical controls for the full-orbit continuum refinement fixture."""
import json
import os
import re
import subprocess
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np

from fo_continuum_reference import initial, loading, rhs
from fo_fine_resolution import compare_domains, prepare, cases as fine_cases
from fo_warm_comparison import snapshot_energy_change
from run_fo_loading_refinement import cases, errors, launch, prepare_deck


class LoadingControls(unittest.TestCase):
    def test_split_full_box_deck_and_cluster_plan(self):
        template=Path(__file__).resolve().parents[3]/'input/test/fo-application-screen-norm.input'
        with TemporaryDirectory() as temp:
            root=Path(temp)
            prepare_deck(template,root/'deck',32,blocks_per_axis=8,particle_capacity=28_000_000)
            text=(root/'deck'/template.name).read_text()
            self.assertIn('BlockCells=128,32,32',text)
            self.assertIn('RequestedParticleBufferLength=28000000',text)
            self.assertIn('AMPS_MESH_BLOCK_EXCHANGE_ROUND_BYTES 536870912',text)
            binary=root/'dummy'
            binary.write_text('test only')
            plan=prepare(binary,root/'batch',32,'full',48,True,blocks_per_axis=8,timeout_seconds=86400,
                         balanced_partition=True)
            recorded=json.loads((plan/'plan.json').read_text())
            self.assertEqual(recorded['blocks_per_axis'],8)
            self.assertEqual(recorded['timeout_seconds'],86400)
            self.assertTrue(recorded['balanced_partition'])
            self.assertEqual(len(recorded['cases']),12)
            self.assertTrue(all(case[3]==48 for case in recorded['cases']))
            with self.assertRaises(ValueError):
                prepare(binary,root/'invalid',32,'full',48,True)
            with self.assertRaises(ValueError):
                prepare_deck(template,root/'tile',32,tile=True,blocks_per_axis=8)

    def test_timeout_matches_recorded_mesh_budget(self):
        # Exercise the same dispatch as the cluster array without allocating
        # its matrix. A stopped job remains an infrastructure ERROR.
        with TemporaryDirectory() as temporary:
            for grid,tile,seconds in ((4,False,1800),(8,False,7200),
                                      (16,False,21600),(32,False,21600),(16,True,1800)):
                with self.subTest(grid=grid,tile=tile):
                    directory=Path(temporary)/f'{grid}-{tile}'
                    case=(grid,4,32,1,'taper','rest','laboratory',1)
                    expired=subprocess.TimeoutExpired('mpiexec',seconds)
                    with patch('run_fo_loading_refinement.subprocess.run',side_effect=expired) as run:
                        self.assertEqual(launch('amps',directory,case,'mpiexec','build','card',tile=tile),'ERROR')
                    self.assertEqual(run.call_args.kwargs['timeout'],seconds)
                    manifest=json.loads((directory/'manifest.json').read_text())
                    self.assertEqual(manifest['timeout_seconds'],seconds)

    def test_warm_signed_energy_includes_motional_background(self):
        # In a single h=2 cell, B0=3 zhat, U=1/4 xhat gives E0=3/4 yhat.
        # For dE_y=+1/2 and dB_z=-1 the change in E²+B² is 1-5=-4.
        # Add the two independent species kinetic-energy changes, +3 and -2.
        setup=np.zeros(17)
        setup[[4,5,8,14]]=[1,2,3,.25]
        records={'APP_MOMENTS':{(t,s):np.zeros(15) for t in (0,32) for s in (0,1)}}
        records['APP_MOMENTS'][32,0][11]=3
        records['APP_MOMENTS'][0,1][11]=2
        with TemporaryDirectory() as temporary:
            path=Path(temporary)
            rows=[]
            for step,fields in ((0,[0.]*6),(32,[0.,.5,0.,0.,0.,-1.])):
                rows.append(f'{step} 0 0 0 '+' '.join(v.hex() for v in fields))
            (path/'application-fields-0.dat').write_text('\n'.join(rows)+'\n')
            value=snapshot_energy_change(path,setup,np.array([0.,0.,1.]),records)
            self.assertAlmostEqual(value,1-4/np.pi,places=14)

    def test_mesh_and_packing_in_generated_decks(self):
        template=Path(__file__).resolve().parents[3]/'input/test/fo-application-screen-norm.input'
        with TemporaryDirectory() as temporary:
            for grid,tile,dimensions,capacity in (
                    (4,False,'64,16,16',None),(8,True,'128,4,4',None),
                    (8,False,'128,32,32',512*1024**2),(32,True,'512,4,4',64*1024**2)):
                dest=Path(temporary)/f'{grid}-{tile}'
                prepare_deck(template,dest,grid,tile=tile)
                deck=(dest/template.name).read_text()
                self.assertIn('BlockCells='+dimensions,deck)
                key='DefineLocation(meshAMR/meshAMRdef.h) AMPS_MESH_BLOCK_EXCHANGE_ROUND_BYTES'
                if capacity is None:
                    self.assertNotIn(key,deck)
                else:
                    self.assertIn(f'{key} {capacity}',deck)
    def test_transverse_tile_bridge(self):
        # Congruent periodic repeats must agree at every corner, even when
        # the physical current varies across a tile. Equal and opposite
        # errors in two different repeats cancel in a plane average and
        # must still fail the local edge comparison.
        ref=np.zeros((2,32,3))
        ref[:,:,0]=np.cos(2*np.pi*np.arange(32)/32)
        tile=np.broadcast_to(ref[:,None,None],(2,2,2,32,3)).copy()
        tile[:,1,0,:,0]*=.9
        repeated=np.tile(tile,(1,3,3,1,1))
        np.testing.assert_array_equal(compare_domains(tile,repeated,ref),0)
        repeated[:,0,0,15,0]+=.02
        repeated[:,2,0,15,0]-=.02
        diff=compare_domains(tile,repeated,ref)
        self.assertTrue((diff[:,0]>.01).all())
        np.testing.assert_allclose(diff[:,1],0,atol=2e-15)
        with self.assertRaises(ValueError):
            compare_domains(tile,repeated[:,:5],ref)

    def test_fine_sweep_keeps_dt_and_quadrature_independent(self):
        for grid in (8,16,32):
            q=max(16,grid)
            cases=fine_cases(grid,4,True)
            self.assertEqual(len(set(cases)),12)
            self.assertEqual({(c[1],c[2]) for c in cases},{(4,q),(8,q),(4,2*q)})
            self.assertTrue(all(c[2]>=grid for c in cases))

    def test_charge_and_density_integrals(self):
        for shape,total in [('full',2.),('taper',sum(min(1,min(abs(i-15),abs(i-16))/4) for i in range(32))/16)]:
            for q in (16,32):
                x=(np.arange(32*q)+.5)/q
                plus=loading(x,shape,2)
                minus=loading(x,shape,-2)
                np.testing.assert_array_equal(plus,minus[::-1])
                np.testing.assert_allclose(plus.sum(axis=1)/q,total,rtol=2e-15)
                self.assertGreaterEqual(plus.min(),0)

    def test_exact_gauss_and_charged_acceleration(self):
        # Away from original knots E is a quadratic. Its symmetric
        # difference equals 4*pi*rho at every intervening midpoint.
        nx=512; dx=32/nx
        x=np.arange(nx)*dx
        s=initial(x,'taper','rest',2)
        ne,ni=loading(x+dx/2,'taper',2)
        np.testing.assert_allclose((np.roll(s[6],-1)-s[6])/dx,4*np.pi*(ni-ne),atol=2e-15)
        # At rest d(nqv_x)/dt = sum_s n_s q_s² E_x/m_s. This expected
        # field is computed independently from the density quadrature.
        e=np.cumsum(4*np.pi*(ni-ne)*dx)
        e=np.roll(e,1); e-=e.mean()
        ds=rhs(s,dx)
        np.testing.assert_allclose(s[1]*ds[3]-s[0]*ds[2],(s[0]+s[1]/25)*e,atol=1e-15)

    def test_neutral_translating_taper(self):
        # Equal densities and a common U in E_y=U B_z produce a
        # force-free pair. Verify density advection on a linear flank,
        # and verify zero acceleration and field source everywhere.
        x=np.arange(1024)/32
        s=initial(x,'taper','moving',0)
        d=rhs(s,1/32)
        np.testing.assert_allclose(d[2:],0,atol=1e-15)
        np.testing.assert_allclose(d[0],d[1],atol=0)
        np.testing.assert_allclose(d[0,(x>12)&(x<12.4)],1/(16*16*4),atol=1e-15)

    def test_physical_planes_and_independent_axes(self):
        ref=np.zeros((2,32,3))
        ref[:,:,0]=np.cos(2*np.pi*np.arange(32)/32)
        delta=np.zeros((2,8,8,32,3))
        delta[:,0,0,15,0]=.04
        delta[:,0,1,15,0]=-.04
        obs=errors(delta,ref)
        self.assertTrue((obs[:,0]>.01).all())
        np.testing.assert_array_equal(obs[:,1],0)
        study=list(cases())
        self.assertEqual(len(study),len(set(study)))
        self.assertEqual(len(study),104)
        self.assertTrue(all((g,4,16,4,'taper','moving','advective',1) in study for g in (1,2,4)))
        self.assertTrue(all((1,t,16,4,'taper','moving','laboratory',1) in study for t in (1,2,4)))


@unittest.skipUnless(os.environ.get('AMPS_FO_GRID1_BINARY'), 'requires the linked full-box G=1 executable')
class LinkedGmresBudget(unittest.TestCase):
    def test_runtime_budgets_change_the_actual_krylov_calls(self):
        binary=Path(os.environ['AMPS_FO_GRID1_BINARY']).resolve()
        env={key:value for key,value in os.environ.items() if not key.startswith('AMPS_SCREEN_')}
        env.update(AMPS_SCREEN_CURRENT_ESTIMATOR='laboratory',OMP_NUM_THREADS='1')
        # Compare the same physical charge perturbation on the same binary.
        # The production wrapper prints the actual matvec count after each
        # call. The fixture independently bounds ||b-Ax|| on every step.
        with TemporaryDirectory() as tmp:
            for ranks in (1,4):
                for cap,restarts in ((30,None),(2,None),(2,1),(2,0),(30,0)):
                    with self.subTest(ranks=ranks,cap=cap,restarts=restarts):
                        path=Path(tmp)/f'r{ranks}-c{cap}-s{restarts}'
                        path.mkdir()
                        args=['mpiexec','-n',str(ranks),str(binary),'--fo-loading-refinement',
                              'taper','rest','1','1','4','16']
                        settings=[]
                        if cap==2:
                            settings.append('max_iter_per_call = 2')
                        if restarts is not None:
                            settings.append(f'max_restarts = {restarts}')
                        if settings:
                            (path/'solver.in').write_text('\n'.join([
                                '#begin linear_solver: ecsim',*settings,'#end linear_solver','']))
                            args.extend(['-i','solver.in'])
                        run=subprocess.run(args,cwd=path,env=env,stdout=subprocess.PIPE,
                                           stderr=subprocess.STDOUT,text=True,timeout=120)
                        self.assertIn(f'MaxIterPerCall={cap} (',run.stdout)
                        self.assertIn(f'MaxRestarts={3 if restarts is None else restarts},',run.stdout)
                        counts=list(map(int,re.findall(r'After nMatVec, Error, iError=\s+(\d+)',run.stdout)))
                        self.assertTrue(counts)
                        self.assertLessEqual(max(counts),cap)
                        if cap==2 and restarts==0:
                            self.assertIn('refinement: returned solve misses independent certificate',run.stdout)
                            self.assertEqual(counts,[2])
                            self.assertNotIn('FO_REFINE_SOLVE ',run.stdout)
                            continue
                        self.assertEqual(run.returncode,0,run.stdout[-3000:])
                        if cap==2:
                            self.assertIn(cap,counts)
                            self.assertGreater(len(counts),8)  # at least one refinement call
                        else:
                            self.assertGreater(max(counts),2)
                            self.assertEqual(len(counts),8)
                        if restarts==1:
                            self.assertLessEqual(len(counts),16)
                        cert=[line.split() for line in run.stdout.splitlines() if line.startswith('FO_REFINE_SOLVE ')]
                        self.assertEqual([int(row[1]) for row in cert],list(range(1,9)))
                        for _,_,residual,rhs in cert:
                            self.assertLessEqual(float(residual),1e-12*float(rhs))


if __name__=='__main__':
    unittest.main()
