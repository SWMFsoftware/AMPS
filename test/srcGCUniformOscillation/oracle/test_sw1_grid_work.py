"""Independent periodic-grid controls for signed SW-1 work and lattice phases."""
import unittest
import numpy as np

from sw1_grid_work import PeriodicProjection, require_close, transform
from sw1_continuity import div


class GridWorkTest(unittest.TestCase):
    def setUp(self):
        self.op=PeriodicProjection((12,8,6),.5)
        self.rng=np.random.default_rng(521)

    def test_null_uniform_and_regular(self):
        op=self.op
        self.assertTrue(op.mean[0,0,0])
        self.assertTrue(op.null[0,4,6])
        self.assertTrue(op.null[3,4,6])
        self.assertTrue(op.regular[0,0,6])
        for index in ((1,2,3),(0,0,6)):
            d=op.d[index]
            e=np.zeros(op.d.shape,complex)
            e[index]=d*(1+2j)
            pieces=op.split(e)
            np.testing.assert_allclose(pieces["longitudinal"],e,atol=1e-14)
            e[index]=np.cross(d,[0,1,0])*(2-3j)
            np.testing.assert_allclose(op.split(e)["transverse"],e,atol=1e-14)
        e=transform(self.rng.normal(size=op.d.shape))
        np.testing.assert_allclose(sum(op.split(e).values()),e,atol=1e-13)

    def test_real_space_divergence_and_work_sign(self):
        # Real-space face differences, independently derived at each centre:
        # (E_right - E_left)/h after transverse four-corner averaging.
        op=self.op
        e=self.rng.normal(size=op.d.shape)
        rho=np.zeros(e.shape[:-1])
        for d in range(3):
            f=e[...,d]
            for axis in ((d+1)%3,(d+2)%3):
                f=(f+np.roll(f,-1,axis=2-axis))/2
            rho+=(np.roll(f,-1,axis=2-d)-f)/(.5*4*np.pi)
        longitudinal=op.split(transform(e))["longitudinal"]
        np.testing.assert_allclose(op.charge_field(transform(rho)),longitudinal,atol=8e-14)
        j=self.rng.normal(size=e.shape)
        direct=(j*e).sum()
        pair=(np.conj(transform(j))*transform(e)).real.sum()/rho.size
        require_close(direct,pair,np.abs(j*e).sum(),"Parseval work")
        with self.assertRaises(ValueError):
            require_close(direct,-pair,np.abs(j*e).sum(),"flipped current")

    def test_two_push_ledger_and_charge_wrap_fault(self):
        # Manufactured closed Maxwell increment at theta=1/2 (no curl
        # term needed). The endpoint charge history is deliberately arbitrary;
        # the identity must account for transport defects, residual and storage.
        shape=self.op.d.shape
        j=self.rng.normal(size=shape)
        e0=self.rng.normal(size=shape)
        residual=.02*self.rng.normal(size=shape)
        storage=.01*self.rng.normal(size=shape)
        dt=.18
        e1=e0-4*np.pi*dt*j-2*residual+storage
        q0,q1,q2=self.rng.normal(size=(3,*shape[:-1]))
        change=div(e1,.5)-2*np.pi*(q1+q2)-(div(e0,.5)-2*np.pi*(q0+q1))
        dc=(q2-q0)/2+dt*div(j,.5)
        rhs=-4*np.pi*dc-2*div(residual,.5)+div(storage,.5)
        np.testing.assert_allclose(rhs,change,atol=2e-14)
        # A single corrupted charge on the periodic x face leaves a
        # localized 2*pi*delta residual even if velocities and E are exact.
        q2[...,0]+=.05
        faulty_change=div(e1,.5)-2*np.pi*(q1+q2)-(div(e0,.5)-2*np.pi*(q0+q1))
        np.testing.assert_allclose((rhs-faulty_change)[...,0],.1*np.pi,atol=2e-14)
        np.testing.assert_allclose((rhs-faulty_change)[...,1:],0.,atol=2e-14)

    def test_adjoint_across_periodic_seam_and_omitted_filter(self):
        # A marker between the last and first x corners sees a Fourier mode
        # with kh=pi/2. A compensated tensor-binomial pass has gain 3/4.
        x=np.arange(12)
        field=np.broadcast_to(np.cos(np.pi*x/2),(6,8,12))
        fraction=.72
        direct=.75*((1-fraction)*field[0,0,11]+fraction*field[0,0,0])
        scatter=np.zeros_like(field)
        scatter[0,0,11]=1-fraction
        scatter[0,0,0]=fraction
        def work(gain):
            return (np.conj(transform(scatter))*gain*transform(field)).real.sum()/field.size
        require_close(direct,work(self.op.gain),1.,"matched transpose")
        with self.assertRaises(ValueError):
            require_close(direct,work(1.),1.,"missing transpose")


if __name__=="__main__":
    unittest.main()
