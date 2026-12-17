"""Potential recovery with reciprocal particle charge and path current."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import quad_vec
from scipy.linalg import LinAlgError, cho_factor, cho_solve
from scipy.spatial import cKDTree

from p3_sphere_static import RADIUS, SHELLS, shell_fields


class PotentialRecovery:
    """The same differentiable scalar shape supplies gather and deposition."""

    def __init__(self,nodes,support):
        self.nodes=nodes
        self.support=support
        self.tree=cKDTree(nodes)

    def evaluate(self,point):
        ids=np.array(self.tree.query_ball_point(point,self.support),dtype=int)
        x,y,z=((self.nodes[ids]-point)/self.support).T
        basis=np.column_stack((np.ones(len(ids)),x,y,z,x*x,y*y,z*z,x*y,x*z,y*z))
        derivative=np.zeros((3,len(ids),10))
        derivative[0,:,1]=-1
        derivative[1,:,2]=-1
        derivative[2,:,3]=-1
        derivative[0,:,4]=-2*x
        derivative[1,:,5]=-2*y
        derivative[2,:,6]=-2*z
        derivative[0,:,7]=-y
        derivative[1,:,7]=-x
        derivative[0,:,8]=-z
        derivative[2,:,8]=-x
        derivative[1,:,9]=-z
        derivative[2,:,9]=-y
        derivative/=self.support
        radius=np.maximum(0.,1-x*x-y*y-z*z)
        weight=radius**4
        dweight=8*radius[:,None]**3*np.column_stack((x,y,z))/self.support
        weighted=weight[:,None]*basis
        normal=basis.T@weighted
        if np.linalg.cond(normal)>1e10:
            raise LinAlgError("unresolved quadratic potential")
        factor=cho_factor(normal)
        unit=np.zeros(10)
        unit[0]=1.
        a=cho_solve(factor,unit)
        shape=weighted@a
        gradient=np.zeros((len(ids),3))
        for axis,dB in enumerate(derivative):
            dweighted=dweight[:,axis,None]*basis+weight[:,None]*dB
            dnormal=dB.T@weighted+basis.T@dweighted
            gradient[:,axis]=dweighted@a-weighted@cho_solve(factor,dnormal@a)
        return ids,shape,gradient

    def global_rows(self,point):
        ids,shape,gradient=self.evaluate(point)
        values=np.zeros((len(self.nodes),4))
        values[ids,0]=shape
        values[ids,1:]=gradient
        return values


def experiment(archive,support):
    data=np.load(archive)
    xyz=data["master_xyz"]
    outside=np.linalg.norm(xyz,axis=1)>RADIUS+1e-12
    values=data["dipole_y_phi"][outside]
    recovery=PotentialRecovery(xyz[outside],support)
    # Off-grid path crosses x=0 outside the sphere on the shifted chart.
    start=np.array([-.7,4.18,.23])
    end=np.array([.85,4.31,.41])
    motion=end-start
    nearby=np.array(recovery.tree.query_ball_point(.5*(start+end),support+np.linalg.norm(motion)/2),dtype=int)
    path_recovery=PotentialRecovery(recovery.nodes[nearby],support)
    path_values=values[nearby]
    a,b=map(path_recovery.global_rows,(start,end))
    q=-.75
    impulse,error=quad_vec(lambda t:q*(path_recovery.global_rows(start+t*motion)[:,1:]@motion),
                           0.,1.,epsabs=1e-12,epsrel=1e-12)
    fast_work=q*((a[:,0]-b[:,0])@path_values)
    dropped=(impulse.copy())
    dropped[np.argmax(abs(dropped))]=0.
    # Differentiate the assembled scalar shape by finite difference along
    # the actual path. This catches omission of the normal-matrix derivative.
    probe=start+.37*motion
    middle=path_recovery.global_rows(probe)
    eps=2e-6
    finite=(path_recovery.global_rows(probe+eps*motion)[:,0]-path_recovery.global_rows(probe-eps*motion)[:,0])/(2*eps)
    c=np.array([.14,-.17,.37])
    polynomial=lambda x: 3+x@c+.31*x[:,0]*x[:,2]
    exact_slope=c+np.array([.31*probe[2],0.,.31*probe[0]])
    polynomial_error=np.max(abs(polynomial(path_recovery.nodes)@middle[:,1:]-exact_slope))
    points=data['probes']
    radius=np.linalg.norm(points,axis=1)
    select=np.flatnonzero((radius>4)&(radius<6))[::6]
    predicted=[]
    covered=[]
    for index in select:
        try:
            ids,_,gradient=recovery.evaluate(points[index])
        except LinAlgError:
            continue
        predicted.append(-values[ids]@gradient)
        covered.append(index)
    _,exact=shell_fields(points[covered],*SHELLS["dipole_y"])
    rms=lambda x:float(np.sqrt(np.mean(np.sum((x-exact)**2,axis=1))))
    result=dict(chart=archive.stem,support=support,probe_count=len(select),
        probe_coverage=len(covered)/len(select),
        partition_error=float(np.max(abs(middle.sum(axis=0)-[1.,0.,0.,0.]))),
        polynomial_gradient_error=float(polynomial_error),
        finite_difference_error=float(np.max(abs(middle[:,1:]@motion-finite))),
        local_continuity_error=float(np.max(abs(impulse-q*(b[:,0]-a[:,0])))),
        dropped_row_error=float(np.max(abs(dropped-q*(b[:,0]-a[:,0])))),
        work_error=float(abs(fast_work+path_values@impulse)),quadrature_error=float(error),
        baseline_rms=rms(data["dipole_y_field_at_probes"][covered]),recovered_rms=rms(np.array(predicted)))
    result['status']='PASS' if (max(result[k] for k in ('partition_error','polynomial_gradient_error',
        'local_continuity_error','work_error','quadrature_error'))<1e-10
        and result['finite_difference_error']<1e-8 and result['dropped_row_error']>1e-4) else 'FAIL'
    return result

if __name__ == "__main__":
    results=[experiment(Path(file),support) for file in sys.argv[1:] for support in (2.,3.)]
    print(json.dumps(results,indent=2))
    raise SystemExit(any(r["status"]!="PASS" for r in results))
