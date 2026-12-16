"""Independent bounded AMR relative-current drift reconstruction.

The reconstruction deposits represented particle mass and momentum on
conforming master hats, then computes the velocity ratio only after
global assembly. The two-level fixture uses a centred refinement
patch. Charts are stored in Cartesian array order x,y,z; outer ghost
extension is applied before combining the coarse and fine interior
traces. No field or moment is read from the implementation's filter.
"""
from itertools import product

import numpy as np
from scipy.interpolate import RegularGridInterpolator

from p3_enriched_nodal import CORNERS


STRIDES = (1, 2, 1, 2, 1)


def smooth(xyz, initial, exterior, coarse=None, keep_sweeps=False):
    """Apply the 15 Jacobi sweeps to full charts.

    The filter is one dimensional per sweep and uses (1,2,1)/4.
    A physical-plane node sees its inward neighbour on both sides.
    Far-side taps from an interior coarse point use the prescribed
    velocity. Fine ghost values use only the completed coarse chart.
    Each direction must read the preceding complete state.
    """
    value = initial.copy()
    side = len(xyz)
    delta = xyz[1]-xyz[0]
    index = np.indices((side, side, side))
    sweeps = []
    for stride in STRIDES:
        for axis in range(3):
            samples = []
            for sign in (-1, 1):
                positions = index[axis]+sign*stride
                inside = (positions >= 0) & (positions < side)
                tap = np.take(value,np.clip(np.arange(side)+sign*stride,0,side-1),axis=axis)
                if coarse is None:
                    tap[~inside] = exterior
                else:
                    coordinates = np.moveaxis(xyz[0]+delta*index,0,-1)[~inside]
                    coordinates[:,axis] += delta*sign*stride
                    tap[~inside] = coarse(coordinates)
                samples.append(tap)
            lo,hi=samples
            if coarse is None:
                plane=index[axis] == 0
                lo[plane]=hi[plane]
                plane=index[axis] == side-1
                hi[plane]=lo[plane]
            value=(2*value+lo+hi)*.25
            if keep_sweeps:
                sweeps.append(value.copy())
    return value,sweeps


def reconstruct(mesh, centre, records, old_b, exterior, keep_sweeps=False):
    """Return smoothed master drift and node-local motional field.

    Coordinates and velocities are physical Gaussian NORM values. A
    marker carries the actual represented number Q/q and species mass
    m. After obtaining U(x_i), the motional field is -U(x_i) × B(x_i)
    before either vector is gathered, a distinction that matters on
    a mixed mesh with nonuniform old B.
    """
    mass = np.zeros(mesh.ns,dtype=np.longdouble)
    momentum = np.zeros((mesh.ns,3),dtype=np.longdouble)
    for p in records:
        weights,_=mesh.evaluate(p['leaf'],p['x'])
        weighted_mass=np.longdouble(p['mass'])*(p['charge']/p['q'])*weights.astype(np.longdouble)
        mass+=weighted_mass
        momentum+=weighted_mass[:,None]*p['v0']
    if np.any(mass<0):
        raise ValueError('negative nodal mass')
    raw=np.zeros_like(momentum,dtype=float)
    nonzero=mass>0
    raw[nonzero]=momentum[nonzero]/mass[nonzero,None]
    master={tuple(p): i for i,p in enumerate(mesh.xyz)}
    coarse_h=float(np.max(mesh.h))
    coarse_x=np.arange(-centre,centre+coarse_h,coarse_h)
    coarse_indices=tuple(product(coarse_x,repeat=3))
    coarse_raw=np.array([raw[master[p]] for p in coarse_indices]).reshape(*(len(coarse_x),)*3,3)
    coarse_u,sweeps_coarse=smooth(coarse_x,coarse_raw,exterior,keep_sweeps=keep_sweeps)
    coarse_lookup=dict(zip(coarse_indices,coarse_u.reshape(-1,3)))
    if np.min(mesh.h) == coarse_h:
        velocity=np.array([coarse_lookup[tuple(p)] for p in mesh.xyz])
        fine_u=None
        sweeps_fine=[]
    else:
        fine=dict()
        fine_h=float(np.min(mesh.h))
        inner=centre/2
        if coarse_h != 2*fine_h:
            raise ValueError('unexpected refinement ratio')
        fine_x=np.arange(-inner,inner+fine_h,fine_h)
        for leaf in np.flatnonzero(mesh.h == fine_h):
            for vertex,weights in zip(mesh.lower[leaf]+fine_h*CORNERS,mesh.corner[leaf]):
                fine[tuple(vertex)]=weights @ raw
        fine_indices=tuple(product(fine_x,repeat=3))
        if set(fine) != set(fine_indices):
            raise ValueError('independent drift requires centred fine patch')
        fine_raw=np.array([fine[p] for p in fine_indices]).reshape(*(len(fine_x),)*3,3)
        interpolate=RegularGridInterpolator((coarse_x,)*3,coarse_u)
        fine_u,sweeps_fine=smooth(fine_x,fine_raw,exterior,interpolate,keep_sweeps)
        fine_lookup=dict(zip(fine_indices,fine_u.reshape(-1,3)))
        velocity=np.array([fine_lookup[tuple(p)] if np.max(abs(p)) < inner
                           else coarse_lookup[tuple(p)] for p in mesh.xyz])
    return dict(velocity=velocity,motional=-np.cross(velocity,old_b),mass=mass,
                momentum=momentum,raw=raw,coarse=coarse_u,fine=fine_u,
                sweeps_coarse=sweeps_coarse,sweeps_fine=sweeps_fine)
