#!/usr/bin/env python3
"""Independent electrostatic energy and wall-work checks on a shell state.

Use frozen shell coefficients and the AMPS scalar geometry. Reintegrate
physical E, the weak boundary reaction and one-sided wall flux from the
leaf polynomials. Neither the Poisson matrix nor its factor enters this
audit. Gaussian NORM is used in the stationary spherical-body frame.
"""
import argparse
from itertools import product
import json
from pathlib import Path

import numpy as np

from p3_b1_forms import CORNERS, HALF, ScalarChart
from p3_sphere_static import FOUR_PI, SHELLS, TOL


def integrate_fields(mesh, phi):
    """Integrate the volume field norm, mean field and weak nodal action.

    E=-grad(phi) is bilinear on each leaf in the directions transverse
    to a derivative. Three Gauss points per direction are sufficient
    to integrate the work and the product with each Q1 basis derivative.
    Use direct corner differences to evaluate each field component.
    """
    gauss, weights = np.polynomial.legendre.leggauss(3)
    coordinate = (gauss+1.)/2
    multiplier = weights/2
    corner = (mesh.trace@phi).reshape(-1,8)
    leaf_action = np.zeros_like(corner)
    integral_field = np.zeros(3)
    integral_energy = 0.
    for i,j,k in product(range(3),repeat=3):
        # Reference unit interval basis values for the eight corners.
        point = coordinate[[i,j,k]]
        weight = multiplier[i]*multiplier[j]*multiplier[k]
        f = np.where(CORNERS,point,1.-point)
        e = np.zeros((len(mesh.h),3))
        for d in range(3):
            tangent = [n for n in range(3) if n != d]
            other = f[:,tangent[0]]*f[:,tangent[1]]
            low = CORNERS[:,d]==0
            high = ~low
            difference = corner[:,high]-corner[:,low]
            e[:,d] = -(difference@other[low])/mesh.h
            derivative = np.where(high,1.,-1.)*other

            # Weak charge is -<grad(w),E>/(4*pi). One h cancels
            # from the physical h^3 volume for each basis derivative.
            leaf_action += (-weight*mesh.h**2*e[:,d]/FOUR_PI)[:,None]*derivative
        field_weight = weight*mesh.h**3
        integral_field += field_weight@e
        integral_energy += float(field_weight@np.sum(e*e,axis=1))/(2*FOUR_PI)
    return integral_energy, integral_field, mesh.trace.T@leaf_action.ravel(), corner


def face_flux(mesh, corner):
    """Outward electric flux integrated directly on each boundary leaf.

    The normal difference of the two opposing corner potentials has a
    bilinear interpolant over the face. Its exact spatial integral is
    the unweighted four-corner sum multiplied by h/4. A strong face
    flux is a physical observable. Finite-resolution weak reactions
    and strong fluxes can differ because the Galerkin test includes
    interior gradient jumps and a particular boundary weighting.
    """
    flux = np.empty((3,2))
    for direction in range(3):
        low = CORNERS[:,direction]==0
        normal_difference = np.sum(corner[:,~low]-corner[:,low],axis=1)
        for side in (0,1):
            sign = 2*side-1
            faces = mesh.lower[:,direction]+side*mesh.h==sign*HALF
            flux[direction,side] = -sign*float(mesh.h[faces]@normal_difference[faces])/4
    return flux/FOUR_PI


def audit(export, count, snapshot):
    mesh = ScalarChart(export,count)
    result = {}
    with np.load(snapshot) as inputs:
        for key, expected in [("master_xyz",mesh.xyz),("leaf_lower",mesh.lower),
                              ("leaf_width",mesh.h),("free_indices",np.flatnonzero(mesh.free_s)),
                              ("wall_indices",np.flatnonzero(~mesh.free_s))]:
            if not np.array_equal(inputs[key],expected):
                raise ValueError(f"snapshot geometry mismatch in {key}")
        for name in SHELLS:
            phi = inputs[name+"_phi"]
            q = inputs[name+"_weak_charge"]
            energy, integral_e, weak, corner = integrate_fields(mesh,phi)
            reaction = weak-q
            wall = reaction[~mesh.free_s]
            wall_phi = phi[~mesh.free_s]
            source_work = .5*float(q@phi)
            wall_work = .5*float(wall@wall_phi)
            scale = max(float(np.max(np.abs(weak))),1.)
            # The sum and affine moments test independent scalar basis
            # identities. For an affine test, sum(x_i grad(w_i)) = I.
            errs = dict(free_gauss=float(np.max(np.abs(reaction[mesh.free_s]))/scale),
                        net_weak_charge=abs(float(q.sum()+wall.sum()))/scale,
                        affine_moment=float(np.max(abs(mesh.xyz.T@weak+integral_e/FOUR_PI))/
                                            max(np.linalg.norm(integral_e)/FOUR_PI,1.)),
                        electrostatic_energy=abs((source_work+wall_work)-energy)/energy)
            if not energy>0. or max(errs.values())>TOL:
                raise ValueError(f"energy or weak wall identity unresolved for {name} {errs}")

            # Hold q and phi fixed. Erasing or reversing the wall work
            # must violate the same energy gate with the actual field.
            faults = dict(omitted_wall=abs(source_work-energy)/energy,
                          reversed_wall=abs(source_work-wall_work-energy)/energy)
            if min(faults.values())<=TOL:
                raise ValueError(f"wall work fault was too small for {name} {faults}")

            flux = face_flux(mesh,corner)
            result[name] = dict(energy=energy, half_volume_charge_work=source_work,
                                half_wall_reaction_work=wall_work,
                                weak_wall_reaction=float(wall.sum()),
                                strong_outward_flux_over_four_pi=flux.tolist(),
                                summed_strong_flux=float(flux.sum()),
                                relative_errors=errs, relative_energy_faults=faults)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("export",type=Path)
    parser.add_argument("count",type=int)
    parser.add_argument("snapshot",type=Path)
    args = parser.parse_args()
    print(json.dumps(audit(args.export,args.count,args.snapshot),indent=2))


if __name__=="__main__":
    main()
