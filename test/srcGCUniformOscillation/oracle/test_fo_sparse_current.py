"""Algebra and planted faults for the prescribed full-orbit current comparison.

Run with Python's unittest runner. These checks need NumPy and mpmath. The
linked campaign additionally needs an AMPS binary and an MPI launcher.
"""
import unittest
from fractions import Fraction as Q
from pathlib import Path
import json
import sys

import numpy as np

from fo_sparse_current import CELLS, flux_reference, load_grid, score_pair, support_reference


class SparseCurrentControls(unittest.TestCase):
    # These algebra controls exercise the reference and the scoring rules
    # before an MPI binary is compared. Exact fractions below are meaningful
    # because the normalized mesh spacing and filter weights are dyadic.
    def test_exact_support_at_holes(self):
        # The axial convolution kernel has K1=155/1024 and K0=21/128.
        # One missing node loses K1*K0*K0 at its axial neighbour. Summing
        # across an entire missing plane removes the two transverse factors.
        plane = support_reference("taper")
        single = support_reference("node")
        self.assertEqual(1-plane[17,16,8], Q(155, 1024))
        self.assertEqual(1-single[17,16,8], Q(68355, 16777216))
        self.assertTrue(np.all(support_reference("full") == 1))
        empty = np.argwhere(support_reference("wide") == 0)
        self.assertEqual(len(empty), 32*16)
        self.assertTrue(np.all(empty[:,0] == 23))

    def test_charge_flux_and_halving(self):
        # q_i-q_e=2, w0=U=1/16. The even (neutral) part cancels.
        # The taper-weighted mean is removed in both signs, so the odd
        # k=0 current vanishes while the first harmonic and edge remain.
        # Homogeneity alone would also accept a zero response. Pin a finite
        # signed flux on the first occupied plane to catch that failure.
        for shape in ("full", "taper"):
            full = flux_reference(shape, 2)
            np.testing.assert_array_equal(full, 2 * flux_reference(shape, 1))
            np.testing.assert_array_equal(full, -flux_reference(shape, -2))
            self.assertLess(abs(sum(full)), 32*np.finfo(float).eps*max(abs(full)))
        self.assertAlmostEqual(flux_reference("taper", 2)[17], -1.7254636135944547e-5, places=18)

    def test_complex_mode_and_local_edge_are_independently_scored(self):
        ref = flux_reference("taper", 2)
        target = np.zeros(CELLS+(3,))
        target[..., 0] = ref[:,None,None]
        def score(current):
            return score_pair(current, -current, "taper", 2, (-1., 1.))
        self.assertEqual(score(target)["status"], "PASS")
        # Taking the spatial average erases current although total charge is
        # conserved. A phase-shifted signal preserves Fourier magnitude.
        for corrupted in (np.zeros_like(target), np.roll(target, 1, axis=0)):
            self.assertGreater(score(corrupted)["mode_relative_error"], 0.01)
        local = target.copy()
        # A localized *transverse* error at a single owner is visible in
        # the vector plane maximum and diluted in the global Fourier mode.
        # The 2% fault is relative to the physical nonzero local x-current.
        local[17,0,0,1] = 0.02 * abs(ref[17])
        self.assertGreater(score(local)["edge_relative_error"], 0.01)
        self.assertLess(score(local)["mode_relative_error"], 0.01)
        self.assertEqual(score(local)["status"], "FAIL")

    def test_normalize_once_in_shear(self):
        # Fractions give an independent 1-D counterexample for a shear across
        # a hole. This checks the noncommutativity of local normalization and
        # convolution before a nonuniform velocity is used in a linked run.
        mask = [Q(i != 16) for i in range(32)]
        shear = [Q(1,16) if i < 16 else Q(1,32) for i in range(32)]
        strides = (1,2,1,2,1)
        def smooth(values, stride):
            return [(values[(i-stride)%32]+2*v+values[(i+stride)%32])/4
                    for i,v in enumerate(values)]
        def apply(values, steps):
            for stride in steps:
                values = smooth(values, stride)
            return values
        numerator = [m*v for m,v in zip(mask,shear)]
        support = apply(mask, strides)
        expected = [v/m for v,m in zip(apply(numerator,strides),support)]
        # Independent sum over filter offsets, using exact 1-D coefficients.
        # Expand each (1 + 2z^s + z^(2s)) as integer coefficients.
        from collections import Counter
        poly = Counter({0:1})
        for s in strides:
            nxt = Counter()
            for k,v in poly.items():
                for off,w in ((-s,1),(0,2),(s,1)):
                    nxt[k+off] += w*v
            poly = nxt
        direct = [sum(w*numerator[(i+j)%32] for j,w in poly.items()) /
                  sum(w*mask[(i+j)%32] for j,w in poly.items()) for i in range(32)]
        self.assertEqual(expected,direct)
        self.assertEqual(float(support[17]),support_reference("taper")[17,0,0])
        wrong = [v/m for v,m in zip(smooth(numerator,1),smooth(mask,1))]
        self.assertNotEqual(expected,apply(wrong,strides[1:]))
        self.assertNotEqual(support,apply(mask,(1,1,1,1,1,1,1)))


def reconstruct_taper_current(arm, level, units, swap_motional_field=False):
    """Independent 1-D contraction for a uniform transverse sheet at first deposit.

    t_s = q_s B dt/(2 m_s c). The xy block of the ECSIM rotation alpha is
    [[1,t_s],[-t_s,1]]/(1+t_s^2). At marker i+1/2 the corner CIC weights
    are exactly 1/2. The two scatters are distinct: S1 acts on the explicit
    peculiar current, and the consistent mass response uses its own field,
    E_launch - E_m. The optional fault substitutes uniform E_m only in M.
    This calculation reads no production current, mass blocks or drift field.
    """
    qe,me,qi,mi = units
    U, B, dt = 1/16, 1/8, 1/4
    i = np.arange(32)
    taper = np.minimum(1, np.minimum(abs(i-15), abs(i-16))/4)
    wave = np.cos(2*np.pi*(i+0.5)/32)
    wave -= sum(taper*wave)/sum(taper)
    support = support_reference("taper")[:,0,0]
    velocity = {"laboratory": np.zeros(32), "zero-filled": U*support,
                "support-normalized": np.full(32,U)}[arm]
    particle_velocity = (velocity + np.roll(velocity,-1))/2
    motional_velocity = U if swap_motional_field else particle_velocity
    explicit = np.zeros((32,3))
    response = np.zeros_like(explicit)
    for q,m,sign in ((qe,me,-1),(qi,mi,1)):
        # Work in the lab frame at the first half-position. In this sheet
        # each old B^n centre equals B_z and the component of -u cross B/c
        # is E_m,y=+u B_z. With unit volume, charge includes q times the
        # full marker weight. Apply the species' gyro-rotation to both
        # the peculiar x-velocity and q dt/(2m)*(E_launch-E_m)_y, as the
        # deposited explicit source and the consistently gathered mass do.
        charge = q*taper*(1+sign*(level/128)*wave)/16
        t = q*B*dt/(2*m)
        weight = charge/(1+t*t)
        peculiar = weight*(U-particle_velocity)
        response_y = weight*(q*dt/(2*m))*B*(U-motional_velocity)
        explicit[:,0] += peculiar
        explicit[:,1] -= t*peculiar
        response[:,0] += t*response_y
        response[:,1] += response_y
    def scatter(values):
        return (values+np.roll(values,1,axis=0))/2
    corner = scatter(explicit)
    if arm != "laboratory":
        corner = (np.roll(corner,1,axis=0)+2*corner+np.roll(corner,-1,axis=0))/4
    return corner + scatter(response)


def audit_saved_campaign(archive):
    """Print an additional read-only source check on the saved MPI data.

    The reference uses the charges/masses from each receipt. The enclosure
    allows 2048 unit roundoffs on the sum of absolute incident species-current
    scales, much larger than the bounded depth of the CIC additions, rotation,
    five binomial passes and 27-column contraction in this deterministic case.
    It is an absolute code-current tolerance, independent of the 1% flux gate.
    """
    reports = []
    # This archive audit checks the original laboratory and comoving laws
    # at prescribed E. Agreement with their own assembled source may coexist
    # with a failure to transport physical charge. The independent odd-flux
    # score and the later two-push Gauss/energy ledger answer those questions.
    for ranks in (1,4):
        for arm in ("laboratory","zero-filled","support-normalized"):
            signed = {}
            for level in (1,-1,2,-2):
                case = archive/f"r{ranks}-{arm}-taper-moving-{level}"
                records = [l.split() for l in (case/"run.log").read_text().splitlines()
                           if l.startswith("FO_SPARSE_V1 ")]
                if len(records)!=1:
                    raise ValueError(f"missing or duplicate receipt at {case}")
                units = tuple(map(float,records[0][7:]))
                reference = reconstruct_taper_current(arm,level,units)
                grid,_ = load_grid(case,ranks)
                actual = grid[...,4:]
                error = float(np.max(np.abs(actual-reference[:,None,None,:])))
                u = 2**-53
                bound = 2048*u/(1-2048*u)*2*(1+2/64)/256
                if error>bound:
                    raise ValueError(f"{case.name} source reconstruction error {error} exceeds {bound}")
                if arm=="zero-filled":
                    swapped = reconstruct_taper_current(arm,level,units,swap_motional_field=True)
                    fault_error = float(np.max(np.abs(actual-swapped[:,None,None,:])))
                    if fault_error <= bound:
                        raise ValueError(f"{case.name} failed to detect swapped motional field")
                else:
                    fault_error = None
                signed[level] = actual
                reports.append(dict(case=case.name,max_source_error=error,absolute_bound=bound,
                                    swapped_field_error=fault_error))
            # Use the physical nonzero reference scale even when the estimator
            # erases the signal. Report homogeneity independently of accuracy.
            odd_full = (signed[2]-signed[-2])/2
            odd_half = (signed[1]-signed[-1])/2
            scale = max(abs(flux_reference("taper",2)))
            reports.append(dict(arm=arm,ranks=ranks,max_halving_defect_over_physical_peak=
                                float(np.max(np.abs(odd_full-2*odd_half))/scale)))
    return reports


if __name__ == "__main__":
    if len(sys.argv)==3 and sys.argv[1]=="--audit-archive":
        print(json.dumps(audit_saved_campaign(Path(sys.argv[2])),indent=2,allow_nan=False))
    else:
        unittest.main()
