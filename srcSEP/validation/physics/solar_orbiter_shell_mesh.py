"""Positive, wall-fitted quadrature for the controlled two-frame slab ONLY."""
import math

import numpy as np
from scipy.optimize import brentq
from scipy.special import roots_legendre

from solar_orbiter_qualification import controlled_deck


def wall_quadrature(speed_order, pitch_order, spacing, epsilon=.2, beta=0., prepared=1,
                    conditional_speed=False):
    """Represent the continuous prepared shell once in the plasma host measure.

    At a reflecting resonance wall the native state represents the accessible
    half dual cell. Assign that cell's integrated initial count to a wall node
    on its own firing orbit. Integrate the complement on ordinary interior
    nodes. The wall/gap boundary is sharp: the gap side contributes no mass
    to the wall. Intersect BOTH frames' partitions before integrating, so
    number cannot be duplicated. The original physical shell is unchanged.

    This routine specializes to the controlled slab preparations for which
    k_min is unreachable and the only internal reflecting ends are at k_max.
    It constructs initial quadrature particles, never relocates existing PIC
    particles after scattering. Refuse a shell whose two half cells overlap.
    """
    if (speed_order < 2 or pitch_order < 2 or not 1e-4 <= spacing <= 1 or
            prepared not in (-1, 1) or not abs(epsilon)<=1 or beta not in (0., .3)):
        raise ValueError("invalid slab quadrature")
    deck = controlled_deck()
    c, va = deck["light_speed_m_per_s"], deck["alfven_m_per_s"]
    ga = 1/math.sqrt(1-(va/c)**2)
    m = float(deck["physical_proton"]["mass_kg"])
    qb = float(deck["physical_proton"]["charge_c"])*float(deck["cell"]["field_t"])
    volume = float(deck["cell"]["volume_m3"])
    kmin, kmax = map(float, deck["band_rad_per_m"])
    edges = 1e-8*np.exp((np.arange(129)-.5)*math.log(1e6)/127)
    wall = ga*qb/kmax
    neighbour = ga*qb/max(edges[edges<kmax])
    z, w = roots_legendre(speed_order)
    speeds = deck["speed_m_per_s"]+deck["speed_half_width_m_per_s"]*z
    # Near a speed endpoint the log of the bump can be below -180,000
    # at 1,024 nodes. In the refined speed integral we evaluate the
    # conditional generator at every speed with positive unit population,
    # and apply these logarithmic quadrature weights outside the PIC
    # kernel. This avoids feeding a rounded zero count into a physical
    # particle API and retains the analytic support at the endpoints.
    log_weights = np.log(w)+2*np.log(speeds)-1/(1-z*z)
    weights = np.exp(log_weights-np.max(log_weights))
    weights /= weights.sum()
    xs, ws = roots_legendre(pitch_order)
    rows = []
    for speed_index, (v, probability) in enumerate(zip(speeds, weights)):
        if conditional_speed:
            probability=1.
        gp = 1/math.sqrt(1-(v/c)**2)
        p = gp*m*v
        def orbit(sign, x):
            if sign == 1:
                return p, p*x
            parallel = -((2*ga**2-1)*p*x+2*ga**2*va*gp*m)
            return math.hypot(parallel, p*math.sqrt((1-x)*(1+x))), parallel

        def face(sign, side, x, middle):
            target, parallel = orbit(sign, x)
            if not wall < target < ga*qb/kmin:
                raise ValueError("shell exceeds the certified slab wall layout")
            # Native B includes the k-edge and every intermediate bin
            # interface. h is its *first* accessible pitch-link width.
            full = (min(target, neighbour)-wall)/target
            h = full/math.ceil(full/spacing)
            return (side*parallel-wall)/target-(h/2 if middle else 0.)

        bounds = [-1., 1.]
        for sign in (1,-1):
            for side in (-1,1):
                for middle in (False,True):
                    bounds.append(brentq(lambda x: face(sign,side,x,middle), -1.,1.,
                                         xtol=1e-15))
        bounds.sort()
        for left, right in zip(bounds,bounds[1:]):
            center = (left+right)/2
            halves = [(sign,side) for sign in (1,-1) for side in (-1,1)
                      if face(sign,side,center,False)>0 and face(sign,side,center,True)<0]
            if len(halves)>1:
                raise ValueError("overlapping branch wall dual cells")
            sign,side = halves[0] if halves else (1,0)
            for x, wq in zip(center+(right-left)*xs/2,ws):
                # dx*(1+eps*x)/2 is primed pitch probability; multiplying
                # by E_pl/E' converts count to a simultaneous plasma slice.
                # The nonlinear control uses the same number density as
                # the linear preparation: integral x² dx/2 = 1/3.
                count = (volume*probability*wq*(right-left)/4*
                         (1+epsilon*x+beta*x*x)/(1+beta/3)*ga*(1+va*v*x/c**2))
                target, parallel = orbit(sign,x)
                # All orbit calculations use the preparation's directed
                # axis. A mirrored preparation reverses the two physical
                # branch IDs while retaining its own pitch coordinate.
                rows.append(dict(branch=prepared*sign, primed_momentum_kg_m_s=target,
                                 pitch=side*wall/target if side else parallel/target,
                                 represented_count=count, wall_side=side,
                                 speed_index=speed_index))
    return (rows, log_weights) if conditional_speed else rows
