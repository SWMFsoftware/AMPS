"""Independent finite-box startup and steady Poisson moments for the V2/V4 slab.

All velocities and outward normals are in the stationary Cartesian mesh frame.
There is no dependence on a measured force or on the production wall sampler.
Only the slab fixture and its declared reservoir and wall inputs are shared.
"""

from functools import lru_cache
import math

import numpy as np
from scipy.special import erf, hyp1f1, i0e, i1e, ndtri, roots_legendre
from scipy.stats import qmc

import goce_drifting_slab as slab


# Two nested integration sizes for the flight-time diagnostic. Common points
# across species and faces preserve their correlations when estimating the
# numerical uncertainty of a sum. Independent scrambles supply that estimate.
SCRAMBLES = 8
POWER = 16
FIRST_SCRAMBLE_SEED = 1808610000
TRANSIENT_WINDOWS = ((174, 200), (374, 400))
ORDERS = (64, 96)
TAIL_STD = 12.0


def geometry(mesh):
    """Recover the Cartesian box, global step and the six *rectangular* panels."""
    _, areas, normals, tri = slab.read_slab()
    with mesh.open() as stream:
        stream.readline()
        nodes = int(stream.readline().split("N=")[1].split(",")[0])
        vertices = np.loadtxt(stream, max_rows=nodes)
    low, high = vertices.min(0), vertices.max(0)
    # Orbiter.cpp uses 0.5 body widths of padding at each end. Exact metre
    # corners for this fixture are representable at the grid's print precision.
    extent = np.ptp(tri, axis=(0, 1))
    if not (np.allclose(low, tri.min((0, 1)) - extent/2, rtol=0, atol=1e-13)
            and np.allclose(high, tri.max((0, 1)) + extent/2, rtol=0, atol=1e-13)):
        raise ValueError("Unexpected slab reservoir limits")
    # Native finest cells span 1/24 of each Cartesian length. Check that
    # spacing in the recorded nodes and also check the step echoed by AMPS.
    smallest = [np.min(np.diff(np.unique(axis))) for axis in vertices.T]
    if not np.allclose(smallest, (high-low)/24, rtol=0, atol=1.01e-6):
        raise ValueError("Unexpected slab cell spacing")
    dt = 0.3 * np.linalg.norm((high-low)/24) / 8000.0
    panels = []
    for i in range(0, len(tri), 2):
        # The two axes point from a shared diagonal endpoint to the other
        # two corners, independent of either triangle's vertex numbering.
        a, b = [set(map(tuple, face)) for face in tri[i:i+2]]
        if len(a & b) != 2 or not np.allclose(normals[i], normals[i+1], atol=1e-13, rtol=0):
            raise ValueError("Expected paired, coplanar triangles")
        origin, opposite = np.array(sorted(a & b))
        u, v = np.array(sorted(a ^ b)) - origin
        area = np.linalg.norm(np.cross(u, v))
        if (not np.allclose(origin+u+v, opposite, rtol=0, atol=1e-13)
                or abs(u @ v) > 1e-13 or abs(area - sum(areas[i:i+2])) > 1e-13):
            raise ValueError("Paired slab triangles do not make a rectangle")
        panels.append((normals[i], area, origin, u, v))
    return (low, high), dt, panels


def weight_rate(box, velocity, std, reference_particles):
    """Physical molecules per simulated particle per second, W/dt.

    Sum both inward half moments for each pair of box faces as E|v_i|.
    In the constant-weight build W = dt * (box arrivals/s) / N_ref.
    The native ±10 sqrt(2)*std normal cutoff is beyond numerical precision
    in this sum. No fitted hit rate or sampled weight enters the prediction.
    """
    length = box[1]-box[0]
    arg = np.abs(velocity)/(math.sqrt(2)*std)
    absolute = np.abs(velocity)*erf(arg) + math.sqrt(2/math.pi)*std*np.exp(-arg**2)
    return slab.DENSITY * np.prod(length) * (absolute @ (1/length)) / reference_particles


@lru_cache(maxsize=None)
def rule(order):
    return roots_legendre(order)


def positive_normal_axis(mu, std, order):
    """Integrate from zero to the positive Gaussian tail in speed [m/s]."""
    z, weights = rule(order)
    lo, hi = max(mu-TAIL_STD*std, 0), mu+TAIL_STD*std
    if hi <= lo:
        return np.zeros(1), np.zeros(1)
    return (hi+lo)/2 + z*(hi-lo)/2, weights*(hi-lo)/2


def recoil(w, ut, std, tw, law, coeff, order):
    """Conditional recoil moments at prescribed inbound normal speed w.

    Return the tangent momentum fraction, emitted tangent variance per
    coordinate, mean and raw second moment of the outward normal speed b,
    and E[v_t1 b] with tangent axis 1 aligned with the in-plane drift.
    Both std and tw are one-axis thermal standard deviations [m/s].
    """
    if law == "specular":
        return 0.0, 0.0, w, w*w, ut*w
    if law == "cll":
        an = coeff["normal_energy_accommodation"]
        st = coeff["tangential_momentum_accommodation"]
        # Normal speed is the length of a displaced 2-D Gaussian. Use
        # the Kummer function for the mean, independent of the archived
        # panel calculation's modified-Bessel representation.
        shift2, variance = (1-an)*w*w, an*tw**2
        mean = (np.sqrt(shift2) if an == 0 else
                math.sqrt(math.pi/2*variance)*hyp1f1(-0.5, 1, -shift2/(2*variance)))
        return st, st*(2-st)*tw**2, mean, shift2+2*variance, ut*mean
    if law == "diffuse":
        mean = math.sqrt(math.pi/2)*tw
        return 1.0, tw**2, mean, 2*tw**2, ut*mean
    if law != "dria":
        raise ValueError(f"Unsupported wall law {law}")
    # DRIA convention A depends on total incident speed. In polar tangent
    # coordinates the radial density is Rice and E[cos(theta)|r]=I1/I0.
    # Scaled Bessel functions avoid overflow. The product with I0 cancels
    # the denominator in the cross moment. Replacing E[v_t1 b] by ut E[b]
    # here would miss a real correlation of velocity and recoil.
    alpha = coeff["energy_accommodation"]
    r, dr = positive_normal_axis(ut, std, order)
    factor = dr*r/std**2 * np.exp(-0.5*((r-ut)/std)**2)
    x = r*ut/std**2
    temperature_scale = alpha*tw**2 + (1-alpha)*(w[:, None]**2+r**2)/3
    b = np.sqrt(math.pi/2*temperature_scale)
    mean = b @ (factor*i0e(x))
    cross = b @ (factor*r*i1e(x))
    tangent_variance = alpha*tw**2 + (1-alpha)*(w*w+ut**2+2*std**2)/3
    return 1.0, tangent_variance, mean, 2*tangent_variance, cross


def steady(panels, velocity, mass, law, coeff, order):
    """Physical hit rate [s^-1], force [N], drag impulse² rate [N² s].

    For a Poisson stream the variance uses the *raw* second moment. With
    L slots of model particles, multiply the last return value by W/(dt L)
    to obtain the variance of the mean drag. This includes random counts.
    """
    speed = np.linalg.norm(velocity)
    std = math.sqrt(slab.KB*slab.GAS_K/mass)
    tw = math.sqrt(slab.KB*slab.WALL_K/mass)
    hits, force, second = 0.0, np.zeros(3), 0.0
    for n, area, *_ in panels:
        mu = -(velocity @ n)
        tangent = velocity+mu*n
        ut = np.linalg.norm(tangent)
        w, dw = positive_normal_axis(mu, std, order)
        flux = (slab.DENSITY*area*dw*w/(std*math.sqrt(2*math.pi))
                * np.exp(-0.5*((w-mu)/std)**2))
        a, vout, b, b2, cross = recoil(w, ut, std, tw, law, coeff, order)
        count = flux.sum()
        hits += count
        force += mass*(a*count*tangent - n*(flux @ (w+b)))
        # The incident-minus-emitted velocity along U is the tangent
        # impulse projected by s plus the inward normal impulse by c.
        c, s = mu/speed, ut/speed
        projected_second = (c*c*(w*w+2*w*b+b2)
                            + s*s*(a*a*(ut*ut+std*std)+vout)
                            + 2*c*s*a*(w*ut+cross))
        second += mass**2*(flux @ projected_second)
    return hits, force, second


def backward_time(x, v, box):
    """Time [s] from the first reservoir boundary on x - tau*v to a hit."""
    distances = np.where(v > 0, x-box[0], box[1]-x)
    times = np.full_like(distances, np.inf, dtype=float)
    np.divide(distances, np.abs(v), out=times, where=v != 0)
    return times.min(axis=1)


def missing_fraction(transit_steps, burn, length):
    """Exact overlap of the missing time interval [0, transit) with a window."""
    return np.clip((transit_steps-burn)/length, 0.0, 1.0)


def startup(box, dt, panels, velocity, power=POWER, scrambles=SCRAMBLES):
    """Average the missing incident rate and force for the two V2 windows.

    The convex body cannot block a backwards incoming ray. Integrate the
    absent fraction only, so the steady term carries no sampling noise.
    The last dimension holds hit rate, specular force XYZ and diffuse XYZ.
    The penultimate dimension holds the half and full Sobol rules.
    """
    if power < 2 or scrambles < 2:
        raise ValueError("Need nested Sobol sizes and independent scrambles")
    shape = (scrambles, len(slab.MASS), len(TRANSIENT_WINDOWS), 2, 7)
    samples = np.zeros(shape)
    for rep in range(scrambles):
        nodes = qmc.Sobol(5, scramble=True, seed=FIRST_SCRAMBLE_SEED+rep).random_base2(power)
        thermal = ndtri(nodes[:, 2:])
        if not np.isfinite(thermal).all():
            raise ValueError("Infinite Gaussian velocity at Sobol endpoint")
        for gas, mass in enumerate(slab.MASS.values()):
            v = velocity + thermal*math.sqrt(slab.KB*slab.GAS_K/mass)
            recoil_speed = math.sqrt(math.pi*slab.KB*slab.WALL_K/(2*mass))
            for n, area, origin, u, t in panels:
                x = origin + nodes[:, :1]*u + nodes[:, 1:2]*t
                transit = backward_time(x, v, box)/dt
                inward = np.maximum(-(v @ n), 0.0)
                for k, (burn, length) in enumerate(TRANSIENT_WINDOWS):
                    flux = (slab.DENSITY*area*inward
                            * missing_fraction(transit, burn, length))
                    # Average nested prefix and full sample without ever
                    # rounding fractional flight times to integer moves.
                    for size, end in enumerate((len(v)//2, len(v))):
                        weights = flux[:end]/end
                        rate = weights.sum()
                        row = samples[rep, gas, k, size]
                        row[0] += rate
                        row[1:4] -= 2*mass*n*(weights @ inward[:end])
                        row[4:7] += mass*(weights @ v[:end] - n*rate*recoil_speed)
    return samples
