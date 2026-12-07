"""Independent outgoing wall-velocity distributions in units of sqrt(2 k Tw/m)."""
from dataclasses import dataclass
import math

import numpy as np
from scipy import integrate, optimize, special, stats


@dataclass
class Kernel:
    mean: np.ndarray
    second: np.ndarray
    cdf: tuple
    quantile: tuple
    speed2: float = None
    atom: np.ndarray = None
    diffuse_fraction: float = None


def independent(normal, tangent, transverse):
    distributions = (normal, tangent, transverse)
    return Kernel(np.array([v.mean() for v in distributions]),
                  np.array([v.moment(2) for v in distributions]),
                  tuple(v.cdf for v in distributions), tuple(v.ppf for v in distributions))


def diffuse():
    return independent(stats.rayleigh(scale=math.sqrt(0.5)),
                       stats.norm(scale=math.sqrt(0.5)), stats.norm(scale=math.sqrt(0.5)))


def nocilla_integrals(drift):
    # Scale out the exponent at x=0 for an inward drift. The scaling cancels in
    # every normalized moment and CDF and keeps the quadrature well conditioned.
    shift = min(0.0, drift)
    high = max(drift, 0.0) + 13.0

    def density(x):
        return x * math.exp(-x*x + 2*drift*x - (drift*drift if shift == 0 else 0))

    normalization = integrate.quad(density, 0, high, epsabs=1e-12)[0]
    mean = integrate.quad(lambda x: x*density(x), 0, high, epsabs=1e-12)[0] / normalization
    second = integrate.quad(lambda x: x*x*density(x), 0, high, epsabs=1e-12)[0] / normalization

    def cdf(x):
        if x <= 0:
            return 0.0
        if x >= high:
            return 1.0
        return integrate.quad(density, 0, x, epsabs=1e-12)[0] / normalization

    return mean, second, high, cdf


def nocilla(incident, a, p):
    if "normal_momentum_accommodation" in p:
        w, t = abs(incident[0]), incident[1]
        sn, st, epsilon = (p[key] for key in ("normal_momentum_accommodation",
                                              "tangential_momentum_accommodation",
                                              "energy_accommodation"))
        normal_mean = (1-sn)*w + sn*math.sqrt(math.pi)/2
        shear_mean = (1-st)*t
        energy = (1-epsilon)*np.dot(incident, incident) + 2*epsilon
        ratio = (energy-shear_mean**2)/normal_mean**2

        def constraint(drift):
            m1, m2, _, _ = nocilla_integrals(drift)
            return (m2+1)/m1**2-ratio

        drift = optimize.brentq(constraint, -32.0, 64.0, xtol=1e-12)
        normal_scale = normal_mean/nocilla_integrals(drift)[0]
    else:
        normal_scale = math.sqrt(p["temperature_k"]/p["wall_temperature_k"])
        tilt = math.radians(p["drift_angle_deg"])
        drift = p["drift_speed_m_s"]*math.cos(tilt)/(a*normal_scale)
        shear_mean = p["drift_speed_m_s"]*math.sin(tilt)/a

    m1, m2, high, cdf = nocilla_integrals(drift)
    sigma = normal_scale/math.sqrt(2)
    normal = lambda x: cdf(x/normal_scale)
    normal_quantile = lambda p: normal_scale*optimize.brentq(lambda q: cdf(q)-p, 0, high)
    if incident[1] == 0.0 and shear_mean != 0.0:
        # At normal incidence the drift azimuth is uniform. Average the
        # conditional Gaussian over that azimuth for either tangent component.
        nodes, weights = special.roots_legendre(48)
        locations = shear_mean*np.cos(0.5*math.pi*(nodes+1))

        def tangent_cdf(x):
            return 0.5*np.dot(weights, special.ndtr((x-locations)/sigma))

        bound = abs(shear_mean)+12*sigma
        def tangent_quantile(p):
            return optimize.brentq(lambda x: tangent_cdf(x)-p, -bound, bound)

        variance = shear_mean**2/2+sigma**2
        return Kernel(np.array([normal_scale*m1, 0.0, 0.0]),
                      np.array([normal_scale**2*m2, variance, variance]),
                      (normal, tangent_cdf, tangent_cdf),
                      (normal_quantile, tangent_quantile, tangent_quantile))

    tangent = stats.norm(loc=shear_mean, scale=sigma)
    transverse = stats.norm(scale=sigma)
    return Kernel(np.array([normal_scale*m1, shear_mean, 0.0]),
                  np.array([normal_scale**2*m2, shear_mean**2+sigma**2, sigma**2]),
                  (normal, tangent.cdf, transverse.cdf),
                  (normal_quantile, tangent.ppf, transverse.ppf))


def arc_length(lo, offset, radius, phase, threshold):
    """Azimuth length satisfying offset + radius*cos(azimuth-phase) <= threshold."""
    if radius < 1e-15:
        return (2*math.pi-2*lo) if offset <= threshold else 0.0
    limit = (threshold-offset)/radius
    if limit >= 1:
        return 2*math.pi-2*lo
    if limit <= -1:
        return 0.0
    theta = math.acos(limit)
    a, b = phase+theta, phase+2*math.pi-theta
    return sum(max(0.0, min(b+shift, 2*math.pi-lo)-max(a+shift, lo))
               for shift in (-2*math.pi, 0.0, 2*math.pi))


def schamberg(incident, p):
    speed = np.linalg.norm(incident)
    sin_axis = (incident[1]/speed)**p["nu"]
    cos_axis = math.sqrt(1-sin_axis**2)
    theta = math.asin(sin_axis)
    width = math.radians(p["beam_half_angle_deg"])
    alpha = p["energy_accommodation"]
    reemit_speed = math.sqrt((1-alpha)*speed**2 + 2*alpha)
    axis = np.array([cos_axis, sin_axis, 0.0])
    meridional = np.array([-sin_axis, cos_axis, 0.0])
    perpendicular = np.array([0.0, 0.0, 1.0])
    grazing = math.pi/2-theta

    def bounds(beta):
        if beta <= grazing or sin_axis == 0:
            return 0.0, 2*math.pi
        lo = math.acos(min(1.0, cos_axis/(sin_axis*math.tan(beta))))
        return lo, 2*math.pi-2*lo

    def beam(beta):
        # Density per solid angle, with sin(beta) from the angular measure.
        return math.cos(math.pi*beta/(2*width))*math.sin(beta)

    def integral(fn, breaks=()):
        points = sorted(set(p for p in (*breaks, grazing) if 0 < p < width))
        return integrate.quad(fn, 0, width, points=points, epsabs=1e-8, limit=180)[0]

    normalization = integral(lambda beta: beam(beta)*bounds(beta)[1])
    means, seconds, cdfs, quantiles = [], [], [], []
    for axis_coefficient, mc, bc in zip(axis, meridional, perpendicular):
        def integrands(beta):
            lo, length = bounds(beta)
            A, B, C = (value*reemit_speed for value in
                       (axis_coefficient*math.cos(beta), mc*math.sin(beta), bc*math.sin(beta)))
            cos1 = -2*math.sin(lo)
            cos2 = length/2 - math.sin(2*lo)/2
            return (beam(beta)*(A*length+B*cos1),
                    beam(beta)*(A*A*length+2*A*B*cos1+B*B*cos2+C*C*(length-cos2)))

        means.append(integral(lambda beta: integrands(beta)[0])/normalization)
        seconds.append(integral(lambda beta: integrands(beta)[1])/normalization)

        def cdf(x, ac=axis_coefficient, pc=mc, qc=bc):
            if x <= -reemit_speed:
                return 0.0
            if x >= reemit_speed:
                return 1.0
            phase = math.atan2(qc, pc)
            def term(beta):
                lo, _ = bounds(beta)
                offset = reemit_speed*ac*math.cos(beta)
                radius = reemit_speed*math.hypot(pc, qc)*math.sin(beta)
                return beam(beta)*arc_length(lo, offset, radius, phase, x)

            polar = math.acos(x/reemit_speed)
            axis_angle = math.acos(ac)
            return integral(term, (abs(polar-axis_angle), polar+axis_angle,
                                   2*math.pi-polar-axis_angle))/normalization

        cdfs.append(cdf)
        quantiles.append(lambda probability, fn=cdf: optimize.brentq(
            lambda q: fn(q)-probability, -reemit_speed, reemit_speed, xtol=1e-8))
    return Kernel(np.array(means), np.array(seconds), tuple(cdfs), tuple(quantiles),
                  speed2=reemit_speed**2)


def theory(model, incident, a, parameters):
    p = parameters["par"]
    if model == "adsorption":
        return Kernel(np.zeros(3), np.zeros(3), (), ())
    if model in ("specular", "maxwell"):
        mirror = incident*np.array([-1.0, 1.0, 1.0])
        if model == "specular":
            return Kernel(mirror, mirror**2, (), (), atom=mirror)
        alpha = p["accommodation"]
        diff = diffuse()
        return Kernel((1-alpha)*mirror + alpha*diff.mean, (1-alpha)*mirror**2+alpha*diff.second,
                      tuple(lambda x, f=f, a=atom: alpha*f(x)+(1-alpha)*(np.asarray(x)>=a)
                            for f, atom in zip(diff.cdf, mirror)), (), atom=mirror, diffuse_fraction=alpha)
    if model == "diffuse":
        return diffuse()
    if model in ("cll", "quasi_specular_cll"):
        an, st = p["normal_energy_accommodation"], p["tangential_momentum_accommodation"]
        sig_n = math.sqrt(an/2)
        sig_t = math.sqrt(st*(2-st)/2)
        shape = math.sqrt(1-an)*abs(incident[0])/sig_n
        normals = (stats.norm(loc=(1-st)*x, scale=sig_t) for x in incident[1:])
        kernel = independent(stats.rice(shape, scale=sig_n), *normals)
        half_shape2 = shape**2 / 4
        kernel.mean[0] = sig_n*math.sqrt(math.pi/2)*(
            (1+2*half_shape2)*special.i0e(half_shape2)+2*half_shape2*special.i1e(half_shape2))
        kernel.second[0] = (1-an)*incident[0]**2+an
        return kernel
    if model == "nocilla":
        return nocilla(incident, a, dict(p, wall_temperature_k=parameters["wall_temperature"]))
    if model == "schamberg":
        return schamberg(incident, p)
    if model == "dria":
        # DRIA (studies/spacecraft_drag/notes/DRIA_DEFINITION.md, convention of the Moe/Sentman closed forms): a single-
        # speed molecule is re-emitted diffusely at T_r = (1-alpha) m|v|^2/(3k) + alpha Tw. In units of a = sqrt(2kTw/m),
        # m|v|^2/(3k Tw) = (2/3)|v/a|^2, so T_r/Tw = (1-alpha)(2/3)|w|^2 + alpha and every outgoing velocity component of
        # the diffuse kernel scales by sqrt(T_r/Tw).
        alpha = p["energy_accommodation"]
        scale = math.sqrt((1-alpha)*2.0/3.0*float(np.dot(incident, incident)) + alpha)
        return independent(stats.rayleigh(scale=scale*math.sqrt(0.5)),
                           stats.norm(scale=scale*math.sqrt(0.5)), stats.norm(scale=scale*math.sqrt(0.5)))
    raise ValueError(f"no independent reference for model {model}")
