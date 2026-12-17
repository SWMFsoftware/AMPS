"""One-sided readback of a radial, parallel-field piston shock in SI units."""

import math
from dataclasses import dataclass


# Windows are counted outwards from the artificial viscosity zone on
# each side. Use both grids of samples, without picking the closest RH
# result. Changes between windows measure extraction sensitivity.
STENCILS = {"near": (0, 4), "separated": (1, 6)}


class UnsupportedShock(ValueError):
    """The resolved cells cannot support the requested one-sided readback."""


@dataclass(frozen=True)
class State:
    density: float
    pressure: float
    velocity: float
    radial_field: float


def intercept(points):
    """Estimate the limit at x=0 with a free slope and report fit scatter."""
    # x is the signed dimensionless radial offset. Rescale to the
    # stencil extent before projecting, keeping the solve well conditioned
    # across resolutions. Samples are correlated, so scatter is descriptive.
    extent = max(abs(x) for x, _ in points)
    xx = [x/extent for x, _ in points]
    yy = [y for _, y in points]
    xbar = math.fsum(xx)/len(xx)
    ybar = math.fsum(yy)/len(yy)
    slope = math.fsum((x-xbar)*(y-ybar) for x, y in zip(xx, yy))
    slope /= math.fsum((x-xbar)**2 for x in xx)
    value = ybar - slope*xbar
    scatter = max(abs(y-(value+slope*x)) for x, y in zip(xx, yy))
    return value, scatter


def local_limits(profile, radius, stencil):
    """Fit upstream and downstream primitive limits at the same Q centroid."""
    if not (math.isfinite(radius) and radius > 0):
        raise UnsupportedShock("missing positive shock radius")
    zone = [i for i, row in enumerate(profile) if row["region"] == "compression"]
    if not zone or len(zone) != zone[-1]-zone[0]+1:
        raise UnsupportedShock("compression zone is absent or noncontiguous")
    if not (float(profile[zone[0]]["left_face_m"]) < radius
            < float(profile[zone[-1]]["right_face_m"])):
        raise UnsupportedShock("shock radius lies outside the selected zone")
    gap, width = STENCILS[stencil]
    downstream = zone[0]-gap-width
    upstream = zone[-1]+1+gap
    if downstream < 0 or upstream+width > len(profile):
        raise UnsupportedShock("one-sided fit would touch a radial boundary")

    def fit(rows, side):
        series = [[], [], [], []]
        for row in rows:
            left, right, center = (float(row[field]) for field in
                                   ("left_face_m", "right_face_m", "center_m"))
            mid = (left + right)/2
            if row["region"] != side or not (0 < left < center < right):
                raise UnsupportedShock("stencil leaves its one-sided material region")
            # Divide rho and p by the exact volume average of (R_sh/r)^2
            # in a spherical shell, with dV proportional to r^2 dr. A
            # linear perturbation after dividing has its shell mean at
            # the radial midpoint. The radial field is already a point
            # sample at the solver's volume centroid, not a shell mean.
            mean_scale = 3*radius**2/(left*left+left*right+right*right)
            midpoint_offset = (mid-radius)/radius
            series[0].append((midpoint_offset, float(row["rho_kg_m3"])/mean_scale))
            series[1].append((midpoint_offset, float(row["pressure_pa"])/mean_scale))
            series[2].append((midpoint_offset, float(row["velocity_m_s"])))
            series[3].append(((center-radius)/radius, float(row["br_t"])*(center/radius)**2))
        for points in series:
            if (len({x for x, _ in points}) != len(points) or
                    not all(math.isfinite(y) for _, y in points)):
                raise UnsupportedShock("invalid or repeated stencil samples")
        values, scatter = zip(*(intercept(points) for points in series))
        if not (values[0] > 0 and values[1] > 0):
            raise UnsupportedShock("one-sided fit yields negative density or pressure")
        return State(*values), scatter

    return (fit(profile[upstream:upstream+width], "ahead"),
            fit(profile[downstream:downstream+width], "interior"))


def centroid_speed(timeline, index, cadence):
    """Differentiate three centroid positions without using plasma states."""
    if index < 1 or len(timeline) < 3:
        raise UnsupportedShock("no adjacent centroid cuts")
    start = min(index-1, len(timeline)-3)
    rows = timeline[start:start+3]
    if not all(row["detected_shock_m"] and int(row["zone_count"]) == 1 for row in rows):
        raise UnsupportedShock("adjacent cuts do not track a single compression")
    t = [float(row["epoch_s"]) for row in rows]
    if any(not 0 < b-a <= cadence for a, b in zip(t, t[1:])):
        raise UnsupportedShock("centroid speed would bridge a gap")
    r = [float(row["detected_shock_m"]) for row in rows]
    a, b = t[1]-t[0], t[2]-t[1]
    left, right = (r[1]-r[0])/a, (r[2]-r[1])/b
    # Newton quadratic interpolation on the nonuniform cuts. A final
    # derivative uses three past cuts, and the two raw secants expose the
    # slope sensitivity of the moving artificial-viscosity centroid.
    at = float(timeline[index]["epoch_s"])-t[0]
    speed = left+(right-left)/(a+b)*(2*at-a)
    return speed, left, right


def balance(up, down, speed, gamma, permeability):
    """Compare local states to parallel-field gas jumps in the shock frame."""
    w1, w2 = speed-up.velocity, speed-down.velocity
    mass1, mass2 = up.density*w1, down.density*w2
    mom1, mom2 = up.pressure+mass1*w1, down.pressure+mass2*w2
    # The radial field is normal to the shock. Its equal normal magnetic
    # stress cancels across the jump, and it contributes no Poynting flux
    # for parallel flow. Report a separate B_n continuity residual.
    h1 = gamma/(gamma-1)*up.pressure/up.density+w1*w1/2
    h2 = gamma/(gamma-1)*down.pressure/down.density+w2*w2/2
    sonic1 = math.sqrt(gamma*up.pressure/up.density)
    sonic2 = math.sqrt(gamma*down.pressure/down.density)
    va1 = abs(up.radial_field)/math.sqrt(permeability*up.density)
    va2 = abs(down.radial_field)/math.sqrt(permeability*down.density)
    m2 = (w1/sonic1)**2
    gas_compression = (gamma+1)*m2/((gamma-1)*m2+2) if w1 > sonic1 else None
    compression = down.density/up.density
    # Use positive inward shock-frame inflow and downstream characteristic
    # ordering as prerequisites. Report the measured residuals even for
    # a failed characteristic screen. No analytical state replaces a fit.
    return {
        "compression": compression,
        "ideal_gas_compression": gas_compression,
        "below_ideal_strong_shock_limit": 1 < compression <= (gamma+1)/(gamma-1),
        "parallel_fast_characteristics": w1 > max(sonic1, va1) and va2 < w2 < max(sonic2, va2),
        "mass_flux_relative_jump": signed_difference(mass1, mass2),
        "normal_momentum_flux_relative_jump": signed_difference(mom1, mom2),
        "energy_flux_relative_jump": signed_difference(mass1*h1, mass2*h2),
        "normal_field_relative_jump": signed_difference(up.radial_field, down.radial_field),
        "mass_implied_speed_m_s": ((down.density*down.velocity-up.density*up.velocity) /
                                  (down.density-up.density) if compression > 1 else None),
    }


def signed_difference(before, after):
    """Use the larger absolute operand, with an exact zero for two zeros."""
    return (after-before)/max(abs(before), abs(after)) if before or after else 0.0
