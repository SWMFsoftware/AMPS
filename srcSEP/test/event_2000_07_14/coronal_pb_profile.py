"""Fit a radial density profile to externally calibrated visible-light pB."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.special import roots_legendre


SIGMA_THOMSON_M2 = 6.6524587e-29  # Total Thomson cross section.
SOLAR_RADIUS_M = 695700000.0  # IAU nominal physical radius.


class PolarizedBrightness:
    """Finite-disk Thomson response for a locally spherical radial profile."""

    def __init__(self, projected_radius_rsun, limb_darkening, order=64):
        impact = np.asarray(projected_radius_rsun, dtype=float)
        if impact.ndim != 1 or not np.all(np.isfinite(impact) & (impact > 1)):
            raise ValueError("impact parameters must be finite and outside the solar disk")
        if not 0 <= limb_darkening <= 1:
            raise ValueError("linear limb-darkening coefficient must lie in [0, 1]")
        nodes, weights = roots_legendre(order)
        # s = b tan(theta) on the positive half of the ray. This maps even
        # LOS support to a finite interval. The Jacobian cancels b²/r² from
        # the polarization projection, leaving one factor of b in metres.
        theta = (nodes + 1) * (np.pi / 4)
        self.radius_rsun = impact[:, None] / np.cos(theta)
        sin_squared = self.radius_rsun**-2
        cos_edge = np.sqrt(1 - sin_squared)
        uniform = cos_edge * sin_squared
        # Compute the limb-weighted solar disk quadrupole in surface mu.
        # Evaluating its positive-radius integral avoids cancellation of
        # the logarithmic van de Hulst expression at large r.
        mu = (nodes + 1) / 2
        cosine = np.sqrt(cos_edge[..., None]**2 + sin_squared[..., None] * mu**2)
        limb = sin_squared * np.sum(
            weights / 2 * mu**2 * (3 * cosine**2 - 1) / cosine, axis=-1)
        disk = (1 - limb_darkening) * uniform + limb_darkening * limb
        # The difference of two linear Thomson cross sections contributes
        # 3 sigma_T / (16 pi). Integrating disk azimuth and both half-rays
        # gives 3 sigma_T / 8. Disk-mean radiance is (1-u/3) times its
        # central value. With n in m^-3 the returned pB/MSB is dimensionless.
        self.weight_m3 = (3 * SIGMA_THOMSON_M2 / 8 / (1 - limb_darkening / 3)
                          * SOLAR_RADIUS_M * impact[:, None]
                          * (np.pi / 4) * weights * disk)

    def power_law(self, exponent, reference_rsun):
        """Return pB/MSB per unit density in m^-3 at the reference radius."""
        return np.sum(self.weight_m3 * (self.radius_rsun / reference_rsun)**-exponent, axis=1)


def fit_profile(radius_rsun, pb_msb, limb_darkening, order=64):
    """Fit a one-power density law within the supplied radial support.

    Equal log-residual weights define this diagnostic fit. A model fit is
    not a measurement of the density uncertainty. Report its separate
    residuals so a bad power-law approximation is visible.
    """
    radius = np.asarray(radius_rsun, dtype=float)
    brightness = np.asarray(pb_msb, dtype=float)
    if (radius.size < 4 or radius.shape != brightness.shape
            or not np.all(np.diff(radius) > 0)
            or not np.all(np.isfinite(brightness) & (brightness > 0))):
        raise ValueError("require at least four increasing radii and positive calibrated values")
    reference = np.exp(np.mean(np.log(radius)))
    operator = PolarizedBrightness(radius, limb_darkening, order)
    log_observed = np.log(brightness)

    def fit_for_exponent(exponent):
        response = np.log(operator.power_law(exponent, reference))
        scale = np.mean(log_observed - response)
        return scale, scale + response - log_observed

    # An imposed decaying profile makes the two-sided LOS integral
    # convergent. Report a fit at an end of the search range explicitly.
    bounds = (0.0, 32.0)
    outcome = minimize_scalar(lambda q: np.mean(fit_for_exponent(q)[1]**2),
                              bounds=bounds, method="bounded", options={"xatol": 1e-10})
    if not outcome.success:
        raise ValueError("density exponent fit failed")
    scale, residual = fit_for_exponent(outcome.x)
    return dict(reference_radius_rsun=float(reference), density_at_reference_m3=float(np.exp(scale)),
                exponent=float(outcome.x), exponent_at_bound=bool(min(outcome.x, 32-outcome.x) < 1e-5),
                radial_range_rsun=[float(radius[0]), float(radius[-1])], sample_count=int(radius.size),
                rms_log_residual=float(np.sqrt(np.mean(residual**2))),
                max_abs_log_residual=float(np.max(np.abs(residual))))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="CSV with header radius_rsun,pb_msb")
    parser.add_argument("--limb-darkening", type=float, required=True)
    parser.add_argument("--provenance", required=True, help="Identity of calibrated pB product and radial selection")
    args = parser.parse_args()
    # Accept only an explicitly unit-labeled radial extract. Detector DN,
    # percent polarization and total brightness require upstream reduction.
    values = np.genfromtxt(args.source, names=True, delimiter=",", ndmin=1)
    if values.dtype.names != ("radius_rsun", "pb_msb"):
        parser.error("expected exactly radius_rsun,pb_msb columns")
    result = fit_profile(values["radius_rsun"], values["pb_msb"], args.limb_darkening)
    result.update(source_sha256=hashlib.sha256(args.source.read_bytes()).hexdigest(),
                  provenance=args.provenance, limb_darkening=args.limb_darkening,
                  scope="Locally spherical diagnostic. Uses the fitted power law over the entire LOS.")
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
