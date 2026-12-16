"""Size the *old* absorbing-shock approximation for the Bastille proposal.

Freeze one local planar slice. All outputs are model sensitivities, without
an observational fit, AMPS runtime verdict or pass threshold. Supply the CSV
and escape JSON from the two preceding calculations in proposal section 10.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

from scipy.integrate import quad
from scipy.special import ndtr

AU = 149597870700.0  # m
C = 299792458.0  # m/s
MP = 1.67262192369e-27  # kg
MEV = 1.602176634e-13  # J
REST = MP * C**2 / MEV
PIVOT = 0.4834  # MeV


def pc(energy):
    """Relativistic momentum times c, in MeV, for proton kinetic energy in MeV."""
    return math.sqrt(energy * (energy + 2 * REST))


def survival(d, drift, kappa, elapsed, observer):
    """Survival at t and absorbed/free *density* ratio at a specified y > 0.

    y measures metres into the upstream along the line. The generator is
    drift*d/dy + kappa*d²/dy². Integrate the drifted Gaussian less its image
    over y > 0. For these fixed arguments exp(-drift*d/kappa) is finite.
    At fixed y the image/direct ratio reduces to exp(-d*y/(kappa*t)).
    """
    sigma = math.sqrt(2 * kappa * elapsed)
    mean = d + drift * elapsed
    direct = ndtr(mean / sigma)
    image = math.exp(-drift * d / kappa) * ndtr((mean - 2 * d) / sigma)
    scale = d / (kappa * elapsed)

    # A separate integration uses the positive killed density instead of
    # subtracting integrated image masses. Standardize the free Gaussian to
    # keep the integral resolved even at large offsets. Bound the omitted
    # mass by the two free normal tails beyond 12 standard deviations.
    def density(z):
        y = mean + z * sigma
        return -math.expm1(-scale * y) * math.exp(-z*z / 2) / math.sqrt(2 * math.pi)

    integral, _ = quad(density, max(-12.0, -mean / sigma), 12.0, epsabs=1e-14,
                       epsrel=1e-13)
    return {"survival": direct - image, "survival_quadrature": integral,
            "density_ratio": -math.expm1(-scale * observer)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path)
    parser.add_argument("escape", type=Path)
    args = parser.parse_args()
    digest = hashlib.sha256(args.csv.read_bytes()).hexdigest()
    source = json.loads(args.escape.read_text())
    if source["sizing_csv_sha256"] != digest:
        raise ValueError("Escape and shock sizing must use the same plasma slice")
    with args.csv.open() as stream:
        row, = (r for r in csv.DictReader(stream)
                if float(r["normal_speed_km_s"]) == 1150 and float(r["eta_B"]) == 1
                and float(r["proton_K"]) == 200000 and float(r["escape_distance_m"]) == 1e8)

    # Use the same GSE vectors as the C++ sizing sweep. Both the normal
    # offset and the relative shock speed require the obliquity projection.
    # 0.022 AU is used as an illustrative along-line observation distance
    # only. No spacecraft trajectory or detector convolution is inferred.
    b = (8.69601479289941, 2.9890325443787, -3.6721834319526603)
    normal = (-.93, .26, .26)
    cosine = abs(sum(x*y for x, y in zip(b, normal))) / (math.hypot(*b) * math.hypot(*normal))
    u1 = 1e3 * float(row["inflow_km_s"])
    closing = u1 / cosine
    observer = 0.022 * AU
    nominal = source["cases"]["nominal"]

    # This steady truncation accounts for the particles flowing through
    # the momentum edge as well as upstream and downstream loss. Its ratio
    # is a scale for the 1% budget, never a yield limit for a transient run.
    cost = (nominal["free"]["upstream_MeV_per_seed"] + nominal["downstream_MeV_per_seed"]
            + nominal["upper_edge_flux_fraction"] * nominal["edge_MeV"])
    swept = 0.5 * MP * u1**2 / MEV
    result = {"csv_sha256": digest, "escape_sha256": hashlib.sha256(args.escape.read_bytes()).hexdigest(),
              "cosine": cosine, "closing_m_s": closing, "observer_along_m": observer,
              "steady_cost_MeV_per_seed": cost, "kinetic_MeV_per_swept_proton": swept,
              "steady_efficiency_at_one_percent": 0.01 * swept / cost, "slices": []}
    for energy in (0.1, 0.408, 0.48, PIVOT, 0.557, 1., 10., 100.):
        speed = C * pc(energy) / (energy + REST)
        mfp = 0.06892 * AU * (pc(energy) / pc(PIVOT))**(1/3)
        kappa = speed * mfp / 3
        # Freeze the drift at 1 AU. Zero is the uniform-tube control,
        # 2/AU approximates an expanding area, 3/AU also includes the
        # local derivative of the proposed kappa proportional to radius.
        # All three are local along-line hypotheses, not global solutions.
        for gradient in (0, 2, 3):
            drift = gradient * kappa / AU - closing
            for offset in (5e7, 1e8, 2e8, observer * cosine):
                d = offset / cosine
                case = {"energy_MeV": energy, "gradient_per_AU": gradient,
                        "offset_normal_m": offset, "distance_along_m": d,
                        "lambda_m": mfp, "kappa_m2_s": kappa, "drift_m_s": drift,
                        "diffusion_length_AU": kappa / closing / AU,
                        "survival_limit": -math.expm1(-drift*d/kappa) if drift > 0 else 0.0}
                for hour in (1, 3, 6):
                    case[str(hour) + "h"] = survival(d, drift, kappa, hour * 3600, observer)
                result["slices"].append(case)
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
