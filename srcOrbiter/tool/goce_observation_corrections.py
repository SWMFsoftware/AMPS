"""Native-epoch GOCE accelerometry corrections and joint covariance operators.

These operators take separately qualified inputs. None of their arguments
estimates a GOCE bias, non-drag acceleration or uncertainty from AMPS residuals.
"""

from __future__ import annotations

from dataclasses import dataclass
from decimal import Decimal
import hashlib
from pathlib import Path

import numpy as np

# Axis x pair for every CCD, bias and kinematic term matrix. Both estimators
# use the same Y(2,5) and Z(3,6), so their projections are correlated.
X_COLUMNS = (0, 2)
TERMS = {
    "rotation_and_lever_arm": (3, 3),
    "direct_solar_pressure": (3,),
    "earth_albedo": (3,),
    "earth_infrared": (3,),
    "thermal_recoil": (3,),
    "propulsion": (3,),
}


@dataclass(frozen=True)
class Evidence:
    path: Path
    sha256: str
    reference: str

    def verify(self):
        if not self.reference.strip() or len(self.sha256) != 64:
            raise ValueError("Evidence needs a source SHA-256 and exact reference")
        digest = hashlib.sha256()
        with self.path.open("rb") as stream:
            for block in iter(lambda: stream.read(1024 * 1024), b""):
                digest.update(block)
        if digest.hexdigest() != self.sha256:
            raise ValueError(f"Evidence hash mismatch for {self.path}")


@dataclass(frozen=True)
class SignedTerm:
    value_m_s2: np.ndarray
    evidence: Evidence
    # 'removed_in_source' and 'inapplicable' require documentary evidence
    # and an explicit zero residual; either case suppresses another subtraction.
    disposition: str


@dataclass(frozen=True)
class QualifiedEpoch:
    gps: Decimal
    evidence: Evidence
    mode: str
    baseline: str
    quality_pass: bool
    bias_axis_pair_grf_m_s2: np.ndarray
    inverse_response_grf_by_pair: np.ndarray
    terms: dict[str, SignedTerm]


def finite(value, shape, label):
    array = np.asarray(value, dtype=float)
    if array.shape != shape or not np.all(np.isfinite(array)):
        raise ValueError(f"Expected finite {label} with shape {shape}")
    return array


def select_estimators(axis_pair):
    return np.array([[axis_pair[0, x], axis_pair[1, 1], axis_pair[2, 2]] for x in X_COLUMNS])


def reduce_native(gps, ccd_axis_pair_grf_m_s2, along_grf, qualified=None):
    """Project the measured and, if supplied, fully reduced signed acceleration.

    The source equation for each pair is CCD = response @ physical + bias.
    The residual lever-arm term is in calibrated GRF at the pair measurement
    points. The other terms are signed GRF accelerations at the center of mass.
    Inputs must match this exact native GPS epoch and source baseline.
    """
    ccd = finite(ccd_axis_pair_grf_m_s2, (3, 3), "CCD acceleration")
    along = finite(along_grf, (3,), "GRF along-track unit vector")
    if not np.isclose(np.linalg.norm(along), 1, atol=1e-12, rtol=0):
        raise ValueError("Expected unit flight direction")
    result = {"raw_signed_along_m_s2": select_estimators(ccd) @ along,
              "drag_signed_along_m_s2": None, "drag_reduction": "SKIPPED"}
    if qualified is None:
        return result
    if (qualified.gps != gps or qualified.mode != "acquisition"
            or qualified.baseline != "0001" or qualified.quality_pass is not True):
        raise ValueError("Qualified package does not match the native epoch, mode, baseline or quality")
    qualified.evidence.verify()
    if qualified.terms.keys() != TERMS.keys():
        raise ValueError("Expected an explicit disposition for every force/kinematic term")
    bias = finite(qualified.bias_axis_pair_grf_m_s2, (3, 3), "CCD bias")
    inverse_response = finite(qualified.inverse_response_grf_by_pair, (3, 3, 3), "inverse response")
    if np.any(np.linalg.matrix_rank(inverse_response) != 3):
        raise ValueError("Singular inverse response")
    used_terms = {}
    for name, shape in TERMS.items():
        term = qualified.terms[name]
        term.evidence.verify()
        vector = finite(term.value_m_s2, shape, name)
        if term.disposition not in ("subtract", "removed_in_source", "inapplicable"):
            raise ValueError(f"Unresolved term disposition for {name}")
        if term.disposition != "subtract" and np.any(vector != 0):
            raise ValueError(f"Nonzero residual for {name} with disposition {term.disposition}")
        used_terms[name] = vector

    calibrated = np.einsum("pij,jp->ip", inverse_response, ccd - bias)
    at_com = select_estimators(calibrated - used_terms["rotation_and_lever_arm"])
    non_drag = sum(used_terms[name] for name in TERMS if name != "rotation_and_lever_arm")
    return {**result, "drag_reduction": "PASS", "calibrated_grf_m_s2": select_estimators(calibrated),
            "center_of_mass_grf_m_s2": at_com, "non_drag_grf_m_s2": non_drag,
            "drag_signed_along_m_s2": (at_com - non_drag) @ along}


def propagate_covariance(jacobian, covariance):
    """Return J C J^T. Supply full cross-pair, cross-source and time covariance."""
    derivative = np.asarray(jacobian, dtype=float)
    if derivative.ndim != 2 or not derivative.size or not np.all(np.isfinite(derivative)):
        raise ValueError("Expected a finite, nonempty response Jacobian")
    count = derivative.shape[1]
    covariance = finite(covariance, (count, count), "covariance")
    if np.any(np.diag(covariance) < 0):
        raise ValueError("Negative input variance")
    # Work in correlation units to test positivity without losing a
    # small-variance channel beside a large-variance channel in mixed SI units.
    sigma = np.sqrt(np.diag(covariance))
    zero = sigma == 0
    if np.any(covariance[zero] != 0) or np.any(covariance[:, zero] != 0):
        raise ValueError("Zero variance cannot have nonzero covariance")
    active = ~zero
    correlation = covariance[np.ix_(active, active)] / sigma[active, None] / sigma[active]
    if not np.allclose(correlation, correlation.T, rtol=0, atol=1e-12):
        raise ValueError("Nonsymmetric input covariance")
    if correlation.size and np.min(np.linalg.eigvalsh(correlation)) < -1e-12:
        raise ValueError("Input covariance must be positive semidefinite")
    output = derivative @ covariance @ derivative.T
    if not np.all(np.isfinite(output)):
        raise ValueError("Nonfinite propagated covariance")
    return (output + output.T) / 2


def residual_covariance(model_jacobian, observation_jacobian, covariance):
    """Use a shared input ordering and a single joint covariance matrix.

    Jacobian rows are matched signed accelerations in SI, for individual
    epochs or for predeclared aggregates. Columns carry the joint input
    variables, including any model and observation sensitivities in common.
    """
    model = np.asarray(model_jacobian, dtype=float)
    observed = finite(observation_jacobian, model.shape, "observation Jacobian")
    return propagate_covariance(model - observed, covariance)
