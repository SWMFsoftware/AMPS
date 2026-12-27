// amps_mhd_reference/ring_integrals.hpp
//
// Adaptive integrals of user-supplied smooth fields over the objects of an
// axisymmetric spherical-meridian mesh: cell volume, radial and angular
// faces, the meridian cross-section of a cell, and radial and angular edges.
// They give the "exact" cell, face and edge integrals that the library under
// test stores or approximates (proposal v3, Sections 5, 6 and 12).
//
// Integrals and measures (geometry and units as in ring_measures.hpp)
//   IntegrateCellVolume      integral of f * 2 pi r^2 sin(theta) dr dtheta    [f m^3]
//   IntegrateMeridianSection integral of f * r dr dtheta                      [f m^2]
//                            (one meridian cross-section, normal +phi_hat;
//                            with f = B_phi this is the toroidal flux F_phi)
//   IntegrateRadialFace      integral of f * 2 pi r^2 sin(theta) dtheta, r fixed      [f m^2]
//   IntegrateAngularFace     integral of f * 2 pi r sin(theta) dr, theta fixed        [f m^2]
//   IntegrateRadialEdge      integral of f dr at fixed theta, toward increasing r     [f m]
//   IntegrateAngularEdge     integral of f r dtheta at fixed r, toward increasing theta [f m]
// The face and volume integrals contain the full azimuthal factor 2 pi; the
// meridian-section and edge integrals lie in one meridian plane and do not.
//
// Orientation
//   The integrators return the integral of the scalar f against a positive
//   measure.  A flux is obtained by passing the component of the field along
//   the face normal: B_r for a radial face (normal +r_hat) and B_theta for an
//   angular face (normal +theta_hat).  A circulation is obtained by passing
//   the component along the edge direction: E_r for a radial edge (direction
//   +r_hat) and E_theta for an angular edge (direction +theta_hat).
//
// Two forms of the integrand
//   ScalarField  f(r, theta)              plain coordinates, as long double.
//   PointField   f(const MeridianPoint&)  the same point with pole-accurate
//                sin(theta), cos(theta), R and z.  Prefer it for fields given
//                in cylindrical variables or evaluated next to the south
//                pole, where theta alone cannot carry sin(theta) accurately.
//   The measure factor (including sin(theta)) is always supplied by the
//   integrator from the pole-accurate value.
//
// Zero-measure objects
//   An angular face on the axis returns exactly 0.0 (status kConverged, zero
//   evaluations); f is not called.  A radial edge on the axis is NOT a
//   zero-measure object: it has length r_plus - r_minus and f is evaluated on
//   the axis.
//
// Method, accuracy and failure behaviour: see ring_quadrature.hpp.  In short,
// a QuadratureResult whose status is not kConverged has value = NaN; invalid
// geometry or control throws ReferenceError(kInvalidInput).
//
// Where f is evaluated
//   At the Gauss-Legendre nodes inside the object and, for the boundary-gap
//   check of the error estimate, ON its sides (the limits of the r and theta
//   intervals) unless QuadratureControl::sample_limits is false.
//   * On the axis the measure of the volume and radial-face integrals
//     vanishes: there f is NOT called and the integrand is taken as 0, which
//     is its limit for every field that is bounded near the axis.  A field
//     that is only defined off the axis (for instance B from Psi/(2 pi R))
//     can therefore be integrated over a polar cap.
//   * A field that is unbounded on the axis but integrable (cot(theta)/r)
//     needs sample_limits = false; with the default it is reported as not
//     converged, never integrated wrongly.
//   * The meridian-section and edge integrals have a non-zero measure on the
//     axis: f is evaluated there and must be finite, or sample_limits must
//     be false.
//
#ifndef AMPS_MHD_REFERENCE_RING_INTEGRALS_HPP
#define AMPS_MHD_REFERENCE_RING_INTEGRALS_HPP

#include <functional>

#include "amps_mhd_reference/ring_measures.hpp"
#include "amps_mhd_reference/ring_quadrature.hpp"

namespace AMPS::MHD::Reference {

/// Scalar field of the spherical coordinates: f(r [m], theta [rad]).
using ScalarField = std::function<long double(long double r, long double theta)>;

/// Scalar field of a meridian point (r, theta, sin, cos, R, z).
using PointField = std::function<long double(const MeridianPoint& point)>;

/// Volume integral over a ring cell, measure 2 pi r^2 sin(theta) dr dtheta.
QuadratureResult IntegrateCellVolume(const RingCell& cell, const PointField& f,
                                     const QuadratureControl& control = QuadratureControl());
QuadratureResult IntegrateCellVolume(const RingCell& cell, const ScalarField& f,
                                     const QuadratureControl& control = QuadratureControl());

/// Integral over the meridian cross-section of a cell, measure r dr dtheta.
QuadratureResult IntegrateMeridianSection(const RingCell& cell, const PointField& f,
                                          const QuadratureControl& control = QuadratureControl());
QuadratureResult IntegrateMeridianSection(const RingCell& cell, const ScalarField& f,
                                          const QuadratureControl& control = QuadratureControl());

/// Area integral over a radial face, measure 2 pi r^2 sin(theta) dtheta.
QuadratureResult IntegrateRadialFace(const RadialFace& face, const PointField& f,
                                     const QuadratureControl& control = QuadratureControl());
QuadratureResult IntegrateRadialFace(const RadialFace& face, const ScalarField& f,
                                     const QuadratureControl& control = QuadratureControl());

/// Area integral over an angular face, measure 2 pi r sin(theta) dr.
/// Exactly zero, without evaluating f, when the face lies on the axis.
QuadratureResult IntegrateAngularFace(const AngularFace& face, const PointField& f,
                                      const QuadratureControl& control = QuadratureControl());
QuadratureResult IntegrateAngularFace(const AngularFace& face, const ScalarField& f,
                                      const QuadratureControl& control = QuadratureControl());

/// Line integral of f dr along a radial edge (fixed theta, increasing r).
QuadratureResult IntegrateRadialEdge(const RadialEdge& edge, const PointField& f,
                                     const QuadratureControl& control = QuadratureControl());
QuadratureResult IntegrateRadialEdge(const RadialEdge& edge, const ScalarField& f,
                                     const QuadratureControl& control = QuadratureControl());

/// Line integral of f r dtheta along an angular edge (fixed r, increasing theta).
QuadratureResult IntegrateAngularEdge(const AngularEdge& edge, const PointField& f,
                                      const QuadratureControl& control = QuadratureControl());
QuadratureResult IntegrateAngularEdge(const AngularEdge& edge, const ScalarField& f,
                                      const QuadratureControl& control = QuadratureControl());

}  // namespace AMPS::MHD::Reference

#endif  // AMPS_MHD_REFERENCE_RING_INTEGRALS_HPP
