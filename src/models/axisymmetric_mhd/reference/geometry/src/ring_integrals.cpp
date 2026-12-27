// ring_integrals.cpp -- adaptive integrals of user-supplied fields over ring
// cells, faces, meridian sections and edges (see ring_integrals.hpp).
//
// Every routine maps its domain to the unit interval or square,
//     r     = r_minus + (r_plus - r_minus) u,
//     theta : pole distances north = theta_minus + width t,
//                            south = (pi - theta_plus) + width (1 - t),
// multiplies the field by the measure density and the Jacobian of the map,
// and hands the product to the two-level adaptive engine of quadrature.cpp.

#include "amps_mhd_reference/ring_integrals.hpp"

#include <cmath>

#include "ring_core.hpp"

namespace AMPS::MHD::Reference {

namespace {

void RequireField(const PointField& f, const char* where) {
  if (!f) throw ReferenceError(ErrorKind::kInvalidInput, where, "empty field callable");
}

/// Adapts f(r, theta) to the point form.
PointField FromScalarField(const ScalarField& f, const char* where) {
  if (!f) throw ReferenceError(ErrorKind::kInvalidInput, where, "empty field callable");
  return [&f](const MeridianPoint& p) { return f(p.r, p.theta); };
}

/// One-entry cache of the trigonometric values of a colatitude node.  The
/// 2-D engine evaluates all radial nodes of a panel for one (t, tc) before it
/// moves to the next, so the two sines of a node are computed once per
/// colatitude node instead of once per integrand evaluation.
class ColatitudeNodeCache {
 public:
  explicit ColatitudeNodeCache(const detail::AngularInterval& angle) : angle_(angle) {}
  /// The point at radius r and angular parameter (t, tc).
  MeridianPoint At(long double r, long double t, long double tc) {
    if (!valid_ || t != t_ || tc != tc_) {
      unit_ = detail::PointOnInterval(1.0L, angle_, t, tc);  // unit radius: angles only
      t_ = t;
      tc_ = tc;
      valid_ = true;
    }
    MeridianPoint p = unit_;
    p.r = r;
    p.R = r * p.sin_theta;
    p.z = r * p.cos_theta;
    return p;
  }

 private:
  detail::AngularInterval angle_;
  MeridianPoint unit_;
  long double t_ = 0.0L, tc_ = 0.0L;
  bool valid_ = false;
};

/// An exactly vanishing, converged result (zero-measure object).
QuadratureResult ExactZero() {
  QuadratureResult zero;
  zero.value = 0.0L;
  zero.estimate = 0.0L;
  zero.abs_error = 0.0L;
  zero.l1 = 0.0L;
  zero.status = QuadratureStatus::kConverged;
  return zero;
}

}  // namespace

QuadratureResult IntegrateCellVolume(const RingCell& cell, const PointField& f,
                                     const QuadratureControl& control) {
  const char* where = "IntegrateCellVolume";
  RequireField(f, where);
  detail::RequireRadialInterval(cell.r_minus, cell.r_plus, where);
  const detail::AngularInterval angle =
      detail::MakeAngularInterval(cell.theta_minus, cell.theta_plus, where);
  const long double dr = cell.r_plus - cell.r_minus;
  const long double jacobian = dr * angle.width;  // d(r, theta) / d(u, t)
  ColatitudeNodeCache nodes(angle);
  const detail::UnitIntegrand2D g = [&](long double u, long double, long double t,
                                        long double tc) {
    const MeridianPoint p = nodes.At(cell.r_minus + dr * u, t, tc);
    if (p.sin_theta == 0.0L) return 0.0L;  // on the axis: zero measure, f is not called
    return f(p) * (kTwoPi * p.r * p.r * p.sin_theta) * jacobian;
  };
  return detail::AdaptiveUnitSquare(g, control, where);
}

QuadratureResult IntegrateCellVolume(const RingCell& cell, const ScalarField& f,
                                     const QuadratureControl& control) {
  return IntegrateCellVolume(cell, FromScalarField(f, "IntegrateCellVolume"), control);
}

QuadratureResult IntegrateMeridianSection(const RingCell& cell, const PointField& f,
                                          const QuadratureControl& control) {
  const char* where = "IntegrateMeridianSection";
  RequireField(f, where);
  detail::RequireRadialInterval(cell.r_minus, cell.r_plus, where);
  const detail::AngularInterval angle =
      detail::MakeAngularInterval(cell.theta_minus, cell.theta_plus, where);
  const long double dr = cell.r_plus - cell.r_minus;
  const long double jacobian = dr * angle.width;
  ColatitudeNodeCache nodes(angle);
  const detail::UnitIntegrand2D g = [&](long double u, long double, long double t,
                                        long double tc) {
    const MeridianPoint p = nodes.At(cell.r_minus + dr * u, t, tc);
    return f(p) * p.r * jacobian;  // area element of the meridian plane: r dr dtheta
  };
  return detail::AdaptiveUnitSquare(g, control, where);
}

QuadratureResult IntegrateMeridianSection(const RingCell& cell, const ScalarField& f,
                                          const QuadratureControl& control) {
  return IntegrateMeridianSection(cell, FromScalarField(f, "IntegrateMeridianSection"), control);
}

QuadratureResult IntegrateRadialFace(const RadialFace& face, const PointField& f,
                                     const QuadratureControl& control) {
  const char* where = "IntegrateRadialFace";
  RequireField(f, where);
  detail::RequirePositiveRadius(face.r, where);
  const detail::AngularInterval angle =
      detail::MakeAngularInterval(face.theta_minus, face.theta_plus, where);
  const detail::UnitIntegrand1D g = [&](long double t, long double tc) {
    const MeridianPoint p = detail::PointOnInterval(face.r, angle, t, tc);
    if (p.sin_theta == 0.0L) return 0.0L;  // on the axis: zero measure, f is not called
    return f(p) * (kTwoPi * p.r * p.r * p.sin_theta) * angle.width;
  };
  return detail::AdaptiveUnitInterval(g, control, where);
}

QuadratureResult IntegrateRadialFace(const RadialFace& face, const ScalarField& f,
                                     const QuadratureControl& control) {
  return IntegrateRadialFace(face, FromScalarField(f, "IntegrateRadialFace"), control);
}

QuadratureResult IntegrateAngularFace(const AngularFace& face, const PointField& f,
                                      const QuadratureControl& control) {
  const char* where = "IntegrateAngularFace";
  RequireField(f, where);
  detail::RequireColatitude(face.theta, where);
  detail::RequireRadialInterval(face.r_minus, face.r_plus, where);
  if (IsOnAxis(face.theta)) return ExactZero();  // collapsed face: f is not evaluated
  const long double dr = face.r_plus - face.r_minus;
  const MeridianPoint direction = MakeMeridianPoint(1.0L, face.theta);  // sin, cos of the face
  const detail::UnitIntegrand1D g = [&](long double u, long double) {
    MeridianPoint p = direction;
    p.r = face.r_minus + dr * u;
    p.R = p.r * p.sin_theta;
    p.z = p.r * p.cos_theta;
    return f(p) * (kTwoPi * p.r * p.sin_theta) * dr;
  };
  return detail::AdaptiveUnitInterval(g, control, where);
}

QuadratureResult IntegrateAngularFace(const AngularFace& face, const ScalarField& f,
                                      const QuadratureControl& control) {
  return IntegrateAngularFace(face, FromScalarField(f, "IntegrateAngularFace"), control);
}

QuadratureResult IntegrateRadialEdge(const RadialEdge& edge, const PointField& f,
                                     const QuadratureControl& control) {
  const char* where = "IntegrateRadialEdge";
  RequireField(f, where);
  detail::RequireColatitude(edge.theta, where);
  detail::RequireRadialInterval(edge.r_minus, edge.r_plus, where);
  const long double dr = edge.r_plus - edge.r_minus;
  const MeridianPoint direction = MakeMeridianPoint(1.0L, edge.theta);
  const detail::UnitIntegrand1D g = [&](long double u, long double) {
    MeridianPoint p = direction;
    p.r = edge.r_minus + dr * u;
    p.R = p.r * p.sin_theta;
    p.z = p.r * p.cos_theta;
    return f(p) * dr;  // line element dr
  };
  return detail::AdaptiveUnitInterval(g, control, where);
}

QuadratureResult IntegrateRadialEdge(const RadialEdge& edge, const ScalarField& f,
                                     const QuadratureControl& control) {
  return IntegrateRadialEdge(edge, FromScalarField(f, "IntegrateRadialEdge"), control);
}

QuadratureResult IntegrateAngularEdge(const AngularEdge& edge, const PointField& f,
                                      const QuadratureControl& control) {
  const char* where = "IntegrateAngularEdge";
  RequireField(f, where);
  detail::RequirePositiveRadius(edge.r, where);
  const detail::AngularInterval angle =
      detail::MakeAngularInterval(edge.theta_minus, edge.theta_plus, where);
  const detail::UnitIntegrand1D g = [&](long double t, long double tc) {
    const MeridianPoint p = detail::PointOnInterval(edge.r, angle, t, tc);
    return f(p) * p.r * angle.width;  // line element r dtheta
  };
  return detail::AdaptiveUnitInterval(g, control, where);
}

QuadratureResult IntegrateAngularEdge(const AngularEdge& edge, const ScalarField& f,
                                      const QuadratureControl& control) {
  return IntegrateAngularEdge(edge, FromScalarField(f, "IntegrateAngularEdge"), control);
}

}  // namespace AMPS::MHD::Reference
