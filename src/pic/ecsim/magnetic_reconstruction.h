#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::MagneticDiffusion {
enum class Spatial { Constant, Minmod, MC };
enum class TimeTreatment { Off, Lagged, Midpoint };
struct Settings {
  TimeTreatment time=TimeTreatment::Off;
  Spatial space=Spatial::Constant;
  std::array<double,3> speedOverC{};
};

// Scalar MUSCL increments in magnetic-field units, for equal-width cells.
// A positive slope increases B along a coordinate axis. A sign change
// between the one-sided differences marks an extremum and gives zero slope.
// Inputs are already differenced field samples. Reject non-finite data even
// if a sign comparison would otherwise quietly classify it as an extremum.
inline double Slope(Spatial space,double left,double right) {
  if (!std::isfinite(left) || !std::isfinite(right))
    return std::numeric_limits<double>::quiet_NaN();
  if (space==Spatial::Constant) return 0.;
  if (space!=Spatial::Minmod && space!=Spatial::MC)
    return std::numeric_limits<double>::quiet_NaN();
  if (!((left>0 && right>0) || (left<0 && right<0))) return 0.;
  const double least=std::min(std::abs(left),std::abs(right));
  if (space==Spatial::Minmod) return std::copysign(least,left);
  // MC chooses the smallest magnitude of 2*dL, (dL+dR)/2 and 2*dR.
  // Form the mean from the smaller magnitude and half their difference
  // to avoid overflow for a large equal slope or underflow for a tiny one.
  const double mean=least+.5*(std::max(std::abs(left),std::abs(right))-least);
  return std::copysign(mean-least<=least ? mean : 2*least,left);
}

// At the common face, B_L = b_left+s_left/2 and B_R = b_right-s_right/2.
// Form the signed jump from centre differences to preserve a small signal
// on a large guide field. The caller multiplies it by a_d/(2c) and applies
// the transverse average and the Faraday curl exactly once.
inline double FaceJump(double left,double right,double slopeLeft,double slopeRight) {
  const double sum=slopeLeft+slopeRight;
  const double mean=std::isfinite(sum) ? .5*sum : .5*slopeLeft+.5*slopeRight;
  return (right-left)-mean;
}

inline const char* Validate(const Settings& s) {
  for (double fraction:s.speedOverC)
    if (!std::isfinite(fraction) || fraction<0) return "expected finite nonnegative fixed speeds a_d/c";
  if (s.space==Spatial::MC) return "MC is an offline comparison and failed front qualification";
  if (s.space!=Spatial::Constant && s.space!=Spatial::Minmod) return "unknown spatial reconstruction";
  switch (s.time) {
    case TimeTreatment::Off:
      if (s.space!=Spatial::Constant || s.speedOverC!=std::array<double,3>{})
        return "off requires constant reconstruction and zero speed";
      return nullptr;
    case TimeTreatment::Lagged: return nullptr;
    case TimeTreatment::Midpoint:
      return s.space==Spatial::Constant ? nullptr : "midpoint requires constant reconstruction";
  }
  return "unknown magnetic time treatment";
}
}
