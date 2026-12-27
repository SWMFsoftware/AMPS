// face_solver.cpp -- shared face-frame physics, the HLL fan, the built-in
// solver list and the name registry (see amps_mhd/face_solver.hpp).
//
// The exact-physics helpers are the formulas previously private to
// riemann.cpp, moved here unchanged (same operations in the same order, so
// every built-in solver produces bit-identical fluxes; the build uses
// -ffp-contract=off and no fast-math).
#include "amps_mhd/face_solver.hpp"

#include <algorithm>
#include <cmath>

#include "amps_mhd/state.hpp"
#include "solvers/builtin_solvers.hpp"

namespace AMPS::MHD {

const char* BranchName(Branch b) {
  switch (b) {
    case Branch::left_exterior: return "left_exterior";
    case Branch::hll_fan: return "hll_fan";
    case Branch::left_star: return "left_star";
    case Branch::left_double_star: return "left_double_star";
    case Branch::right_double_star: return "right_double_star";
    case Branch::right_star: return "right_star";
    case Branch::right_exterior: return "right_exterior";
    case Branch::zero_bn_left_star: return "zero_bn_left_star";
    case Branch::zero_bn_right_star: return "zero_bn_right_star";
    case Branch::unclassified: return "unclassified";
  }
  return "unknown";
}

const char* FallbackName(FallbackReason r) {
  switch (r) {
    case FallbackReason::none: return "none";
    case FallbackReason::singular_contact: return "singular_contact";
    case FallbackReason::unordered_waves: return "unordered_waves";
    case FallbackReason::nonpositive_star: return "nonpositive_star";
    case FallbackReason::nonfinite: return "nonfinite";
    case FallbackReason::pressure_mismatch: return "pressure_mismatch";
    case FallbackReason::other: return "other";
  }
  return "unknown";
}

// ---------------------------------------------------------------------------
// Exact face-frame physics
// ---------------------------------------------------------------------------
double FaceFrameTotalPressure(const FaceFrameState& s, double bn) {
  return s.p + 0.5 * (bn * bn + s.b1 * s.b1 + s.b2 * s.b2);
}

double FaceFrameEnergy(const FaceFrameState& s, double bn, double gamma) {
  return s.p / (gamma - 1.0) + 0.5 * s.rho * (s.u * s.u + s.v1 * s.v1 + s.v2 * s.v2) +
         0.5 * (bn * bn + s.b1 * s.b1 + s.b2 * s.b2);
}

FaceFrameVector FaceFrameConserved(const FaceFrameState& s, double bn, double gamma) {
  return {s.rho, s.rho * s.u, s.rho * s.v1, s.rho * s.v2, FaceFrameEnergy(s, bn, gamma), s.b1, s.b2};
}

FaceFrameVector FaceFramePhysicalFlux(const FaceFrameState& s, double bn, double gamma) {
  const double P = FaceFrameTotalPressure(s, bn);
  const double E = FaceFrameEnergy(s, bn, gamma);
  const double vb = s.u * bn + s.v1 * s.b1 + s.v2 * s.b2;
  return {s.rho * s.u,
          s.rho * s.u * s.u + P - bn * bn,
          s.rho * s.u * s.v1 - bn * s.b1,
          s.rho * s.u * s.v2 - bn * s.b2,
          (E + P) * s.u - bn * vb,
          s.u * s.b1 - bn * s.v1,
          s.u * s.b2 - bn * s.v2};
}

double FaceFrameFastSpeed(const FaceFrameState& s, double bn, double gamma) {
  // Heaviside units: mu0 = 1 in FastSpeed.
  return FastSpeed(s.rho, s.p, bn, s.b1 * s.b1 + s.b2 * s.b2, gamma, 1.0);
}

Result<WaveBounds> DavisBounds(const FaceFrameProblem& p) {
  const FaceFrameState& L = p.minus;
  const FaceFrameState& R = p.plus;
  const double cL = FaceFrameFastSpeed(L, p.bn, p.gamma);
  const double cR = FaceFrameFastSpeed(R, p.bn, p.gamma);
  WaveBounds b;
  b.S_left = std::min(L.u - cL, R.u - cR);
  b.S_right = std::max(L.u + cL, R.u + cR);
  if (!(std::isfinite(b.S_left) && std::isfinite(b.S_right) && b.S_right > b.S_left))
    return MakeError(Code::nonphysical, "SolveFace", "singular HLL fan (S_R <= S_L)");
  return b;
}

UctCoefficients HllUctCoefficients(double S_left, double S_right) {
  UctCoefficients c;
  const double sp = std::max(0.0, S_right), sm = std::max(0.0, -S_left);
  const double sum = sp + sm;
  if (sum > 0.0) {
    c.a_minus = sp / sum;
    c.a_plus = sm / sum;
    c.d_minus = c.d_plus = sp * sm / sum;
  }
  return c;
}

FaceFrameFlux HllFaceFrameFlux(const FaceFrameProblem& p, const WaveBounds& b) {
  const FaceFrameState& L = p.minus;
  const FaceFrameState& R = p.plus;
  const double SL = b.S_left, SR = b.S_right;
  FaceFrameFlux f;
  f.S_left = SL;
  f.S_right = SR;
  // The HLL flux below is exactly a- F_L + a+ F_R - d (U_R - U_L) with these
  // coefficients, in every branch (the exterior branches have d = 0).
  f.uct = HllUctCoefficients(SL, SR);
  f.uct.provided = true;
  f.S_contact = 0.0;  // HLL resolves no contact
  const FaceFrameVector FL = FaceFramePhysicalFlux(L, p.bn, p.gamma);
  const FaceFrameVector FR = FaceFramePhysicalFlux(R, p.bn, p.gamma);
  if (SL >= 0.0) {
    f.flux = FL;
    f.branch = Branch::left_exterior;
    return f;
  }
  if (SR <= 0.0) {
    f.flux = FR;
    f.branch = Branch::right_exterior;
    return f;
  }
  // F_HLL = (S_R F_L - S_L F_R + S_L S_R (U_R - U_L)) / (S_R - S_L)
  const FaceFrameVector UL = FaceFrameConserved(L, p.bn, p.gamma);
  const FaceFrameVector UR = FaceFrameConserved(R, p.bn, p.gamma);
  for (int k = 0; k < 7; ++k)
    f.flux[k] = (SR * FL[k] - SL * FR[k] + SL * SR * (UR[k] - UL[k])) / (SR - SL);
  f.branch = Branch::hll_fan;
  return f;
}

// ---------------------------------------------------------------------------
// Built-ins and registry
// ---------------------------------------------------------------------------
std::vector<FaceSolverPtr> BuiltinFaceSolvers() {
  // Function-local statics: created on first use (no static-initialization
  // order dependence), shared thereafter, destroyed at exit.
  static const FaceSolverPtr hll = detail::MakeHllSolver();
  static const FaceSolverPtr hlld = detail::MakeHlldSolver();
  return {hll, hlld};
}

FaceSolverPtr DefaultFaceSolver() { return BuiltinFaceSolvers()[1]; }

bool IsValidFaceSolverName(const std::string& name) {
  if (name.empty() || name.size() > 64) return false;
  if (!(name[0] >= 'a' && name[0] <= 'z')) return false;
  for (char c : name) {
    const bool ok = (c >= 'a' && c <= 'z') || (c >= '0' && c <= '9') || c == '_' || c == '-' || c == '.';
    if (!ok) return false;
  }
  return true;
}

FaceSolverRegistry::FaceSolverRegistry() {
  for (const FaceSolverPtr& s : BuiltinFaceSolvers()) solvers_[s->Name()] = s;
}

FaceSolverRegistry& FaceSolverRegistry::Global() {
  static FaceSolverRegistry registry;
  return registry;
}

Status FaceSolverRegistry::Register(FaceSolverPtr solver) {
  const char* op = "FaceSolverRegistry::Register";
  if (!solver) return MakeError(Code::invalid_input, op, "null solver");
  const std::string name = solver->Name();
  if (!IsValidFaceSolverName(name))
    return MakeError(Code::invalid_input, op,
                     "invalid solver name '" + name +
                         "' (1-64 characters: a lower-case letter, then lower-case letters, digits, '_', '-' or '.')");
  std::lock_guard<std::mutex> lock(mutex_);
  if (solvers_.count(name) != 0)
    return MakeError(Code::invalid_input, op, "a solver named '" + name + "' is already registered");
  solvers_[name] = std::move(solver);
  return Status();
}

Result<FaceSolverPtr> FaceSolverRegistry::Find(const std::string& name) const {
  std::lock_guard<std::mutex> lock(mutex_);
  const auto it = solvers_.find(name);
  if (it != solvers_.end()) return it->second;
  std::string known;
  for (const auto& kv : solvers_) known += (known.empty() ? "" : ", ") + kv.first;
  return MakeError(Code::invalid_input, "FaceSolverRegistry::Find",
                   "unknown face solver '" + name + "'; registered: " + known);
}

std::vector<std::string> FaceSolverRegistry::Names() const {
  std::lock_guard<std::mutex> lock(mutex_);
  std::vector<std::string> out;
  for (const auto& kv : solvers_) out.push_back(kv.first);
  return out;  // std::map iterates in lexicographic order
}

Result<FaceSolverPtr> FindFaceSolver(const std::string& name) {
  return FaceSolverRegistry::Global().Find(name);
}

}  // namespace AMPS::MHD
