// src/solvers/hll.cpp -- the "hll" face solver.
//
// HLL [Harten, Lax & van Leer 1983, SIAM Rev. 25, 35] with the Davis outer
// bounds S_L = min(u_L - c_fL, u_R - c_fR), S_R = max(u_L + c_fL, u_R + c_fR)
// (proposal draft 3.1, A3).  One intermediate state; no contact, rotational
// or slow wave is resolved.  The flux formula itself is the shared helper
// HllFaceFrameFlux (face_solver.cpp), which HLLD also uses as its documented
// substitute.  Branches: left_exterior (S_L >= 0), hll_fan, right_exterior
// (S_R <= 0).  Never reports a fallback.
#include "solvers/builtin_solvers.hpp"

namespace AMPS::MHD {
namespace {

class HllSolver final : public FaceSolver {
 public:
  std::string Name() const override { return "hll"; }
  std::string Description() const override {
    return "HLL (Harten, Lax & van Leer 1983) with Davis outer bounds; single intermediate state";
  }
  Result<FaceFrameFlux> Solve(const FaceFrameProblem& p) const override {
    const auto b = DavisBounds(p);
    if (!b.ok()) return b.error();
    return HllFaceFrameFlux(p, b.value());
  }
};

}  // namespace

namespace detail {
FaceSolverPtr MakeHllSolver() { return std::make_shared<const HllSolver>(); }
}  // namespace detail

}  // namespace AMPS::MHD
