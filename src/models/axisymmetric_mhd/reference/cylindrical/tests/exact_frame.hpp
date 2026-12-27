// exact_frame.hpp -- test helper: impose an analytic solution in a frame of
// interior cells instead of only in the exterior layers.
//
// Why.  The solver advances its exterior cells with the analytic time
// derivative of the exterior state.  For a TIME-DEPENDENT exterior the values
// this produces at the third and fourth Runge-Kutta stage differ by O(dt^3)
// from the stage values the scheme itself would compute there (the classical
// stage-order limitation of Runge-Kutta methods with time-dependent boundary
// data).  Each stage reaches kGhostLayers = 3 cells, so after one step the
// mismatch has contaminated at most the 6 outermost interior layers.
// Overwriting those 6 layers with the exact solution after every step removes
// the effect completely for the cells further inside: the verification tests
// use this to measure the order of the interior discretisation.  The
// magnetic-ring problem has a stationary exterior, where the stage values are
// exact and no such treatment is needed or used.

#ifndef AMPS_MHD_REFERENCE_CYLINDRICAL_TEST_EXACT_FRAME_HPP
#define AMPS_MHD_REFERENCE_CYLINDRICAL_TEST_EXACT_FRAME_HPP

#include <cstddef>

#include "amps_mhd_reference_cylindrical/solver.hpp"

namespace amhd_cylindrical_test {

/// Layers contaminated by the exterior stage mismatch in one step:
/// two affected stages times the stencil reach of kGhostLayers cells.
inline constexpr int kFrameWidth = 2 * AMPS::MHD::Reference::Cylindrical::kGhostLayers;

/// True if cell (i, j) lies in the frame of `width` outermost interior layers.
inline bool InFrame(const AMPS::MHD::Reference::Cylindrical::GridSpec& g, int i, int j,
                    int width) {
  return i < width || i >= g.nr - width || j < width || j >= g.nz - width;
}

/// True if node (f, m) touches a frame cell.
inline bool NodeInFrame(const AMPS::MHD::Reference::Cylindrical::GridSpec& g, int f, int m,
                        int width) {
  return f <= width || f >= g.nr - width || m <= width || m >= g.nz - width;
}

/// Copy the frame cells and frame nodes of `exact` into `s`.  `exact` must be
/// a solver on the same mesh initialised from the analytic solution at the
/// current time of `s`.
inline void CopyFrame(const AMPS::MHD::Reference::Cylindrical::Solver& exact,
                      AMPS::MHD::Reference::Cylindrical::Solver& s, int width) {
  namespace cyl = AMPS::MHD::Reference::Cylindrical;
  const cyl::GridSpec& g = s.grid();
  cyl::State& u = s.mutable_state();
  const cyl::State& e = exact.state();
  for (int k = 0; k < cyl::kNumHydro; ++k) {
    const std::size_t kk = static_cast<std::size_t>(k);
    for (int i = 0; i < g.nr; ++i)
      for (int j = 0; j < g.nz; ++j)
        if (InFrame(g, i, j, width)) u.q[kk](i, j) = e.q[kk](i, j);
  }
  for (int f = 0; f <= g.nr; ++f)
    for (int m = 0; m <= g.nz; ++m)
      if (NodeInFrame(g, f, m, width)) u.psi(f, m) = e.psi(f, m);
}

}  // namespace amhd_cylindrical_test

#endif  // AMPS_MHD_REFERENCE_CYLINDRICAL_TEST_EXACT_FRAME_HPP
