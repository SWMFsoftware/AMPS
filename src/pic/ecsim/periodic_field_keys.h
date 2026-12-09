#pragma once

#include <array>

namespace PIC::FieldSolver::Electromagnetic::ECSIM {

// A zero period is used by the bounded operator. Positive periods identify
// translations of a geometric key on the torus. This is an identification
// of field unknowns, independent of AMPS's padded octree and image blocks.
// For an oriented edge or face, apply it to the anchor only. The direction,
// extent and signs from the unwrapped cell are required by Stokes' theorem.
struct PeriodicFieldKeys {
  std::array<int,3> period{};
  std::array<int,3> origin{};

  std::array<int,3> Canonical(std::array<int,3> point) const {
    for (int d=0;d<3;++d) {
      if (!period[d]) continue;
      int offset=(point[d]-origin[d])%period[d];
      if (offset<0) offset+=period[d];
      point[d]=origin[d]+offset;
    }
    return point;
  }
};

} // namespace PIC::FieldSolver::Electromagnetic::ECSIM
