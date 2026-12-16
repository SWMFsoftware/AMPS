#pragma once

#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

// Audit-side AMR relocation in the centre charge space. All coordinates
// and cell widths use the replay's normalized length. Q is the represented
// signed particle charge. This is a scratch operation on a saved physical
// state. It has no access to particle lists or live Maxwell field storage.
namespace PIC::FieldSolver::Electromagnetic::ECSIM::GaussLevelReplay {
using Cell = std::array<int,3>;
using Vector = std::array<double,3>;

struct Chart {
  Vector lower{}, spacing{};
  Cell cells{};
  std::array<bool,3> periodic{};

  double Volume() const { return spacing[0]*spacing[1]*spacing[2]; }
};

struct Tap {
  Cell cell;
  double weight;
  Vector derivative;
};
using Stencil = std::array<Tap,8>;

struct Coordinates {
  Cell cell;
  Vector fraction;
};

inline Coordinates Locate(const Chart& chart, const Vector& x, double offset) {
  Coordinates result{};
  for (int d=0; d<3; ++d) {
    // A centre basis has its knots one half-cell from the physical
    // cell edges. At a knot choose the polynomial to the right.
    const double position=(x[d]-chart.lower[d])/chart.spacing[d]-offset;
    const double floor=std::floor(position);
    result.cell[d]=static_cast<int>(floor);
    result.fraction[d]=position-floor;
  }
  return result;
}

inline Stencil CentreShape(const Chart& chart, const Vector& x) {
  const auto [low, t]=Locate(chart,x,.5);
  Stencil taps{};
  for (int a=0; a<8; ++a) {
    auto& tap=taps[a];
    Vector factors{}, slopes{};
    for (int d=0; d<3; ++d) {
      const int side=(a>>d)&1;
      tap.cell[d]=low[d]+side;
      factors[d]=side ? t[d] : 1.-t[d];
      slopes[d]=(side ? 1. : -1.)/chart.spacing[d];
    }
    tap.weight=factors[0]*factors[1]*factors[2];
    for (int d=0; d<3; ++d)
      tap.derivative[d]=slopes[d]*factors[(d+1)%3]*factors[(d+2)%3];
  }
  return taps;
}

inline Cell Canonical(Cell cell, const Chart& chart) {
  for (int d=0; d<3; ++d)
    if (chart.periodic[d]) cell[d]=(cell[d]%chart.cells[d]+chart.cells[d])%chart.cells[d];
  return cell;
}

// Transfer densities to the receiving chart using that chart's volume.
// In the own-level term the grid halo supplies periodic sums. The
// adjacent-level terms use the overlap of the two physical charts.
template<class Accumulate>
void AddDensity(const Chart& receiving, const Vector& position, double charge,
                bool ownLevel, Accumulate accumulate) {
  const double density=charge/receiving.Volume();
  for (const auto& tap:CentreShape(receiving,position))
    accumulate(ownLevel ? Canonical(tap.cell,receiving) : tap.cell,density*tap.weight);
}

// H is the mass-weighted Gram matrix of the centre-hat derivatives,
// H_ij=sum_p |Q_p| grad(S_i) dot grad(S_j)/V. Only eligible markers on
// the home level enter this assembly. The caller applies row masks so
// amplitudes on either side of a material or mesh constraint can be audited.
template<class Accumulate>
void AddResponse(const Chart& receiving, const Vector& position, double charge,
                 Accumulate accumulate) {
  const double scale=std::abs(charge)/receiving.Volume();
  const auto taps=CentreShape(receiving,position);
  for (const auto& row:taps)
    for (const auto& column:taps) {
      double dot=0.;
      Cell offset{};
      for (int d=0; d<3; ++d) {
        dot+=row.derivative[d]*column.derivative[d];
        offset[d]=column.cell[d]-row.cell[d];
      }
      const int index=13+9*offset[0]+3*offset[1]+offset[2];
      accumulate(Canonical(row.cell,receiving),index,scale*dot);
    }
}

struct Shift {
  Vector value{};
  bool limited=false;
};

// Reconstruct the prescribed-potential shift ∆x=4π sign(Q) grad(λ).
// The component test is intentionally separate from the radial limiter.
// On a cubic mesh a subthreshold diagonal step can reach 0.1*sqrt(3)*h.
// The AMPS bounded-fit policy has a different box and uses this operation
// only for the cross-code replay.
inline Shift Displacement(const Chart& chart, const Vector& position,double charge,
                          const std::array<double,8>& potential) {
  const auto taps=CentreShape(chart,position);
  Shift result;
  for (int a=0; a<8; ++a)
    for (int d=0; d<3; ++d)
      result.value[d]+=potential[a]*taps[a].derivative[d];
  const double factor=std::copysign(4.*std::acos(-1.),charge);
  double squaredNorm=0.;
  for (int d=0; d<3; ++d) {
    result.value[d]*=factor;
    result.limited|=std::abs(result.value[d])/chart.spacing[d]>.1;
    squaredNorm+=result.value[d]*result.value[d];
  }
  if (result.limited)
    for (auto& value:result.value) value*=.1*chart.spacing[0]/std::sqrt(squaredNorm);
  return result;
}
} // namespace PIC::FieldSolver::Electromagnetic::ECSIM::GaussLevelReplay
