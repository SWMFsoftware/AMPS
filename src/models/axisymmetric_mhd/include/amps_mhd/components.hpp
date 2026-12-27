// amps_mhd/components.hpp
//
// Component order of the seven-component conserved vector used along one
// grid line (cell integrals, face fluxes and flux corrections share it):
//   mass, momentum x (the line direction), momentum y, momentum z,
//   B_y, B_z (the two transverse induction variables), total energy.
// The normal field B_x is not a component: it is uniform along a planar line
// (div B = 0 in one dimension) and is carried separately.
#pragma once

namespace AMPS::MHD {

enum Component : int { kMass = 0, kMomX = 1, kMomY = 2, kMomZ = 3, kBy = 4, kBz = 5, kEnergy = 6 };
constexpr int kComponents = 7;

}  // namespace AMPS::MHD
