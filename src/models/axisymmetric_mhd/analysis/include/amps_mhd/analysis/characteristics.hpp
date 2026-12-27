// amps_mhd/analysis/characteristics.hpp
//
// Projection of a local primitive-variable perturbation onto the seven
// characteristic families of one-dimensional ideal MHD (proposal §10,
// "project outgoing perturbations onto local characteristic families where
// the eigenbasis is regular").  Diagnostic only.
//
// Primitive vector (scaled by the §10 units so amplitudes are comparable):
//   W = (rho/d, u/u*, v/u*, w/u*, B_y/B*, B_z/B*, p/p*),
// constant normal field B_x.  The quasi-linear system W_t + A(W) W_x = 0 has
// eigenvalues u, u +- c_A, u +- c_f, u +- c_s (c_A = |B_x|/sqrt(mu0 rho)).
// Right eigenvectors are obtained numerically as null vectors of
// (A - lambda I) (Gaussian elimination with full pivoting) and normalized to
// unit Euclidean length in the scaled variables; amplitudes solve R a = dW.
// The basis is declared IRREGULAR when two eigenvalues coincide within
// `kDegenerateGap` (relative to the fast speed) -- e.g. B_t = 0 or B_x = 0,
// where Alfven, slow and entropy waves merge -- or when R is ill conditioned.
#pragma once

#include <array>
#include <string>

#include "amps_mhd/planar_column.hpp"
#include "amps_mhd/problems/planar.hpp"

namespace AMPS::MHD::Analysis {

struct CharacteristicProjection {
  bool regular = false;
  std::string reason;                 // why the basis is irregular (if so)
  std::array<double, 7> speed_m_s{};  // eigenvalues (lab frame), family order below
  std::array<double, 7> amplitude{};  // a_k with dW = sum_k a_k r_k (scaled units)
  double min_gap = 0.0;               // min |lambda_i - lambda_j| / c_f
};

// Family order: 0 fast-, 1 Alfven-, 2 slow-, 3 entropy, 4 slow+, 5 Alfven+, 6 fast+.
const char* FamilyName(int k);

// Project dW = W_num - W_ref (both SI primitives) about the base state W_ref.
CharacteristicProjection ProjectCharacteristics(const Primitive& reference, const Primitive& perturbed,
                                                double Bx_T, double gamma, double mu0,
                                                const Planar::Units& units);

}  // namespace AMPS::MHD::Analysis
