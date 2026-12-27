// amps_mhd/problems/planar.hpp
//
// Planar problem pack (proposal draft 3.1, §3.5 pack `planar`; §§9.1-9.3, 10).
// The ONLY problem pack enabled by the part-1 grant of decision 01.
//
// Contents
//   * Units: the §10 normalization d = 1e-17 kg m^-3, u = 1e6 m/s,
//     p* = d u^2, B* = sqrt(mu0 p*), L = 1e9 m.  Used for scaling only; all
//     physics is evaluated in SI.
//   * Step problems: two uniform states separated at x0 on a fixed segment,
//     with EXACT cut-cell averages (the frozen §10 initialization).  The pack
//     does not compute Rankine-Hugoniot states: the caller supplies them from
//     an independent oracle (reference/), so the solver, the pack and the
//     oracle stay separable.
//   * Piston problems: gas at rest compressed by an impermeable wall that
//     starts at x = 0 and moves along +x, either impulsively (§9.2) or with
//     the smooth sin^2 ramp (§9.3).  Exact wall kinematics are provided.
//   * Registry: an explicit allowlist of problem names; any other name is
//     refused with Code::unsupported (no dynamic loading, no event decks).
#pragma once

#include <array>
#include <string>
#include <vector>

#include "amps_mhd/planar_column.hpp"
#include "amps_mhd/state.hpp"
#include "amps_mhd/status.hpp"

namespace AMPS::MHD::Planar {

struct Units {
  double d_kg_m3 = 1e-17;
  double u_m_s = 1e6;
  double length_m = 1e9;
  double mu0 = kMu0;
  double p_Pa() const { return d_kg_m3 * u_m_s * u_m_s; }
  double B_T() const;  // sqrt(mu0 p*)
  // Scale of each planar conserved component (density units): the §10
  // error normalization (d, du, du, du, B*, B*, p*).
  std::array<double, kComponents> component_scale() const;
  // Build an SI primitive state from fixture-unit values (rho, p, v, B_t).
  Primitive Scaled(double rho, double p, double vx, double vy, double vz, double by,
                   double bz) const;
};

// ---------------------------------------------------------------------------
// Step (Riemann / travelling discontinuity) problems
// ---------------------------------------------------------------------------
struct StepProblem {
  Primitive left;    // state for x < x0 (lab frame); B.x ignored
  Primitive right;   // state for x > x0
  double Bx_T = 0.0;
  double x0_m = 0.0; // initial jump position measured from the left end
  double length_m = 0.0;
  // Speed of the exact travelling discontinuity (if the jump is an exact
  // single wave); used only by analysis, never by the solver.
  double exact_speed_m_s = 0.0;
};

// Exact cell integrals per area of a step at position xj (from the left end)
// on a uniform grid of `cells` cells over [0, length]: cell i receives the
// exact fraction clamp(xj/dx - i, 0, 1) of the left state.
PlanarCells StepCells(const StepProblem& p, double xj_m, int cells, double gamma, double mu0);

// Column configuration for a fixed-grid step problem with exact exterior
// ghost states (left/right exterior boundaries).
PlanarConfig StepConfig(const StepProblem& p, int cells, double gamma, double mu0);

// ---------------------------------------------------------------------------
// Piston problems (§9.1)
// ---------------------------------------------------------------------------
struct PistonProblem {
  double rho1_kg_m3 = 1e-17;     // ambient density
  double U_m_s = 1.4e6;          // final piston speed
  double a1_m_s = 1.4e6;         // ambient sound speed (p1 = rho1 a1^2 / gamma)
  double Bn_T = 0.0;             // normal (parallel) field, uniform
  double ramp_s = 0.0;           // T_r; 0 selects the sudden start
  double length_m = 2e9;         // translating domain length
  double gamma = 5.0 / 3.0;
  double p1_Pa() const { return rho1_kg_m3 * a1_m_s * a1_m_s / gamma; }
  Primitive ambient() const;     // gas at rest, zero transverse field, B.x = Bn
  // Wall kinematics (exact): speed and displacement from x = 0.
  double speed(double t_s) const;
  double displacement(double t_s) const;
};

PlanarCells PistonCells(const PistonProblem& p, int cells, double mu0);
// Translating grid, moving wall on the left, exact ambient exterior on the
// right, landing knot at the ramp end (if any).
PlanarConfig PistonConfig(const PistonProblem& p, int cells, double mu0);

// ---------------------------------------------------------------------------
// Registry (explicit allowlist, §3.5)
// ---------------------------------------------------------------------------
// Names enabled by the part-1 grant.  Everything else is refused.
const std::vector<std::string>& AllowedProblems();
Status CheckAllowed(const std::string& problem);

}  // namespace AMPS::MHD::Planar
