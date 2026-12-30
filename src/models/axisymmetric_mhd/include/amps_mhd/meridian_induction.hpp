// amps_mhd/meridian_induction.hpp
//
// Staggered magnetic fluxes of the spherical-meridian mesh and their update
// by shared edge voltages (proposal draft 3.1, §6 and Appendix A4; stage A of
// owner decision DECISIONS.md item 20).
//
// "Magnetic flux is authoritative" (§6): the poloidal field is stored ONLY as
// the flux through every face, in webers, and is changed ONLY by the voltage
// around the face.  The discrete divergence of a cell is the signed sum of
// its four face fluxes; an update by edge voltages cannot change it, because
// every edge enters the two adjacent faces of a cell with opposite signs.
//
// Orientation and sign conventions (SI; right-handed r, theta, phi)
// -----------------------------------------------------------------
//   flux_r      [Wb]  flux through a radial face, positive toward +r
//   flux_theta  [Wb]  flux through a conical face, positive toward +theta
//   flux_phi    [Wb]  toroidal flux through ONE meridian section of a cell
//                     (area (1/2) D(r^2) D(theta)), positive along +phi
//   emf_phi     [V]   voltage of an edge ring: the electric field component
//                     E_phi integrated once around the ring, positive along
//                     +phi (E = -v x B)
// Flux function: Psi(R, z) [Wb] is the flux through the spherical cap (or any
// surface spanning the ring) between the axis and the ring through (R, z),
// positive toward +r.  Then, with D_theta f = f(theta_+) - f(theta_-) and
// D_r f = f(r_+) - f(r_-),
//   flux_r     =  D_theta Psi        (difference of the face's two corners)
//   flux_theta = -D_r Psi
// and Faraday's law for an accepted stage reads (§6)
//   d(flux_r)/dt     = -D_theta emf_phi
//   d(flux_theta)/dt = +D_r     emf_phi.
// Derivation of the signs: the boundary of a radial face consists of its two
// rings; circulating right-handedly about +r the ring at theta_+ is traversed
// along +phi and the ring at theta_- along -phi, so the circulation of E is
// D_theta emf_phi and d(flux_r)/dt = -(circulation).  For a conical face
// (normal +theta) the ring at r_- is traversed along +phi and the ring at r_+
// along -phi, giving circulation -D_r emf_phi.
//
// The axis: a conical face on the axis has zero area and carries exactly zero
// flux; an edge on the axis has zero length and must carry exactly zero
// voltage.  Both are refused if violated (Code::invalid_input), never
// silently zeroed.
#pragma once

#include <cstddef>
#include <functional>
#include <vector>

#include "amps_mhd/meridian_mesh.hpp"
#include "amps_mhd/meridian_window.hpp"
#include "amps_mhd/status.hpp"

namespace AMPS::MHD {

struct MeridianFluxes {
  std::vector<double> flux_r;      // (nr+1) x ntheta   [Wb]  index mesh.radial_face(i_f, j)
  std::vector<double> flux_theta;  // nr x (ntheta+1)   [Wb]  index mesh.conical_face(i, j_f)
  std::vector<double> flux_phi;    // nr x ntheta       [Wb]  index mesh.cell(i, j)
};

// Zero fluxes with the shapes of the mesh.
MeridianFluxes ZeroFluxes(const MeridianMesh& mesh);

// Poloidal fluxes from a flux function evaluated at the corner rings.
// `psi_Wb(R_m, z_m)` must return a finite value; on the axis (R = 0) it must
// return the same value everywhere along each connected axis segment of the
// mesh (a gauge constant), otherwise the collapsed faces would carry flux and
// the call is refused.  flux_phi is left unchanged.
Status SetPoloidalFluxesFromPsi(const MeridianMesh& mesh, const std::function<double(double, double)>& psi_Wb,
                                MeridianFluxes* fluxes);

// Signed flux sum of every cell, V D_B = D_r flux_r + D_theta flux_theta
// [Wb], against the sum of the absolute values of the same four fluxes.
struct FluxImbalance {
  double max_abs_Wb = 0.0;       // largest |signed sum| over the cells
  double max_relative = 0.0;     // largest |signed sum| / (sum of |flux|) over cells with a nonzero sum of |flux|
  double max_unsigned_Wb = 0.0;  // largest sum of |flux| over the cells (the mesh scale of §11)
  std::size_t worst_cell = 0;    // cell index of max_abs_Wb
  bool nonzero_on_zero_scale = false;  // a cell with zero sum of |flux| and nonzero signed sum (impossible; kept as a guard)
};
FluxImbalance MeasureFluxImbalance(const MeridianMesh& mesh, const MeridianFluxes& fluxes);
// The signed sum of one cell [Wb].
double CellFluxSum(const MeridianMesh& mesh, const MeridianFluxes& fluxes, int i, int j);
// The same two measures on a window of the mesh: `fluxes` has the shapes of
// the window, i and j are its indices, and `worst_cell` is the index of the
// cell in the mesh.  The operations are the ones above, so the largest value
// over windows that cover the mesh is the value of the mesh.
FluxImbalance MeasureFluxImbalance(const MeridianWindow& window, const MeridianFluxes& fluxes);
double CellFluxSum(const MeridianWindow& window, const MeridianFluxes& fluxes, int i, int j);

// Faraday update of the poloidal fluxes by the edge voltages over dt_s:
//   flux_r     -= dt * D_theta emf_phi
//   flux_theta += dt * D_r     emf_phi
// `emf_phi_V` has the edge shape (nr+1) x (ntheta+1).  Refused if the shapes
// do not match, if a value is not finite, or if an axis edge carries a
// nonzero voltage.  On refusal `fluxes` is unchanged.
Status ApplyEdgeVoltages(const MeridianMesh& mesh, const std::vector<double>& emf_phi_V, double dt_s,
                         MeridianFluxes* fluxes);

}  // namespace AMPS::MHD
