// src/meridian_induction.cpp -- staggered fluxes and the Faraday update.
// Conventions and derivations: include/amps_mhd/meridian_induction.hpp.
#include "amps_mhd/meridian_induction.hpp"

#include <cmath>
#include <string>

namespace AMPS::MHD {

namespace {

Error Invalid(const std::string& op, const std::string& detail, std::int64_t index = -1) {
  return MakeError(Code::invalid_input, op, detail, index);
}

bool ShapesMatch(const MeridianMesh& m, const MeridianFluxes& f) {
  return f.flux_r.size() == m.radial_faces() && f.flux_theta.size() == m.conical_faces() &&
         f.flux_phi.size() == m.cells();
}

}  // namespace

MeridianFluxes ZeroFluxes(const MeridianMesh& mesh) {
  MeridianFluxes f;
  f.flux_r.assign(mesh.radial_faces(), 0.0);
  f.flux_theta.assign(mesh.conical_faces(), 0.0);
  f.flux_phi.assign(mesh.cells(), 0.0);
  return f;
}

Status SetPoloidalFluxesFromPsi(const MeridianMesh& mesh, const std::function<double(double, double)>& psi_Wb,
                                MeridianFluxes* fluxes) {
  const char* op = "SetPoloidalFluxesFromPsi";
  if (!fluxes || !ShapesMatch(mesh, *fluxes)) return Invalid(op, "flux arrays do not have the shapes of the mesh");
  if (!mesh.spherical())
    return MakeError(Code::unsupported, op, "this helper evaluates Psi(R, z) and is defined for the spherical mesh only");
  const int nr = mesh.nr(), nt = mesh.ntheta();
  // Psi at every corner ring.  R and z use the exact sine and cosine of the
  // face, so R is exactly zero on the axis.
  std::vector<double> psi(mesh.edges());
  for (int i = 0; i <= nr; ++i)
    for (int j = 0; j <= nt; ++j) {
      const double r = mesh.r_face_m()[i];
      const double v = psi_Wb(r * mesh.sin_face(j), r * mesh.cos_face(j));
      if (!std::isfinite(v)) return Invalid(op, "the flux function is not finite at a corner", static_cast<std::int64_t>(mesh.edge(i, j)));
      psi[mesh.edge(i, j)] = v;
    }
  // A collapsed (axis) face has zero area: Psi must not change along it.
  for (int j = 0; j <= nt; ++j) {
    if (!mesh.axis_face(j)) continue;
    for (int i = 0; i < nr; ++i)
      if (psi[mesh.edge(i + 1, j)] != psi[mesh.edge(i, j)])
        return Invalid(op, "the flux function varies along the axis: a collapsed face would carry flux",
                       static_cast<std::int64_t>(mesh.conical_face(i, j)));
  }
  std::vector<double> fr(mesh.radial_faces()), ft(mesh.conical_faces());
  for (int i = 0; i <= nr; ++i)
    for (int j = 0; j < nt; ++j) fr[mesh.radial_face(i, j)] = psi[mesh.edge(i, j + 1)] - psi[mesh.edge(i, j)];
  for (int i = 0; i < nr; ++i)
    for (int j = 0; j <= nt; ++j) ft[mesh.conical_face(i, j)] = -(psi[mesh.edge(i + 1, j)] - psi[mesh.edge(i, j)]);
  fluxes->flux_r = std::move(fr);
  fluxes->flux_theta = std::move(ft);
  return Status::Ok();
}

namespace {

// The two measures, for a mesh and for a window of one: both have the same
// sizes and index functions.
template <class Grid>
double FluxSumOf(const Grid& mesh, const MeridianFluxes& f, int i, int j) {
  // Outward flux: +r face minus -r face, +theta face minus -theta face.
  return (f.flux_r[mesh.radial_face(i + 1, j)] - f.flux_r[mesh.radial_face(i, j)]) +
         (f.flux_theta[mesh.conical_face(i, j + 1)] - f.flux_theta[mesh.conical_face(i, j)]);
}

template <class Grid>
FluxImbalance ImbalanceOf(const Grid& mesh, const MeridianFluxes& f) {
  FluxImbalance out;
  for (int i = 0; i < mesh.nr(); ++i)
    for (int j = 0; j < mesh.ntheta(); ++j) {
      const double sum = FluxSumOf(mesh, f, i, j);
      const double scale = std::fabs(f.flux_r[mesh.radial_face(i + 1, j)]) + std::fabs(f.flux_r[mesh.radial_face(i, j)]) +
                           std::fabs(f.flux_theta[mesh.conical_face(i, j + 1)]) +
                           std::fabs(f.flux_theta[mesh.conical_face(i, j)]);
      if (std::fabs(sum) > out.max_abs_Wb) {
        out.max_abs_Wb = std::fabs(sum);
        out.worst_cell = mesh.cell(i, j);
      }
      if (scale > 0.0) out.max_relative = std::fmax(out.max_relative, std::fabs(sum) / scale);
      else if (sum != 0.0) out.nonzero_on_zero_scale = true;
      out.max_unsigned_Wb = std::fmax(out.max_unsigned_Wb, scale);
    }
  return out;
}

}  // namespace

double CellFluxSum(const MeridianMesh& mesh, const MeridianFluxes& f, int i, int j) { return FluxSumOf(mesh, f, i, j); }
double CellFluxSum(const MeridianWindow& window, const MeridianFluxes& f, int i, int j) { return FluxSumOf(window, f, i, j); }

FluxImbalance MeasureFluxImbalance(const MeridianMesh& mesh, const MeridianFluxes& f) { return ImbalanceOf(mesh, f); }

FluxImbalance MeasureFluxImbalance(const MeridianWindow& window, const MeridianFluxes& f) {
  FluxImbalance out = ImbalanceOf(window, f);
  // From the window's index of the cell to the mesh's.
  const std::size_t nt = static_cast<std::size_t>(window.ntheta());
  out.worst_cell = window.mesh_cell(static_cast<int>(out.worst_cell / nt), static_cast<int>(out.worst_cell % nt));
  return out;
}

Status ApplyEdgeVoltages(const MeridianMesh& mesh, const std::vector<double>& emf, double dt_s, MeridianFluxes* fluxes) {
  const char* op = "ApplyEdgeVoltages";
  if (!fluxes || !ShapesMatch(mesh, *fluxes)) return Invalid(op, "flux arrays do not have the shapes of the mesh");
  if (emf.size() != mesh.edges()) return Invalid(op, "the voltage array does not have the edge shape of the mesh");
  if (!std::isfinite(dt_s)) return Invalid(op, "the time step is not finite");
  const int nr = mesh.nr(), nt = mesh.ntheta();
  for (int i = 0; i <= nr; ++i)
    for (int j = 0; j <= nt; ++j) {
      const double v = emf[mesh.edge(i, j)];
      if (!std::isfinite(v)) return Invalid(op, "a voltage is not finite", static_cast<std::int64_t>(mesh.edge(i, j)));
      if (mesh.axis_face(j) && v != 0.0)
        return Invalid(op, "an edge on the axis carries a nonzero voltage", static_cast<std::int64_t>(mesh.edge(i, j)));
    }
  // Every check passed: the update below cannot fail.
  for (int i = 0; i <= nr; ++i)
    for (int j = 0; j < nt; ++j)
      fluxes->flux_r[mesh.radial_face(i, j)] -= dt_s * (emf[mesh.edge(i, j + 1)] - emf[mesh.edge(i, j)]);
  for (int i = 0; i < nr; ++i)
    for (int j = 0; j <= nt; ++j)
      fluxes->flux_theta[mesh.conical_face(i, j)] += dt_s * (emf[mesh.edge(i + 1, j)] - emf[mesh.edge(i, j)]);
  return Status::Ok();
}

}  // namespace AMPS::MHD
