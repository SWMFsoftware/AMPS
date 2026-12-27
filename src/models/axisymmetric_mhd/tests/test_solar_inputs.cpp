// tests/test_solar_inputs.cpp
//
// Stage B, group `solar`: the input rows of DECISIONS.md item 30, judged by
// the closed forms of the independent reference R4 (reference/solar,
// amps_mhd_reference_solar/wind_profiles.hpp; long double).
//   wind.constants                     base pressure, sound speed, field and
//       heating coefficient of the pack against R4, and the three figures
//       quoted in the proposal (2.54e-4 Pa, 206 km/s, 22.4 uT);
//   wind.initial.cell_integrals        mass, radial momentum and stored energy
//       of every cell of the wind;
//   wind.initial.radial_flux           the radial magnetic flux of the wind is
//       the same on every radial face of a column (r^2 B_r constant);
//   wind.potential_moments             the potential moments of every cell and
//       face against the closed forms, and the same numbers in
//       initialization, recovery, the face flux and a restart (reading p);
//   wind.heating.cell_integrals        the heating power of every cell;
//   hydrostatic.initial.cell_integrals the same three integrals of the static
//       control, without field and with the radial field.
//
// What "stored energy of a cell" means (item 30, pre-run contract; the
// solver's header): the mean pressure over (gamma - 1), plus the kinetic
// energy of the cell's momentum, plus the energy of the cell-mean field, plus
// the cell mass times the ONE potential moment of the cell.  The oracle below
// is built from R4's closed forms for exactly these four parts:
//   pressure integral / (gamma - 1) + u0^2 M / 2 + V (F dr / V)^2 / (2 mu0)
//   + M <Phi>_cell,
// with F the radial magnetic flux of the column and F dr / V the exact volume
// mean of B_r.
//
// Meshes: the four of definition 1 (256x64, 512x128, 1,024x256, 769x193).
// Production code under test: MeridianSolver::Create with the pack
// amps_mhd/problems/solar.hpp and the options every solar run uses
// (support/solar_fixtures.hpp).  Units SI; frame: inertial, centred on the
// point mass; deterministic, one thread.  No time is advanced except one step
// in the face-flux part of wind.potential_moments.
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <iostream>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#include "amps_mhd/meridian_restart.hpp"
#include "amps_mhd/meridian_solver.hpp"
#include "amps_mhd/problems/solar.hpp"
#include "amps_mhd_reference_solar/wind_profiles.hpp"
#include "support/row_writer.hpp"
#include "support/solar_fixtures.hpp"
#include "support/test_support.hpp"

using namespace AMPS::MHD;
using namespace AMPS::MHD::TestSupport;
namespace R4 = AMPS::MHD::Reference::Solar;

namespace {

using Clock = std::chrono::steady_clock;
using Real = long double;

// Gates of item 30.
const double kConstantsGate = 1e-14;
const double kIntegralGate = 1e-12;
const double kFluxGate = 1e-13;
const double kMomentGate = 1e-14;

struct MeshSize {
  int nr, nt;
  const char* name;
};
const MeshSize kMeshes[] = {{256, 64, "256x64"}, {512, 128, "512x128"}, {1024, 256, "1,024x256"}, {769, 193, "769x193"}};

// The reference's parameters from the pack's, field by field, so that both
// sides work on the same binary numbers.
R4::SolarParameters ReferenceParameters(const Solar::WindParameters& w) {
  R4::SolarParameters p;
  p.solar_radius_m = Solar::kSolarRadius_m;
  p.gm_m3_s2 = w.gm_m3_s2;
  p.gamma = w.gamma;
  p.mu0_H_m = w.mu0;
  p.r0_m = w.r0_m;
  p.rho0_kg_m3 = w.rho0_kg_m3;
  p.u0_m_s = w.u0_m_s;
  p.alfven_speed0_m_s = w.alfven0_m_s;
  return p;
}

double Relative(double measured, Real exact) { return static_cast<double>(std::fabs((static_cast<Real>(measured) - exact) / exact)); }

R4::RingCell CellOf(const MeridianMesh& m, int i, int j) {
  return R4::RingCell{m.r_face_m()[i], m.r_face_m()[i + 1], m.theta_face_rad()[j], m.theta_face_rad()[j + 1]};
}

std::string Where(const char* mesh, const char* what, int i, int j) {
  return std::string(mesh) + " " + what + " cell (" + std::to_string(i) + ", " + std::to_string(j) + ")";
}

std::shared_ptr<const MeridianProblem> QuietWind() { return Take(Solar::MakeWind(Solar::WindSetup{}), "wind"); }

// ---------------------------------------------------------------------------
// wind.constants
// ---------------------------------------------------------------------------
void ConstantsRow(Rows& rows) {
  const auto t0 = Clock::now();
  const Solar::WindParameters w;
  const R4::DerivedConstants d = R4::Derive(ReferenceParameters(w));
  Worst worst;
  const auto add = [&](const char* name, double pack, Real ref) { worst.Add(Relative(pack, ref), [&] { return std::string(name); }); };
  add("base pressure", w.p0_Pa(), d.p0_Pa);
  add("base sound speed", w.sound0_m_s(), d.sound_speed0_m_s);
  add("base field", w.B0_T(), d.b0_T);
  add("heating coefficient", w.heating0_W_m3(), d.q0_W_m3);
  add("isothermal speed squared", w.isothermal2_m2_s2(), d.isothermal_speed2_m2_s2);
  // The three figures the proposal quotes, to the digits it quotes.
  char pb[32], cb[32], bb[32];
  std::snprintf(pb, sizeof pb, "%.2e", w.p0_Pa());
  std::snprintf(cb, sizeof cb, "%.0f", w.sound0_m_s() / 1e3);
  std::snprintf(bb, sizeof bb, "%.1f", w.B0_T() * 1e6);
  const bool quoted = std::string(pb) == "2.54e-04" && std::string(cb) == "206" && std::string(bb) == "22.4";
  rows.Judge("wind.constants", worst.value <= kConstantsGate && quoted, worst.value, kConstantsGate, "<=", "relative",
             "R4 closed forms (reference/solar); the proposal's quoted 2.54e-4 Pa, 206 km/s and 22.4 uT",
             std::string("base pressure, sound speed, field, heating coefficient and isothermal speed squared of the pack; quoted digits "
                         "reproduced: ") +
                 (quoted ? "yes" : "no") + " (" + pb + " Pa, " + cb + " km/s, " + bb + " uT)",
             worst.where, Since(t0),
             {{"p0_Pa", w.p0_Pa()}, {"sound0_m_s", w.sound0_m_s()}, {"B0_T", w.B0_T()}, {"heating0_W_m3", w.heating0_W_m3()}});
}

// ---------------------------------------------------------------------------
// wind.initial.cell_integrals, wind.initial.radial_flux,
// wind.heating.cell_integrals
// ---------------------------------------------------------------------------
struct WindInitial {
  Worst mass, momentum, energy, heating;       // relative to R4
  Worst imbalance;                             // cell: |signed flux sum| / unsigned sum
  Worst along_column;                          // |F(i, j) - F(0, j)| / |F(0, j)|
  Worst against_closed_form;                   // |F(i, j) - F_R4(j)| / F_R4(j)
  long nonzero_transverse = 0;                 // cells with a polar or azimuthal momentum, or a toroidal flux
  long nonzero_conical = 0;                    // conical faces with a magnetic flux
  double heating_total = 0.0, heating_total_error = 0.0;
};

WindInitial MeasureWind(const MeshSize& size) {
  const Solar::WindParameters w;
  const R4::SolarParameters rp = ReferenceParameters(w);
  const MeridianMesh mesh = SolarMesh(size.nr, size.nt);
  const MeridianSolver s = Take(MeridianSolver::Create(mesh, QuietWind(), SolarOptions(w, false), 0.0), "create the wind");
  const MeridianSolution& u = s.solution();
  const std::vector<double>& heat = s.heating_W();
  Require(heat.size() == mesh.cells(), "one heating integral per cell");
  WindInitial out;
  const Real gm1 = static_cast<Real>(w.gamma) - 1.0L, mu0 = w.mu0, u0 = w.u0_m_s;
  CompensatedSum heat_sum;
  for (int j = 0; j < size.nt; ++j) {
    const Real flux = R4::RadialMagneticFlux(rp, mesh.theta_face_rad()[j], mesh.theta_face_rad()[j + 1]);
    const double base = u.fluxes.flux_r[mesh.radial_face(0, j)];
    for (int i = 0; i <= size.nr; ++i) {
      const double f = u.fluxes.flux_r[mesh.radial_face(i, j)];
      out.along_column.Add(std::fabs(f - base) / std::fabs(base), [&] { return Where(size.name, "radial face below", i, j); });
      out.against_closed_form.Add(Relative(f, flux), [&] { return Where(size.name, "radial face below", i, j); });
    }
    for (int i = 0; i < size.nr; ++i) {
      const std::size_t c = mesh.cell(i, j);
      const R4::RingCell cell = CellOf(mesh, i, j);
      const Real mass = R4::WindCellMass(rp, cell), volume = R4::RingCellVolume(cell);
      const Real mean_br = flux * (cell.r_max_m - cell.r_min_m) / volume;
      const Real stored = R4::WindCellPressureIntegral(rp, cell) / gm1 + 0.5L * u0 * u0 * mass + volume * mean_br * mean_br / (2.0L * mu0) +
                          mass * R4::PotentialCellVolumeMean(rp, cell.r_min_m, cell.r_max_m);
      out.mass.Add(Relative(u.mass[c], mass), [&] { return Where(size.name, "mass,", i, j); });
      out.momentum.Add(Relative(u.pr[c], R4::WindCellRadialMomentum(rp, cell)), [&] { return Where(size.name, "radial momentum,", i, j); });
      out.energy.Add(Relative(u.etot[c], stored), [&] { return Where(size.name, "stored energy,", i, j); });
      out.heating.Add(Relative(heat[c], R4::WindCellHeatingPower(rp, cell)), [&] { return Where(size.name, "heating,", i, j); });
      heat_sum.Add(heat[c]);
      if (u.ptheta[c] != 0.0 || u.lz[c] != 0.0 || u.fluxes.flux_phi[c] != 0.0) ++out.nonzero_transverse;
      const double fl = u.fluxes.flux_r[mesh.radial_face(i, j)], fh = u.fluxes.flux_r[mesh.radial_face(i + 1, j)];
      const double tl = u.fluxes.flux_theta[mesh.conical_face(i, j)], th = u.fluxes.flux_theta[mesh.conical_face(i, j + 1)];
      const double scale = std::fabs(fl) + std::fabs(fh) + std::fabs(tl) + std::fabs(th);
      out.imbalance.Add(std::fabs((fh - fl) + (th - tl)) / scale, [&] { return Where(size.name, "flux sum,", i, j); });
    }
  }
  for (int i = 0; i < size.nr; ++i)
    for (int j = 0; j <= size.nt; ++j)
      if (u.fluxes.flux_theta[mesh.conical_face(i, j)] != 0.0) ++out.nonzero_conical;
  out.heating_total = heat_sum.Value();
  out.heating_total_error = Relative(out.heating_total, R4::WindShellHeatingPower(rp, mesh.r_face_m().front(), mesh.r_face_m().back(),
                                                                                  mesh.theta_face_rad().front(), mesh.theta_face_rad().back()));
  return out;
}

void WindRows(Rows& rows) {
  const auto t0 = Clock::now();
  Worst integrals, imbalance, heating, along, closed;
  long transverse = 0, conical = 0;
  Extra e_int, e_flux, e_heat;
  for (const MeshSize& size : kMeshes) {
    const WindInitial m = MeasureWind(size);
    integrals.Merge(m.mass);
    integrals.Merge(m.momentum);
    integrals.Merge(m.energy);
    imbalance.Merge(m.imbalance);
    heating.Merge(m.heating);
    along.Merge(m.along_column);
    closed.Merge(m.against_closed_form);
    transverse += m.nonzero_transverse;
    conical += m.nonzero_conical;
    const std::string tag = std::string(size.name) == "1,024x256" ? "1024x256" : size.name;
    e_int.push_back({"mass_" + tag, m.mass.value});
    e_int.push_back({"radial_momentum_" + tag, m.momentum.value});
    e_int.push_back({"stored_energy_" + tag, m.energy.value});
    e_flux.push_back({"imbalance_" + tag, m.imbalance.value});
    e_flux.push_back({"along_column_" + tag, m.along_column.value});
    e_flux.push_back({"against_closed_form_" + tag, m.against_closed_form.value});
    e_heat.push_back({"cells_" + tag, m.heating.value});
    e_heat.push_back({"domain_total_W_" + tag, m.heating_total});
    e_heat.push_back({"domain_total_error_" + tag, m.heating_total_error});
  }
  e_int.push_back({"cells_with_transverse_momentum_or_toroidal_flux", static_cast<double>(transverse)});
  e_flux.push_back({"conical_faces_with_flux", static_cast<double>(conical)});
  const double elapsed = Since(t0);
  rows.Judge("wind.initial.cell_integrals", integrals.value <= kIntegralGate && transverse == 0, integrals.value, kIntegralGate, "<=", "relative",
             "R4 closed forms of the cell integrals (reference/solar)",
             std::string("mass, radial momentum and stored energy of every cell of the wind on the four meshes of definition 1; polar and "
                         "azimuthal momentum and toroidal flux exactly zero: ") +
                 (transverse == 0 ? "yes" : "no"),
             integrals.where, elapsed, e_int);
  rows.Judge("wind.initial.radial_flux", imbalance.value <= kFluxGate && along.value <= kFluxGate && conical == 0, std::fmax(imbalance.value, along.value),
             kFluxGate, "<=", "of the face scale", "r^2 B_r constant: the same flux through every radial face of a column",
             std::string("the larger of the cell's signed flux sum over its unsigned sum and of the change of the radial flux along a column, "
                         "four meshes; conical faces exactly without flux: ") +
                 (conical == 0 ? "yes" : "no") + "; the closed-form flux of R4 is reported beside it",
             imbalance.value >= along.value ? imbalance.where : along.where, elapsed, e_flux);
  rows.Judge("wind.heating.cell_integrals", heating.value <= kIntegralGate, heating.value, kIntegralGate, "<=", "relative",
             "R4 closed form of the integral of Q0 (r0/r)^4 over the cell",
             "the heating power the solver holds for every cell, four meshes; the domain total is reported beside it", heating.where, elapsed, e_heat);
}

// ---------------------------------------------------------------------------
// hydrostatic.initial.cell_integrals
// ---------------------------------------------------------------------------
void HydrostaticRow(Rows& rows) {
  const auto t0 = Clock::now();
  const Solar::WindParameters w;
  const R4::SolarParameters rp = ReferenceParameters(w);
  const Real gm1 = static_cast<Real>(w.gamma) - 1.0L, mu0 = w.mu0;
  Worst worst, parts;
  double cancellation = 0.0;
  long moving = 0;
  Extra extra;
  for (const MeshSize& size : kMeshes)
    for (const bool field : {false, true}) {
      const MeridianMesh mesh = SolarMesh(size.nr, size.nt);
      Solar::HydrostaticSetup setup;
      setup.radial_field = field;
      const MeridianSolver s =
          Take(MeridianSolver::Create(mesh, Take(Solar::MakeHydrostatic(setup), "static control"), StaticOptions(w, false), 0.0), "create the static control");
      const MeridianSolution& u = s.solution();
      Worst mass, energy, energy_parts;
      const char* what = field ? "radial field" : "zero field";
      for (int j = 0; j < size.nt; ++j) {
        const Real flux = field ? R4::RadialMagneticFlux(rp, mesh.theta_face_rad()[j], mesh.theta_face_rad()[j + 1]) : 0.0L;
        for (int i = 0; i < size.nr; ++i) {
          const std::size_t c = mesh.cell(i, j);
          const R4::RingCell cell = CellOf(mesh, i, j);
          const Real m = R4::StaticCellMass(rp, cell), volume = R4::RingCellVolume(cell);
          const Real mean_br = flux * (cell.r_max_m - cell.r_min_m) / volume;
          const Real thermal = R4::StaticCellPressureIntegral(rp, cell) / gm1, magnetic = volume * mean_br * mean_br / (2.0L * mu0);
          const Real potential = m * R4::PotentialCellVolumeMean(rp, cell.r_min_m, cell.r_max_m);
          const Real stored = thermal + magnetic + potential;
          mass.Add(Relative(u.mass[c], m), [&] { return Where(size.name, (std::string(what) + ", mass,").c_str(), i, j); });
          energy.Add(Relative(u.etot[c], stored), [&] { return Where(size.name, (std::string(what) + ", stored energy,").c_str(), i, j); });
          // Judged (owner's decision, DECISIONS.md item 32): the same difference
          // over the summed absolute parts.  The stored energy of the static
          // control changes sign near r = 2 r0, where the thermal and the
          // potential part cancel, so the number relative to the energy itself
          // (above) is reported and not judged.
          energy_parts.Add(static_cast<double>(std::fabs(static_cast<Real>(u.etot[c]) - stored) / (thermal + magnetic + std::fabs(potential))),
                           [&] { return Where(size.name, (std::string(what) + ", stored energy,").c_str(), i, j); });
          cancellation = std::fmax(cancellation, static_cast<double>((thermal + magnetic + std::fabs(potential)) / std::fabs(stored)));
          if (u.pr[c] != 0.0 || u.ptheta[c] != 0.0 || u.lz[c] != 0.0) ++moving;
          if (!field && (u.fluxes.flux_r[mesh.radial_face(i, j)] != 0.0 || u.fluxes.flux_r[mesh.radial_face(i + 1, j)] != 0.0)) ++moving;
        }
      }
      worst.Merge(mass);
      worst.Merge(energy_parts);
      const std::string tag = (std::string(size.name) == "1,024x256" ? std::string("1024x256") : std::string(size.name)) + (field ? "_radial_field" : "_zero_field");
      extra.push_back({"mass_" + tag, mass.value});
      extra.push_back({"stored_energy_over_summed_parts_" + tag, energy_parts.value});
      extra.push_back({"stored_energy_over_itself_" + tag, energy.value});
      parts.Merge(energy);
    }
  extra.push_back({"stored_energy_over_itself_worst", parts.value});
  extra.push_back({"largest_summed_parts_over_stored_energy", cancellation});
  extra.push_back({"cells_with_momentum_or_unexpected_flux", static_cast<double>(moving)});
  rows.Judge("hydrostatic.initial.cell_integrals", worst.value <= kIntegralGate && moving == 0, worst.value, kIntegralGate, "<=",
             "relative (mass); of the summed absolute parts (stored energy)",
             "R4: the radial integral of r^2 exp[3 (r0/r - 1)] by its qualified quadrature, and the closed forms of volume, flux and potential mean",
             std::string("mass and stored energy of every cell of the static control, without field and with the radial field, four meshes; "
                         "every momentum exactly zero, and no flux without field: ") +
                 (moving == 0 ? "yes" : "no") +
                 "; the stored energy is judged against its summed absolute parts (item 32), because it changes sign near r = 2 r0; the "
                 "number relative to the energy itself is in the extra columns",
             worst.where, Since(t0), extra);
}

// ---------------------------------------------------------------------------
// wind.potential_moments
// ---------------------------------------------------------------------------
// Parts (DECISIONS.md item 31, reading p):
//   closed forms  every cell and face moment against R4, the gate of the row;
//   exact         the same number in initialization (the stored energy is the
//                 stored energy of the run without gravity plus mass times
//                 the cell moment), in recovery (the pressure is the one
//                 obtained from the stored energy with the cell moment), in
//                 the restart record and after a restart; a record with one
//                 moment changed in its last bit is refused;
//   to rounding   in the face flux, where the moment multiplies a mass flux
//                 inside a sum: the change of the stored energy of every cell
//                 over one accepted step against the recorded face transfers
//                 with the face moments, within the gate of the row of the
//                 summed absolute operands.  The same residual with the
//                 conical-face moment replaced by the potential at the cell's
//                 centroid radius is reported as a control.
bool SameBitsOne(double a, double b) { return std::memcmp(&a, &b, sizeof a) == 0; }

struct FaceFluxCheck {
  Worst with_moments;   // |residual| / summed absolute operands
  Worst with_centroid;  // the control
  double largest_conical_share = 0.0;  // largest |conical mass transfer| / cell mass: shows the control has something to act on
};

FaceFluxCheck FaceFluxPart() {
  const Solar::WindParameters w;
  const MeridianMesh mesh = SolarMesh(256, 64);
  // The wind with a pressure that depends on angle (even about the equator),
  // so that mass crosses the conical faces in the first step.
  auto p = std::make_shared<Decorated>(QuietWind());
  p->name_suffix = "+angular-pressure";
  p->state = [](const MeridianPoint& at, MeridianState* st) { st->p *= 1.0 + 0.01 * std::cos(2.0 * at.x2); };
  MeridianOptions o = SolarOptions(w, false);
  o.record_step_fluxes = true;
  MeridianSolver s = Take(MeridianSolver::Create(mesh, p, o, 0.0), "create");
  const MeridianSolution before = s.solution();
  Need(s.StepToward(3600.0), "one step");
  const MeridianSolution& after = s.solution();
  const MeridianStepFluxes f = Take(s.LastStepFluxes(), "step fluxes");
  FaceFluxCheck out;
  for (int i = 0; i < mesh.nr(); ++i) {
    const double pl = s.radial_face_potential_J_kg(i), ph = s.radial_face_potential_J_kg(i + 1);
    const double pt = s.conical_face_potential_J_kg(i), pt_control = -w.gm_m3_s2 / mesh.centroid_r_m(i);
    for (int j = 0; j < mesh.ntheta(); ++j) {
      const std::size_t c = mesh.cell(i, j);
      const std::size_t rm = mesh.radial_face(i, j), rp = mesh.radial_face(i + 1, j), tm = mesh.conical_face(i, j), tp = mesh.conical_face(i, j + 1);
      const auto residual = [&](double conical_moment) {
        CompensatedSum sum;
        for (double t : {f.fluid_energy_r[rm], -f.fluid_energy_r[rp], f.fluid_energy_theta[tm], -f.fluid_energy_theta[tp], pl * f.mass_r[rm],
                         -(ph * f.mass_r[rp]), conical_moment * f.mass_theta[tm], -(conical_moment * f.mass_theta[tp]), f.heating_J[c]})
          sum.Add(t);
        const double scale = std::fabs(after.etot[c]) + std::fabs(before.etot[c]) + sum.AbsoluteScale();
        return std::fabs((after.etot[c] - before.etot[c]) - sum.Value()) / scale;
      };
      const auto where = [&] { return "256x64 cell (" + std::to_string(i) + ", " + std::to_string(j) + ")"; };
      out.with_moments.Add(residual(pt), where);
      out.with_centroid.Add(residual(pt_control), where);
      out.largest_conical_share =
          std::fmax(out.largest_conical_share, std::fmax(std::fabs(f.mass_theta[tm]), std::fabs(f.mass_theta[tp])) / before.mass[c]);
    }
  }
  return out;
}

void PotentialRow(Rows& rows) {
  const auto t0 = Clock::now();
  const Solar::WindParameters w;
  const R4::SolarParameters rp = ReferenceParameters(w);
  const double gm1 = w.gamma - 1.0;
  Worst closed;
  long init_differs = 0, recovery_differs = 0, record_differs = 0, restored_differs = 0;
  bool altered_refused = true;
  Extra extra;
  for (const MeshSize& size : kMeshes) {
    const MeridianMesh mesh = SolarMesh(size.nr, size.nt);
    const MeridianOptions o = SolarOptions(w, false);
    const MeridianSolver s = Take(MeridianSolver::Create(mesh, QuietWind(), o, 0.0), "create the wind");
    // (1) Closed forms.
    Worst here;
    const std::vector<double>& r = mesh.r_face_m();
    for (int i = 0; i < size.nr; ++i) {
      here.Add(Relative(s.cell_potential_J_kg(i), R4::PotentialCellVolumeMean(rp, r[i], r[i + 1])),
               [&] { return std::string(size.name) + " cell moment, radial index " + std::to_string(i); });
      here.Add(Relative(s.conical_face_potential_J_kg(i), R4::PotentialConicalFaceMean(rp, r[i], r[i + 1])),
               [&] { return std::string(size.name) + " conical-face moment, radial index " + std::to_string(i); });
    }
    for (int i = 0; i <= size.nr; ++i)
      here.Add(Relative(s.radial_face_potential_J_kg(i), R4::PotentialRadialFaceMean(rp, r[i])),
               [&] { return std::string(size.name) + " radial-face moment, face " + std::to_string(i); });
    closed.Merge(here);
    extra.push_back({std::string("closed_forms_") + (std::string(size.name) == "1,024x256" ? "1024x256" : size.name), here.value});
    // (2) Initialization: the same data built without gravity give the fluid
    //     energy; the stored energy must be that plus mass times the moment.
    MeridianOptions flat = o;
    flat.gm_m3_s2 = 0.0;
    const MeridianSolver g0 = Take(MeridianSolver::Create(mesh, QuietWind(), flat, 0.0), "create without gravity");
    // (3) Recovery: the pressure from the stored energy with the cell moment,
    //     by the expression of the solver's header (stored - M Phi_cell, minus
    //     the kinetic energy of the momentum and the energy of the cell field).
    const MeridianPrimitives prim = Take(s.Primitives(), "primitives");
    const MeridianSolution& u = s.solution();
    for (int i = 0; i < size.nr; ++i)
      for (int j = 0; j < size.nt; ++j) {
        const std::size_t c = mesh.cell(i, j);
        const double M = u.mass[c], V = mesh.volume_m3(i, j), phi = s.cell_potential_J_kg(i);
        if (!SameBitsOne(u.etot[c], g0.solution().etot[c] + M * phi)) ++init_differs;
        const double br = mesh.cell_Br_T(i, j, u.fluxes.flux_r[mesh.radial_face(i, j)], u.fluxes.flux_r[mesh.radial_face(i + 1, j)]);
        const double ke = (u.pr[c] * u.pr[c] + u.ptheta[c] * u.ptheta[c]) / (2.0 * M);
        const double me = V * (br * br) / (2.0 * w.mu0);
        const double efl = u.etot[c] - M * phi;
        const double pressure = gm1 * (efl - ke - me) / V;
        if (!SameBitsOne(prim.p[c], pressure)) ++recovery_differs;
      }
    // (4) Restart: the record holds the cell moments bit for bit; a restored
    //     solver returns the same three sets; a record with one moment changed
    //     in its last bit is refused.
    const MeridianRestart record = Take(DecodeRestart(EncodeRestart(s.Snapshot())), "restart bytes");
    if (record.potential_cell_J_kg.size() != static_cast<std::size_t>(size.nr)) {
      record_differs += size.nr;
    } else {
      for (int i = 0; i < size.nr; ++i)
        if (!SameBitsOne(record.potential_cell_J_kg[i], s.cell_potential_J_kg(i))) ++record_differs;
    }
    const MeridianSolver back = Take(MeridianSolver::Restore(mesh, QuietWind(), o, record), "restore");
    for (int i = 0; i < size.nr; ++i)
      if (!SameBitsOne(back.cell_potential_J_kg(i), s.cell_potential_J_kg(i)) ||
          !SameBitsOne(back.conical_face_potential_J_kg(i), s.conical_face_potential_J_kg(i)))
        ++restored_differs;
    for (int i = 0; i <= size.nr; ++i)
      if (!SameBitsOne(back.radial_face_potential_J_kg(i), s.radial_face_potential_J_kg(i))) ++restored_differs;
    MeridianRestart altered = record;
    if (!altered.potential_cell_J_kg.empty()) {
      double& x = altered.potential_cell_J_kg[altered.potential_cell_J_kg.size() / 2];
      x = std::nextafter(x, 0.0);
    }
    const auto refused = MeridianSolver::Restore(mesh, QuietWind(), o, altered);
    if (refused.ok() || refused.error().code != Code::generation_conflict) altered_refused = false;
  }
  // (5) The face flux, to rounding.
  const FaceFluxCheck ff = FaceFluxPart();
  const bool exact = init_differs == 0 && recovery_differs == 0 && record_differs == 0 && restored_differs == 0 && altered_refused;
  const bool flux_ok = ff.with_moments.value <= kMomentGate && ff.with_centroid.value > kMomentGate;
  extra.push_back({"initialization_cells_differing", static_cast<double>(init_differs)});
  extra.push_back({"recovery_cells_differing", static_cast<double>(recovery_differs)});
  extra.push_back({"restart_record_moments_differing", static_cast<double>(record_differs)});
  extra.push_back({"restored_moments_differing", static_cast<double>(restored_differs)});
  extra.push_back({"altered_record_refused", altered_refused ? 1.0 : 0.0});
  extra.push_back({"face_flux_residual", ff.with_moments.value});
  extra.push_back({"face_flux_residual_with_centroid_potential", ff.with_centroid.value});
  extra.push_back({"largest_conical_mass_transfer_over_cell_mass", ff.largest_conical_share});
  rows.Judge("wind.potential_moments", closed.value <= kMomentGate && exact && flux_ok, closed.value, kMomentGate, "<=", "relative",
             "R4 closed forms: volume mean of -GM/r over a cell, area means over a radial and over a conical face",
             std::string("every cell and face moment on the four meshes; the same number, bit for bit, in initialization, recovery, the "
                         "restart record and after a restart, and a record with one moment changed in its last bit refused: ") +
                 (exact ? "yes" : "no") + "; in the face flux of one accepted step (256x64, pressure depending on angle) the stored-energy change "
                                          "of every cell matches the recorded transfers with the face moments to " +
                 std::to_string(ff.with_moments.value / kMomentGate) + " of the gate, and misses it with the centroid potential: " +
                 (ff.with_centroid.value > kMomentGate ? "yes" : "no") + " (reading p)",
             closed.where, Since(t0), extra);
}

}  // namespace

int main(int argc, char** argv) {
  auto args = Args::Parse(argc, argv, {"group-dir", "group", "test-name", "only"}, {});
  if (!args.ok()) {
    std::cerr << args.error().Describe() << '\n';
    return 2;
  }
  auto ctx = RunContext::Open(args.value().get("group-dir"), args.value().get("group"), args.value().get("test-name", "inputs"));
  if (!ctx.ok()) {
    std::cerr << ctx.error().Describe() << '\n';
    return 2;
  }
  const std::string only = args.value().get("only");
  const auto want = [&](const char* family) { return only.empty() || only == family; };
  Rows rows;
  rows.ctx = &ctx.value();
  if (want("constants")) RunFamily(rows, {"wind.constants"}, [&] { ConstantsRow(rows); });
  if (want("wind"))
    RunFamily(rows, {"wind.initial.cell_integrals", "wind.initial.radial_flux", "wind.heating.cell_integrals"}, [&] { WindRows(rows); });
  if (want("hydrostatic")) RunFamily(rows, {"hydrostatic.initial.cell_integrals"}, [&] { HydrostaticRow(rows); });
  if (want("potential")) RunFamily(rows, {"wind.potential_moments"}, [&] { PotentialRow(rows); });
  return rows.not_pass ? 1 : 0;
}
