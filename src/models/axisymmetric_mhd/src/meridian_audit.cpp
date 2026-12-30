// meridian_audit.cpp
//
// Independent audit of the boundary transfers of the meridian solver.  The
// interface, the definition of an entry and the degree of independence of the
// rebuilt stream for each boundary kind are in amps_mhd/meridian_audit.hpp.
//
// This file does not include the solver's implementation and reads none of
// its flux arrays.  It shares with the solver: the mesh measures, the face
// kernel (SolveFace) at boundaries that pose a Riemann problem, the padded
// primitive cell data and limited slopes of the stage, and the problem's
// declared data.  The ideal-MHD flux of a single state, the assembly of the
// face states, the mirror pair of a wall, the subtraction of the quiet
// counterpart, the reference mass flux, the potential part of the energy
// flux and the donor rule of the tags are written here a second time.
//
// Units: SI.  A face-integrated flux is in kg/s (mass, tags), N (momentum),
// N m (angular momentum), W (energy); the toroidal entry is in Wb/s.
#include "amps_mhd/meridian_audit.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <string>

#include "amps_mhd/face_solver.hpp"
#include "amps_mhd/riemann.hpp"

namespace AMPS::MHD {

namespace {

namespace P = MeridianPrimitiveIndex;

// Ledger quantities, in the order of MeridianLedger and of the solver's taps.
constexpr int qMass = 0, qPr = 1, qPt = 2, qLz = 3, qE = 4, qFphi = 5, qFirstTag = 6;

Error Fail(Code code, const std::string& detail, std::int64_t index = -1) {
  return MakeError(code, "MeridianBoundaryAudit::Stage", detail, index);
}

// A state in the frame of a face at rest: normal n and tangents t1, t2.
struct FrameState {
  double rho = 0.0, p = 0.0;         // kg m^-3, Pa
  double vn = 0.0, v1 = 0.0, v2 = 0.0;  // m/s
  double bn = 0.0, b1 = 0.0, b2 = 0.0;  // T
};

// Flux densities through the face, toward +n.
struct FrameFlux {
  double mass = 0.0;                 // kg m^-2 s^-1
  double mn = 0.0, m1 = 0.0, m2 = 0.0;  // Pa
  double energy = 0.0;               // W m^-2
  double ind1 = 0.0, ind2 = 0.0;     // T m/s: flux of B_t1 and of B_t2
};

// Ideal-MHD flux of one state through a face at rest (SI):
//   mass      rho v_n
//   momentum  rho v_n v + (p + B^2/(2 mu0)) n - B_n B / mu0
//   energy    (e + p + B^2/(2 mu0)) v_n - B_n (v.B)/mu0,
//             e = p/(gamma - 1) + rho v^2/2 + B^2/(2 mu0)
//   induction v_n B_t - B_n v_t
FrameFlux OwnFlux(const FrameState& s, double gamma, double mu0) {
  const double b2 = s.bn * s.bn + s.b1 * s.b1 + s.b2 * s.b2;
  const double v2 = s.vn * s.vn + s.v1 * s.v1 + s.v2 * s.v2;
  const double pm = b2 / (2.0 * mu0);
  const double e = s.p / (gamma - 1.0) + 0.5 * s.rho * v2 + pm;
  const double vb = s.vn * s.bn + s.v1 * s.b1 + s.v2 * s.b2;
  FrameFlux f;
  f.mass = s.rho * s.vn;
  f.mn = s.rho * s.vn * s.vn + s.p + pm - s.bn * s.bn / mu0;
  f.m1 = s.rho * s.vn * s.v1 - s.bn * s.b1 / mu0;
  f.m2 = s.rho * s.vn * s.v2 - s.bn * s.b2 / mu0;
  f.energy = (e + s.p + pm) * s.vn - s.bn * vb / mu0;
  f.ind1 = s.vn * s.b1 - s.bn * s.v1;
  f.ind2 = s.vn * s.b2 - s.bn * s.v2;
  return f;
}

// The face-integrated transfer of one boundary face before the quiet
// counterpart is subtracted, toward the + coordinate.
struct FaceTransfer {
  double q[5] = {0.0, 0.0, 0.0, 0.0, 0.0};  // mass, radial momentum, polar momentum, angular momentum, energy
  double fb = 0.0;                          // toroidal induction flux times the line factor, T m/s
  double minus[kMeridianMaxTags] = {};      // tag fraction on the low-coordinate side of the face
  double plus[kMeridianMaxTags] = {};       // and on the high-coordinate side
  bool fallback = false;                    // the face kernel substituted its two-wave flux
};

// Reads the stage (live or quiet) through one small interface.
struct Reader {
  const MeridianAuditStage& v;
  bool quiet;
  const double* W;
  const double* Sr;
  const double* St;
  const MeridianFluxes* fluxes;
  double time_s;
  int nt;

  Reader(const MeridianAuditStage& view, bool quiet_data)
      : v(view),
        quiet(quiet_data),
        W(quiet_data ? view.Wq : view.W),
        Sr(quiet_data ? view.Srq : view.Sr),
        St(quiet_data ? view.Stq : view.St),
        fluxes(quiet_data ? view.quiet_fluxes : view.fluxes),
        time_s(quiet_data ? view.start_s : view.time_s),
        nt(view.window.ntheta()) {}

  std::size_t at(int i, int j) const {
    return (static_cast<std::size_t>(i + v.ghost) * static_cast<std::size_t>(nt + 2 * v.ghost) + static_cast<std::size_t>(j + v.ghost)) *
           static_cast<std::size_t>(v.nv);
  }
  // Value of variable n of cell (i, j) at the offsets (dx, dy) from its centroid.
  double value(int i, int j, int n, double dx, double dy) const {
    const std::size_t c = at(i, j);
    return W[c + n] + Sr[c + n] * dx + St[c + n] * dy;
  }
};

bool Admissible(const FrameState& s) {
  return s.rho > 0.0 && s.p > 0.0 && std::isfinite(s.rho) && std::isfinite(s.p) && std::isfinite(s.vn) && std::isfinite(s.v1) &&
         std::isfinite(s.v2) && std::isfinite(s.bn) && std::isfinite(s.b1) && std::isfinite(s.b2);
}

Primitive ToPrimitive(const FrameState& s) {
  Primitive q;
  q.rho = s.rho;
  q.p = s.p;
  q.v = {s.vn, s.v1, s.v2};
  q.B = {s.bn, s.b1, s.b2};
  return q;
}

// The face kernel on a pair of frame states; `two_wave` selects the
// registered two-wave solver instead of the configured one.
Result<FaceFlux> Kernel(const MeridianAuditStage& v, const FrameState& minus, const FrameState& plus, bool two_wave) {
  FaceInput in;
  in.minus = ToPrimitive(minus);
  in.plus = ToPrimitive(plus);
  in.Bn_T = minus.bn;
  in.face_speed_m_s = 0.0;
  SolverOptions opt = v.options->face;
  if (two_wave) {
    const auto hll = FindFaceSolver("hll");
    if (!hll.ok()) return hll.error();
    opt.solver = hll.value();
  }
  return SolveFace(in, opt);
}

// One radial boundary face (i_face = 0 or nr, column j): frame
// (n, t1, t2) = (r, theta, phi).  Indices are those of the piece; an index
// in an error, and the one the options name, are the mesh's.
Status RadialFace(const MeridianAuditStage& v, bool quiet, int i_face, int j, bool two_wave, FaceTransfer* out) {
  const Reader rd(v, quiet);
  const MeridianWindow& mesh = v.window;
  const MeridianOptions& opt = *v.options;
  const int nr = mesh.nr(), g = v.ghost;
  const bool inner = i_face == 0;
  const MeridianBoundary kind = inner ? opt.inner : opt.outer;
  const bool columns = opt.transport == MeridianTransport::columns;
  const double gamma = opt.face.gamma, mu0 = opt.face.mu0;
  const std::size_t f = mesh.radial_face(i_face, j);
  const std::int64_t f_mesh = static_cast<std::int64_t>(mesh.mesh_radial_face(i_face, j));
  const double area = mesh.area_r_m2(i_face, j);
  // The face state carries v_phi = Omega L and B_phi = beta L with L the
  // root-mean-square lever arm of the face; the toroidal induction flux
  // takes the ratio of the line mean of R to L (DECISIONS.md item 27).
  const double lever = mesh.radial_face_rms_lever_arm_m(i_face, j);
  const double line = mesh.radial_face_line_lever_arm_m(i_face, j) / lever;
  const double bn = rd.fluxes->flux_r[f] / area;
  const double xf = v.rf[i_face + g];

  // The state of the cell on one side, taken to the face.
  const auto side = [&](int i) {
    FrameState s;
    const double dx = xf - v.rc[i + g];
    s.rho = rd.value(i, j, P::rho, dx, 0.0);
    s.p = rd.value(i, j, P::p, dx, 0.0);
    s.vn = rd.value(i, j, P::v_r, dx, 0.0);
    s.v1 = columns ? 0.0 : rd.value(i, j, P::v_theta, dx, 0.0);
    s.v2 = columns ? 0.0 : rd.value(i, j, P::omega, dx, 0.0) * lever;
    s.bn = bn;
    s.b1 = columns ? 0.0 : rd.value(i, j, P::B_theta, dx, 0.0);
    s.b2 = columns ? 0.0 : rd.value(i, j, P::beta, dx, 0.0) * lever;
    return s;
  };
  const auto fractions = [&](int i, double* dst) {
    const double dx = xf - v.rc[i + g];
    for (int n = 0; n < v.tags; ++n) dst[n] = rd.value(i, j, P::first_tag + n, dx, 0.0);
  };
  const int i_in = inner ? 0 : nr - 1;  // the interior cell next to the face

  FrameFlux fl;
  out->fallback = false;
  if (kind == MeridianBoundary::inflow) {
    // The problem's prescribed state for the whole face, requested again.
    MeridianBoundaryFace face;
    face.time_s = rd.time_s;
    face.inner = inner;
    face.x1 = mesh.r_face_m()[i_face];
    face.x2_lo = mesh.theta_face_rad()[j];
    face.x2_hi = mesh.theta_face_rad()[j + 1];
    face.x2_centroid = v.tc[j + g];
    face.quiet = quiet;
    const auto st = v.problem->InflowState(face);
    if (!st.ok()) return st.error();
    const MeridianState& b = st.value();
    FrameState s;
    s.rho = b.rho;
    s.p = b.p;
    s.vn = b.v.x;
    s.v1 = columns ? 0.0 : b.v.y;
    s.v2 = columns ? 0.0 : b.v.z;
    s.bn = bn;
    s.b1 = columns ? 0.0 : b.B.y;
    s.b2 = columns ? 0.0 : b.B.z;
    if (!Admissible(s)) return Fail(Code::invalid_input, "the prescribed inflow state is not admissible", f_mesh);
    fl = OwnFlux(s, gamma, mu0);
    // Donor fractions: the prescribed ones on the exterior side, the
    // interior cell's on the other.
    double prescribed[kMeridianMaxTags] = {}, interior[kMeridianMaxTags] = {};
    for (int n = 0; n < v.tags; ++n) prescribed[n] = b.fraction[n];
    fractions(i_in, interior);
    for (int n = 0; n < v.tags; ++n) {
      out->minus[n] = inner ? prescribed[n] : interior[n];
      out->plus[n] = inner ? interior[n] : prescribed[n];
    }
  } else if (kind == MeridianBoundary::outflow) {
    // The interior state at the face; the other side has no data.
    const FrameState s = side(i_in);
    if (!Admissible(s)) return Fail(Code::nonphysical, "inadmissible state at an outflow face", f_mesh);
    fl = OwnFlux(s, gamma, mu0);
    fractions(i_in, out->minus);
    fractions(i_in, out->plus);
  } else {
    // A Riemann problem between the two padded cells (the ghost values are
    // the stage's; they are not rebuilt here).
    const FrameState a = side(i_face - 1), b = side(i_face);
    const bool forced = !quiet && opt.force_two_wave_radial_face == f_mesh;
    const auto r = Kernel(v, a, b, two_wave || forced);
    if (!r.ok()) return r.error();
    const FaceFlux& k = r.value();
    fl.mass = k.mass;
    fl.mn = k.momentum.x;
    fl.m1 = k.momentum.y;
    fl.m2 = k.momentum.z;
    fl.energy = k.energy;
    fl.ind1 = k.induction_t1;
    fl.ind2 = k.induction_t2;
    out->fallback = forced || k.fallback != FallbackReason::none;
    fractions(i_face - 1, out->minus);
    fractions(i_face, out->plus);
  }
  out->q[qMass] = area * fl.mass;
  out->q[qPr] = area * fl.mn;
  out->q[qPt] = columns ? 0.0 : area * fl.m1;
  out->q[qLz] = columns ? 0.0 : area * lever * fl.m2;
  out->q[qE] = area * fl.energy;
  out->fb = columns ? 0.0 : fl.ind2 * line;
  return Status::Ok();
}

// One conical boundary face (j_face = 0 or ntheta, radial index i): frame
// (n, t1, t2) = (theta, phi, r).
Status ConicalFace(const MeridianAuditStage& v, bool quiet, int i, int j_face, bool two_wave, FaceTransfer* out) {
  const Reader rd(v, quiet);
  const MeridianWindow& mesh = v.window;
  const MeridianOptions& opt = *v.options;
  const int nt = mesh.ntheta(), g = v.ghost;
  const bool lower = j_face == 0;
  const MeridianBoundary kind = lower ? opt.lower : opt.upper;
  *out = FaceTransfer();
  // A collapsed face has no area; in column mode nothing crosses a conical face.
  if (mesh.axis_face(j_face) || opt.transport == MeridianTransport::columns) return Status::Ok();
  const std::size_t f = mesh.conical_face(i, j_face);
  const double area = mesh.area_theta_m2(i, j_face);
  const double lever = mesh.conical_face_rms_lever_arm_m(i, j_face);
  const double line = mesh.conical_face_line_lever_arm_m(i, j_face) / lever;
  const double bn = rd.fluxes->flux_theta[f] / area;
  const double yf = v.tf[j_face + g];
  const double dx = v.rcf[i + g] - v.rc[i + g];  // from the cell centroid to the centroid of the conical face

  const auto side = [&](int j) {
    FrameState s;
    const double dy = yf - v.tc[j + g];
    s.rho = rd.value(i, j, P::rho, dx, dy);
    s.p = rd.value(i, j, P::p, dx, dy);
    s.vn = rd.value(i, j, P::v_theta, dx, dy);
    s.v1 = rd.value(i, j, P::omega, dx, dy) * lever;
    s.v2 = rd.value(i, j, P::v_r, dx, dy);
    s.bn = bn;
    s.b1 = rd.value(i, j, P::beta, dx, dy) * lever;
    s.b2 = rd.value(i, j, P::B_r, dx, dy);
    return s;
  };
  const auto fractions = [&](int j, double* dst) {
    const double dy = yf - v.tc[j + g];
    // Tag fractions: the theta slope alone, without the radial offset (the
    // rule of the update; DECISIONS.md item 31, reading o).
    for (int n = 0; n < v.tags; ++n) dst[n] = rd.value(i, j, P::first_tag + n, 0.0, dy);
  };

  FrameState a, b;
  const bool wall = kind == MeridianBoundary::reflect;
  if (wall) {
    // Mirror pair: the image of the interior face state has the opposite
    // normal velocity; the tangential field component B_theta of the cell is
    // not part of the face state (the face-normal field is the face's own).
    const int j_in = lower ? 0 : nt - 1;
    const FrameState in_state = side(j_in);
    FrameState image = in_state;
    image.vn = -in_state.vn;
    a = lower ? image : in_state;
    b = lower ? in_state : image;
    fractions(j_in, out->minus);
    fractions(j_in, out->plus);
  } else {
    a = side(j_face - 1);
    b = side(j_face);
    fractions(j_face - 1, out->minus);
    fractions(j_face, out->plus);
  }
  const auto r = Kernel(v, a, b, two_wave);
  if (!r.ok()) return r.error();
  const FaceFlux& k = r.value();
  out->fallback = k.fallback != FallbackReason::none;
  if (wall) {
    // v_n = 0 and B_n = 0 on a wall: only the pressure on it is transferred.
    out->q[qPt] = area * k.momentum.x;
    return Status::Ok();
  }
  out->q[qMass] = area * k.mass;
  out->q[qPt] = area * k.momentum.x;
  out->q[qLz] = area * lever * k.momentum.y;
  out->q[qPr] = area * k.momentum.z;
  out->q[qE] = area * k.energy;
  out->fb = k.induction_t1 * line;
  return Status::Ok();
}

}  // namespace

void MeridianBoundaryAudit::Reset(int nr, int ntheta, int tags, bool enabled) {
  enabled_ = enabled;
  nr_ = nr;
  nt_ = ntheta;
  tags_ = tags;
  for (Entries* set : {&expected_[0], &expected_[1], &operands_[0], &operands_[1]})
    for (int side = 0; side < 4; ++side)
      for (int q = 0; q < kMeridianLedgerQuantities; ++q) {
        if (enabled && q < qFirstTag + tags)
          (*set)[side][q].assign(static_cast<std::size_t>(side < 2 ? ntheta : nr), 0.0);
        else
          (*set)[side][q].clear();
      }
  for (int q = 0; q < kMeridianLedgerQuantities; ++q)
    mismatch_[q] = expected_abs_[q] = aggregate_[q] = operand_abs_[q] = CompensatedSum();
  entries_ = 0;
  worst_ = 0.0;
  worst_generation_ = 0;
  worst_where_ = {0, 0, 0, 0};
}

Status MeridianBoundaryAudit::Stage(int stage, const MeridianAuditStage& v, std::int64_t* position) {
  if (!enabled_) return Status::Ok();
  if (stage < 0 || stage > 1) return Fail(Code::invalid_input, "the stage index must be 0 or 1");
  const MeridianWindow& mesh = v.window;  // of the piece; the loops below run over its own faces
  const MeridianOptions& opt = *v.options;
  const bool has_quiet = v.Wq != nullptr;
  const bool gravity = opt.gm_m3_s2 > 0.0;
  const bool has_reference = has_quiet && v.problem->HasReferenceMassFlux();
  Entries& e = expected_[stage];
  Entries& ops = operands_[stage];

  // Effective transfer of one face from the live transfer, its quiet
  // counterpart, the reference mass flux and the potential moment of the
  // face; and the sum of the absolute operands of each (`mag`, `fb_mag`).
  const auto combine = [&](const FaceTransfer& live, const FaceTransfer* q, double reference_kg_s, double potential_J_kg,
                           double eff[5], double* fb, double mag[5], double* fb_mag) {
    if (!q) {
      for (int n = 0; n < 5; ++n) {
        eff[n] = live.q[n];
        mag[n] = std::fabs(live.q[n]);
      }
      if (gravity) {
        eff[qE] += potential_J_kg * live.q[qMass];
        mag[qE] += std::fabs(potential_J_kg * live.q[qMass]);
      }
      *fb = live.fb;
      *fb_mag = std::fabs(live.fb);
      return;
    }
    const double dm = live.q[qMass] - q->q[qMass];
    eff[qMass] = dm + reference_kg_s;
    eff[qPr] = live.q[qPr] - q->q[qPr];
    eff[qPt] = live.q[qPt] - q->q[qPt];
    eff[qLz] = live.q[qLz] - q->q[qLz];
    eff[qE] = live.q[qE] - q->q[qE];
    for (int n = 0; n < 5; ++n) mag[n] = std::fabs(live.q[n]) + std::fabs(q->q[n]);
    mag[qMass] += std::fabs(reference_kg_s);
    if (gravity) {
      eff[qE] += potential_J_kg * dm;
      mag[qE] += std::fabs(potential_J_kg) * (std::fabs(live.q[qMass]) + std::fabs(q->q[qMass]));
    }
    *fb = live.fb - q->fb;
    *fb_mag = std::fabs(live.fb) + std::fabs(q->fb);
  };

  // Notes where a call for the whole mesh would stand at the entry `n` (an
  // index of the mesh) of the side `s`.
  const auto stop = [&](int s, int n, const Error& error) -> Status {
    if (position) *position = static_cast<std::int64_t>(s) * std::max(nr_, nt_) + n;
    return error;
  };

  // ---- the two radial boundaries -------------------------------------------------
  for (int s = 0; s < 2; ++s) {
    if (!(s == 0 ? mesh.touches_inner() : mesh.touches_outer())) continue;  // the boundary belongs to another piece
    const int i_face = s == 0 ? 0 : mesh.nr();
    const double into = s == 0 ? 1.0 : -1.0;  // sign that turns a flux toward +r into a transfer into the domain
    for (int j = 0; j < mesh.ntheta(); ++j) {
      const int n_mesh = j + mesh.j0();  // position along the side
      FaceTransfer live, quiet;
      Status st = RadialFace(v, false, i_face, j, false, &live);
      if (!st.ok()) return stop(s, n_mesh, st.error());
      if (has_quiet) {
        // "The quiet counterpart uses the live face's stencil."
        st = RadialFace(v, true, i_face, j, live.fallback, &quiet);
        if (!st.ok()) return stop(s, n_mesh, st.error());
      }
      double reference = 0.0;
      if (has_reference) {
        MeridianFaceBox box;
        box.radial = true;
        box.x1_lo = box.x1_hi = mesh.r_face_m()[i_face];
        box.x2_lo = mesh.theta_face_rad()[j];
        box.x2_hi = mesh.theta_face_rad()[j + 1];
        const auto ref = v.problem->ReferenceMassFluxKgS(box);
        if (!ref.ok()) return stop(s, n_mesh, ref.error());
        reference = ref.value();
      }
      double eff[5], fb, mag[5], fb_mag;
      combine(live, has_quiet ? &quiet : nullptr, reference, gravity ? v.phi_rface[i_face] : 0.0, eff, &fb, mag, &fb_mag);
      for (int n = 0; n < 5; ++n) {
        e[s][n][n_mesh] = into * eff[n];
        ops[s][n][n_mesh] = mag[n];
      }
      e[s][qFphi][n_mesh] = into * mesh.meridian_length_r_m(i_face, j) * fb;
      ops[s][qFphi][n_mesh] = mesh.meridian_length_r_m(i_face, j) * fb_mag;
      // Tags: the fraction of the donor chosen by the sign of the effective
      // mass flux, times that flux; never subtracted.
      for (int n = 0; n < tags_; ++n) {
        const double fraction = eff[qMass] >= 0.0 ? live.minus[n] : live.plus[n];
        e[s][qFirstTag + n][n_mesh] = into * eff[qMass] * fraction;
        ops[s][qFirstTag + n][n_mesh] = mag[qMass] * std::fabs(fraction);
      }
    }
  }

  // ---- the two conical boundaries ------------------------------------------------
  for (int s = 2; s < 4; ++s) {
    if (!(s == 2 ? mesh.touches_lower() : mesh.touches_upper())) continue;
    const int j_face = s == 2 ? 0 : mesh.ntheta();
    const double into = s == 2 ? 1.0 : -1.0;
    const MeridianBoundary kind = s == 2 ? opt.lower : opt.upper;
    const bool closed = mesh.axis_face(j_face) || kind == MeridianBoundary::reflect;  // no mass crosses
    for (int i = 0; i < mesh.nr(); ++i) {
      const int n_mesh = i + mesh.i0();
      FaceTransfer live, quiet;
      Status st = ConicalFace(v, false, i, j_face, false, &live);
      if (!st.ok()) return stop(s, n_mesh, st.error());
      if (has_quiet) {
        st = ConicalFace(v, true, i, j_face, live.fallback, &quiet);
        if (!st.ok()) return stop(s, n_mesh, st.error());
      }
      double reference = 0.0;
      if (has_reference && !closed) {
        MeridianFaceBox box;
        box.radial = false;
        box.x1_lo = mesh.r_face_m()[i];
        box.x1_hi = mesh.r_face_m()[i + 1];
        box.x2_lo = box.x2_hi = mesh.theta_face_rad()[j_face];
        const auto ref = v.problem->ReferenceMassFluxKgS(box);
        if (!ref.ok()) return stop(s, n_mesh, ref.error());
        reference = ref.value();
      }
      double eff[5], fb, mag[5], fb_mag;
      combine(live, has_quiet ? &quiet : nullptr, reference, gravity ? v.phi_cface[i] : 0.0, eff, &fb, mag, &fb_mag);
      for (int n = 0; n < 5; ++n) {
        e[s][n][n_mesh] = into * eff[n];
        ops[s][n][n_mesh] = mag[n];
      }
      e[s][qFphi][n_mesh] = into * mesh.meridian_length_theta_m(i) * fb;
      ops[s][qFphi][n_mesh] = mesh.meridian_length_theta_m(i) * fb_mag;
      for (int n = 0; n < tags_; ++n) {
        const double fraction = eff[qMass] >= 0.0 ? live.minus[n] : live.plus[n];
        e[s][qFirstTag + n][n_mesh] = into * eff[qMass] * fraction;
        ops[s][qFirstTag + n][n_mesh] = mag[qMass] * std::fabs(fraction);
      }
    }
  }
  return Status::Ok();
}

void MeridianBoundaryAudit::Commit(double dt_s, std::uint64_t generation, const Entries& applied0, const Entries& applied1,
                                   const std::array<double, kMeridianLedgerQuantities>& ledger_boundary_increment) {
  if (!enabled_) return;
  const double weight = 0.5 * dt_s;  // both stages of the two-stage scheme
  const int used = qFirstTag + tags_;
  for (int q = 0; q < used; ++q) {
    CompensatedSum step;  // signed sum of the expected entries of this step
    for (int stage = 0; stage < 2; ++stage) {
      const Entries& applied = stage == 0 ? applied0 : applied1;
      const Entries& expected = expected_[stage];
      // Reference magnitude of the single-entry measure: the largest
      // |expected| of this quantity among the boundary entries of this stage.
      double largest = 0.0;
      for (int side = 0; side < 4; ++side)
        for (double x : expected[side][q]) largest = std::fmax(largest, std::fabs(x));
      for (int side = 0; side < 4; ++side) {
        const std::vector<double>& a = applied[side][q];
        const std::vector<double>& x = expected[side][q];
        for (std::size_t n = 0; n < x.size(); ++n) {
          const double diff = std::fabs(a[n] - x[n]);
          mismatch_[q].Add(diff * weight);
          expected_abs_[q].Add(std::fabs(x[n]) * weight);
          operand_abs_[q].Add(operands_[stage][side][q][n] * weight);
          step.Add(x[n] * weight);
          ++entries_;
          if (diff > 0.0) {
            const double ratio = largest > 0.0 ? diff / largest : std::numeric_limits<double>::max();
            if (ratio > worst_) {
              worst_ = ratio;
              worst_generation_ = generation;
              worst_where_ = {stage, side, static_cast<int>(n), q};
            }
          }
        }
      }
    }
    aggregate_[q].Add(std::fabs(step.Value() - ledger_boundary_increment[q]));
  }
}

MeridianAuditReport MeridianBoundaryAudit::Report() const {
  MeridianAuditReport r;
  r.enabled = enabled_;
  r.entries = entries_;
  for (int q = 0; q < kMeridianLedgerQuantities; ++q) {
    r.mismatch[q] = mismatch_[q].Value();
    r.expected_abs[q] = expected_abs_[q].Value();
    r.aggregate[q] = aggregate_[q].Value();
    r.operand_abs[q] = operand_abs_[q].Value();
  }
  r.worst = worst_;
  r.worst_generation = worst_generation_;
  r.worst_stage = worst_where_[0];
  r.worst_side = worst_where_[1];
  r.worst_index = worst_where_[2];
  r.worst_quantity = worst_where_[3];
  return r;
}

void MeridianBoundaryAudit::Save(MeridianRestart* record) const {
  for (int q = 0; q < kMeridianLedgerQuantities; ++q) {
    record->audit_mismatch[q] = mismatch_[q].Raw();
    record->audit_expected[q] = expected_abs_[q].Raw();
    record->audit_aggregate[q] = aggregate_[q].Raw();
    record->audit_operand[q] = operand_abs_[q].Raw();
  }
  record->audit_entries = entries_;
  record->audit_worst = worst_;
  record->audit_worst_generation = worst_generation_;
  record->audit_worst_where = worst_where_;
}

void MeridianBoundaryAudit::Load(const MeridianRestart& record) {
  for (int q = 0; q < kMeridianLedgerQuantities; ++q) {
    mismatch_[q] = CompensatedSum::FromRaw(record.audit_mismatch[q]);
    expected_abs_[q] = CompensatedSum::FromRaw(record.audit_expected[q]);
    aggregate_[q] = CompensatedSum::FromRaw(record.audit_aggregate[q]);
    operand_abs_[q] = CompensatedSum::FromRaw(record.audit_operand[q]);
  }
  entries_ = record.audit_entries;
  worst_ = record.audit_worst;
  worst_generation_ = record.audit_worst_generation;
  worst_where_ = record.audit_worst_where;
}

}  // namespace AMPS::MHD
