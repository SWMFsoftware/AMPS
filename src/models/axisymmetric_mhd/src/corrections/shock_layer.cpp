// corrections/shock_layer.cpp -- the built-in "shock-layer" stage-flux
// correction: jump-condition-consistent fluxes inside captured fast shocks.
//
// The physical argument and the ten steps of the algorithm are stated in
// flux_correction.hpp.  This file adds the formulas and the reasons for the
// implementation choices.  All quantities are SI unless marked "scaled".
//
// Frame and symmetry by construction
//   * Galilean boosts.  Sensors use only velocity differences, densities,
//     pressures and fields.  Norms and the projection are evaluated in the
//     frame moving with the mean normal velocity V of the two end states;
//     the fluxes are mapped into that frame and the correction is mapped
//     back with the exact linear maps ShockLayer::ToFrame(+V) / (-V).
//   * Reflection x -> -x.  Every two-cell quantity is a symmetric function
//     of its two cells, the scan result does not depend on the scan
//     direction, and the projection is anchored at the DOWNSTREAM end state
//     (not at "the left one"), so the mirrored problem executes the mirrored
//     floating-point operations.
//   * Units.  Norms are taken in units of the end states' mean density and
//     largest fast speed; no dimensional constant appears.
#include <algorithm>
#include <cmath>
#include <limits>
#include <string>

#include "amps_mhd/flux_correction.hpp"
#include "corrections/builtin_corrections.hpp"

namespace AMPS::MHD {

// ---------------------------------------------------------------------------
// Closed-form pieces (public for the tests)
// ---------------------------------------------------------------------------
namespace ShockLayer {

LineVector ConservedDensities(const Primitive& q, double Bn, double gamma, double mu0) {
  const double v2 = q.v.x * q.v.x + q.v.y * q.v.y + q.v.z * q.v.z;
  const double B2 = Bn * Bn + q.B.y * q.B.y + q.B.z * q.B.z;
  const double E = q.p / (gamma - 1.0) + 0.5 * q.rho * v2 + B2 / (2.0 * mu0);
  return {q.rho, q.rho * q.v.x, q.rho * q.v.y, q.rho * q.v.z, q.B.y, q.B.z, E};
}

// Ideal-MHD flux through a face moving with speed w along x (proposal A3):
//   mass        rho (u - w)
//   momentum    rho v (u - w) + P_t n - B_n B / mu0,   P_t = p + B^2/(2 mu0)
//   induction   B_t (u - w) - B_n v_t
//   energy      E (u - w) + P_t u - B_n (v.B) / mu0
LineVector RelativeFlux(const Primitive& q, double Bn, double face_speed, double gamma, double mu0) {
  const double un = q.v.x - face_speed;
  const double v2 = q.v.x * q.v.x + q.v.y * q.v.y + q.v.z * q.v.z;
  const double B2 = Bn * Bn + q.B.y * q.B.y + q.B.z * q.B.z;
  const double Pt = q.p + B2 / (2.0 * mu0);
  const double E = q.p / (gamma - 1.0) + 0.5 * q.rho * v2 + B2 / (2.0 * mu0);
  const double vB = q.v.x * Bn + q.v.y * q.B.y + q.v.z * q.B.z;
  return {q.rho * un,
          q.rho * q.v.x * un + Pt - Bn * Bn / mu0,
          q.rho * q.v.y * un - Bn * q.B.y / mu0,
          q.rho * q.v.z * un - Bn * q.B.z / mu0,
          q.B.y * un - Bn * q.v.y,
          q.B.z * un - Bn * q.v.z,
          E * un + Pt * q.v.x - Bn * vB / mu0};
}

// Left eigenvector of the fast family, eigenvalue u + sign c_f.
//
// In primitive variables W = (rho, u, v, w, p, B_y, B_z) the quasi-linear
// system W_t + A W_x = 0 has, with b = B_t/(mu0 rho) and a_n^2 = B_n^2/(mu0 rho),
//   u_t : u u_x + p_x/rho + b . B_t,x          v_t : u v_x - B_n B_y,x/(mu0 rho)
//   p_t : u p_x + gamma p u_x                  B_y,t : u B_y,x + B_y u_x - B_n v_x
// Solving l (A - (u + sign c) I) = 0 column by column gives, up to a factor,
//   l_rho = 0,          l_u = D,                 l_p = D / (rho sign c),
//   l_v,w = -B_n B_y,z / (mu0 rho),              l_By,z = sign c B_y,z / (mu0 rho),
// with D = c^2 - a_n^2.  The remaining column reproduces the fast/slow
// dispersion relation (c^2 - a^2)(c^2 - a_n^2) = c^2 B_t^2/(mu0 rho), so the
// vector is exact for c = c_f.  This unnormalized form needs no division by
// D; it vanishes only when D = 0 and B_t = 0 together (fast = Alfven speed
// along the field), which is reported through `ok`.
//
// The covector on conserved densities is l_U = l_W dW/dU with
//   du/drho = -u/rho, du/dm_x = 1/rho (same for v, w),
//   dp/drho = (gamma-1) v^2/2, dp/dm = -(gamma-1) v, dp/dE = gamma-1,
//   dp/dB_t = -(gamma-1) B_t/mu0.
LineVector FastLeftEigenvector(const Primitive& q, double Bn, int sign, double gamma, double mu0,
                               bool* ok) {
  const double sg = sign >= 0 ? 1.0 : -1.0;
  const double Bt2 = q.B.y * q.B.y + q.B.z * q.B.z;
  const double c = FastSpeed(q.rho, q.p, Bn, Bt2, gamma, mu0);
  const double an2 = Bn * Bn / (mu0 * q.rho);
  const double D = c * c - an2;
  const double mr = mu0 * q.rho;
  // Dimensionless size of the two independent parts (acoustic and magnetic).
  const double size = std::fabs(D) / (c * c) + std::sqrt(Bt2 / mr) / c;
  if (ok) *ok = std::isfinite(size) && size > 1e-8;
  const double lu = D;
  const double lv = -Bn * q.B.y / mr;
  const double lw = -Bn * q.B.z / mr;
  const double lp = D / (q.rho * sg * c);
  const double lby = sg * c * q.B.y / mr;
  const double lbz = sg * c * q.B.z / mr;
  const double g1 = (gamma - 1.0) * lp;
  const double v2 = q.v.x * q.v.x + q.v.y * q.v.y + q.v.z * q.v.z;
  LineVector l;
  l[kMass] = -(q.v.x * lu + q.v.y * lv + q.v.z * lw) / q.rho + 0.5 * g1 * v2;
  l[kMomX] = lu / q.rho - g1 * q.v.x;
  l[kMomY] = lv / q.rho - g1 * q.v.y;
  l[kMomZ] = lw / q.rho - g1 * q.v.z;
  l[kBy] = lby - g1 * q.B.y / mu0;
  l[kBz] = lbz - g1 * q.B.z / mu0;
  l[kEnergy] = g1;
  return l;
}

// Flux of the quantities seen from a frame moving with V, through the same
// faces.  From U' = (rho, m_x - rho V, m_y, m_z, B_t, E - m_x V + rho V^2/2)
// and linearity of the map U -> U':
//   G'_mx = G_mx - V G_rho,   G'_E = G_E - V G_mx + V^2 G_rho / 2.
LineVector ToFrame(const LineVector& g, double V) {
  LineVector o = g;
  o[kMomX] = g[kMomX] - V * g[kMass];
  o[kEnergy] = g[kEnergy] - V * g[kMomX] + 0.5 * V * V * g[kMass];
  return o;
}

}  // namespace ShockLayer

namespace {

inline double Clamp01(double x) { return x < 0.0 ? 0.0 : (x > 1.0 ? 1.0 : x); }

class ShockLayerCorrection final : public FluxCorrection {
 public:
  ShockLayerCorrection(std::string name, const ShockLayerParameters& p) : name_(std::move(name)), p_(p) {}

  std::string Name() const override { return name_; }

  std::string Description() const override {
    auto num = [](double x) {
      std::string s = std::to_string(x);
      return s;
    };
    return "jump-condition-consistent flux in captured fast-shock layers (seed " +
           num(p_.seed_compression) + " c_f/face, stencil peak +/- " + std::to_string(p_.half_width_faces) +
           " faces, pad " + std::to_string(p_.pad_cells) + " cells, neighbourhood " +
           std::to_string(p_.neighbourhood_faces) + " faces, outside fraction " + num(p_.outside_full) + ".." +
           num(p_.outside_zero) + ", residual " + num(p_.residual_full) + ".." + num(p_.residual_zero) +
           ", min grid speed " + num(p_.min_grid_speed) + " c_f)";
  }

  Status Apply(const FluxLine& line, LineVector* flux, FluxCorrectionStats* stats) const override {
    FluxCorrectionStats local;
    local.calls = 1;
    // A layer needs interior faces on both sides of at least one cell.
    if (line.cells != nullptr && flux != nullptr && line.n >= 4) Run(line, flux, local);
    if (stats) stats->Add(local);
    return Status::Ok();
  }

 private:
  // Scratch for one seed: cell data and face jumps in a fixed neighbourhood
  // of the seed, on the stack (no heap allocation, so Apply stays allocation
  // free and thread safe).  With R = neighbourhood_faces and h =
  // half_width_faces, the faces examined lie within R + 2h + 1 faces of the
  // seed (peak test and effective width) and each face needs the cells
  // within R of it for its scales: 2 R + 2 h + 4 cells on either side.
  static constexpr int kMaxReachFaces = 64;       // ShockLayerParameters::Validate
  static constexpr int kMaxHalfWidth = 8;         // ShockLayerParameters::Validate
  static constexpr int kReach = 2 * kMaxReachFaces + 2 * kMaxHalfWidth + 4;  // cells either side
  struct Neighbourhood {
    int first = 0, last = -1;        // cell range held, inclusive
    double rho[2 * kReach + 2];      // per cell
    double p[2 * kReach + 2];
    double cf[2 * kReach + 2];       // fast speed
    double jump[2 * kReach + 3];     // per face (slot = face - first); NaN = not yet evaluated
  };

  static double Fast(const FluxLine& L, int cell) {
    const Primitive& q = L.cells[cell];
    return FastSpeed(q.rho, q.p, L.Bn_T, q.B.y * q.B.y + q.B.z * q.B.z, L.gamma, L.mu0);
  }

  // Step 1 sensor: normal-velocity drop across face f (cells f-1 | f) in
  // units of the mean fast speed of the two cells; 0 for an expanding face.
  static double Compression(const FluxLine& L, int f) {
    const double drop = L.cells[f - 1].v.x - L.cells[f].v.x;
    if (!(drop > 0.0)) return 0.0;
    return drop / (0.5 * (Fast(L, f - 1) + Fast(L, f)));
  }

  void Load(const FluxLine& L, int seed, Neighbourhood& nb) const {
    const int reach = 2 * p_.neighbourhood_faces + 2 * p_.half_width_faces + 4;
    nb.first = std::max(0, seed - reach);
    nb.last = std::min(L.n - 1, seed + reach);
    for (int i = nb.first; i <= nb.last; ++i) {
      nb.rho[i - nb.first] = L.cells[i].rho;
      nb.p[i - nb.first] = L.cells[i].p;
      nb.cf[i - nb.first] = Fast(L, i);
    }
    std::fill(nb.jump, nb.jump + (nb.last - nb.first + 2), std::numeric_limits<double>::quiet_NaN());
  }

  // Step 2 measure: size of the jump across face f,
  //   |d rho|/rho* + |d p|/p* + |d v|_1/c* + |d B_t|_1/(c* sqrt(mu0 rho*)),
  // where rho*, p*, c* are the LARGEST density, pressure and fast speed among
  // the cells within neighbourhood_faces of the face.  Scaling by the largest
  // nearby values (not by the local ones) is essential: the correction acts
  // on absolute flux differences, so a 1% ripple of the dense, hot downstream
  // state must count as much as it weighs there, and a large RELATIVE change
  // of the thin upstream state must not dominate.  Only velocity differences
  // enter, so the measure is Galilean invariant; the window is centred on
  // the face, so it is reflection symmetric.  Faces outside the interior
  // (f < 1 or f > n-1) have no jump: 0.
  double Jump(const FluxLine& L, Neighbourhood& nb, int f) const {
    if (f < 1 || f > L.n - 1) return 0.0;
    const int slot = f - nb.first;
    if (!std::isnan(nb.jump[slot])) return nb.jump[slot];
    const int K = p_.neighbourhood_faces;
    const int c0 = std::max(nb.first, f - K), c1 = std::min(nb.last, f + K - 1);
    double rho = 0.0, p = 0.0, c = 0.0;
    for (int i = c0; i <= c1; ++i) {
      rho = std::max(rho, nb.rho[i - nb.first]);
      p = std::max(p, nb.p[i - nb.first]);
      c = std::max(c, nb.cf[i - nb.first]);
    }
    const Primitive& a = L.cells[f - 1];
    const Primitive& b = L.cells[f];
    const double bscale = c * std::sqrt(L.mu0 * rho);
    const double j = std::fabs(b.rho - a.rho) / rho + std::fabs(b.p - a.p) / p +
                     (std::fabs(b.v.x - a.v.x) + std::fabs(b.v.y - a.v.y) + std::fabs(b.v.z - a.v.z)) / c +
                     (std::fabs(b.B.y - a.B.y) + std::fabs(b.B.z - a.B.z)) / bscale;
    nb.jump[slot] = j;
    return j;
  }

  void Run(const FluxLine& L, LineVector* flux, FluxCorrectionStats& st) const {
    const int n = L.n;
    const int h = p_.half_width_faces;
    const int R = p_.neighbourhood_faces;
    const int guard = 2 * h + 1;  // two peaks this far apart have disjoint stencils
    for (int f = 1; f <= n - 1; ++f) {
      if (!(Compression(L, f) > p_.seed_compression)) continue;
      ++st.seed_faces;

      // ---- Step 2: is this seed the peak of its neighbourhood? -----------
      // The peak is the face (or run of adjacent faces with EXACTLY equal
      // jump, e.g. a profile centred on a cell) whose jump exceeds that of
      // every other face within 2h+1 faces.  The test is local, independent
      // of the scan direction (mirror symmetric) and makes the stencils of
      // two peaks disjoint.  A seed on the flank of a larger feature is not
      // a peak and is left alone: the feature is handled at its own peak.
      Neighbourhood nb;
      Load(L, f, nb);
      const double jp = Jump(L, nb, f);
      int lo = f, hi = f;
      while (lo - 1 >= 1 && f - lo < guard && Jump(L, nb, lo - 1) == jp) --lo;
      while (hi + 1 <= n - 1 && hi - f < guard && Jump(L, nb, hi + 1) == jp) ++hi;
      // Handle each plateau once: at its lowest-index seed face.
      bool earlier_seed = false;
      for (int k = lo; k < f; ++k) earlier_seed = earlier_seed || Compression(L, k) > p_.seed_compression;
      if (earlier_seed) continue;
      bool is_peak = hi - lo < guard;  // a plateau as wide as the guard is no peak
      for (int k = lo - guard; is_peak && k <= hi + guard; ++k)
        if ((k < lo || k > hi) && !(Jump(L, nb, k) < jp)) is_peak = false;
      if (!is_peak) continue;
      ++st.layers_found;

      // ---- Step 3: is the jump contained in the stencil? -----------------
      // X = (jump outside the stencil) / (jump inside the stencil), the
      // outside part summed over the neighbourhood with a window that is
      // flat out to R/2 faces from the peak and falls linearly to zero at
      // R+1.  X measures everything that violates the picture of two uniform
      // states joined by a compact layer: a compression that is still
      // resolved, a smooth wave arriving behind a young shock, a second
      // feature nearby, and the oscillation train of a shock that already
      // has the base scheme's profile.  X is continuous in the data; the
      // tapered window keeps it continuous while a neighbouring feature
      // enters or leaves the neighbourhood.
      double inside = 0.0, outside = 0.0;
      const double flat = 0.5 * R;
      for (int k = lo - R; k <= hi + R; ++k) {
        const int d = k < lo ? lo - k : (k > hi ? k - hi : 0);
        if (d <= h) {
          inside += Jump(L, nb, k);
        } else {
          const double window = d <= flat ? 1.0 : (R + 1 - d) / (R + 1 - flat);
          outside += window * Jump(L, nb, k);
        }
      }
      const double X = outside / inside;  // inside >= jp > 0
      double w_compact = 0.0;
      if (X <= p_.outside_full)
        w_compact = 1.0;
      else if (X < p_.outside_zero)
        w_compact = std::log(p_.outside_zero / X) / std::log(p_.outside_zero / p_.outside_full);
      if (!(w_compact > 0.0)) {  // also catches a non-finite X
        ++st.rejected_length;
        continue;
      }

      // ---- Steps 4-5: the layer is the stencil, peak +/- h faces, and it
      // needs `pad_cells` cells beyond each end for its end states.  Next to
      // a line end there is no such cell: a clamped end cell would lie
      // inside the layer and would not be an end state.
      const int first = lo - h, last = hi + h;  // layer faces
      if (first - 1 - p_.pad_cells < 0 || last + p_.pad_cells > n - 1) {
        ++st.rejected_at_line_end;
        continue;
      }
      CorrectLayer(L, first, last, w_compact, flux, st);
    }
  }

  // Steps 5-10 for the layer of faces lo..hi; `w_compact` is the factor of step 3.
  void CorrectLayer(const FluxLine& L, int lo, int hi, double w_compact, LineVector* flux,
                    FluxCorrectionStats& st) const {
    const int len = hi - lo + 1;
    const double gamma = L.gamma, mu0 = L.mu0, Bn = L.Bn_T;

    // ---- Strength factor (needs no end state). ----------------------------
    double strength = 0.0;  // largest face compression of the layer
    for (int f = lo; f <= hi; ++f) strength = std::max(strength, Compression(L, f));
    const double w_strength = Clamp01(strength / p_.seed_compression - 1.0);
    if (!(w_strength > 0.0)) {
      ++st.rejected_weak;
      return;
    }

    // ---- Step 5: end cells, `pad_cells` beyond the layer. ----------------
    // Cells lo-1 and hi are the cells just outside the layer faces.
    const int ca = lo - 1 - p_.pad_cells;  // both inside the line (checked by Run)
    const int cb = hi + p_.pad_cells;

    // ---- Step 6: layer frame and scales. ---------------------------------
    Primitive qa = L.cells[ca], qb = L.cells[cb];
    const double V = 0.5 * (qa.v.x + qb.v.x);     // frame velocity, lab
    const double wrel = L.face_speed_m_s - V;     // face speed in the layer frame
    qa.v.x -= V;
    qb.v.x -= V;
    const double cfa = Fast(L, ca), cfb = Fast(L, cb);
    const double c0 = std::max(cfa, cfb);
    const double rho0 = 0.5 * (qa.rho + qb.rho);
    const double B0 = c0 * std::sqrt(mu0 * rho0);
    const LineVector S = {rho0, rho0 * c0, rho0 * c0, rho0 * c0, B0, B0, rho0 * c0 * c0};  // U scale
    const LineVector Ua = ShockLayer::ConservedDensities(qa, Bn, gamma, mu0);
    const LineVector Ub = ShockLayer::ConservedDensities(qb, Bn, gamma, mu0);
    const LineVector Fa = ShockLayer::RelativeFlux(qa, Bn, wrel, gamma, mu0);
    const LineVector Fb = ShockLayer::RelativeFlux(qb, Bn, wrel, gamma, mu0);

    // ---- Step 7: speed of the discontinuity and jump-condition residual. -
    // s is the least-squares solution of dF = s dU in the scaled layer-frame
    // norm, i.e. the speed that makes the residual smallest.  A one-component
    // estimate (mass flux over density jump) puts all the noise of that
    // component into every other one and makes the weight flicker.
    double j2 = 0.0, dj = 0.0;
    for (int k = 0; k < kComponents; ++k) {
      const double j = (Ub[k] - Ua[k]) / S[k];
      const double d = (Fb[k] - Fa[k]) / (S[k] * c0);
      j2 += j * j;
      dj += d * j;
    }
    if (!(j2 > 0.0)) {  // identical end states: nothing to correct
      ++st.rejected_weak;
      return;
    }
    const double s = c0 * dj / j2;  // m/s, relative to the faces
    double r2 = 0.0;
    for (int k = 0; k < kComponents; ++k) {
      const double r = (Fb[k] - Fa[k] - s * (Ub[k] - Ua[k])) / (S[k] * c0);
      r2 += r * r;
    }
    const double residual = std::sqrt(r2 / j2);
    double w_residual = 0.0;
    if (residual <= p_.residual_full)
      w_residual = 1.0;
    else if (residual < p_.residual_zero)
      w_residual = std::log(p_.residual_zero / residual) / std::log(p_.residual_zero / p_.residual_full);
    if (!(w_residual > 0.0)) {  // also catches a non-finite residual
      ++st.rejected_jump_conditions;
      return;
    }
    const double w_motion = p_.min_grid_speed > 0.0
                                ? Clamp01(std::fabs(s) / (c0 * p_.min_grid_speed) - 1.0)
                                : (s != 0.0 ? 1.0 : 0.0);
    if (!(w_motion > 0.0)) {
      ++st.rejected_slow_in_grid;
      return;
    }

    // ---- Step 8: Lax conditions of a fast shock (speeds relative to the
    // faces).  Right-running: downstream is the left end a and the fast
    // family u + c_f runs into the shock from behind.  Left-running: mirror.
    const double ua = qa.v.x - wrel, ub = qb.v.x - wrel;
    const Primitive* down = nullptr;
    const LineVector* Fd = nullptr;
    const LineVector* Fu = nullptr;
    int sign = 0;
    if (ua + cfa > s && s > ub + cfb) {
      down = &qa;
      Fd = &Fa;
      Fu = &Fb;
      sign = +1;
    } else if (ub - cfb < s && s < ua - cfa) {
      down = &qb;
      Fd = &Fb;
      Fu = &Fa;
      sign = -1;
    } else {
      ++st.rejected_wave_family;
      return;
    }

    // ---- Step 9: measuring covector at the downstream end state. ---------
    bool ok = false;
    const LineVector ell = ShockLayer::FastLeftEigenvector(*down, Bn, sign, gamma, mu0, &ok);
    LineVector chord;  // F_u - F_d, layer frame
    double den = 0.0, l2 = 0.0, c2 = 0.0;
    for (int k = 0; k < kComponents; ++k) {
      chord[k] = (*Fu)[k] - (*Fd)[k];
      den += ell[k] * chord[k];
      const double ls = ell[k] * S[k] * c0;  // covector in scaled units
      const double cs = chord[k] / (S[k] * c0);
      l2 += ls * ls;
      c2 += cs * cs;
    }
    // The projection is singular if l is orthogonal to the chord.  For a Lax
    // fast shock it is not (l . dU != 0 is the stability condition), so this
    // is a guard far from the working range.
    if (!ok || !(std::fabs(den) > 1e-6 * std::sqrt(l2 * c2))) {
      ++st.rejected_degenerate;
      return;
    }

    // ---- Step 10: move the layer fluxes onto the jump-condition line. ----
    const double weight = w_residual * w_compact * w_strength * w_motion;
    for (int f = lo; f <= hi; ++f) {
      const LineVector F = ShockLayer::ToFrame(flux[f], V);  // layer frame
      double num = 0.0;
      for (int k = 0; k < kComponents; ++k) num += ell[k] * (F[k] - (*Fd)[k]);
      const double g = num / den;
      LineVector delta;
      for (int k = 0; k < kComponents; ++k) delta[k] = weight * ((*Fd)[k] + g * chord[k] - F[k]);
      const LineVector dlab = ShockLayer::ToFrame(delta, -V);  // back to laboratory quantities
      for (int k = 0; k < kComponents; ++k) flux[f][k] += dlab[k];
    }
    ++st.layers_corrected;
    st.faces_corrected += static_cast<std::uint64_t>(len);
    st.max_weight = std::max(st.max_weight, weight);
    st.max_accepted_residual = std::max(st.max_accepted_residual, residual);
    st.longest_layer_faces = std::max(st.longest_layer_faces, len);
  }

  std::string name_;
  ShockLayerParameters p_;
};

}  // namespace

namespace detail {

FluxCorrectionPtr MakeShockLayer(const std::string& name, const ShockLayerParameters& parameters) {
  return std::make_shared<const ShockLayerCorrection>(name, parameters);
}

}  // namespace detail

}  // namespace AMPS::MHD
