// test_ring.cpp -- checks (e) and (f) on the magnetic-ring-1 problem itself:
//   (e) self-convergence: observed order of the bin integrals from three
//       resolutions (128, 256, 512 cells per r0);
//   (f) symmetry under z -> 2 z_c - z, and amplitude scaling: halving the
//       amplitude halves the response up to a nonlinear correction that is
//       itself proportional to the amplitude;
//   plus the supporting facts used by the reference file:
//       * the flank transport obtained by interpolation agrees with the exact
//         time integral of the scheme's own face fluxes on a mesh whose faces
//         coincide with the flanks;
//       * the result does not depend on the domain size (three domains);
//       * the result does not depend on the time step (steps doubled).

#include <cmath>
#include <string>
#include <vector>

#include "amps_mhd_reference_cylindrical/ring_problem.hpp"
#include "test_support.hpp"

namespace cyl = AMPS::MHD::Reference::Cylindrical;
using amhd_cylindrical_test::Reporter;

namespace {

/// sum |a - b| / sum |b| over bins for quantity q; `scale` multiplies a.
double RelDiff(const cyl::RingResult& a, const cyl::RingResult& b, int q, double scale = 1.0) {
  cyl::CompensatedSum diff, norm;
  for (std::size_t k = 0; k < b.bins.size(); ++k) {
    diff.Add(std::fabs(scale * a.bins[k].integral[static_cast<std::size_t>(q)] -
                       b.bins[k].integral[static_cast<std::size_t>(q)]));
    norm.Add(std::fabs(b.bins[k].integral[static_cast<std::size_t>(q)]));
  }
  return diff.value() / norm.value();
}

double WorstRelDiff(const cyl::RingResult& a, const cyl::RingResult& b, double scale = 1.0) {
  double w = 0.0;
  for (int q = 0; q < cyl::kRingQuantities; ++q) w = std::fmax(w, RelDiff(a, b, q, scale));
  return w;
}

std::string Failed(const cyl::RingResult& r) {
  std::string s;
  for (const std::string& f : r.failed_checks) s += (s.empty() ? "" : ", ") + f;
  return s.empty() ? "none" : s;
}

}  // namespace

int main(int argc, char** argv) {
  const bool quick = amhd_cylindrical_test::QuickMode(argc, argv);
  Reporter rep;
  const int coarse = quick ? 64 : 128;

  // ---- (e) self-convergence ----
  cyl::RingConfig c;
  c.cells_per_r0 = coarse;
  const cyl::RingResult r1 = cyl::RunRing(c);
  c.cells_per_r0 = 2 * coarse;
  const cyl::RingResult r2 = cyl::RunRing(c);
  rep.Check(r1.failed_checks.empty() && r2.failed_checks.empty(),
            "self-checks of the two coarser runs", "failed: " + Failed(r1) + " / " + Failed(r2));
  if (!quick) {
    c.cells_per_r0 = 4 * coarse;
    const cyl::RingResult r3 = cyl::RunRing(c);
    rep.Check(r3.failed_checks.empty(), "self-checks of the 512 run", "failed: " + Failed(r3));
    double min_order = 1e300, max_fine = 0.0;
    for (int q = 0; q < cyl::kRingQuantities; ++q) {
      const double d12 = RelDiff(r1, r2, q), d23 = RelDiff(r2, r3, q);
      const double order = std::log2(d12 / d23);
      rep.Info(std::string("(e) ") + cyl::RingQuantityNames()[static_cast<std::size_t>(q)] +
               ": sum|128-256|/N " + Reporter::Num(d12) + ", sum|256-512|/N " +
               Reporter::Num(d23) + ", observed order " + Reporter::Num(order));
      min_order = std::fmin(min_order, order);
      max_fine = std::fmax(max_fine, d23);
    }
    rep.AtLeast("(e) self-convergence: smallest observed order of the 7 quantities", min_order,
                3.5);
    // Two orders of magnitude below the 1 % uncertainty the reference may claim.
    rep.AtMost("(e) self-convergence: largest sum|256-512|/N", max_fine, 1e-4);
    const double fe = std::fabs(r2.flank_inner.energy_J / r3.flank_inner.energy_J - 1.0);
    const double fo = std::fabs(r2.flank_outer.energy_J / r3.flank_outer.energy_J - 1.0);
    rep.AtMost("(e) flank energy transport, 256 against 512 (relative)", std::fmax(fe, fo), 1e-5);
    rep.Check(r3.flank_inner.energy_J > 0.0 && r3.flank_outer.energy_J > 0.0,
              "flank energy transport points away from the ring on both flanks",
              "inner " + Reporter::Num(r3.flank_inner.energy_J) + " J, outer " +
                  Reporter::Num(r3.flank_outer.energy_J) + " J");
  } else {
    rep.AtMost("(e) coarse pair 64 / 128: largest sum|diff|/N (order gate not run)",
               WorstRelDiff(r1, r2), 2e-2);
    rep.NotRun("(e) observed self-convergence order on 128/256/512", "reduced --quick mode");
  }

  // ---- (f) mirror symmetry ----
  // The scheme has no preferred z direction; only rounding breaks the
  // symmetry: about steps * epsilon / (relative perturbation 1e-2).
  rep.AtMost("(f) z-mirror asymmetry of the bins, coarse run", r1.z_mirror_asymmetry, 1e-10);
  rep.AtMost("(f) z-mirror asymmetry of the bins, finer run", r2.z_mirror_asymmetry, 1e-10);
  rep.AtMost("(f) z-momentum through the flanks vanishes by symmetry [fraction of N_rho_vz]",
             std::fmax(std::fabs(r2.flank_inner.z_momentum_kg_m_s),
                       std::fabs(r2.flank_outer.z_momentum_kg_m_s)) /
                 r2.norm[cyl::kRingMomentumZ],
             1e-10);

  // ---- (f) amplitude scaling ----
  {
    cyl::RingConfig ca;
    ca.cells_per_r0 = coarse;
    ca.amplitude = 0.1;
    const cyl::RingResult h = cyl::RunRing(ca);
    ca.amplitude = 0.05;
    const cyl::RingResult qtr = cyl::RunRing(ca);
    // r(A) = q(A)/A = r_lin + A r_1 + O(A^2):
    //   2 q(0.1) - q(0.2)  = -0.2 (0.1 r_1) + ...,  4 q(0.05) - 2 q(0.1) = -0.2 (0.05 r_1) + ...
    double worst_half = 0.0, min_ratio = 1e300, max_ratio = 0.0;
    for (int q = 0; q < cyl::kRingQuantities; ++q) {
      const double d_half = RelDiff(h, r1, q, 2.0);           // |2 q(0.1) - q(0.2)| / |q(0.2)|
      cyl::CompensatedSum d_quarter, norm;
      for (std::size_t k = 0; k < r1.bins.size(); ++k) {
        const std::size_t qq = static_cast<std::size_t>(q);
        d_quarter.Add(std::fabs(4.0 * qtr.bins[k].integral[qq] - 2.0 * h.bins[k].integral[qq]));
        norm.Add(std::fabs(r1.bins[k].integral[qq]));
      }
      const double ratio = (d_quarter.value() / norm.value()) / d_half;
      rep.Info(std::string("(f) ") + cyl::RingQuantityNames()[static_cast<std::size_t>(q)] +
               ": |2 q(0.1) - q(0.2)|/N = " + Reporter::Num(d_half) +
               ", ratio of the next halving " + Reporter::Num(ratio));
      worst_half = std::fmax(worst_half, d_half);
      min_ratio = std::fmin(min_ratio, ratio);
      max_ratio = std::fmax(max_ratio, ratio);
    }
    // The nonlinear correction is O(A) = at most a few tens of per cent of
    // the response at A = 0.2 and must itself halve with the amplitude.
    rep.AtMost("(f) halving the amplitude halves the response within the nonlinear correction",
               worst_half, 0.2);
    rep.AtLeast("(f) the response is not exactly linear (nonlinear terms are active)", worst_half,
                1e-3);
    rep.Within("(f) the nonlinear correction halves with the amplitude: smallest ratio",
               min_ratio, 0.4, 0.6);
    rep.Within("(f) the nonlinear correction halves with the amplitude: largest ratio",
               max_ratio, 0.4, 0.6);
  }

  // ---- flank transport: interpolation against the scheme's face fluxes ----
  {
    // 10 x 10 bins make meshes of 100 and 200 cells per r0 admissible; their
    // faces coincide with R = 1.34, 1.46 and z = 0.4, 0.6.
    cyl::RingConfig cf;
    cf.bins_r = 10;
    cf.bins_z = 10;
    std::vector<double> mismatch;
    for (int cells : (quick ? std::vector<int>{100} : std::vector<int>{100, 200})) {
      cf.cells_per_r0 = cells;
      const cyl::RingResult r = cyl::RunRing(cf);
      rep.Check(r.flank_inner.face_aligned && r.flank_outer.face_aligned,
                "flanks coincide with faces at " + std::to_string(cells) + " cells per r0",
                r.flank_inner.face_aligned && r.flank_outer.face_aligned ? "yes" : "no");
      const double m =
          std::fmax(std::fmax(std::fabs(r.flank_inner.energy_J / r.flank_inner.energy_face_J - 1.0),
                              std::fabs(r.flank_outer.energy_J / r.flank_outer.energy_face_J - 1.0)),
                    std::fmax(std::fabs(r.flank_inner.mass_kg / r.flank_inner.mass_face_kg - 1.0),
                              std::fabs(r.flank_outer.mass_kg / r.flank_outer.mass_face_kg - 1.0)));
      mismatch.push_back(m);
      rep.Info("flank transport at " + std::to_string(cells) +
               " cells per r0: interpolated vs face receipts, worst relative mismatch " +
               Reporter::Num(m) + " (inner energy " + Reporter::Num(r.flank_inner.energy_J) +
               " J, outer " + Reporter::Num(r.flank_outer.energy_J) + " J)");
    }
    // Both are fourth-order approximations of the same integral.
    rep.AtMost("flank transport: interpolation vs face receipts at 100 cells per r0",
               mismatch[0], 2e-3);
    if (!quick) {
      rep.AtMost("flank transport: interpolation vs face receipts at 200 cells per r0",
                 mismatch[1], 2e-4);
      rep.AtLeast("flank transport: the mismatch converges (observed order)",
                  std::log2(mismatch[0] / mismatch[1]), 3.0);
    }
  }

  // ---- domain independence ----
  {
    cyl::RingConfig cd;
    cd.cells_per_r0 = coarse;
    cd.r_min = 0.65;
    cd.r_max = 2.15;
    cd.z_min = -0.25;
    cd.z_max = 1.25;
    const cyl::RingResult large = cyl::RunRing(cd);
    // Half width 0.40625 r0 = 26 cells at 64 cells per r0.
    cd.r_min = 1.4 - 0.40625;
    cd.r_max = 1.4 + 0.40625;
    cd.z_min = 0.5 - 0.40625;
    cd.z_max = 0.5 + 0.40625;
    const cyl::RingResult small = cyl::RunRing(cd);
    rep.Info("largest boundary perturbation: default " +
             Reporter::Num(r1.boundary_max_rel_perturbation) + ", large " +
             Reporter::Num(large.boundary_max_rel_perturbation) + ", small " +
             Reporter::Num(small.boundary_max_rel_perturbation));
    rep.Check(large.failed_checks.empty(), "self-checks on the larger domain",
              "failed: " + Failed(large));
    // The brief asks for < 0.1 %; with an undisturbed boundary the change is
    // rounding only.
    rep.AtMost("domain independence: larger domain [0.65, 2.15] x [-0.25, 1.25], sum|diff|/N",
               WorstRelDiff(large, r1), 1e-9);
    rep.AtMost("domain independence: smaller domain (half width 0.40625 r0), sum|diff|/N",
               WorstRelDiff(small, r1), 1e-9);
    rep.AtMost("domain independence: flank energy, larger domain (relative)",
               std::fmax(std::fabs(large.flank_inner.energy_J / r1.flank_inner.energy_J - 1.0),
                         std::fabs(large.flank_outer.energy_J / r1.flank_outer.energy_J - 1.0)),
               1e-9);
  }

  // ---- time-step independence ----
  {
    cyl::RingConfig ct;
    ct.cells_per_r0 = coarse;
    ct.steps = 2 * r1.steps;
    const cyl::RingResult half_dt = cyl::RunRing(ct);
    const double d = WorstRelDiff(half_dt, r1);
    rep.Info("time step halved at " + std::to_string(coarse) + " cells per r0: sum|diff|/N = " +
             Reporter::Num(d) + "; mesh refinement changes it by " +
             Reporter::Num(WorstRelDiff(r1, r2)));
    // The time-integration error must not dominate: smaller than the change
    // caused by refining the mesh.
    rep.AtMost("time-step independence: halving dt changes less than refining the mesh (ratio)",
               d / WorstRelDiff(r1, r2), 0.5);
  }
  return rep.Finish("test_ring");
}
