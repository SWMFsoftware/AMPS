// linear_ring.cpp -- Hankel-Fourier evaluation of the linear magnetic-ring
// solution.  The formulas are stated in linear_ring.hpp; this file documents
// the quadrature.
//
// Bin integral of a field  f = int k dk int (dkappa/pi) G_R G_z amp(k, kappa, t)
// J_n(k R) trig(kappa z'):
//   int_bin f 2 pi R dR dz = 2 int k dk G_R(k) IR_n(k; bin)
//                              int dkappa G_z(kappa) amp IZ(kappa; bin),
//   IR_0 = int J0(k R) R dR = [R J1(k R)] / k            (closed form),
//   IR_1 = int J1(k R) R dR                              (Gauss-Legendre),
//   IZ_c = int cos(kappa z') dz = 2 cos(kappa m) sin(kappa h) / kappa,
//   IZ_s = int sin(kappa z') dz = 2 sin(kappa m) sin(kappa h) / kappa,
// with m the bin's mid height relative to the ring and h its half height (the
// product forms avoid the cancellation of the antiderivative at small kappa).
// The kappa integral is done first for every k (it does not depend on the
// radial bin), then the k integral.

#include "amps_mhd_reference_cylindrical/linear_ring.hpp"

#include <cmath>
#include <string>

namespace AMPS::MHD::Reference::Cylindrical {

namespace {

constexpr const char* kWhere = "Cylindrical::SolveLinearRing";
const double kPi = std::acos(-1.0);

/// Composite Gauss-Legendre rule on [0, upper]: uniform panels of width
/// <= panel, the first one subdivided geometrically (halving `levels` times
/// towards zero).
void MakeGradedRule(double upper, double panel, int levels, const GaussLegendreRule& g,
                    std::vector<double>& x, std::vector<double>& w) {
  const int n_uniform = static_cast<int>(std::ceil(upper / panel));
  const double width = upper / n_uniform;
  std::vector<double> edges;
  edges.push_back(0.0);
  for (int l = levels; l >= 1; --l) edges.push_back(width / std::pow(2.0, l));
  for (int p = 1; p <= n_uniform; ++p) edges.push_back(p * width);
  x.clear();
  w.clear();
  for (std::size_t e = 0; e + 1 < edges.size(); ++e) {
    const double lo = edges[e], len = edges[e + 1] - edges[e];
    for (std::size_t a = 0; a < g.x.size(); ++a) {
      x.push_back(lo + (0.5 + g.x[a]) * len);
      w.push_back(g.w[a] * len);
    }
  }
}

}  // namespace

LinearRingResult SolveLinearRing(const RingConfig& c, double t_s,
                                 const LinearRingOptions& opt) {
  if (!(t_s >= 0.0) || !std::isfinite(t_s))
    throw ReferenceError(ErrorKind::kInvalidInput, kWhere, "time must be >= 0");
  if (!(opt.cutoff_sigmas > 0.0) || !(opt.radial_extent_sigmas > 0.0) ||
      !(opt.panel_phase_rad > 0.0) || opt.gauss_points < 2 || opt.bin_gauss_points < 2 ||
      opt.grading_levels < 0 || opt.grading_levels > 40)
    throw ReferenceError(ErrorKind::kInvalidInput, kWhere, "invalid quadrature options");
  if (!(c.sigma > 0.0) || !(c.r0_m > 0.0) || !(c.gamma > 1.0) || c.bins_r < 1 || c.bins_z < 1 ||
      !(c.window_r_hi > c.window_r_lo) || !(c.window_z_hi > c.window_z_lo))
    throw ReferenceError(ErrorKind::kInvalidInput, kWhere, "invalid problem parameters");

  const double r0 = c.r0_m;
  const double sigma = c.sigma * r0, rc = c.ring_r * r0, zc = c.ring_z * r0;
  const double rho0 = c.rho0_kg_m3, gamma = c.gamma, mu0 = c.mu0_H_m;
  const double a2 = c.sound_speed_m_s * c.sound_speed_m_s;
  const double va2 = c.alfven_speed_m_s * c.alfven_speed_m_s;
  const double b0 = RingAxialField_T(c), p0 = RingPressure_Pa(c);
  const double y0 = -1.0 / gamma;
  // Enthalpy-like factor of the first-order energy flux, E0 + P_t0.
  const double flux_factor = gamma * p0 / (gamma - 1.0) + b0 * b0 / mu0;

  const double r_lo = rc - opt.radial_extent_sigmas * sigma;
  const double r_hi = rc + opt.radial_extent_sigmas * sigma;
  if (!(r_lo > 0.0))
    throw ReferenceError(ErrorKind::kInvalidInput, kWhere,
                         "radial quadrature range reaches the axis");

  // Geometry of bins and flanks [m].
  const int nbr = c.bins_r, nbz = c.bins_z;
  std::vector<double> r_edge(static_cast<std::size_t>(nbr + 1)), z_edge(static_cast<std::size_t>(nbz + 1));
  for (int i = 0; i <= nbr; ++i)
    r_edge[static_cast<std::size_t>(i)] =
        r0 * (c.window_r_lo + (c.window_r_hi - c.window_r_lo) * i / nbr);
  for (int j = 0; j <= nbz; ++j)
    z_edge[static_cast<std::size_t>(j)] =
        r0 * (c.window_z_lo + (c.window_z_hi - c.window_z_lo) * j / nbz);
  const double flank_r[2] = {c.flank_inner_r * r0, c.flank_outer_r * r0};
  const double flank_za = c.flank_z_lo * r0 - zc, flank_zb = c.flank_z_hi * r0 - zc;

  // Panel widths from the largest phase rates of the oscillatory factors:
  //   in k:     J(k R) G_R(k) ~ cos(k (R + R'))  with R, R' up to the largest radius used;
  //   in kappa: trig(kappa z') with |z'| up to the largest height used;
  //   in R:     J0(k R) with k up to the cutoff.
  const double k_max = opt.cutoff_sigmas / sigma;
  double r_big = std::fmax(r_edge.back(), r_hi);
  r_big = std::fmax(r_big, flank_r[1]);
  double z_big = std::fmax(std::fabs(z_edge.front() - zc), std::fabs(z_edge.back() - zc));
  z_big = std::fmax(z_big, std::fmax(std::fabs(flank_za), std::fabs(flank_zb)));
  const GaussLegendreRule g = MakeGaussLegendreRule(opt.gauss_points);
  std::vector<double> kx, kw, qx, qw;
  MakeGradedRule(k_max, opt.panel_phase_rad / (2.0 * r_big), opt.grading_levels, g, kx, kw);
  MakeGradedRule(k_max, opt.panel_phase_rad / z_big, opt.grading_levels, g, qx, qw);
  // Radial rule for G_R: panels no wider than the phase bound at the cutoff
  // and no wider than sigma/2 (resolution of the Gaussian itself).
  std::vector<double> rx, rw;
  {
    const double panel = std::fmin(opt.panel_phase_rad / k_max, 0.5 * sigma);
    const int n = static_cast<int>(std::ceil((r_hi - r_lo) / panel));
    const double len = (r_hi - r_lo) / n;
    for (int p = 0; p < n; ++p)
      for (std::size_t a = 0; a < g.x.size(); ++a) {
        rx.push_back(r_lo + (p + 0.5 + g.x[a]) * len);
        rw.push_back(g.w[a] * len);
      }
  }
  const GaussLegendreRule gb = MakeGaussLegendreRule(opt.bin_gauss_points);

  // kappa tables.
  const std::size_t nq = qx.size();
  std::vector<double> gz(nq), izc(nq * static_cast<std::size_t>(nbz)),
      izs(nq * static_cast<std::size_t>(nbz)), izc_flank(nq);
  for (std::size_t q = 0; q < nq; ++q) {
    const double kap = qx[q];
    gz[q] = sigma * std::sqrt(2.0 * kPi) * std::exp(-0.5 * sigma * sigma * kap * kap);
    for (int j = 0; j < nbz; ++j) {
      const double za = z_edge[static_cast<std::size_t>(j)] - zc;
      const double zb = z_edge[static_cast<std::size_t>(j + 1)] - zc;
      const double mid = 0.5 * (za + zb), half = 0.5 * (zb - za);
      const double s = 2.0 * std::sin(kap * half) / kap;
      izc[q * static_cast<std::size_t>(nbz) + static_cast<std::size_t>(j)] = std::cos(kap * mid) * s;
      izs[q * static_cast<std::size_t>(nbz) + static_cast<std::size_t>(j)] = std::sin(kap * mid) * s;
    }
    izc_flank[q] = 2.0 * std::cos(kap * 0.5 * (flank_za + flank_zb)) *
                   std::sin(kap * 0.5 * (flank_zb - flank_za)) / kap;
  }

  // Accumulators: bins[quantity][ir * nbz + iz].
  const std::size_t nbins = static_cast<std::size_t>(nbr) * static_cast<std::size_t>(nbz);
  std::array<std::vector<CompensatedSum>, kRingQuantities> acc;
  for (auto& v : acc) v.assign(nbins, CompensatedSum());
  CompensatedSum flank_disp[2];  // int k dk G_R J1(k R_f) int dkappa G_z X IZ_c

  std::vector<double> t_p(static_cast<std::size_t>(nbz)), t_rho(static_cast<std::size_t>(nbz)),
      t_bz(static_cast<std::size_t>(nbz)), t_br(static_cast<std::size_t>(nbz)),
      t_vr(static_cast<std::size_t>(nbz)), t_vz(static_cast<std::size_t>(nbz));
  std::vector<double> ir0(static_cast<std::size_t>(nbr)), ir1(static_cast<std::size_t>(nbr));

  for (std::size_t ik = 0; ik < kx.size(); ++ik) {
    const double k = kx[ik];
    // G_R(k) by quadrature.
    double j0 = 0.0, j1 = 0.0;
    CompensatedSum gr_sum;
    for (std::size_t m = 0; m < rx.size(); ++m) {
      BesselJ01(k * rx[m], j0, j1);
      const double d = rx[m] - rc;
      gr_sum.Add(rw[m] * std::exp(-d * d / (2.0 * sigma * sigma)) * j0 * rx[m]);
    }
    const double gr = gr_sum.value();
    // Radial bin integrals.
    double edge_prev = 0.0;
    for (int i = 0; i <= nbr; ++i) {
      const double re = r_edge[static_cast<std::size_t>(i)];
      BesselJ01(k * re, j0, j1);
      const double edge = re * j1;
      if (i > 0) ir0[static_cast<std::size_t>(i - 1)] = (edge - edge_prev) / k;
      edge_prev = edge;
    }
    for (int i = 0; i < nbr; ++i) {
      const double ra = r_edge[static_cast<std::size_t>(i)];
      const double len = r_edge[static_cast<std::size_t>(i + 1)] - ra;
      double sum = 0.0;
      for (std::size_t a = 0; a < gb.x.size(); ++a) {
        const double r = ra + (0.5 + gb.x[a]) * len;
        BesselJ01(k * r, j0, j1);
        sum += gb.w[a] * len * r * j1;
      }
      ir1[static_cast<std::size_t>(i)] = sum;
    }
    double flank_j1[2];
    for (int f = 0; f < 2; ++f) {
      BesselJ01(k * flank_r[f], j0, j1);
      flank_j1[f] = j1;
    }

    // kappa integral for this k.
    for (int j = 0; j < nbz; ++j) {
      const std::size_t jj = static_cast<std::size_t>(j);
      t_p[jj] = t_rho[jj] = t_bz[jj] = t_br[jj] = t_vr[jj] = t_vz[jj] = 0.0;
    }
    double t_flank = 0.0;
    for (std::size_t q = 0; q < nq; ++q) {
      const double kap = qx[q];
      const double k2 = k * k + kap * kap;
      const double A = a2 * k * k + va2 * k2, B = a2 * k * kap, C = a2 * kap * kap;
      const double diff = A - C;
      const double D = std::sqrt(diff * diff + 4.0 * B * B);
      const double wf2 = 0.5 * (A + C + D);
      const double wf = std::sqrt(wf2);
      // ws^2 = (A C - B^2)/wf^2 = a^2 vA^2 kappa^2 (k^2 + kappa^2)/wf^2.
      const double ws_over_kap = std::sqrt(a2 * va2 * k2) / wf;
      const double ws = ws_over_kap * kap;
      // Weights of the fast and slow branch in Y (they sum to one); the small
      // one is computed without cancellation.
      double fast_w, slow_w;
      if (diff >= 0.0) {
        fast_w = 2.0 * B * B / (D * (D + diff));
        slow_w = (D + diff) / (2.0 * D);
      } else {
        fast_w = (D - diff) / (2.0 * D);
        slow_w = 2.0 * B * B / (D * (D - diff));
      }
      const double cf = std::cos(wf * t_s), cs = std::cos(ws * t_s);
      const double sf = std::sin(wf * t_s), ss = std::sin(ws * t_s);
      const double xk = a2 * k / D;  // X = y0 xk (cf - cs)
      const double X = y0 * xk * (cf - cs);
      const double Y = y0 * (fast_w * cf + slow_w * cs);
      const double Xdot = -y0 * xk * (wf * sf - ws * ss);
      // (dY/dt)/kappa: fast_w/kappa is regular (fast_w ~ kappa^2 for
      // kappa -> 0 when diff >= 0), and ws/kappa is regular.
      const double fast_w_over_kap =
          (diff >= 0.0) ? 2.0 * a2 * a2 * k * k * kap / (D * (D + diff)) : fast_w / kap;
      const double Zdot = -y0 * (fast_w_over_kap * wf * sf + slow_w * ws_over_kap * ss);
      const double compression = k * X + Y;
      const double weight = qw[q] * gz[q];
      const double a_p = -gamma * p0 * compression * weight;
      const double a_rho = -rho0 * (compression - y0) * weight;
      const double a_bz = -b0 * k * X * weight;
      const double a_br = -b0 * kap * X * weight;
      const double a_vr = rho0 * Xdot * weight;
      const double a_vz = rho0 * Zdot * weight;
      const double* zc_row = &izc[q * static_cast<std::size_t>(nbz)];
      const double* zs_row = &izs[q * static_cast<std::size_t>(nbz)];
      for (int j = 0; j < nbz; ++j) {
        const std::size_t jj = static_cast<std::size_t>(j);
        t_p[jj] += a_p * zc_row[jj];
        t_rho[jj] += a_rho * zc_row[jj];
        t_bz[jj] += a_bz * zc_row[jj];
        t_vr[jj] += a_vr * zc_row[jj];
        t_br[jj] += a_br * zs_row[jj];
        t_vz[jj] += a_vz * zs_row[jj];
      }
      t_flank += X * weight * izc_flank[q];
    }

    // k integral: measure 2 k dk G_R(k) (2 = 2 pi from the azimuth times 1/pi
    // from the cosine transform).
    const double wk = 2.0 * kw[ik] * k * gr;
    for (int i = 0; i < nbr; ++i) {
      const double f0 = wk * ir0[static_cast<std::size_t>(i)];
      const double f1 = wk * ir1[static_cast<std::size_t>(i)];
      for (int j = 0; j < nbz; ++j) {
        const std::size_t jj = static_cast<std::size_t>(j);
        const std::size_t bin = static_cast<std::size_t>(i) * static_cast<std::size_t>(nbz) + jj;
        acc[kRingPressure][bin].Add(f0 * t_p[jj]);
        acc[kRingDensity][bin].Add(f0 * t_rho[jj]);
        acc[kRingFieldZ][bin].Add(f0 * t_bz[jj]);
        acc[kRingMomentumZ][bin].Add(f0 * t_vz[jj]);
        acc[kRingMomentumR][bin].Add(f1 * t_vr[jj]);
        acc[kRingFieldR][bin].Add(f1 * t_br[jj]);
      }
    }
    for (int f = 0; f < 2; ++f) flank_disp[f].Add(wk * flank_j1[f] * t_flank);
  }

  LinearRingResult out;
  out.k_points = static_cast<int>(kx.size());
  out.kappa_points = static_cast<int>(nq);
  out.radial_points = static_cast<int>(rx.size());
  out.bins.resize(nbins);
  for (int i = 0; i < nbr; ++i)
    for (int j = 0; j < nbz; ++j) {
      const std::size_t bin = static_cast<std::size_t>(i) * static_cast<std::size_t>(nbz) +
                              static_cast<std::size_t>(j);
      RingBin& b = out.bins[bin];
      b.ir = i;
      b.iz = j;
      b.r_lo_m = r_edge[static_cast<std::size_t>(i)];
      b.r_hi_m = r_edge[static_cast<std::size_t>(i + 1)];
      b.z_lo_m = z_edge[static_cast<std::size_t>(j)];
      b.z_hi_m = z_edge[static_cast<std::size_t>(j + 1)];
      b.volume_m3 = kPi * (b.r_hi_m - b.r_lo_m) * (b.r_hi_m + b.r_lo_m) * (b.z_hi_m - b.z_lo_m);
      for (int q = 0; q < kRingQuantities; ++q)
        if (q != kRingEnergy)
          b.integral[static_cast<std::size_t>(q)] = acc[static_cast<std::size_t>(q)][bin].value();
      // First-order energy perturbation: thermal plus B0 . delta B / mu0.
      b.integral[kRingEnergy] =
          b.integral[kRingPressure] / (gamma - 1.0) + b0 * b.integral[kRingFieldZ] / mu0;
    }
  for (int q = 0; q < kRingQuantities; ++q) {
    CompensatedSum sum;
    for (const RingBin& b : out.bins) sum.Add(std::fabs(b.integral[static_cast<std::size_t>(q)]));
    out.norm[static_cast<std::size_t>(q)] = sum.value();
  }
  // Flank transport along the normal away from the ring.  With the measure
  // 2 k dk used above (2 pi times the transform measure k dk dkappa/pi),
  //   flank_disp = 2 pi * int_{flank} xi_R(R_f, z, t) dz,
  // so the volume displaced through the full cylinder, 2 pi R_f int xi_R dz,
  // is R_f * flank_disp [m^3 per unit amplitude].
  for (int f = 0; f < 2; ++f) {
    const double sign = (flank_r[f] < rc) ? -1.0 : 1.0;
    const double displaced_volume = sign * flank_r[f] * flank_disp[f].value();  // m^3
    (f == 0 ? out.flank_inner_energy_J : out.flank_outer_energy_J) =
        flux_factor * displaced_volume;
    (f == 0 ? out.flank_inner_mass_kg : out.flank_outer_mass_kg) = rho0 * displaced_volume;
  }
  return out;
}

}  // namespace AMPS::MHD::Reference::Cylindrical
