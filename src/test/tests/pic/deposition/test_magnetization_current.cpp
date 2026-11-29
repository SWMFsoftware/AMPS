// Stand-alone verification of the tensor-product CIC shape-function gradient
// and the guiding-centre (GC) magnetization-current deposit implemented in
// src/pic/pic_deposition_kernels.h:
//
//   TrilinearWeightGradients(xi,h,G)       G[c][d] = dS_c/dx_d (X)  [1/length]
//   DepositMagnetizationCurrent(xi,h,m,K)  K[c]    = m x grad S_c(X) [m/length]
//
// Corner order is c = ix + 2*iy + 4*iz.  xi is the dimensionless coordinate
// inside one cell; values in [-tol, 1+tol]^3 (tol = 32e-15) are accepted and
// clipped to [0,1]^3, others return OutsideDomain.  h is the physical cell size
// along x, y, z (any consistent length unit).  ECSIM::ProcessCell sums K over
// the GC markers of a cell with m_p = -mu_p w_p b_p and adds c*K/V to the
// corner current (c = 1 in SI); that caller-side wiring is NOT exercised here.
//
// Every oracle below avoids the kernel's own tensor-product arithmetic:
//   * finite differences of the separately implemented TrilinearWeights
//     (exact for a function that is linear in each coordinate separately);
//   * the partition-of-unity and linear-reproduction identities of CIC;
//   * a monomial-basis trilinear interpolant with analytic derivatives, and the
//     closed-form curl of an affine field;
//   * the analytic magnetization current curl(-mu n(x) z) = mu n'(x) y of a
//     regular sub-lattice of dipoles (midpoint quadrature is exact here);
//   * the documented typed Status contract with sentinel-filled outputs.
// Randomized samples come from a fixed-seed std::mt19937_64 mapped to [0,1)
// with an explicit 53-bit construction, so the inputs do not depend on the
// standard library's distribution implementation.  Every tolerance is a
// stated multiple of an a-priori floating-point rounding bound; README.md
// gives each bound.  u below is the binary64 unit roundoff 2^-53.

#include "test_harness.h"
#include "pic_deposition_kernels.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <initializer_list>
#include <limits>
#include <random>
#include <string>
#include <vector>

namespace {

namespace DK = PIC::DepositionKernels;
using DK::Status;

// Documented default acceptance tolerance of both kernels.
const double kDomainTolerance = 32.0e-15;

int Bit(int corner, int dimension) { return (corner >> dimension) & 1; }

const char* StatusName(Status status) {
  switch (status) {
    case Status::Success: return "Success";
    case Status::InvalidArgument: return "InvalidArgument";
    case Status::OutsideDomain: return "OutsideDomain";
  }
  return "unknown";
}

// One evidence line per measured quantity.  The adapter only parses
// "[ID] PASS|FAIL" records, so these lines are retained in the transcript
// without being mistaken for case results.
void Metric(const char* id, const char* name, double value, double limit) {
  std::printf("METRIC %s %s=%.6e limit=%.6e\n", id, name, value, limit);
}

class Random {
 public:
  explicit Random(std::uint64_t seed) : engine_(seed) {}
  // [0,1) from the top 53 bits of the 64-bit Mersenne-twister output.
  double Uniform() {
    return std::ldexp(static_cast<double>(engine_() >> 11), -53);
  }
  double Uniform(double low, double high) {
    return low + (high - low) * Uniform();
  }
  // 10^U(low_exponent, high_exponent): anisotropic, multi-decade cell sizes.
  double LogUniform(double low_exponent, double high_exponent) {
    return std::pow(10.0, Uniform(low_exponent, high_exponent));
  }

 private:
  std::mt19937_64 engine_;
};

// Coordinates for identity checks: 15 % exact 0, 15 % exact 1, otherwise a
// random interior value, so faces, edges and vertices are always sampled.
double FaceBiasedCoordinate(Random& random) {
  const double select = random.Uniform();
  if (select < 0.15) return 0.0;
  if (select < 0.30) return 1.0;
  return random.Uniform();
}

double MaxAbs3(const double v[3]) {
  return std::max(std::fabs(v[0]), std::max(std::fabs(v[1]), std::fabs(v[2])));
}

// Independent trilinear interpolant in the monomial basis
//   f(u,v,w) = a0 + a1 u + a2 v + a3 w + a4 uv + a5 uw + a6 vw + a7 uvw,
// with coefficients from inclusion-exclusion of the corner values f_c
// (c = ix + 2 iy + 4 iz).  This is a different algebraic form from the
// kernel's tensor product s_x s_y s_z, so a wrong corner sign, order or
// derivative factor in the kernel cannot cancel against the oracle.
struct MonomialTrilinear {
  double a[8];
  explicit MonomialTrilinear(const double f[8]) {
    a[0] = f[0];
    a[1] = f[1] - f[0];
    a[2] = f[2] - f[0];
    a[3] = f[4] - f[0];
    a[4] = f[3] - f[1] - f[2] + f[0];
    a[5] = f[5] - f[1] - f[4] + f[0];
    a[6] = f[6] - f[2] - f[4] + f[0];
    a[7] = f[7] - f[3] - f[5] - f[6] + f[1] + f[2] + f[4] - f[0];
  }
  // Analytic partial derivatives with respect to the dimensionless u, v, w.
  double DerivativeU(double v, double w) const {
    return a[1] + a[4] * v + a[5] * w + a[7] * v * w;
  }
  double DerivativeV(double u, double w) const {
    return a[2] + a[4] * u + a[6] * w + a[7] * u * w;
  }
  double DerivativeW(double u, double v) const {
    return a[3] + a[5] * u + a[6] * v + a[7] * u * v;
  }
};

// m . (curl E_h)(X) for the independently coded trilinear interpolant E_h of
// the corner field E_c, evaluated at the dimensionless point u in [0,1]^3 of a
// cell with physical sizes h:  d/dx_d = (1/h_d) d/du_d.
double MomentDotCurlInterpolant(const double moment[3], const double field[8][3],
                                const double u[3], const double h[3]) {
  double fx[8], fy[8], fz[8];
  for (int c = 0; c < 8; ++c) {
    fx[c] = field[c][0];
    fy[c] = field[c][1];
    fz[c] = field[c][2];
  }
  const MonomialTrilinear ex(fx), ey(fy), ez(fz);
  const double dEz_dy = ez.DerivativeV(u[0], u[2]) / h[1];
  const double dEy_dz = ey.DerivativeW(u[0], u[1]) / h[2];
  const double dEx_dz = ex.DerivativeW(u[0], u[1]) / h[2];
  const double dEz_dx = ez.DerivativeU(u[1], u[2]) / h[0];
  const double dEy_dx = ey.DerivativeU(u[1], u[2]) / h[0];
  const double dEx_dy = ex.DerivativeV(u[0], u[2]) / h[1];
  return moment[0] * (dEz_dy - dEy_dz) + moment[1] * (dEx_dz - dEz_dx) +
         moment[2] * (dEy_dx - dEx_dy);
}

// Finite-difference oracle for dS_c/dx_d from the production TrilinearWeights.
// S_c is linear in xi_d for fixed other coordinates, so a forward, backward
// or central difference is free of truncation error; the realized step
// (xi_plus - xi_minus) is used so the representation of xi +- step is not an
// error source.  side = -1 forward from xi (face 0), +1 backward (face 1),
// 0 central.
void WeightDifference(const double xi[3], int dimension, int side, double step,
                      const double h[3], double derivative[8]) {
  double plus[3] = {xi[0], xi[1], xi[2]};
  double minus[3] = {xi[0], xi[1], xi[2]};
  if (side <= 0) plus[dimension] += step;
  if (side >= 0) minus[dimension] -= step;
  double weight_plus[8], weight_minus[8];
  if (DK::TrilinearWeights(plus, weight_plus) != Status::Success ||
      DK::TrilinearWeights(minus, weight_minus) != Status::Success) {
    throw AMPS::Test::Failure("finite-difference stencil left the cell");
  }
  const double realized = plus[dimension] - minus[dimension];
  for (int c = 0; c < 8; ++c) {
    derivative[c] = (weight_plus[c] - weight_minus[c]) / (realized * h[dimension]);
  }
}

const double kSentinel = -6.02214076e23;

void FillSentinel(double values[8][3]) {
  for (int c = 0; c < 8; ++c)
    for (int d = 0; d < 3; ++d) values[c][d] = kSentinel;
}

bool AllSentinel(const double values[8][3]) {
  for (int c = 0; c < 8; ++c)
    for (int d = 0; d < 3; ++d)
      if (!(values[c][d] == kSentinel)) return false;
  return true;
}

void ExpectRejected(Status observed, Status expected, const double output[8][3],
                    const std::string& what) {
  if (observed != expected) {
    throw AMPS::Test::Failure("status for " + what + ": got " +
                              StatusName(observed) + ", expected " +
                              StatusName(expected));
  }
  if (output != nullptr && !AllSentinel(output)) {
    throw AMPS::Test::Failure("rejected call wrote its output: " + what);
  }
}

}  // namespace

// ---------------------------------------------------------------------------
// 1. Gradient against finite differences of the production weights.
// ---------------------------------------------------------------------------
AMPS_TEST_CASE("PIC-DEPOSITION-GRADIENT-FD-001",
               "CIC shape gradients equal truncation-free central differences of production weights at anisotropic h") {
  const char* id = "PIC-DEPOSITION-GRADIENT-FD-001";
  const int samples = 2000;
  const double step = 0.125;  // dimensionless; no truncation for linear S_c(xi_d)
  // |G - FD| * h_d: a-priori rounding bound ~36u = 4.0e-15; limit = 25x bound.
  const double limit = 1.0e-13;
  Random random(UINT64_C(20261127001));
  double worst = 0.0;
  for (int sample = 0; sample < samples; ++sample) {
    double xi[3], h[3];
    for (int d = 0; d < 3; ++d) {
      xi[d] = random.Uniform(step, 1.0 - step);
      h[d] = random.LogUniform(-3.0, 3.0);
    }
    double gradient[8][3];
    AMPS_EXPECT_TRUE(DK::TrilinearWeightGradients(xi, h, gradient) == Status::Success);
    for (int d = 0; d < 3; ++d) {
      double difference[8];
      WeightDifference(xi, d, 0, step, h, difference);
      for (int c = 0; c < 8; ++c) {
        worst = std::max(worst, std::fabs(gradient[c][d] - difference[c]) * h[d]);
        AMPS_EXPECT_NEAR(gradient[c][d], difference[c], limit / h[d]);
      }
    }
  }
  Metric(id, "max_abs_gradient_error_times_h", worst, limit);
}

// ---------------------------------------------------------------------------
// 2. Partition identities: sum_c grad S_c = 0, sum_c K_c = 0, and the first
//    moment (1/2) sum_c x_c x K_c = m (the deposit carries the dipole moment).
// ---------------------------------------------------------------------------
AMPS_TEST_CASE("PIC-DEPOSITION-MAGNETIZATION-PARTITION-001",
               "shape gradients and dipole corner currents sum to zero and the corner currents carry moment m") {
  const char* id = "PIC-DEPOSITION-MAGNETIZATION-PARTITION-001";
  const int samples = 2000;
  // Limits relative to the exact absolute-term sums (README.md): gradient
  // bound ~20u, current bound ~12u, moment bound ~22u of their scales.
  const double gradient_limit = 1.0e-14;
  const double current_limit = 1.0e-14;
  const double moment_limit = 1.0e-13;
  Random random(UINT64_C(20261127002));
  double worst_gradient = 0.0, worst_current = 0.0, worst_moment = 0.0;
  for (int sample = 0; sample < samples; ++sample) {
    double xi[3], h[3], moment[3];
    const double moment_scale = random.LogUniform(-6.0, 6.0);
    for (int d = 0; d < 3; ++d) {
      xi[d] = FaceBiasedCoordinate(random);
      h[d] = random.LogUniform(-2.0, 2.0);
      moment[d] = moment_scale * random.Uniform(-1.0, 1.0);
    }
    double gradient[8][3], current[8][3];
    AMPS_EXPECT_TRUE(DK::TrilinearWeightGradients(xi, h, gradient) == Status::Success);
    AMPS_EXPECT_TRUE(DK::DepositMagnetizationCurrent(xi, h, moment, current) ==
                     Status::Success);

    for (int d = 0; d < 3; ++d) {
      double sum = 0.0;
      for (int c = 0; c < 8; ++c) sum += gradient[c][d];
      // Exact: sum_c |dS_c/dx_d| = 2/h_d.
      const double scale = 2.0 / h[d];
      worst_gradient = std::max(worst_gradient, std::fabs(sum) / scale);
      AMPS_EXPECT_NEAR(sum, 0.0, gradient_limit * scale);
    }

    for (int i = 0; i < 3; ++i) {
      const int j = (i + 1) % 3, k = (i + 2) % 3;
      double sum = 0.0;
      for (int c = 0; c < 8; ++c) sum += current[c][i];
      // K_i = m_j g_k - m_k g_j and sum_c |m_a g_{c,b}| = 2|m_a|/h_b exactly.
      const double scale = 2.0 * (std::fabs(moment[j]) / h[k] + std::fabs(moment[k]) / h[j]);
      if (scale > 0.0) worst_current = std::max(worst_current, std::fabs(sum) / scale);
      AMPS_EXPECT_NEAR(sum, 0.0, current_limit * scale);
    }

    // Linear reproduction sum_c x_{c,i} dS_c/dx_j = delta_ij gives
    // (1/2) sum_c x_c x (m x grad S_c) = (1/2)(3m - m) = m, with corner
    // positions x_c = (ix h_x, iy h_y, iz h_z) in the cell-origin frame.
    double first_moment[3] = {0.0, 0.0, 0.0};
    for (int c = 0; c < 8; ++c) {
      const double x[3] = {Bit(c, 0) * h[0], Bit(c, 1) * h[1], Bit(c, 2) * h[2]};
      first_moment[0] += 0.5 * (x[1] * current[c][2] - x[2] * current[c][1]);
      first_moment[1] += 0.5 * (x[2] * current[c][0] - x[0] * current[c][2]);
      first_moment[2] += 0.5 * (x[0] * current[c][1] - x[1] * current[c][0]);
    }
    const double scale = MaxAbs3(moment) * (h[0] + h[1] + h[2]) *
                         (1.0 / h[0] + 1.0 / h[1] + 1.0 / h[2]);
    for (int i = 0; i < 3; ++i) {
      worst_moment = std::max(worst_moment, std::fabs(first_moment[i] - moment[i]) / scale);
      AMPS_EXPECT_NEAR(first_moment[i], moment[i], moment_limit * scale);
    }
  }
  Metric(id, "max_gradient_sum_over_scale", worst_gradient, gradient_limit);
  Metric(id, "max_current_sum_over_scale", worst_current, current_limit);
  Metric(id, "max_moment_error_over_scale", worst_moment, moment_limit);
}

// ---------------------------------------------------------------------------
// 3. Adjoint identity sum_c K_c . E_c = m . (curl E_h)(X).
// ---------------------------------------------------------------------------
AMPS_TEST_CASE("PIC-DEPOSITION-MAGNETIZATION-ADJOINT-001",
               "dipole corner currents are the adjoint of the curl of an independent trilinear interpolant") {
  const char* id = "PIC-DEPOSITION-MAGNETIZATION-ADJOINT-001";
  const int samples = 2000;
  // Scale A = |m|_inf |E|_inf sum_d 1/h_d; worst-case bound ~480u A = 5.3e-14 A.
  const double limit = 1.0e-12;
  Random random(UINT64_C(20261127003));
  double worst_random = 0.0, worst_affine = 0.0;
  for (int sample = 0; sample < samples; ++sample) {
    double xi[3], h[3], moment[3];
    const double moment_scale = random.LogUniform(-6.0, 6.0);
    const double field_scale = random.LogUniform(-6.0, 6.0);
    for (int d = 0; d < 3; ++d) {
      xi[d] = FaceBiasedCoordinate(random);
      h[d] = random.LogUniform(-2.0, 2.0);
      moment[d] = moment_scale * random.Uniform(-1.0, 1.0);
    }
    double current[8][3];
    AMPS_EXPECT_TRUE(DK::DepositMagnetizationCurrent(xi, h, moment, current) ==
                     Status::Success);
    const double inverse_h_sum = 1.0 / h[0] + 1.0 / h[1] + 1.0 / h[2];

    // (a) Random corner field; oracle is the monomial interpolant's curl.
    double field[8][3];
    double field_max = 0.0;
    for (int c = 0; c < 8; ++c) {
      for (int d = 0; d < 3; ++d) field[c][d] = field_scale * random.Uniform(-1.0, 1.0);
      field_max = std::max(field_max, MaxAbs3(field[c]));
    }
    double pairing = 0.0;
    for (int c = 0; c < 8; ++c)
      for (int d = 0; d < 3; ++d) pairing += current[c][d] * field[c][d];
    const double oracle = MomentDotCurlInterpolant(moment, field, xi, h);
    double scale = MaxAbs3(moment) * field_max * inverse_h_sum;
    worst_random = std::max(worst_random, std::fabs(pairing - oracle) / scale);
    AMPS_EXPECT_NEAR(pairing, oracle, limit * scale);

    // (b) Affine field E(x) = E0 + G x sampled at the corners.  The trilinear
    //     interpolant reproduces it exactly, so curl E_h is the closed-form
    //     constant (G_zy - G_yz, G_xz - G_zx, G_yx - G_xy), G_ij = dE_i/dx_j.
    double offset[3], slope[3][3];
    for (int i = 0; i < 3; ++i) {
      offset[i] = field_scale * random.Uniform(-1.0, 1.0);
      for (int j = 0; j < 3; ++j)
        slope[i][j] = field_scale * random.Uniform(-1.0, 1.0) / h[j];
    }
    field_max = 0.0;
    for (int c = 0; c < 8; ++c) {
      const double x[3] = {Bit(c, 0) * h[0], Bit(c, 1) * h[1], Bit(c, 2) * h[2]};
      for (int i = 0; i < 3; ++i)
        field[c][i] = offset[i] + slope[i][0] * x[0] + slope[i][1] * x[1] + slope[i][2] * x[2];
      field_max = std::max(field_max, MaxAbs3(field[c]));
    }
    pairing = 0.0;
    for (int c = 0; c < 8; ++c)
      for (int d = 0; d < 3; ++d) pairing += current[c][d] * field[c][d];
    const double curl[3] = {slope[2][1] - slope[1][2], slope[0][2] - slope[2][0],
                            slope[1][0] - slope[0][1]};
    const double affine_oracle = moment[0] * curl[0] + moment[1] * curl[1] + moment[2] * curl[2];
    scale = MaxAbs3(moment) * field_max * inverse_h_sum;
    worst_affine = std::max(worst_affine, std::fabs(pairing - affine_oracle) / scale);
    AMPS_EXPECT_NEAR(pairing, affine_oracle, limit * scale);
  }
  Metric(id, "max_random_field_error_over_scale", worst_random, limit);
  Metric(id, "max_affine_field_error_over_scale", worst_affine, limit);
}

// ---------------------------------------------------------------------------
// 4. Lattice oracle: magnetization M = -mu n0 (1 + a x) z in a chain of cells.
// ---------------------------------------------------------------------------
AMPS_TEST_CASE("PIC-DEPOSITION-MAGNETIZATION-LATTICE-001",
               "sub-lattice of GC dipoles with linear density deposits the exact interior current mu n0 a y") {
  const char* id = "PIC-DEPOSITION-MAGNETIZATION-LATTICE-001";
  // SI-like units (c = 1): lengths [m], mu [A m^2], n0 [m^-3], a [m^-1].
  const int cells[3] = {6, 2, 2};             // x open; y and z periodic
  const double h[3] = {0.5, 1.25, 0.2};       // anisotropic cell sizes
  const double origin_x = 0.75;               // chain starts at x = 0.75 m
  const int markers[3] = {4, 3, 2};           // midpoint sub-lattice per cell
  const double mu = 1.7, n0 = 3.0, a = 0.2;
  const double volume = h[0] * h[1] * h[2];
  const double marker_volume = volume / (markers[0] * markers[1] * markers[2]);
  const int nodes_x = cells[0] + 1;
  auto node_index = [&](int i, int j, int k) {
    return (i * cells[1] + j) * cells[2] + k;
  };
  std::vector<double> nodal(static_cast<std::size_t>(nodes_x * cells[1] * cells[2] * 3), 0.0);

  for (int ci = 0; ci < cells[0]; ++ci)
    for (int cj = 0; cj < cells[1]; ++cj)
      for (int ck = 0; ck < cells[2]; ++ck)
        for (int p = 0; p < markers[0]; ++p)
          for (int q = 0; q < markers[1]; ++q)
            for (int r = 0; r < markers[2]; ++r) {
              const double xi[3] = {(p + 0.5) / markers[0], (q + 0.5) / markers[1],
                                    (r + 0.5) / markers[2]};
              const double x = origin_x + (ci + xi[0]) * h[0];
              // Marker statistical weight w = n(x_p) dV_p; GC dipole m = -mu w z.
              const double weight = n0 * (1.0 + a * x) * marker_volume;
              const double moment[3] = {0.0, 0.0, -mu * weight};
              double current[8][3];
              AMPS_EXPECT_TRUE(DK::DepositMagnetizationCurrent(xi, h, moment, current) ==
                               Status::Success);
              // CIC-consistent assembly: corner c of cell (ci,cj,ck) is node
              // (ci+ix, (cj+iy) mod Ny, (ck+iz) mod Nz).
              for (int c = 0; c < 8; ++c) {
                const int node = node_index(ci + Bit(c, 0), (cj + Bit(c, 1)) % cells[1],
                                            (ck + Bit(c, 2)) % cells[2]);
                for (int d = 0; d < 3; ++d)
                  nodal[static_cast<std::size_t>(3 * node + d)] += current[c][d];
              }
            }

  // Exact results (README.md): interior J = (0, mu n0 a, 0); end nodes carry
  // the discrete surface current M x n_out: J_y = +-mu n0 (1 + a xbar)/h_x with
  // xbar the first/last cell centre; the chain's net current is zero.
  const double x_max = origin_x + cells[0] * h[0];
  const double limit = 1.0e-13;  // of the per-node absolute-sum scale; bound ~200u
  const double scale[3] = {2.0 * mu * n0 * (1.0 + a * x_max) / h[1],
                           2.0 * mu * n0 * (1.0 + a * x_max) / h[0], 0.0};
  const double interior_y = mu * n0 * a;
  const double first_centre = origin_x + 0.5 * h[0];
  const double last_centre = origin_x + (cells[0] - 0.5) * h[0];
  double worst_interior = 0.0, worst_end = 0.0, net[3] = {0.0, 0.0, 0.0};
  double interior_min = std::numeric_limits<double>::infinity();
  double interior_max = -std::numeric_limits<double>::infinity();
  for (int i = 0; i < nodes_x; ++i)
    for (int j = 0; j < cells[1]; ++j)
      for (int k = 0; k < cells[2]; ++k) {
        const int node = node_index(i, j, k);
        double expected[3] = {0.0, interior_y, 0.0};
        if (i == 0) expected[1] = mu * n0 * (1.0 + a * first_centre) / h[0];
        if (i == cells[0]) expected[1] = -mu * n0 * (1.0 + a * last_centre) / h[0];
        for (int d = 0; d < 3; ++d) {
          const double density = nodal[static_cast<std::size_t>(3 * node + d)] / volume;
          net[d] += nodal[static_cast<std::size_t>(3 * node + d)];
          if (d < 2) {
            const double error = std::fabs(density - expected[d]) / scale[d];
            if (i == 0 || i == cells[0]) {
              worst_end = std::max(worst_end, error);
            } else {
              worst_interior = std::max(worst_interior, error);
              if (d == 1) {
                interior_min = std::min(interior_min, density);
                interior_max = std::max(interior_max, density);
              }
            }
          }
          // z is exactly zero: m_x = m_y = 0 makes K_z = 0*g_y - 0*g_x.
          AMPS_EXPECT_NEAR(density, expected[d], limit * scale[d]);
        }
      }
  const double node_count = static_cast<double>(nodes_x * cells[1] * cells[2]);
  for (int d = 0; d < 3; ++d)
    AMPS_EXPECT_NEAR(net[d] / volume, 0.0, limit * scale[d] * node_count);
  Metric(id, "max_interior_error_over_scale", worst_interior, limit);
  Metric(id, "max_end_node_error_over_scale", worst_end, limit);
  std::printf("METRIC %s interior_Jy_expected=%.17g observed_min=%.17g observed_max=%.17g\n",
              id, interior_y, interior_min, interior_max);
}

// ---------------------------------------------------------------------------
// 5. Typed rejection without partial writes.
// ---------------------------------------------------------------------------
AMPS_TEST_CASE("PIC-DEPOSITION-MAGNETIZATION-INVALID-001",
               "gradient and magnetization kernels return typed status without partial writes for invalid input") {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();
  const double good_xi[3] = {0.3, 0.6, 0.9};
  const double good_h[3] = {1.0, 2.0, 0.5};
  const double good_m[3] = {1.0, -2.0, 3.0};
  const double lower = -kDomainTolerance;
  const double upper = 1.0 + kDomainTolerance;  // same expression as the kernel
  const double nonfinite[3] = {nan, inf, -inf};
  const double bad_h[7] = {nan, inf, -inf, 0.0, -0.0, -1.0,
                           -std::numeric_limits<double>::denorm_min()};
  const double outside[8] = {std::nextafter(lower, -1.0), -1.0e-13, -0.5, -1.0e300,
                             std::nextafter(upper, 2.0), 1.0 + 1.0e-13, 1.5, 1.0e300};
  double output[8][3];
  int checked = 0;

  auto gradient_case = [&](const double* xi, const double* h, Status expected,
                           const std::string& what) {
    FillSentinel(output);
    ExpectRejected(DK::TrilinearWeightGradients(xi, h, output), expected, output,
                   "TrilinearWeightGradients " + what);
    ++checked;
  };
  auto current_case = [&](const double* xi, const double* h, const double* m,
                          Status expected, const std::string& what) {
    FillSentinel(output);
    ExpectRejected(DK::DepositMagnetizationCurrent(xi, h, m, output), expected, output,
                   "DepositMagnetizationCurrent " + what);
    ++checked;
  };

  for (int d = 0; d < 3; ++d) {
    const std::string axis = " axis " + std::to_string(d);
    for (double value : nonfinite) {
      double xi[3] = {good_xi[0], good_xi[1], good_xi[2]};
      xi[d] = value;
      gradient_case(xi, good_h, Status::InvalidArgument, "nonfinite xi" + axis);
      current_case(xi, good_h, good_m, Status::InvalidArgument, "nonfinite xi" + axis);
      double m[3] = {good_m[0], good_m[1], good_m[2]};
      m[d] = value;
      current_case(good_xi, good_h, m, Status::InvalidArgument, "nonfinite moment" + axis);
    }
    for (double value : bad_h) {
      double h[3] = {good_h[0], good_h[1], good_h[2]};
      h[d] = value;
      gradient_case(good_xi, h, Status::InvalidArgument, "invalid h" + axis);
      current_case(good_xi, h, good_m, Status::InvalidArgument, "invalid h" + axis);
    }
    for (double value : outside) {
      double xi[3] = {good_xi[0], good_xi[1], good_xi[2]};
      xi[d] = value;
      gradient_case(xi, good_h, Status::OutsideDomain, "outside xi" + axis);
      current_case(xi, good_h, good_m, Status::OutsideDomain, "outside xi" + axis);
    }
  }

  // Null pointers and invalid explicit tolerances.
  gradient_case(nullptr, good_h, Status::InvalidArgument, "null xi");
  gradient_case(good_xi, nullptr, Status::InvalidArgument, "null h");
  ExpectRejected(DK::TrilinearWeightGradients(good_xi, good_h, nullptr),
                 Status::InvalidArgument, nullptr, "TrilinearWeightGradients null output");
  current_case(nullptr, good_h, good_m, Status::InvalidArgument, "null xi");
  current_case(good_xi, nullptr, good_m, Status::InvalidArgument, "null h");
  current_case(good_xi, good_h, nullptr, Status::InvalidArgument, "null moment");
  ExpectRejected(DK::DepositMagnetizationCurrent(good_xi, good_h, good_m, nullptr),
                 Status::InvalidArgument, nullptr, "DepositMagnetizationCurrent null output");
  for (double tolerance : {nan, inf, -1.0e-15}) {
    FillSentinel(output);
    ExpectRejected(DK::TrilinearWeightGradients(good_xi, good_h, output, tolerance),
                   Status::InvalidArgument, output, "TrilinearWeightGradients invalid tolerance");
    ++checked;
  }
  AMPS_EXPECT_EQ(checked, 3 * (3 * 3 + 7 * 2 + 8 * 2) + 5 + 3);

  // Positive control: a valid call overwrites every sentinel, so the
  // no-write checks above are not vacuous.
  FillSentinel(output);
  AMPS_EXPECT_TRUE(DK::DepositMagnetizationCurrent(good_xi, good_h, good_m, output) ==
                   Status::Success);
  for (int c = 0; c < 8; ++c)
    for (int d = 0; d < 3; ++d) AMPS_EXPECT_TRUE(output[c][d] != kSentinel);
}

// ---------------------------------------------------------------------------
// 6. Faces, edges and vertices: exact one-sided values and clipping.
// ---------------------------------------------------------------------------
AMPS_TEST_CASE("PIC-DEPOSITION-GRADIENT-FACE-001",
               "face, edge and vertex coordinates and tolerance-outside values give the clipped one-sided gradients") {
  const char* id = "PIC-DEPOSITION-GRADIENT-FACE-001";

  // (a) Hand-derived vertex tables, h = (2, 4, 1/2): 1/h = (1/2, 1/4, 2).
  //     At xi = 0 only S_0, S_1, S_2, S_4 have nonzero one-sided gradients;
  //     at xi = 1 only S_7, S_6, S_5, S_3.  All values are exact dyadics.
  {
    const double h[3] = {2.0, 4.0, 0.5};
    const double origin[3] = {0.0, 0.0, 0.0};
    const double vertex_one[3] = {1.0, 1.0, 1.0};
    double expected0[8][3] = {};
    expected0[0][0] = -0.5; expected0[0][1] = -0.25; expected0[0][2] = -2.0;
    expected0[1][0] = 0.5;
    expected0[2][1] = 0.25;
    expected0[4][2] = 2.0;
    double expected1[8][3] = {};
    expected1[7][0] = 0.5; expected1[7][1] = 0.25; expected1[7][2] = 2.0;
    expected1[6][0] = -0.5;
    expected1[5][1] = -0.25;
    expected1[3][2] = -2.0;
    // m x g for m = (1, 2, 3) at xi = 0, by hand.
    const double moment[3] = {1.0, 2.0, 3.0};
    double expected_current0[8][3] = {};
    expected_current0[0][0] = -3.25; expected_current0[0][1] = 0.5; expected_current0[0][2] = 0.75;
    expected_current0[1][1] = 1.5;   expected_current0[1][2] = -1.0;
    expected_current0[2][0] = -0.75; expected_current0[2][2] = 0.25;
    expected_current0[4][0] = 4.0;   expected_current0[4][1] = -2.0;
    double gradient0[8][3], gradient1[8][3], current0[8][3];
    AMPS_EXPECT_TRUE(DK::TrilinearWeightGradients(origin, h, gradient0) == Status::Success);
    AMPS_EXPECT_TRUE(DK::TrilinearWeightGradients(vertex_one, h, gradient1) == Status::Success);
    AMPS_EXPECT_TRUE(DK::DepositMagnetizationCurrent(origin, h, moment, current0) ==
                     Status::Success);
    for (int c = 0; c < 8; ++c)
      for (int d = 0; d < 3; ++d) {
        AMPS_EXPECT_NEAR(gradient0[c][d], expected0[c][d], 0.0);
        AMPS_EXPECT_NEAR(gradient1[c][d], expected1[c][d], 0.0);
        AMPS_EXPECT_NEAR(current0[c][d], expected_current0[c][d], 0.0);
      }
  }

  // (b) Random faces/edges/vertices against one-sided (at 0 or 1) and central
  //     (interior) differences of TrilinearWeights; (c) coordinates within the
  //     acceptance tolerance outside the cell must reproduce the clipped
  //     values exactly (numeric equality; -0.0 == +0.0).
  const int samples = 1000;
  const double step = 0.125;
  // |G - FD| * h_d: bound ~80u = 8.9e-15 for a one-sided step; limit ~11x.
  const double limit = 1.0e-13;
  const double below[3] = {-0.0, -16.0e-15, -kDomainTolerance};
  const double above[2] = {1.0 + 16.0e-15, 1.0 + kDomainTolerance};
  Random random(UINT64_C(20261127006));
  double worst = 0.0;
  int clipped_checks = 0;
  for (int sample = 0; sample < samples; ++sample) {
    double xi[3], h[3], moment[3];
    int mode[3];  // 0: xi = 0, 1: xi = 1, 2: interior
    bool has_face = false;
    for (int d = 0; d < 3; ++d) {
      mode[d] = static_cast<int>(3.0 * random.Uniform());
      has_face = has_face || mode[d] != 2;
    }
    if (!has_face) mode[sample % 3] = sample % 2;
    for (int d = 0; d < 3; ++d) {
      xi[d] = mode[d] == 0 ? 0.0 : (mode[d] == 1 ? 1.0 : random.Uniform(step, 1.0 - step));
      h[d] = random.LogUniform(-3.0, 3.0);
      moment[d] = random.Uniform(-1.0, 1.0);
    }
    double gradient[8][3], current[8][3];
    AMPS_EXPECT_TRUE(DK::TrilinearWeightGradients(xi, h, gradient) == Status::Success);
    AMPS_EXPECT_TRUE(DK::DepositMagnetizationCurrent(xi, h, moment, current) ==
                     Status::Success);
    for (int d = 0; d < 3; ++d) {
      double difference[8];
      WeightDifference(xi, d, mode[d] == 0 ? -1 : (mode[d] == 1 ? 1 : 0), step, h,
                       difference);
      for (int c = 0; c < 8; ++c) {
        worst = std::max(worst, std::fabs(gradient[c][d] - difference[c]) * h[d]);
        AMPS_EXPECT_NEAR(gradient[c][d], difference[c], limit / h[d]);
      }
    }

    double perturbed[3] = {xi[0], xi[1], xi[2]};
    for (int d = 0; d < 3; ++d) {
      if (mode[d] == 0) perturbed[d] = below[sample % 3];
      if (mode[d] == 1) perturbed[d] = above[sample % 2];
    }
    double clipped_gradient[8][3], clipped_current[8][3];
    AMPS_EXPECT_TRUE(DK::TrilinearWeightGradients(perturbed, h, clipped_gradient) ==
                     Status::Success);
    AMPS_EXPECT_TRUE(DK::DepositMagnetizationCurrent(perturbed, h, moment, clipped_current) ==
                     Status::Success);
    for (int c = 0; c < 8; ++c)
      for (int d = 0; d < 3; ++d) {
        AMPS_EXPECT_TRUE(clipped_gradient[c][d] == gradient[c][d]);
        AMPS_EXPECT_TRUE(clipped_current[c][d] == current[c][d]);
      }
    ++clipped_checks;
  }
  AMPS_EXPECT_EQ(clipped_checks, samples);
  Metric(id, "max_one_sided_gradient_error_times_h", worst, limit);
}
