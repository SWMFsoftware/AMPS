// characteristics.cpp -- see characteristics.hpp.
#include "amps_mhd/analysis/characteristics.hpp"

#include <algorithm>
#include <cmath>

namespace AMPS::MHD::Analysis {

namespace {

using Mat = std::array<std::array<double, 7>, 7>;
using Vec = std::array<double, 7>;

// Coincidence threshold for eigenvalues relative to the fast speed: below
// 1e-6 the eigenvector formulas are indeterminate to working precision.
constexpr double kDegenerateGap = 1e-6;
// Largest acceptable condition estimate of R (max |a| / max |dW| growth).
constexpr double kMaxAmplification = 1e8;

// Null vector of a (numerically) singular 7x7 matrix M by Gaussian
// elimination with full pivoting: the last pivot is treated as zero.
Vec NullVector(Mat M) {
  std::array<int, 7> col;
  for (int i = 0; i < 7; ++i) col[i] = i;
  for (int k = 0; k < 6; ++k) {
    int pr = k, pc = k;
    double best = -1.0;
    for (int i = k; i < 7; ++i)
      for (int j = k; j < 7; ++j)
        if (std::fabs(M[i][col[j]]) > best) {
          best = std::fabs(M[i][col[j]]);
          pr = i;
          pc = j;
        }
    std::swap(M[k], M[pr]);
    std::swap(col[k], col[pc]);
    const double piv = M[k][col[k]];
    if (piv == 0.0) break;
    for (int i = k + 1; i < 7; ++i) {
      const double f = M[i][col[k]] / piv;
      for (int j = k; j < 7; ++j) M[i][col[j]] -= f * M[k][col[j]];
    }
  }
  // Back substitution with the last (free) variable set to 1.
  Vec x{};
  x[col[6]] = 1.0;
  for (int k = 5; k >= 0; --k) {
    double s = 0.0;
    for (int j = k + 1; j < 7; ++j) s += M[k][col[j]] * x[col[j]];
    const double piv = M[k][col[k]];
    x[col[k]] = piv != 0.0 ? -s / piv : 0.0;
  }
  double n = 0.0;
  for (double v : x) n += v * v;
  n = std::sqrt(n);
  for (double& v : x) v /= n;
  return x;
}

// Solve R a = b with partial pivoting; returns false if singular.
bool Solve(Mat R, Vec b, Vec& a) {
  for (int k = 0; k < 7; ++k) {
    int p = k;
    for (int i = k + 1; i < 7; ++i)
      if (std::fabs(R[i][k]) > std::fabs(R[p][k])) p = i;
    if (R[p][k] == 0.0) return false;
    std::swap(R[k], R[p]);
    std::swap(b[k], b[p]);
    for (int i = k + 1; i < 7; ++i) {
      const double f = R[i][k] / R[k][k];
      for (int j = k; j < 7; ++j) R[i][j] -= f * R[k][j];
      b[i] -= f * b[k];
    }
  }
  for (int k = 6; k >= 0; --k) {
    double s = b[k];
    for (int j = k + 1; j < 7; ++j) s -= R[k][j] * a[j];
    a[k] = s / R[k][k];
  }
  return true;
}

}  // namespace

const char* FamilyName(int k) {
  static const char* n[7] = {"fast-", "alfven-", "slow-", "entropy", "slow+", "alfven+", "fast+"};
  return (k >= 0 && k < 7) ? n[k] : "unknown";
}

CharacteristicProjection ProjectCharacteristics(const Primitive& ref, const Primitive& pert, double Bx,
                                                double gamma, double mu0, const Planar::Units& un) {
  CharacteristicProjection out;
  // Scaled primitive variables: rho/d, v/u, B/B*, p/p*.  In these units the
  // magnetic field is Heaviside-normalized (B*^2 = mu0 p*), so the system
  // below has mu0 = 1.
  // The field unit is formed with the caller's mu0 (B0^2 = mu0 p*), so the
  // scaled system is Heaviside-normalized for that permeability.
  if (!(std::isfinite(mu0) && mu0 > 0.0)) return out;  // regular = false
  const double d = un.d_kg_m3, u0 = un.u_m_s, P0 = un.p_Pa(), B0 = std::sqrt(mu0 * P0);
  const double rho = ref.rho / d, u = ref.v.x / u0, by = ref.B.y / B0, bz = ref.B.z / B0, p = ref.p / P0,
               bx = Bx / B0;
  Mat A{};
  // rows/cols: 0 rho, 1 u, 2 v, 3 w, 4 by, 5 bz, 6 p
  A[0] = {u, rho, 0, 0, 0, 0, 0};
  A[1] = {0, u, 0, 0, by / rho, bz / rho, 1.0 / rho};
  A[2] = {0, 0, u, 0, -bx / rho, 0, 0};
  A[3] = {0, 0, 0, u, 0, -bx / rho, 0};
  A[4] = {0, by, -bx, 0, u, 0, 0};
  A[5] = {0, bz, 0, -bx, 0, u, 0};
  A[6] = {0, gamma * p, 0, 0, 0, 0, u};
  const double a2 = gamma * p / rho, ca = std::fabs(bx) / std::sqrt(rho);
  const double bt2 = by * by + bz * bz;
  const double cf = FastSpeed(rho, p, bx, bt2, gamma, 1.0);
  const double cs = SlowSpeed(rho, p, bx, bt2, gamma, 1.0);
  (void)a2;
  const std::array<double, 7> lam = {u - cf, u - ca, u - cs, u, u + cs, u + ca, u + cf};
  for (int k = 0; k < 7; ++k) out.speed_m_s[k] = lam[k] * u0;
  double gap = 1e300;
  for (int i = 0; i < 7; ++i)
    for (int j = i + 1; j < 7; ++j) gap = std::min(gap, std::fabs(lam[i] - lam[j]) / cf);
  out.min_gap = gap;
  if (!(gap > kDegenerateGap)) {
    out.reason = "coincident characteristic speeds (B_t or B_n vanishes, or a = v_A)";
    return out;
  }
  Mat R{};  // columns are right eigenvectors
  for (int k = 0; k < 7; ++k) {
    Mat M = A;
    for (int i = 0; i < 7; ++i) M[i][i] -= lam[k];
    const Vec r = NullVector(M);
    for (int i = 0; i < 7; ++i) R[i][k] = r[i];
  }
  const Vec dW = {(pert.rho - ref.rho) / d, (pert.v.x - ref.v.x) / u0, (pert.v.y - ref.v.y) / u0,
                  (pert.v.z - ref.v.z) / u0, (pert.B.y - ref.B.y) / B0, (pert.B.z - ref.B.z) / B0,
                  (pert.p - ref.p) / P0};
  Vec a{};
  if (!Solve(R, dW, a)) {
    out.reason = "singular eigenvector matrix";
    return out;
  }
  double amax = 0.0, wmax = 0.0;
  for (int k = 0; k < 7; ++k) {
    amax = std::max(amax, std::fabs(a[k]));
    wmax = std::max(wmax, std::fabs(dW[k]));
  }
  if (wmax > 0.0 && amax > kMaxAmplification * wmax) {
    out.reason = "ill-conditioned eigenvector matrix";
    return out;
  }
  out.amplitude = a;
  out.regular = true;
  return out;
}

}  // namespace AMPS::MHD::Analysis
