// cell_means.cpp -- volume-weighted cell means of the smeared manufactured
// field by tensor Gauss-Legendre quadrature with error control, for single
// cells and whole meshes (see cell_means.hpp).
//
// Cost model.  A jump solution (SolveFastShock) takes about 0.1 ms, a field
// evaluation about 0.1 microseconds.  For kappa = 0 the states depend on
// theta only, so the angular nodes of a mesh column are solved once and
// shared by all radial cells and radial nodes of that column: a 1024 x 256
// mesh needs 256 x (n_low + n_high + 1) jump solutions.  For kappa != 0
// every quadrature point has its own theta'; the whole-mesh routines then
// read the states from a verified periodic table (StateTable below).

#include "amps_mhd_reference_manufactured/cell_means.hpp"

#include <cmath>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#include "internal.hpp"

namespace AMPS::MHD::Reference::Manufactured {

namespace {

using Internal::Constants;
using Internal::Fmt;
using Internal::LD;
using Internal::StatesLD;

// pi to long double precision.
constexpr LD kPi = 3.141592653589793238462643383279502884L;

// Uniformity of the radial mesh in ln r: |ln(r_{i+1}/r_i) - h| <= this * h.
constexpr LD kLogUniformityTolerance = 1.0e-12L;

// State table of the sheared variant: stencil size of the Lagrange
// interpolation, required agreement with direct jump solutions at the
// interval midpoints (fraction of the largest table value of the component)
// and the largest refinement of the requested node count.
constexpr int kTableStencil = 12;
constexpr LD kTableTolerance = 1.0e-14L;
constexpr int kTableMaxRefinement = 16;

// ---------------------------------------------------------------------------
// Gauss-Legendre rule on [-1, 1]
// ---------------------------------------------------------------------------

struct Rule {
  int n = 0;
  std::vector<LD> x;  // nodes, ascending
  std::vector<LD> w;  // weights, sum = 2
};

// Nodes by Newton iteration on the Legendre polynomial P_n, started from the
// guess -cos(pi (i + 3/4)/(n + 1/2)), i = 0..n-1 (ascending); weights
// 2/((1 - x^2) P_n'(x)^2).  The iteration converges quadratically; 100 steps
// is a cap that is never reached.
Rule MakeRule(int n, const char* where) {
  if (n < kMinQuadratureOrder || n > kMaxQuadratureOrder) {
    throw ReferenceError(ErrorKind::kInvalidInput, where,
                         "quadrature order must lie in [" + std::to_string(kMinQuadratureOrder) +
                             ", " + std::to_string(kMaxQuadratureOrder) + "], got " +
                             std::to_string(n));
  }
  Rule rule;
  rule.n = n;
  rule.x.assign(static_cast<std::size_t>(n), 0.0L);
  rule.w.assign(static_cast<std::size_t>(n), 0.0L);
  // P_n(x) and P_{n-1}(x) by the three-term recurrence
  //   k P_k = (2k - 1) x P_{k-1} - (k - 1) P_{k-2}.
  const auto legendre = [n](LD x, LD* p_previous) {
    LD p0 = 1.0L, p1 = x;  // P_0, P_1
    for (int k = 2; k <= n; ++k) {
      const LD pk = ((2.0L * k - 1.0L) * x * p1 - (k - 1.0L) * p0) / k;
      p0 = p1;
      p1 = pk;
    }
    *p_previous = p0;
    return p1;
  };
  for (int i = 0; i < n; ++i) {
    LD x = -std::cos(kPi * (static_cast<LD>(i) + 0.75L) / (static_cast<LD>(n) + 0.5L));
    LD previous_step = std::numeric_limits<LD>::infinity();
    bool converged = false;
    for (int it = 0; it < 100; ++it) {
      LD p_previous = 0.0L;
      const LD pn = legendre(x, &p_previous);
      // P_n'(x) = n (x P_n - P_{n-1}) / (x^2 - 1)
      const LD dp = static_cast<LD>(n) * (x * pn - p_previous) / (x * x - 1.0L);
      const LD step = pn / dp;
      x -= step;
      // Converged at the rounding level: the step is a few units in the last
      // place, or it no longer decreases.
      if (std::fabs(step) <= 4.0L * std::numeric_limits<LD>::epsilon() ||
          (it >= 3 && std::fabs(step) >= previous_step)) {
        converged = true;
        break;
      }
      previous_step = std::fabs(step);
    }
    if (!converged) {
      throw ReferenceError(ErrorKind::kConvergenceFailure, where,
                           "Gauss-Legendre node " + std::to_string(i) + " of order " +
                               std::to_string(n) + " did not converge");
    }
    LD p_previous = 0.0L;
    const LD pn = legendre(x, &p_previous);
    const LD dp = static_cast<LD>(n) * (x * pn - p_previous) / (x * x - 1.0L);
    rule.x[static_cast<std::size_t>(i)] = x;
    rule.w[static_cast<std::size_t>(i)] = 2.0L / ((1.0L - x * x) * dp * dp);
  }
  return rule;
}

// ---------------------------------------------------------------------------
// Sources of the inner states at a given theta'
// ---------------------------------------------------------------------------

class StateSource {
 public:
  virtual ~StateSource() = default;
  // States 2 and 3, r_s and d r_s/d theta' at the surface parameter theta'.
  virtual StatesLD At(LD theta_prime) = 0;
  long long jump_solutions = 0;
};

// One jump solution per request: the definition itself.
class DirectSource : public StateSource {
 public:
  DirectSource(const Constants& c, LD time_s, const char* where)
      : c_(c), time_s_(time_s), where_(where) {}
  StatesLD At(LD theta_prime) override {
    ++jump_solutions;
    const FrontData front = Internal::SolveFront(c_, theta_prime, time_s_, where_);
    return Internal::ToStatesLD(c_, theta_prime, time_s_, front, where_);
  }

 private:
  const Constants& c_;
  LD time_s_;
  const char* where_;
};

// Verified periodic table of the downstream state for the sheared variant.
//
// At fixed time the states are functions of theta' alone, analytic and of
// period pi (they depend on theta' through sin^2 theta' and sin 2 theta').
// The six non-trivial components of state 2 are tabulated at theta'_k =
// k pi/N, k = 0..N-1, and interpolated with the 12-point Lagrange polynomial
// through the nodes k0-5..k0+6 around the interval [k0, k0+1] that contains
// the argument (barycentric form, periodic wrap).  State 3 follows from
// state 2 (density times D, tag 1); r_s and its slope are evaluated
// analytically at the argument, not interpolated.
//
// Verification at construction: at every interval midpoint the interpolant
// is compared with a direct jump solution; the largest difference, as a
// fraction of the largest table value of the component, must not exceed
// kTableTolerance, else N is doubled (at most kTableMaxRefinement times the
// request) and finally kConvergenceFailure is thrown.
class StateTable : public StateSource {
 public:
  StateTable(const Constants& c, LD time_s, int requested_nodes, const char* where)
      : c_(c), time_s_(time_s), where_(where) {
    // Barycentric weights of 12 equidistant nodes: (-1)^j binomial(11, j).
    LD binomial = 1.0L;
    for (int j = 0; j < kTableStencil; ++j) {
      bary_[j] = (j % 2 == 0 ? 1.0L : -1.0L) * binomial;
      binomial = binomial * static_cast<LD>(kTableStencil - 1 - j) / static_cast<LD>(j + 1);
    }
    DirectSource direct(c, time_s, where);
    int n = requested_nodes < 2 * kTableStencil ? 2 * kTableStencil : requested_nodes;
    const int n_max = n * kTableMaxRefinement;
    for (;;) {
      Build(n, &direct);
      error_ = MidpointError(&direct);
      if (error_ <= kTableTolerance) break;
      if (2 * n > n_max) {
        throw ReferenceError(ErrorKind::kConvergenceFailure, where,
                             "the state table of the sheared variant does not reach " +
                                 Fmt(kTableTolerance) + " with " + std::to_string(n) +
                                 " nodes (measured " + Fmt(error_) + ")");
      }
      n *= 2;
    }
    jump_solutions = direct.jump_solutions;
  }

  StatesLD At(LD theta_prime) override {
    const Internal::Shape sh = Internal::EvaluateShape(c_, theta_prime, time_s_);
    StatesLD s;
    s.rs = sh.rs;
    s.drs = sh.drs;
    // Reduce to one period [0, pi) and locate the interval.
    const LD periods = std::floor(theta_prime / kPi);
    LD position = (theta_prime - periods * kPi) / spacing_;  // in [0, N)
    long k0 = static_cast<long>(std::floor(position));
    if (k0 < 0) k0 = 0;
    if (k0 >= nodes_) k0 = nodes_ - 1;
    const LD xi = position - static_cast<LD>(k0);  // in [0, 1]
    // Barycentric Lagrange on the stencil offsets -5..6.
    LD value[kTabulated] = {};
    bool on_node = false;
    LD denominator = 0.0L;
    for (int j = 0; j < kTableStencil; ++j) {
      const LD offset = static_cast<LD>(j - (kTableStencil / 2 - 1));
      const long k = Wrap(k0 + j - (kTableStencil / 2 - 1));
      const LD* row = &table_[static_cast<std::size_t>(k) * kTabulated];
      if (xi == offset) {
        for (int m = 0; m < kTabulated; ++m) value[m] = row[m];
        on_node = true;
        break;
      }
      const LD term = bary_[j] / (xi - offset);
      denominator += term;
      for (int m = 0; m < kTabulated; ++m) value[m] += term * row[m];
    }
    if (!on_node) {
      for (int m = 0; m < kTabulated; ++m) value[m] /= denominator;
    }
    for (int m = 0; m < kTabulated; ++m) s.q2[kTabulatedComponent[m]] = value[m];
    for (std::size_t k = 0; k < kComponentCount; ++k) s.q3[k] = s.q2[k];
    s.q3[kRho] = c_.D * s.q2[kRho];
    s.q3[kTag] = 1.0L;
    return s;
  }

  int nodes() const { return static_cast<int>(nodes_); }
  LD error() const { return error_; }

 private:
  static constexpr int kTabulated = 6;
  static constexpr std::size_t kTabulatedComponent[kTabulated] = {kRho, kPressure, kVr,
                                                                 kVtheta, kBr, kBtheta};

  long Wrap(long k) const {
    k %= nodes_;
    return k < 0 ? k + nodes_ : k;
  }

  void Build(int n, DirectSource* direct) {
    nodes_ = n;
    spacing_ = kPi / static_cast<LD>(n);
    table_.assign(static_cast<std::size_t>(n) * kTabulated, 0.0L);
    for (int m = 0; m < kTabulated; ++m) largest_[m] = 0.0L;
    for (int k = 0; k < n; ++k) {
      const StatesLD s = direct->At(static_cast<LD>(k) * spacing_);
      for (int m = 0; m < kTabulated; ++m) {
        const LD v = s.q2[kTabulatedComponent[m]];
        table_[static_cast<std::size_t>(k) * kTabulated + static_cast<std::size_t>(m)] = v;
        if (std::fabs(v) > largest_[m]) largest_[m] = std::fabs(v);
      }
    }
  }

  LD MidpointError(DirectSource* direct) {
    LD worst = 0.0L;
    for (long k = 0; k < nodes_; ++k) {
      const LD theta_prime = (static_cast<LD>(k) + 0.5L) * spacing_;
      const StatesLD exact = direct->At(theta_prime);
      const StatesLD table = At(theta_prime);
      for (int m = 0; m < kTabulated; ++m) {
        const std::size_t comp = kTabulatedComponent[m];
        const LD diff = std::fabs(table.q2[comp] - exact.q2[comp]);
        if (diff == 0.0L) continue;
        // A component that vanishes at every node (A = 0) must vanish here too.
        const LD e = largest_[m] > 0.0L ? diff / largest_[m] : std::numeric_limits<LD>::infinity();
        if (!(e <= worst)) worst = e;
      }
    }
    return worst;
  }

  const Constants& c_;
  LD time_s_;
  const char* where_;
  long nodes_ = 0;
  LD spacing_ = 0.0L;
  std::vector<LD> table_;
  LD largest_[kTabulated] = {};
  LD bary_[kTableStencil] = {};
  LD error_ = 0.0L;
};

// ---------------------------------------------------------------------------
// One ring cell
// ---------------------------------------------------------------------------

struct Cell {
  LD a = 0.0L;   // inner radius [m]
  LD b = 0.0L;   // outer radius [m]
  LD t1 = 0.0L;  // smaller colatitude [rad]
  LD t2 = 0.0L;  // larger colatitude [rad]
};

// W = Int r^2 dr Int sin(theta) dtheta, in forms without cancellation:
//   (b^3 - a^3)/3 = (b - a)(a^2 + a b + b^2)/3,
//   cos t1 - cos t2 = 2 sin((t1 + t2)/2) sin((t2 - t1)/2).
LD CellWeight(const Cell& cell) {
  const LD radial = (cell.b - cell.a) * (cell.a * cell.a + cell.a * cell.b + cell.b * cell.b) / 3.0L;
  const LD angular =
      2.0L * std::sin(0.5L * (cell.t1 + cell.t2)) * std::sin(0.5L * (cell.t2 - cell.t1));
  return radial * angular;
}

// Adds Int Int q_k r^2 sin(theta) dr dtheta over the cell, by the n x n
// tensor rule, to sums[k].  For kappa = 0 the states of the angular nodes
// are taken from node_states (if given) or solved once per node; for
// kappa != 0 every point asks the source.
void IntegrateTensor(const Constants& c, LD h, const Rule& rule, const Cell& cell,
                     StateSource* source, const StatesLD* node_states, LD* sums,
                     long long* evaluations) {
  const LD half_r = 0.5L * (cell.b - cell.a);
  const LD mid_r = 0.5L * (cell.a + cell.b);
  const LD half_t = 0.5L * (cell.t2 - cell.t1);
  const LD mid_t = 0.5L * (cell.t1 + cell.t2);
  const std::size_t n = static_cast<std::size_t>(rule.n);
  LD q[kComponentCount];
  for (std::size_t m = 0; m < n; ++m) {
    const LD theta = mid_t + half_t * rule.x[m];
    const LD weight_theta = half_t * rule.w[m] * std::sin(theta);
    StatesLD ray_states;
    const StatesLD* states = nullptr;
    if (!c.sheared) {
      if (node_states != nullptr) {
        states = &node_states[m];
      } else {
        ray_states = source->At(theta);
        states = &ray_states;
      }
    }
    for (std::size_t l = 0; l < n; ++l) {
      const LD r = mid_r + half_r * rule.x[l];
      const LD weight = weight_theta * half_r * rule.w[l] * r * r;
      if (c.sheared) {
        ray_states = source->At(Internal::ShearedAngleLD(c, r, theta));
        states = &ray_states;
      }
      Internal::EvaluateSmeared(c, h, r, *states, q);
      for (std::size_t k = 0; k < kComponentCount; ++k) sums[k] += weight * q[k];
    }
  }
  *evaluations += static_cast<long long>(n * n);
}

// Local scale of each component: the largest absolute value of the three
// sharp states at the cell centre.
void LocalScale(const Constants& c, const Cell& cell, const StatesLD& centre_states, LD* scale) {
  const Internal::Wind wind = Internal::EvaluateWind(c, 0.5L * (cell.a + cell.b));
  LD q1[kComponentCount] = {};
  q1[kRho] = wind.rho;
  q1[kPressure] = wind.p;
  q1[kVr] = c.u0;
  q1[kBr] = wind.Br;
  for (std::size_t k = 0; k < kComponentCount; ++k) {
    LD s = std::fabs(q1[k]);
    if (std::fabs(centre_states.q2[k]) > s) s = std::fabs(centre_states.q2[k]);
    if (std::fabs(centre_states.q3[k]) > s) s = std::fabs(centre_states.q3[k]);
    scale[k] = s;
  }
}

// Sheared angle of a cell centre.
LD CentreAngle(const Constants& c, const Cell& cell) {
  return Internal::ShearedAngleLD(c, 0.5L * (cell.a + cell.b), 0.5L * (cell.t1 + cell.t2));
}

// Accumulated integrals of an adaptively integrated cell.
struct Accumulator {
  LD high[kComponentCount] = {};   // integrals by the higher rule
  LD error[kComponentCount] = {};  // sum of |high - low| over the leaves
  int leaves = 0;
  long long evaluations = 0;
};

// Two-rule integration of a cell with 2 x 2 subdivision until every leaf
// satisfies |high_k - low_k| <= tolerance scale_k W_leaf.
void IntegrateAdaptive(const Constants& c, LD h, const Rule& low, const Rule& high,
                       const Cell& cell, const LD* scale, LD tolerance, int depth,
                       int max_depth, StateSource* source, const StatesLD* low_states,
                       const StatesLD* high_states, Accumulator* acc, const char* where) {
  LD s_low[kComponentCount] = {};
  LD s_high[kComponentCount] = {};
  IntegrateTensor(c, h, low, cell, source, low_states, s_low, &acc->evaluations);
  IntegrateTensor(c, h, high, cell, source, high_states, s_high, &acc->evaluations);
  const LD weight = CellWeight(cell);
  bool accepted = true;
  std::size_t worst = 0;
  for (std::size_t k = 0; k < kComponentCount; ++k) {
    const LD diff = std::fabs(s_high[k] - s_low[k]);
    if (!(diff <= tolerance * scale[k] * weight)) {
      accepted = false;
      worst = k;
    }
  }
  if (accepted) {
    for (std::size_t k = 0; k < kComponentCount; ++k) {
      acc->high[k] += s_high[k];
      acc->error[k] += std::fabs(s_high[k] - s_low[k]);
    }
    ++acc->leaves;
    return;
  }
  if (depth >= max_depth) {
    throw ReferenceError(
        ErrorKind::kConvergenceFailure, where,
        "cell mean not converged after " + std::to_string(depth) + " subdivisions: r in [" +
            Fmt(cell.a) + ", " + Fmt(cell.b) + "] m, theta in [" + Fmt(cell.t1) + ", " +
            Fmt(cell.t2) + "] rad, component " + ComponentName(worst) + ", |high - low| = " +
            Fmt(std::fabs(s_high[worst] - s_low[worst]) / weight) + ", local scale " +
            Fmt(scale[worst]) + ", orders " + std::to_string(low.n) + "/" +
            std::to_string(high.n));
  }
  const LD rm = 0.5L * (cell.a + cell.b);
  const LD tm = 0.5L * (cell.t1 + cell.t2);
  const Cell parts[4] = {{cell.a, rm, cell.t1, tm},
                         {rm, cell.b, cell.t1, tm},
                         {cell.a, rm, tm, cell.t2},
                         {rm, cell.b, tm, cell.t2}};
  for (const Cell& part : parts) {
    IntegrateAdaptive(c, h, low, high, part, scale, tolerance, depth + 1, max_depth, source,
                      nullptr, nullptr, acc, where);
  }
}

void ValidateCell(double r_lo, double r_hi, double t_lo, double t_hi, const char* where) {
  Internal::RequirePositive(r_lo, "r_lo_m", where);
  Internal::RequirePositive(r_hi, "r_hi_m", where);
  Internal::RequireFinite(t_lo, "theta_lo_rad", where);
  Internal::RequireFinite(t_hi, "theta_hi_rad", where);
  if (!(r_lo < r_hi)) {
    throw ReferenceError(ErrorKind::kInvalidInput, where,
                         "need r_lo < r_hi, got " + Fmt(r_lo) + " and " + Fmt(r_hi));
  }
  if (!(t_lo >= 0.0) || !(t_lo < t_hi) || !(static_cast<LD>(t_hi) <= kPi)) {
    throw ReferenceError(ErrorKind::kInvalidInput, where,
                         "need 0 <= theta_lo < theta_hi <= pi, got " + Fmt(t_lo) + " and " +
                             Fmt(t_hi));
  }
}

void ValidateControl(const QuadratureControl& control, const char* where) {
  if (control.order_low < kMinQuadratureOrder || control.order_high > kMaxQuadratureOrder ||
      !(control.order_low < control.order_high)) {
    throw ReferenceError(ErrorKind::kInvalidInput, where,
                         "need " + std::to_string(kMinQuadratureOrder) +
                             " <= order_low < order_high <= " +
                             std::to_string(kMaxQuadratureOrder) + ", got " +
                             std::to_string(control.order_low) + " and " +
                             std::to_string(control.order_high));
  }
  if (!std::isfinite(control.relative_tolerance) || !(control.relative_tolerance > 0.0)) {
    throw ReferenceError(ErrorKind::kInvalidInput, where,
                         "relative_tolerance must be finite and > 0, got " +
                             Fmt(control.relative_tolerance));
  }
  if (control.max_subdivision_depth < 0 || control.max_subdivision_depth > 20) {
    throw ReferenceError(ErrorKind::kInvalidInput, where,
                         "max_subdivision_depth must lie in [0, 20], got " +
                             std::to_string(control.max_subdivision_depth));
  }
  if (control.sheared_state_table_nodes < 0) {
    throw ReferenceError(ErrorKind::kInvalidInput, where,
                         "sheared_state_table_nodes must be >= 0, got " +
                             std::to_string(control.sheared_state_table_nodes));
  }
}

// rho and p of a mean must be positive, everything finite.
void RequireAdmissibleMean(const LD* mean, const Cell& cell, const char* where) {
  bool finite = true;
  for (std::size_t k = 0; k < kComponentCount; ++k) finite = finite && std::isfinite(mean[k]);
  if (!finite || !(mean[kRho] > 0.0L) || !(mean[kPressure] > 0.0L)) {
    throw ReferenceError(ErrorKind::kNonPhysicalState, where,
                         "cell mean is not admissible: r in [" + Fmt(cell.a) + ", " +
                             Fmt(cell.b) + "] m, theta in [" + Fmt(cell.t1) + ", " +
                             Fmt(cell.t2) + "] rad, rho = " + Fmt(mean[kRho]) + ", p = " +
                             Fmt(mean[kPressure]));
  }
}

void ValidateFaces(const std::vector<double>& radial_faces, const std::vector<double>& theta_faces,
                   const char* where) {
  if (radial_faces.size() < 2 || theta_faces.size() < 2) {
    throw ReferenceError(ErrorKind::kInvalidInput, where,
                         "need at least two radial and two angular faces, got " +
                             std::to_string(radial_faces.size()) + " and " +
                             std::to_string(theta_faces.size()));
  }
  for (std::size_t i = 0; i < radial_faces.size(); ++i) {
    Internal::RequirePositive(radial_faces[i], "radial face", where);
    if (i > 0 && !(radial_faces[i] > radial_faces[i - 1])) {
      throw ReferenceError(ErrorKind::kInvalidInput, where,
                           "radial faces must increase strictly (face " + std::to_string(i) +
                               ")");
    }
  }
  for (std::size_t j = 0; j < theta_faces.size(); ++j) {
    Internal::RequireFinite(theta_faces[j], "angular face", where);
    if (j > 0 && !(theta_faces[j] > theta_faces[j - 1])) {
      throw ReferenceError(ErrorKind::kInvalidInput, where,
                           "angular faces must increase strictly (face " + std::to_string(j) +
                               ")");
    }
  }
  if (!(theta_faces.front() >= 0.0) || !(static_cast<LD>(theta_faces.back()) <= kPi)) {
    throw ReferenceError(ErrorKind::kInvalidInput, where,
                         "angular faces must lie in [0, pi], got [" + Fmt(theta_faces.front()) +
                             ", " + Fmt(theta_faces.back()) + "]");
  }
}

// Whole-mesh driver shared by the error-controlled and the fixed-order
// routine (low == nullptr: one rule, no error control).
MeshCellMeans FillMesh(const Parameters& p, const std::vector<double>& radial_faces,
                       const std::vector<double>& theta_faces, double time_s, const Rule* low,
                       const Rule& high, LD tolerance, int max_depth, int table_nodes,
                       const char* where) {
  const Constants c = Internal::MakeConstants(p);
  Internal::RequireTime(c, time_s, where);
  ValidateFaces(radial_faces, theta_faces, where);
  MeshCellMeans out;
  out.h = LogarithmicStep(radial_faces);
  const LD h = out.h;
  out.n_r = radial_faces.size() - 1;
  out.n_theta = theta_faces.size() - 1;
  out.time_s = time_s;
  out.order_low = low != nullptr ? low->n : 0;
  out.order_high = high.n;
  const std::size_t cells = out.n_r * out.n_theta;
  for (auto& array : out.mean) array.assign(cells, 0.0);
  if (low != nullptr) out.normalized_error.assign(cells, 0.0);

  DirectSource direct(c, time_s, where);
  StateSource* source = &direct;
  // The table is only built for the sheared variant, on request.
  std::unique_ptr<StateTable> table;
  if (c.sheared && table_nodes > 0) {
    table = std::make_unique<StateTable>(c, time_s, table_nodes, where);
    source = table.get();
    out.state_table_nodes = table->nodes();
    out.state_table_error = static_cast<double>(table->error());
  }

  const std::size_t n_low = low != nullptr ? static_cast<std::size_t>(low->n) : 0;
  const std::size_t n_high = static_cast<std::size_t>(high.n);
  std::vector<StatesLD> low_states(n_low), high_states(n_high);
  for (std::size_t j = 0; j < out.n_theta; ++j) {
    Cell cell;
    cell.t1 = theta_faces[j];
    cell.t2 = theta_faces[j + 1];
    const LD half_t = 0.5L * (cell.t2 - cell.t1);
    const LD mid_t = 0.5L * (cell.t1 + cell.t2);
    StatesLD column_centre;
    if (!c.sheared) {
      // The states of this column depend on theta only: solve its angular
      // nodes and its centre once.
      for (std::size_t m = 0; m < n_low; ++m) {
        low_states[m] = source->At(mid_t + half_t * low->x[m]);
      }
      for (std::size_t m = 0; m < n_high; ++m) {
        high_states[m] = source->At(mid_t + half_t * high.x[m]);
      }
      if (low != nullptr) column_centre = source->At(mid_t);
    }
    for (std::size_t i = 0; i < out.n_r; ++i) {
      cell.a = radial_faces[i];
      cell.b = radial_faces[i + 1];
      const std::size_t index = i * out.n_theta + j;
      const LD weight = CellWeight(cell);
      LD mean[kComponentCount] = {};
      if (low == nullptr) {
        IntegrateTensor(c, h, high, cell, source, c.sheared ? nullptr : high_states.data(), mean,
                        &out.evaluations);
        for (std::size_t k = 0; k < kComponentCount; ++k) mean[k] /= weight;
      } else {
        LD scale[kComponentCount];
        LocalScale(c, cell, c.sheared ? source->At(CentreAngle(c, cell)) : column_centre, scale);
        Accumulator acc;
        IntegrateAdaptive(c, h, *low, high, cell, scale, tolerance, 0, max_depth, source,
                          c.sheared ? nullptr : low_states.data(),
                          c.sheared ? nullptr : high_states.data(), &acc, where);
        out.evaluations += acc.evaluations;
        if (acc.leaves > 1) ++out.subdivided_cells;
        LD normalized = 0.0L;
        for (std::size_t k = 0; k < kComponentCount; ++k) {
          mean[k] = acc.high[k] / weight;
          const LD err = acc.error[k] / weight;
          // err > 0 with scale == 0 cannot occur here: such a leaf is never accepted.
          if (err > 0.0L && err / scale[k] > normalized) normalized = err / scale[k];
        }
        out.normalized_error[index] = static_cast<double>(normalized);
        if (out.normalized_error[index] > out.max_normalized_error) {
          out.max_normalized_error = out.normalized_error[index];
          out.worst_cell = index;
        }
      }
      RequireAdmissibleMean(mean, cell, where);
      for (std::size_t k = 0; k < kComponentCount; ++k) {
        out.mean[k][index] = static_cast<double>(mean[k]);
      }
    }
  }
  out.jump_solutions = direct.jump_solutions + (table ? table->jump_solutions : 0);
  return out;
}

}  // namespace

CellMean ComputeCellMean(const Parameters& p, double h, double r_lo_m, double r_hi_m,
                         double theta_lo_rad, double theta_hi_rad, double time_s,
                         const QuadratureControl& control) {
  static const char* kWhere = "Manufactured::ComputeCellMean";
  const Constants c = Internal::MakeConstants(p);
  Internal::RequireTime(c, time_s, kWhere);
  Internal::RequirePositive(h, "h", kWhere);
  ValidateCell(r_lo_m, r_hi_m, theta_lo_rad, theta_hi_rad, kWhere);
  ValidateControl(control, kWhere);
  const Rule low = MakeRule(control.order_low, kWhere);
  const Rule high = MakeRule(control.order_high, kWhere);
  const Cell cell{r_lo_m, r_hi_m, theta_lo_rad, theta_hi_rad};
  DirectSource source(c, time_s, kWhere);
  LD scale[kComponentCount];
  LocalScale(c, cell, source.At(CentreAngle(c, cell)), scale);
  Accumulator acc;
  IntegrateAdaptive(c, h, low, high, cell, scale, control.relative_tolerance, 0,
                    control.max_subdivision_depth, &source, nullptr, nullptr, &acc, kWhere);
  const LD weight = CellWeight(cell);
  CellMean out;
  LD mean[kComponentCount];
  LD normalized = 0.0L;
  for (std::size_t k = 0; k < kComponentCount; ++k) {
    mean[k] = acc.high[k] / weight;
    const LD err = acc.error[k] / weight;
    out.mean[k] = static_cast<double>(mean[k]);
    out.scale[k] = static_cast<double>(scale[k]);
    out.error_estimate[k] = static_cast<double>(err);
    if (err > 0.0L && err / scale[k] > normalized) normalized = err / scale[k];
  }
  RequireAdmissibleMean(mean, cell, kWhere);
  out.max_normalized_error = static_cast<double>(normalized);
  out.leaves = acc.leaves;
  out.evaluations = acc.evaluations;
  return out;
}

Primitive ComputeCellMeanFixedOrder(const Parameters& p, double h, double r_lo_m, double r_hi_m,
                                    double theta_lo_rad, double theta_hi_rad, double time_s,
                                    int order) {
  static const char* kWhere = "Manufactured::ComputeCellMeanFixedOrder";
  const Constants c = Internal::MakeConstants(p);
  Internal::RequireTime(c, time_s, kWhere);
  Internal::RequirePositive(h, "h", kWhere);
  ValidateCell(r_lo_m, r_hi_m, theta_lo_rad, theta_hi_rad, kWhere);
  const Rule rule = MakeRule(order, kWhere);
  const Cell cell{r_lo_m, r_hi_m, theta_lo_rad, theta_hi_rad};
  DirectSource source(c, time_s, kWhere);
  LD sums[kComponentCount] = {};
  long long evaluations = 0;
  IntegrateTensor(c, h, rule, cell, &source, nullptr, sums, &evaluations);
  const LD weight = CellWeight(cell);
  Primitive out{};
  for (std::size_t k = 0; k < kComponentCount; ++k) {
    sums[k] /= weight;
    out[k] = static_cast<double>(sums[k]);
  }
  RequireAdmissibleMean(sums, cell, kWhere);
  return out;
}

double LogarithmicStep(const std::vector<double>& radial_faces_m) {
  static const char* kWhere = "Manufactured::LogarithmicStep";
  if (radial_faces_m.size() < 2) {
    throw ReferenceError(ErrorKind::kInvalidInput, kWhere,
                         "need at least two radial faces, got " +
                             std::to_string(radial_faces_m.size()));
  }
  for (std::size_t i = 0; i < radial_faces_m.size(); ++i) {
    Internal::RequirePositive(radial_faces_m[i], "radial face", kWhere);
    if (i > 0 && !(radial_faces_m[i] > radial_faces_m[i - 1])) {
      throw ReferenceError(ErrorKind::kInvalidInput, kWhere,
                           "radial faces must increase strictly (face " + std::to_string(i) +
                               ")");
    }
  }
  const std::size_t n = radial_faces_m.size() - 1;
  const LD h = std::log(static_cast<LD>(radial_faces_m.back()) /
                        static_cast<LD>(radial_faces_m.front())) /
               static_cast<LD>(n);
  for (std::size_t i = 0; i < n; ++i) {
    const LD step =
        std::log(static_cast<LD>(radial_faces_m[i + 1]) / static_cast<LD>(radial_faces_m[i]));
    if (!(std::fabs(step - h) <= kLogUniformityTolerance * h)) {
      throw ReferenceError(ErrorKind::kInvalidInput, kWhere,
                           "the radial mesh is not uniform in ln r: cell " + std::to_string(i) +
                               " has ln(r_hi/r_lo) = " + Fmt(step) + ", mean step h = " + Fmt(h) +
                               " (relative deviation " + Fmt(std::fabs(step - h) / h) +
                               ", allowed " + Fmt(kLogUniformityTolerance) + ")");
    }
  }
  return static_cast<double>(h);
}

MeshCellMeans ComputeMeshCellMeans(const Parameters& p, const std::vector<double>& radial_faces_m,
                                   const std::vector<double>& theta_faces_rad, double time_s,
                                   const QuadratureControl& control) {
  static const char* kWhere = "Manufactured::ComputeMeshCellMeans";
  ValidateControl(control, kWhere);
  const Rule low = MakeRule(control.order_low, kWhere);
  const Rule high = MakeRule(control.order_high, kWhere);
  return FillMesh(p, radial_faces_m, theta_faces_rad, time_s, &low, high,
                  control.relative_tolerance, control.max_subdivision_depth,
                  control.sheared_state_table_nodes, kWhere);
}

MeshCellMeans ComputeMeshCellMeansFixedOrder(const Parameters& p,
                                             const std::vector<double>& radial_faces_m,
                                             const std::vector<double>& theta_faces_rad,
                                             double time_s, int order,
                                             int sheared_state_table_nodes) {
  static const char* kWhere = "Manufactured::ComputeMeshCellMeansFixedOrder";
  if (sheared_state_table_nodes < 0) {
    throw ReferenceError(ErrorKind::kInvalidInput, kWhere,
                         "sheared_state_table_nodes must be >= 0, got " +
                             std::to_string(sheared_state_table_nodes));
  }
  const Rule rule = MakeRule(order, kWhere);
  return FillMesh(p, radial_faces_m, theta_faces_rad, time_s, nullptr, rule, 0.0L, 0,
                  sheared_state_table_nodes, kWhere);
}

std::vector<Region> ClassifyMeshCellCentres(const Parameters& p,
                                            const std::vector<double>& radial_faces_m,
                                            const std::vector<double>& theta_faces_rad,
                                            double time_s) {
  static const char* kWhere = "Manufactured::ClassifyMeshCellCentres";
  ValidateFaces(radial_faces_m, theta_faces_rad, kWhere);
  const std::size_t n_r = radial_faces_m.size() - 1;
  const std::size_t n_theta = theta_faces_rad.size() - 1;
  std::vector<Region> out(n_r * n_theta, Region::kUpstream);
  for (std::size_t i = 0; i < n_r; ++i) {
    const double r = 0.5 * (radial_faces_m[i] + radial_faces_m[i + 1]);
    for (std::size_t j = 0; j < n_theta; ++j) {
      const double theta = 0.5 * (theta_faces_rad[j] + theta_faces_rad[j + 1]);
      out[i * n_theta + j] = ClassifyPoint(p, r, theta, time_s);
    }
  }
  return out;
}

}  // namespace AMPS::MHD::Reference::Manufactured
