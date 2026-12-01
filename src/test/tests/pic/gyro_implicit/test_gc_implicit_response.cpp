// Stand-alone verification (PHASE1_DESIGN.md section 5, gate K1) of the
// guiding-centre (GC) implicit-response kernel src/pic/gyro/gc_implicit_response.h:
//
//   ComputeLocalGeometry(B, gradB, g)            |B|, b, grad|B|, curl b  (gradB[i][j] = d_i B_j)
//   ComputeImplicitResponse(B, gradB, v_par^n, mu, q, m, dt, theta, E^n, polarization, r)
//       v_par_bar = p_hat + a.E,   V_bar = V_hat + A E      (E = E^{n+theta})
//   Evaluate(r, E, v_par_bar, V_bar)
//
// UNITS.  The kernel uses SI-form equations in the mover's code units (NORM:
// normalized q, m, E, B, x, v; SI: q [C], m [kg], E [V/m], B [T], x [m],
// v [m/s], mu [J/T], dt [s]).  The fixtures draw both NORM-like and SI-like
// magnitudes; every identity below is unit-system independent.  Frame: one
// fixed Cartesian frame; no time-system dependence (dt only).
//
// Every oracle avoids the kernel's own arithmetic:
//   * a direct long-double evaluation of the PHASE1_DESIGN.md section 2.2
//     equations (not the section 2.3 affine split), with the local geometry
//     coded from the vector identity curl(B/|B|) = (curl B - grad|B| x b)/|B|;
//     its central-difference Jacobian is truncation-free because V_bar(E) is
//     affine in E;
//   * the exact energy identity of section 2.3 and its polarization residual;
//   * the closed-form remainder between ECSIM's full-orbit alpha (transcribed
//     from ECSIM::ProcessCell) and the GC response at theta = 1/2;
//   * hand-derived analytic derivatives of four analytic magnetic fields and
//     complex-step derivatives of b(x) = B(x)/|B(x)| and |B(x)|;
//   * the uniform-field closed form and the documented typed Status contract.
// Inputs come from fixed-seed std::mt19937_64 streams mapped to [0,1) with an
// explicit 53-bit construction, so they do not depend on the standard
// library's distribution code.  Oracles are evaluated in long double from the
// same binary64 inputs given to the kernel.  Every comparison is
// |kernel - oracle| <= 1e-12 * S, where S is an a-priori magnitude of the
// terms that form the compared quantity (README.md lists each S and the
// rounding bound, which is below 1e-14 S).  1e-12 is the frozen K1 acceptance.

#include "test_harness.h"
#include "gc_implicit_response.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <initializer_list>
#include <limits>
#include <random>
#include <sstream>
#include <string>
#include <vector>

// The kernel header declares `extern bool PolarizationEnabled;`.  Its
// production definition is in src/pic/gyro/gyro_mover.cpp, which this
// stand-alone binary does not link.  The kernel functions receive the
// polarization switch as an explicit argument and never read the variable;
// this definition only satisfies the declaration, with the documented
// production default (ON).
namespace PIC { namespace GYROKINETIC { namespace Implicit {
bool PolarizationEnabled = true;
}}}  // namespace PIC::GYROKINETIC::Implicit

namespace {

namespace GC = PIC::GYROKINETIC::Implicit;
using GC::Status;
typedef long double LD;

// Frozen K1 acceptance (PHASE1_DESIGN.md section 5): identities <= 1e-12
// relative to the term magnitude S of the compared quantity.
const double kLimit = 1.0e-12;

// SI constants (2019 SI exact e; CODATA 2018 masses).
const double kElementaryCharge = 1.602176634e-19;  // C
const double kElectronMass = 9.1093837015e-31;     // kg
const double kProtonMass = 1.67262192369e-27;      // kg

enum UnitSystem { kNorm = 0, kSI = 1 };

const char* UnitName(int units) { return units == kNorm ? "NORM" : "SI"; }

const char* StatusName(Status status) {
  switch (status) {
    case Status::Success: return "Success";
    case Status::InvalidArgument: return "InvalidArgument";
    case Status::ZeroMagneticField: return "ZeroMagneticField";
    case Status::NonPositiveBstarPar: return "NonPositiveBstarPar";
    case Status::NonFiniteInput: return "NonFiniteInput";
    case Status::NonFiniteOutput: return "NonFiniteOutput";
    case Status::ReversedMagneticDirectionHistory: return "ReversedMagneticDirectionHistory";
  }
  return "unknown";
}

// One evidence line per measured quantity; the adapter parses only
// "[ID] PASS|FAIL" records, so these lines stay in the transcript without
// being mistaken for case results.
void Metric(const char* id, const char* name, double value, double limit) {
  std::printf("METRIC %s %s=%.6e limit=%.6e\n", id, name, value, limit);
}

class Random {
 public:
  explicit Random(std::uint64_t seed) : engine_(seed) {}
  // [0,1) from the top 53 bits of the 64-bit Mersenne-twister output.
  double Uniform() { return std::ldexp(static_cast<double>(engine_() >> 11), -53); }
  double Uniform(double low, double high) { return low + (high - low) * Uniform(); }
  double LogUniform(double low_exponent, double high_exponent) {
    return std::pow(10.0, Uniform(low_exponent, high_exponent));
  }
  double Sign() { return Uniform() < 0.5 ? -1.0 : 1.0; }

 private:
  std::mt19937_64 engine_;
};

// Uniform direction by rejection from the cube (no library distribution).
void RandomUnit(Random& random, double v[3]) {
  for (;;) {
    const double x = random.Uniform(-1.0, 1.0), y = random.Uniform(-1.0, 1.0),
                 z = random.Uniform(-1.0, 1.0);
    const double n2 = x * x + y * y + z * z;
    if (n2 > 1.0e-4 && n2 <= 1.0) {
      const double n = std::sqrt(n2);
      v[0] = x / n; v[1] = y / n; v[2] = z / n;
      return;
    }
  }
}

template <class T>
T Dot(const T a[3], const T b[3]) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

template <class T>
void Cross(const T a[3], const T b[3], T c[3]) {
  c[0] = a[1] * b[2] - a[2] * b[1];
  c[1] = a[2] * b[0] - a[0] * b[2];
  c[2] = a[0] * b[1] - a[1] * b[0];
}

template <class T>
T MaxAbs3(const T v[3]) {
  using std::fabs;
  return std::max(fabs(v[0]), std::max(fabs(v[1]), fabs(v[2])));
}

LD MaxAbs33(const double g[3][3]) {
  LD worst = 0.0L;
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) worst = std::max(worst, std::fabs(static_cast<LD>(g[i][j])));
  return worst;
}

std::string Describe(const std::string& what, LD observed, LD reference, LD scale,
                     double ratio, double limit) {
  std::ostringstream out;
  out.precision(17);
  out << what << ": observed " << static_cast<double>(observed) << " reference "
      << static_cast<double>(reference) << " |diff|/S " << ratio << " > " << limit
      << " (S " << static_cast<double>(scale) << ")";
  return out.str();
}

// |observed - reference| <= limit * scale, else FAIL naming the identity.
void CheckNear(const std::string& what, LD observed, LD reference, LD scale, double& worst,
               double limit = kLimit) {
  const LD error = std::fabs(observed - reference);
  double ratio = std::numeric_limits<double>::infinity();
  if (scale > 0.0L) ratio = static_cast<double>(error / scale);
  else if (error == 0.0L) ratio = 0.0;
  if (!std::isfinite(observed) || !std::isfinite(reference) || !std::isfinite(scale) ||
      !(ratio <= limit)) {
    throw AMPS::Test::Failure(Describe(what, observed, reference, scale, ratio, limit));
  }
  worst = std::max(worst, ratio);
}

void Require(bool condition, const std::string& what) {
  if (!condition) throw AMPS::Test::Failure(what);
}

std::string Num(double value) {
  char buffer[40];
  std::snprintf(buffer, sizeof(buffer), "%.17g", value);
  return buffer;
}

std::string Index(const char* name, int i) { return std::string(name) + "[" + std::to_string(i) + "]"; }
std::string Index(const char* name, int i, int j) {
  return std::string(name) + "[" + std::to_string(i) + "][" + std::to_string(j) + "]";
}

// ---------------------------------------------------------------------------
// Marker state and the independent long-double oracle of section 2.2.
// ---------------------------------------------------------------------------
struct State {
  int units;
  double B[3], gradB[3][3];
  double v_par, mu, q, m, dt, theta;
  double En[3];
  bool polarization;
  double thermal_speed;  // generator scale only (not a kernel input)
};

// Local geometry from the vector identity curl(B/|B|) = (curl B - grad|B| x b)/|B|
// and grad|B| = (gradB . B)/|B|; a different algebraic route from the kernel's
// d_i b_j table.
void OracleGeometry(const double B[3], const double gradB[3][3], LD& absB, LD b[3], LD gA[3],
                    LD curlb[3]) {
  const LD Bl[3] = {B[0], B[1], B[2]};
  absB = std::sqrt(Dot(Bl, Bl));
  for (int k = 0; k < 3; ++k) b[k] = Bl[k] / absB;
  for (int i = 0; i < 3; ++i)
    gA[i] = (static_cast<LD>(gradB[i][0]) * Bl[0] + static_cast<LD>(gradB[i][1]) * Bl[1] +
             static_cast<LD>(gradB[i][2]) * Bl[2]) / absB;
  const LD curlB[3] = {static_cast<LD>(gradB[1][2]) - gradB[2][1],
                       static_cast<LD>(gradB[2][0]) - gradB[0][2],
                       static_cast<LD>(gradB[0][1]) - gradB[1][0]};
  LD gAxb[3];
  Cross(gA, b, gAxb);
  for (int k = 0; k < 3; ++k) curlb[k] = (curlB[k] - gAxb[k]) / absB;
}

struct Oracle {
  LD absB, b[3], gA[3], curlb[3];
  LD c;            // m v_par^n / q
  LD Bs[3], Bsp;   // B*, B*par
  LD k;            // dt q / (2 m)
  LD cp;           // m / (q |B|^2 theta dt) with polarization, else 0
  LD G;            // max |gradB_ij|
  // A-priori term magnitudes (README.md "Scales").
  LD S_Bs;         // components of B*
  LD S_h;          // components of B*/B*par
  LD S_a, S_A, S_P;
};

void BuildOracle(const State& s, Oracle& o) {
  OracleGeometry(s.B, s.gradB, o.absB, o.b, o.gA, o.curlb);
  o.c = static_cast<LD>(s.m) * s.v_par / s.q;
  for (int k = 0; k < 3; ++k) o.Bs[k] = static_cast<LD>(s.B[k]) + o.c * o.curlb[k];
  o.Bsp = Dot(o.b, o.Bs);
  o.k = static_cast<LD>(s.dt) * s.q / (2.0L * s.m);
  o.cp = s.polarization ? static_cast<LD>(s.m) / (static_cast<LD>(s.q) * o.absB * o.absB *
                                                  s.theta * s.dt)
                        : 0.0L;
  o.G = MaxAbs33(s.gradB);
  const LD Bl[3] = {s.B[0], s.B[1], s.B[2]};
  o.S_Bs = MaxAbs3(Bl) + std::fabs(o.c) * 6.0L * o.G / o.absB;
  o.S_h = o.S_Bs / o.Bsp;
  o.S_a = std::fabs(o.k) * o.S_h;
  o.S_P = std::fabs(o.cp);
  o.S_A = std::fabs(o.k) * o.S_h * o.S_h + 1.0L / o.Bsp + o.S_P;
}

LD ScaleEs(const State& s, const Oracle& o, const LD E[3]) {
  return MaxAbs3(E) + std::fabs(static_cast<LD>(s.mu) / s.q) * 3.0L * o.G;
}
LD ScaleVbar(const State& s, const Oracle& o, const LD E[3]) {
  return std::fabs(static_cast<LD>(s.v_par)) + std::fabs(o.k) * 3.0L * o.S_h * ScaleEs(s, o, E);
}
LD ScaleV(const State& s, const Oracle& o, const LD E[3]) {
  const LD En[3] = {s.En[0], s.En[1], s.En[2]};
  const LD pol = s.polarization ? o.S_P * 3.0L * (MaxAbs3(E) + MaxAbs3(En)) : 0.0L;
  return ScaleVbar(s, o, E) * o.S_h + 2.0L * ScaleEs(s, o, E) / o.Bsp + pol;
}

// Polarization drift of section 2.2 as a projection (not a P-matrix product).
void OraclePolarization(const State& s, const Oracle& o, const LD E[3], LD vpol[3]) {
  for (int k = 0; k < 3; ++k) vpol[k] = 0.0L;
  if (!s.polarization) return;
  const LD d[3] = {E[0] - s.En[0], E[1] - s.En[1], E[2] - s.En[2]};
  const LD bd = Dot(o.b, d);
  for (int k = 0; k < 3; ++k) vpol[k] = o.cp * (d[k] - o.b[k] * bd);
}

// Direct evaluation of PHASE1_DESIGN.md section 2.2 at E = E^{n+theta}.
void Direct(const State& s, const Oracle& o, const LD E[3], LD& vbar, LD V[3]) {
  const LD q = s.q, m = s.m, mu = s.mu, dt = s.dt;
  LD Es[3];
  for (int k = 0; k < 3; ++k) Es[k] = E[k] - (mu / q) * o.gA[k];
  vbar = static_cast<LD>(s.v_par) + (dt / 2.0L) * (q / m) * Dot(o.Bs, Es) / o.Bsp;
  LD Esxb[3], vpol[3];
  Cross(Es, o.b, Esxb);
  OraclePolarization(s, o, E, vpol);
  for (int k = 0; k < 3; ++k) V[k] = vbar * o.Bs[k] / o.Bsp + Esxb[k] / o.Bsp + vpol[k];
}

// Random marker state with NORM-like or SI-like magnitudes.  The parallel
// velocity is reduced until B*par >= |B|/2 and |B*| <= 2|B| (small rho_par/L),
// which bounds the conditioning |B*|/B*par of every quantity by 4.
State RandomState(Random& random, int units, double sign, bool polarization) {
  State s;
  s.units = units;
  s.polarization = polarization;
  double absB, L, vth;
  if (units == kNorm) {
    s.q = sign;
    s.m = random.LogUniform(-3.3, 0.0);
    absB = random.LogUniform(-1.0, 1.0);
    L = random.LogUniform(0.0, 3.0);
    vth = random.LogUniform(-3.0, -0.5);
  } else {
    s.q = sign * kElementaryCharge;
    s.m = random.Uniform() < 0.5 ? kElectronMass : kProtonMass;
    absB = random.LogUniform(-9.0, -4.0);
    L = random.LogUniform(3.0, 7.0);
    vth = random.LogUniform(4.0, 7.0);
  }
  s.thermal_speed = vth;
  double b[3];
  RandomUnit(random, b);
  for (int k = 0; k < 3; ++k) s.B[k] = absB * b[k];
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) s.gradB[i][j] = (absB / L) * random.Uniform(-1.0, 1.0);
  s.gradB[2][2] = -(s.gradB[0][0] + s.gradB[1][1]);  // div B = 0
  const double omega = std::fabs(s.q) * absB / s.m;
  s.dt = random.LogUniform(-1.0, 3.0) / omega;     // Omega dt in [0.1, 1e3]
  s.theta = random.Uniform() < 0.5 ? 0.5 : random.Uniform(0.5, 0.95);
  s.v_par = random.Sign() * vth * random.LogUniform(-1.0, 0.5);
  const double vperp = vth * random.LogUniform(-1.0, 0.5);
  s.mu = random.Uniform() < 0.1 ? 0.0 : s.m * vperp * vperp / (2.0 * absB);
  for (int k = 0; k < 3; ++k) s.En[k] = 0.0;
  for (;;) {
    Oracle o;
    BuildOracle(s, o);
    if (o.Bsp >= 0.5L * o.absB && std::sqrt(Dot(o.Bs, o.Bs)) <= 2.0L * o.absB) break;
    s.v_par *= 0.25;
  }
  return s;
}

// E = E_perp + E_par b with |E_perp| = |B| v_E and a parallel kick
// (dt/2)(|q|/m)|E_par| comparable to |v_par|; E^n = E + a random offset.
void RandomElectricField(Random& random, State& s, double E[3]) {
  const LD Bl[3] = {s.B[0], s.B[1], s.B[2]};
  const double absB = static_cast<double>(std::sqrt(Dot(Bl, Bl)));
  const double b[3] = {s.B[0] / absB, s.B[1] / absB, s.B[2] / absB};
  double u[3], n = 0.0;
  while (!(n > 1.0e-3)) {
    RandomUnit(random, u);
    const double ub = Dot(u, b);
    for (int k = 0; k < 3; ++k) u[k] -= ub * b[k];
    n = std::sqrt(Dot(u, u));
  }
  const double vE = s.thermal_speed * random.LogUniform(-2.0, 0.5);
  const double kick = std::max(std::fabs(s.v_par), 1.0e-3 * s.thermal_speed) *
                      random.LogUniform(-2.0, 1.0);
  const double Epar = random.Sign() * kick * 2.0 * s.m / (std::fabs(s.q) * s.dt);
  for (int k = 0; k < 3; ++k) E[k] = absB * vE * u[k] / n + Epar * b[k];
  double d[3];
  RandomUnit(random, d);
  const double offset = random.LogUniform(-2.0, 0.0) * MaxAbs3(E);
  for (int k = 0; k < 3; ++k) s.En[k] = E[k] + offset * d[k];
}

Status Respond(const State& s, GC::cResponse& r) {
  return GC::ComputeImplicitResponse(s.B, s.gradB, s.v_par, s.mu, s.q, s.m, s.dt, s.theta,
                                     s.En, s.polarization, r);
}

void RequireSuccess(Status status, const std::string& what) {
  if (status != Status::Success)
    throw AMPS::Test::Failure(what + ": unexpected status " + StatusName(status));
}

// Sample layout shared by randomized cases: units, charge sign and
// polarization alternate so every combination is sampled equally.
int SampleUnits(int sample) { return sample % 2; }
double SampleSign(int sample) { return (sample / 2) % 2 == 0 ? 1.0 : -1.0; }
bool SamplePolarization(int sample) { return (sample / 4) % 2 == 0; }

std::string SampleLabel(int sample, const State& s) {
  std::ostringstream out;
  out << "sample " << sample << " (" << UnitName(s.units) << ", q " << (s.q > 0 ? "+" : "-")
      << ", polarization " << (s.polarization ? "on" : "off") << ")";
  return out.str();
}

}  // namespace

// ---------------------------------------------------------------------------
// 1. A = dV_bar/dE and a = dv_par_bar/dE against central differences of the
//    direct section 2.2 evaluation (affine -> truncation-free at any step).
// ---------------------------------------------------------------------------
AMPS_TEST_CASE("GYRO-IMPLICIT-JACOBIAN-FD-001",
               "response A and a equal truncation-free central-difference Jacobians of an independent direct section 2.2 evaluation") {
  const char* id = "GYRO-IMPLICIT-JACOBIAN-FD-001";
  const int samples = 2000;
  Random random(UINT64_C(20261127101));
  double worst_A = 0.0, worst_a = 0.0;
  for (int sample = 0; sample < samples; ++sample) {
    State s = RandomState(random, SampleUnits(sample), SampleSign(sample),
                          SamplePolarization(sample));
    double E0[3];
    RandomElectricField(random, s, E0);
    GC::cResponse r;
    const std::string label = SampleLabel(sample, s);
    RequireSuccess(Respond(s, r), label);
    Oracle o;
    BuildOracle(s, o);
    const LD E0l[3] = {E0[0], E0[1], E0[2]};
    // E scale at which A E dominates every offset; two steps 2^10 apart
    // show the difference is step independent.
    const LD base = ScaleEs(s, o, E0l) + o.absB * ScaleV(s, o, E0l);
    for (int step_index = 0; step_index < 2; ++step_index) {
      const LD step = (step_index == 0 ? 1024.0L : 1.0L) * base;
      for (int j = 0; j < 3; ++j) {
        LD Ep[3] = {E0l[0], E0l[1], E0l[2]}, Em[3] = {E0l[0], E0l[1], E0l[2]};
        Ep[j] += step;
        Em[j] -= step;
        const LD realized = Ep[j] - Em[j];
        LD vp, vm, Vp[3], Vm[3];
        Direct(s, o, Ep, vp, Vp);
        Direct(s, o, Em, vm, Vm);
        CheckNear(label + " " + Index("a", j), r.a[j], (vp - vm) / realized, o.S_a, worst_a);
        for (int i = 0; i < 3; ++i)
          CheckNear(label + " " + Index("A", i, j), r.A[i][j], (Vp[i] - Vm[i]) / realized,
                    o.S_A, worst_A);
      }
    }
  }
  Metric(id, "max_A_error_over_S_A", worst_A, kLimit);
  Metric(id, "max_a_error_over_S_a", worst_a, kLimit);
}

// ---------------------------------------------------------------------------
// 2. Energy identity q E.V_bar = m v_bar (v^{n+1} - v^n)/dt + mu V_bar.grad|B|
//    without polarization; with polarization the residual is q E*.v_pol.
// ---------------------------------------------------------------------------
AMPS_TEST_CASE("GYRO-IMPLICIT-ENERGY-IDENTITY-001",
               "q E.V_bar equals m v_bar (v_par^{n+1}-v_par^n)/dt + mu V_bar.grad(abs B) without polarization and differs by q E*.v_pol with it") {
  const char* id = "GYRO-IMPLICIT-ENERGY-IDENTITY-001";
  const int samples = 2000;
  Random random(UINT64_C(20261127102));
  double worst_off = 0.0, worst_on = 0.0;
  double min_parallel_share = std::numeric_limits<double>::infinity(), max_parallel_share = 0.0;
  for (int sample = 0; sample < samples; ++sample) {
    State s = RandomState(random, SampleUnits(sample), SampleSign(sample), false);
    double E[3];
    RandomElectricField(random, s, E);
    const LD El[3] = {E[0], E[1], E[2]};
    for (int pass = 0; pass < 2; ++pass) {
      s.polarization = pass == 1;
      const std::string label = SampleLabel(sample, s);
      GC::cResponse r;
      RequireSuccess(Respond(s, r), label);
      double vbar_d, V_d[3];
      GC::Evaluate(r, E, vbar_d, V_d);
      Oracle o;
      BuildOracle(s, o);
      const LD q = s.q, m = s.m, mu = s.mu, dt = s.dt, vn = s.v_par;
      const LD vbar = vbar_d, V[3] = {V_d[0], V_d[1], V_d[2]};
      const LD vnp1 = 2.0L * vbar - vn;
      const LD lhs = q * Dot(El, V);
      const LD parallel = m * vbar * (vnp1 - vn) / dt;
      const LD rhs = parallel + mu * Dot(V, o.gA);
      // Term magnitudes: |q| sum|E_i V_i|, m |v_bar| |v^{n+1}-v^n| / dt and
      // mu sum|V_i d_i|B||, each from a-priori bounds (README.md).
      const LD S_V = ScaleV(s, o, El), S_vbar = ScaleVbar(s, o, El);
      const LD T = std::fabs(q) * 3.0L * MaxAbs3(El) * S_V + 4.0L * m * S_vbar * S_vbar / dt +
                   mu * 9.0L * o.G * S_V;
      if (!s.polarization) {
        CheckNear(label + " energy identity", lhs, rhs, T, worst_off);
        const double share = static_cast<double>(std::fabs(parallel) / T);
        min_parallel_share = std::min(min_parallel_share, share);
        max_parallel_share = std::max(max_parallel_share, share);
      } else {
        LD Es[3], vpol[3];
        for (int k = 0; k < 3; ++k) Es[k] = El[k] - (mu / q) * o.gA[k];
        OraclePolarization(s, o, El, vpol);
        CheckNear(label + " polarization work residual", lhs - rhs, q * Dot(Es, vpol), T,
                  worst_on);
      }
    }
  }
  Metric(id, "max_identity_error_over_T_no_polarization", worst_off, kLimit);
  Metric(id, "max_residual_error_over_T_polarization", worst_on, kLimit);
  std::printf("METRIC %s parallel_work_over_T min=%.3e max=%.3e\n", id, min_parallel_share,
              max_parallel_share);
}

// ---------------------------------------------------------------------------
// 3. Exact relation to ECSIM's full-orbit alpha at theta = 1/2, uniform B,
//    mu = 0, v_par = 0, polarization ON:
//      (q dt/2m) alpha - A = -(I - bb)/(|B| beta (1+beta^2)) + [b]x/(|B|(1+beta^2)).
// ---------------------------------------------------------------------------
namespace {

// Transcription of the non-AVX ECSIM::ProcessCell alpha
// (src/pic/pic_field_solver_ecsim.cpp), with B already divided by the light
// speed (c = 1 in the code units of this comparison).  alpha[3*i+j] = alpha_ij.
void EcsimAlpha(const double B[3], double q, double m, double dt, double alpha[9],
                double& QdT_over_2m) {
  const double QdT_over_m = q * dt / m;
  QdT_over_2m = 0.5 * QdT_over_m;
  const double QdT_over_2m_squared = QdT_over_2m * QdT_over_2m;
  double BB[3][3], P[3];
  for (int ii = 0; ii < 3; ii++) {
    P[ii] = -QdT_over_2m * B[ii];
    for (int jj = 0; jj <= ii; jj++) {
      BB[ii][jj] = QdT_over_2m_squared * B[ii] * B[jj];
      BB[jj][ii] = BB[ii][jj];
    }
  }
  const double c0 = 1.0 / (1.0 + QdT_over_2m_squared * (B[0] * B[0] + B[1] * B[1] + B[2] * B[2]));
  alpha[0] = c0 * (1.0 + BB[0][0]);
  alpha[1] = c0 * (-P[2] + BB[0][1]);
  alpha[2] = c0 * (P[1] + BB[0][2]);
  alpha[3] = c0 * (P[2] + BB[1][0]);
  alpha[4] = c0 * (1.0 + BB[1][1]);
  alpha[5] = c0 * (-P[0] + BB[1][2]);
  alpha[6] = c0 * (-P[1] + BB[2][0]);
  alpha[7] = c0 * (P[0] + BB[2][1]);
  alpha[8] = c0 * (1.0 + BB[2][2]);
}

}  // namespace

AMPS_TEST_CASE("GYRO-IMPLICIT-ECSIM-ALPHA-001",
               "theta=1/2 uniform-B response differs from ECSIM full-orbit (q dt/2m) alpha by the exact closed-form remainder for Omega dt 0.5..1e3") {
  const char* id = "GYRO-IMPLICIT-ECSIM-ALPHA-001";
  const double grid[] = {0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0, 200.0, 500.0, 1000.0};
  const int grid_size = static_cast<int>(sizeof(grid) / sizeof(grid[0]));
  const int random_values = 100, directions = 10;
  Random random(UINT64_C(20261127103));
  double worst = 0.0, worst_inverse = 0.0, decay_min = 1.0e300, decay_max = 0.0;
  int evaluated = 0;
  for (int units = 0; units < 2; ++units)
    for (int sign_index = 0; sign_index < 2; ++sign_index)
      for (int value = 0; value < grid_size + random_values; ++value)
        for (int direction = 0; direction < directions; ++direction) {
          const double sign = sign_index == 0 ? 1.0 : -1.0;
          const double omega_dt = value < grid_size ? grid[value] : 0.5 * random.LogUniform(0.0, std::log10(2000.0));
          State s;
          s.units = units;
          s.thermal_speed = 0.0;
          s.polarization = true;
          s.theta = 0.5;
          s.v_par = 0.0;
          s.mu = 0.0;
          double absB;
          if (units == kNorm) {
            s.q = sign;
            s.m = random.LogUniform(-3.3, 0.0);
            absB = random.LogUniform(-1.0, 1.0);
          } else {
            s.q = sign * kElementaryCharge;
            s.m = random.Uniform() < 0.5 ? kElectronMass : kProtonMass;
            absB = random.LogUniform(-9.0, -4.0);
          }
          double b[3];
          RandomUnit(random, b);
          for (int k = 0; k < 3; ++k) s.B[k] = absB * b[k];
          for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) s.gradB[i][j] = 0.0;
          s.dt = omega_dt * s.m / (std::fabs(s.q) * absB);
          double En[3];
          RandomUnit(random, En);
          for (int k = 0; k < 3; ++k) s.En[k] = absB * 1.0e-2 * En[k];
          std::ostringstream label_stream;
          label_stream << UnitName(units) << " q " << (sign > 0 ? "+" : "-") << " Omega dt "
                       << omega_dt << " direction " << direction;
          const std::string label = label_stream.str();

          GC::cResponse r;
          RequireSuccess(Respond(s, r), label);
          double alpha[9], k_d;
          EcsimAlpha(s.B, s.q, s.m, s.dt, alpha, k_d);

          LD absB_l, bl[3], gA[3], curlb[3];
          OracleGeometry(s.B, s.gradB, absB_l, bl, gA, curlb);
          const LD k = k_d;
          const LD beta = k * absB_l;  // signed: q dt |B| / (2m)
          // [b]x v = b x v:  ([b]x)_ij = -eps_ijk b_k.
          const LD bx[3][3] = {{0.0L, -bl[2], bl[1]}, {bl[2], 0.0L, -bl[0]}, {-bl[1], bl[0], 0.0L}};

          // Transcription self-check: alpha (I + beta [b]x) = I (implicit midpoint inverse).
          for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) {
              LD product = 0.0L;
              for (int l = 0; l < 3; ++l)
                product += static_cast<LD>(alpha[3 * i + l]) * ((l == j ? 1.0L : 0.0L) + beta * bx[l][j]);
              CheckNear(label + " " + Index("alpha(I+beta[b]x)", i, j), product,
                        i == j ? 1.0L : 0.0L, 3.0L * (1.0L + std::fabs(beta)), worst_inverse);
            }

          LD max_kalpha = 0.0L, max_A = 0.0L, max_difference = 0.0L;
          for (int i = 0; i < 9; ++i) {
            max_kalpha = std::max(max_kalpha, std::fabs(k * alpha[i]));
            max_A = std::max(max_A, std::fabs(static_cast<LD>(r.A[i / 3][i % 3])));
          }
          const LD S = max_kalpha + max_A;
          for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) {
              const LD projector = (i == j ? 1.0L : 0.0L) - bl[i] * bl[j];
              const LD remainder = -projector / (absB_l * beta * (1.0L + beta * beta)) +
                                   bx[i][j] / (absB_l * (1.0L + beta * beta));
              const LD difference = k * alpha[3 * i + j] - static_cast<LD>(r.A[i][j]);
              max_difference = std::max(max_difference, std::fabs(difference));
              CheckNear(label + " " + Index("(q dt/2m)alpha - A", i, j), difference, remainder, S,
                        worst);
            }
          if (value == grid_size - 1) {  // Omega dt = 1e3: informational decay constant
            const double decay = static_cast<double>(max_difference / max_A) * omega_dt * omega_dt * omega_dt;
            decay_min = std::min(decay_min, decay);
            decay_max = std::max(decay_max, decay);
          }
          ++evaluated;
        }
  AMPS_EXPECT_EQ(evaluated, 2 * 2 * (grid_size + random_values) * directions);
  Metric(id, "max_remainder_error_over_S", worst, kLimit);
  Metric(id, "max_alpha_inverse_error_over_scale", worst_inverse, kLimit);
  std::printf("METRIC %s max|kalpha-A|/max|A|*(Omega dt)^3 at Omega dt=1e3: min=%.4f max=%.4f (informational)\n",
              id, decay_min, decay_max);
}

// ---------------------------------------------------------------------------
// 4. Geometry for analytic fields against hand-derived derivatives and
//    complex-step derivatives of |B(x)| and b(x); vacuum b.curl b = 0.
// ---------------------------------------------------------------------------
namespace {

enum FieldKind { kToroidal = 0, kSlab = 1, kHelical = 2, kDipole = 3 };
const char* FieldName(int kind) {
  switch (kind) {
    case kToroidal: return "toroidal B0 R0 phi/r";
    case kSlab: return "slab B0(1+x/L) z";
    case kHelical: return "helical (B1 sin kz, B1 cos kz, Bg)";
    case kDipole: return "dipole";
  }
  return "unknown";
}

struct FieldParams {
  int kind;
  LD B0, L, B1, Bg, kz, M[3];
};

// B(x) for real or complex coordinates (complex-step differentiation).
template <class T>
void FieldValue(const FieldParams& p, const T x[3], T B[3]) {
  switch (p.kind) {
    case kToroidal: {  // B = B0 R0 phi_hat / r,  r^2 = x^2 + y^2,  R0 = L
      const T scale = (p.B0 * p.L) / (x[0] * x[0] + x[1] * x[1]);
      B[0] = -x[1] * scale; B[1] = x[0] * scale; B[2] = T(0.0L);
      return;
    }
    case kSlab:
      B[0] = T(0.0L); B[1] = T(0.0L); B[2] = p.B0 * (T(1.0L) + x[0] / p.L);
      return;
    case kHelical:
      B[0] = p.B1 * std::sin(p.kz * x[2]); B[1] = p.B1 * std::cos(p.kz * x[2]); B[2] = T(p.Bg);
      return;
    case kDipole: {  // B = B0 L^3 (3 (M.x) x / r^5 - M / r^3),  |M| = 1
      using std::sqrt;
      const T r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
      const T r = sqrt(r2);
      const T r3 = r2 * r, r5 = r3 * r2;
      const T Mx = p.M[0] * x[0] + p.M[1] * x[1] + p.M[2] * x[2];
      const LD C = p.B0 * p.L * p.L * p.L;
      for (int j = 0; j < 3; ++j) B[j] = C * (T(3.0L) * Mx * x[j] / r5 - p.M[j] / r3);
      return;
    }
  }
}

// Hand-derived gradB[i][j] = d_i B_j.
void FieldGradient(const FieldParams& p, const LD x[3], LD g[3][3]) {
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) g[i][j] = 0.0L;
  switch (p.kind) {
    case kToroidal: {
      const LD C = p.B0 * p.L, r2 = x[0] * x[0] + x[1] * x[1], r4 = r2 * r2;
      g[0][0] = 2.0L * C * x[0] * x[1] / r4;
      g[0][1] = C * (x[1] * x[1] - x[0] * x[0]) / r4;
      g[1][0] = C * (x[1] * x[1] - x[0] * x[0]) / r4;
      g[1][1] = -2.0L * C * x[0] * x[1] / r4;
      return;
    }
    case kSlab:
      g[0][2] = p.B0 / p.L;
      return;
    case kHelical:
      g[2][0] = p.B1 * p.kz * std::cos(p.kz * x[2]);
      g[2][1] = -p.B1 * p.kz * std::sin(p.kz * x[2]);
      return;
    case kDipole: {
      const LD C = p.B0 * p.L * p.L * p.L;
      const LD r2 = Dot(x, x), r = std::sqrt(r2), r5 = r2 * r2 * r, r7 = r5 * r2;
      const LD Mx = Dot(p.M, x);
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
          g[i][j] = C * (3.0L * p.M[i] * x[j] / r5 + (i == j ? 3.0L * Mx / r5 : 0.0L) -
                         15.0L * Mx * x[i] * x[j] / r7 + 3.0L * p.M[j] * x[i] / r5);
      return;
    }
  }
}

// Hand-derived |B|, b, grad|B| and curl b.
void FieldGeometry(const FieldParams& p, const LD x[3], LD& absB, LD b[3], LD gA[3], LD curlb[3]) {
  switch (p.kind) {
    case kToroidal: {
      const LD C = p.B0 * p.L, r = std::sqrt(x[0] * x[0] + x[1] * x[1]), r3 = r * r * r;
      absB = C / r;
      b[0] = -x[1] / r; b[1] = x[0] / r; b[2] = 0.0L;
      gA[0] = -C * x[0] / r3; gA[1] = -C * x[1] / r3; gA[2] = 0.0L;
      curlb[0] = 0.0L; curlb[1] = 0.0L; curlb[2] = 1.0L / r;  // curl phi_hat = z/r
      return;
    }
    case kSlab:
      absB = p.B0 * (1.0L + x[0] / p.L);
      b[0] = 0.0L; b[1] = 0.0L; b[2] = 1.0L;
      gA[0] = p.B0 / p.L; gA[1] = 0.0L; gA[2] = 0.0L;
      curlb[0] = curlb[1] = curlb[2] = 0.0L;
      return;
    case kHelical: {
      absB = std::sqrt(p.B1 * p.B1 + p.Bg * p.Bg);
      const LD s = std::sin(p.kz * x[2]), c = std::cos(p.kz * x[2]);
      b[0] = p.B1 * s / absB; b[1] = p.B1 * c / absB; b[2] = p.Bg / absB;
      gA[0] = gA[1] = gA[2] = 0.0L;
      // |B| uniform: curl b = curl B/|B| = k B1 (sin kz, cos kz, 0)/|B|.
      curlb[0] = p.kz * p.B1 * s / absB; curlb[1] = p.kz * p.B1 * c / absB; curlb[2] = 0.0L;
      return;
    }
    case kDipole: {
      const LD C = p.B0 * p.L * p.L * p.L;
      const LD r2 = Dot(x, x), r6 = r2 * r2 * r2, r8 = r6 * r2, r10 = r8 * r2;
      const LD Mx = Dot(p.M, x);
      // |B|^2 = C^2 (3 (M.x)^2 / r^8 + 1 / r^6)
      absB = C * std::sqrt(3.0L * Mx * Mx / r8 + 1.0L / r6);
      LD B[3];
      FieldValue(p, x, B);
      for (int k = 0; k < 3; ++k) b[k] = B[k] / absB;
      // grad|B| = grad|B|^2 / (2|B|)
      for (int k = 0; k < 3; ++k)
        gA[k] = C * C * (6.0L * Mx * p.M[k] / r8 - 24.0L * Mx * Mx * x[k] / r10 - 6.0L * x[k] / r8) /
                (2.0L * absB);
      // curl B = 0: curl b = b x grad|B| / |B|
      Cross(b, gA, curlb);
      for (int k = 0; k < 3; ++k) curlb[k] /= absB;
      return;
    }
  }
}

// Complex-step derivatives: d_i f = Im f(x + i h e_i)/h (no subtraction, so
// no cancellation; truncation O(h^2) is negligible at h = 1e-40 L).
void ComplexStep(const FieldParams& p, const LD x[3], LD dB[3][3], LD dAbs[3], LD curlb[3]) {
  typedef std::complex<LD> C;
  const LD h = 1.0e-40L * p.L;
  LD db[3][3];
  for (int i = 0; i < 3; ++i) {
    C xc[3] = {C(x[0]), C(x[1]), C(x[2])};
    xc[i] += C(0.0L, h);
    C Bc[3];
    FieldValue(p, xc, Bc);
    const C absc = std::sqrt(Bc[0] * Bc[0] + Bc[1] * Bc[1] + Bc[2] * Bc[2]);  // analytic, no conj
    dAbs[i] = std::imag(absc) / h;
    for (int j = 0; j < 3; ++j) {
      dB[i][j] = std::imag(Bc[j]) / h;
      db[i][j] = std::imag(Bc[j] / absc) / h;
    }
  }
  curlb[0] = db[1][2] - db[2][1];
  curlb[1] = db[2][0] - db[0][2];
  curlb[2] = db[0][1] - db[1][0];
}

}  // namespace

AMPS_TEST_CASE("GYRO-IMPLICIT-GEOMETRY-ANALYTIC-001",
               "grad(abs B), curl b, B* and B*par for toroidal 1/r, linear slab, helical and dipole fields equal analytic and complex-step derivatives; b.curl b = 0 in vacuum") {
  const char* id = "GYRO-IMPLICIT-GEOMETRY-ANALYTIC-001";
  const int points = 250;
  Random random(UINT64_C(20261127104));
  double worst_fixture = 0.0, worst_abs = 0.0, worst_b = 0.0, worst_grad = 0.0,
         worst_curl = 0.0, worst_curl_cs = 0.0, worst_grad_cs = 0.0, worst_bstar = 0.0,
         worst_vacuum = 0.0, worst_twist = 0.0;
  for (int kind = 0; kind < 4; ++kind)
    for (int units = 0; units < 2; ++units)
      for (int point = 0; point < points; ++point) {
        FieldParams p;
        p.kind = kind;
        double q, m;
        const double sign = point % 2 == 0 ? 1.0 : -1.0;
        if (units == kNorm) {
          p.B0 = random.LogUniform(-1.0, 1.0);
          p.L = random.LogUniform(0.0, 2.0);
          q = sign;
          m = random.LogUniform(-3.3, 0.0);
        } else {
          p.B0 = random.LogUniform(-9.0, -4.0);
          p.L = random.LogUniform(5.0, 7.0);
          q = sign * kElementaryCharge;
          m = random.Uniform() < 0.5 ? kElectronMass : kProtonMass;
        }
        p.B1 = p.B0 * random.LogUniform(-0.5, 0.3);
        p.Bg = p.B0 * random.Uniform(-2.0, 2.0);
        p.kz = random.Sign() * random.LogUniform(-0.5, 0.5) / p.L;
        double M[3];
        RandomUnit(random, M);
        for (int k = 0; k < 3; ++k) p.M[k] = M[k];
        double xd[3];
        switch (kind) {
          case kToroidal: {
            const double r = p.L * random.LogUniform(-0.7, 0.7);
            const double phi = 2.0 * 3.14159265358979323846 * random.Uniform();
            xd[0] = r * std::cos(phi); xd[1] = r * std::sin(phi);
            xd[2] = static_cast<double>(p.L) * random.Uniform(-1.0, 1.0);
            break;
          }
          case kSlab:
            xd[0] = static_cast<double>(p.L) * random.Uniform(-0.5, 2.0);
            xd[1] = static_cast<double>(p.L) * random.Uniform(-1.0, 1.0);
            xd[2] = static_cast<double>(p.L) * random.Uniform(-1.0, 1.0);
            break;
          case kHelical:
            for (int k = 0; k < 3; ++k) xd[k] = static_cast<double>(p.L) * random.Uniform(-1.0, 1.0);
            break;
          default: {
            double u[3];
            RandomUnit(random, u);
            const double r = p.L * random.LogUniform(-0.3, 0.7);
            for (int k = 0; k < 3; ++k) xd[k] = r * u[k];
          }
        }
        const LD x[3] = {xd[0], xd[1], xd[2]};
        std::ostringstream label_stream;
        label_stream << FieldName(kind) << " " << UnitName(units) << " point " << point;
        const std::string label = label_stream.str();

        LD Bl[3], gl[3][3];
        FieldValue(p, x, Bl);
        FieldGradient(p, x, gl);
        double B[3], gradB[3][3];
        for (int i = 0; i < 3; ++i) {
          B[i] = static_cast<double>(Bl[i]);
          for (int j = 0; j < 3; ++j) gradB[i][j] = static_cast<double>(gl[i][j]);
        }
        LD absB, b[3], gA[3], curlb[3], dB[3][3], dAbs[3], curl_cs[3];
        FieldGeometry(p, x, absB, b, gA, curlb);
        ComplexStep(p, x, dB, dAbs, curl_cs);
        const LD G = MaxAbs33(gradB);
        // Fixture self-check: hand-derived gradB equals the complex-step gradB.
        for (int i = 0; i < 3; ++i)
          for (int j = 0; j < 3; ++j)
            CheckNear(label + " fixture " + Index("gradB", i, j), gl[i][j], dB[i][j], G,
                      worst_fixture);

        GC::cLocalGeometry geo;
        RequireSuccess(GC::ComputeLocalGeometry(B, gradB, geo), label);
        CheckNear(label + " |B|", geo.absB, absB, absB, worst_abs);
        for (int k = 0; k < 3; ++k) {
          CheckNear(label + " " + Index("b", k), geo.b[k], b[k], 1.0L, worst_b);
          CheckNear(label + " " + Index("grad|B|", k), geo.grad_absB[k], gA[k], 3.0L * G, worst_grad);
          CheckNear(label + " complex-step " + Index("grad|B|", k), geo.grad_absB[k], dAbs[k],
                    3.0L * G, worst_grad_cs);
          CheckNear(label + " " + Index("curl b", k), geo.curl_b[k], curlb[k], 6.0L * G / absB,
                    worst_curl);
          CheckNear(label + " complex-step " + Index("curl b", k), geo.curl_b[k], curl_cs[k],
                    6.0L * G / absB, worst_curl_cs);
        }

        // B* and B*par: c = m v/q with |c| 6G/|B| <= |B|/2 so that B*par >= |B|/2.
        const LD c_target = static_cast<LD>(random.Sign() * random.Uniform(0.0, 0.5)) * absB * absB /
                            (6.0L * G > 0.0L ? 6.0L * G : 1.0L);
        const double v_par = static_cast<double>(c_target * q / m);
        const LD c = static_cast<LD>(m) * v_par / q;
        const double En[3] = {0.0, 0.0, 0.0};
        GC::cResponse r;
        RequireSuccess(GC::ComputeImplicitResponse(B, gradB, v_par, 0.0, q, m, 1.0e-3 * m / (std::fabs(q) * static_cast<double>(absB)),
                                                   0.5, En, false, r), label + " response");
        const LD S_star = absB + std::fabs(c) * 6.0L * G / absB;
        const LD bdotcurl = Dot(b, curlb);
        CheckNear(label + " B*par", r.Bstar_par, absB + c * bdotcurl, S_star, worst_bstar);
        CheckNear(label + " B*par (complex-step curl b)", r.Bstar_par, absB + c * Dot(b, curl_cs),
                  S_star, worst_bstar);
        for (int k = 0; k < 3; ++k)
          CheckNear(label + " " + Index("B*", k), r.Bstar[k], Bl[k] + c * curlb[k], S_star,
                    worst_bstar);
        const LD kernel_b[3] = {geo.b[0], geo.b[1], geo.b[2]};
        const LD kernel_curl[3] = {geo.curl_b[0], geo.curl_b[1], geo.curl_b[2]};
        if (kind == kToroidal || kind == kDipole) {
          // Vacuum (curl B = 0): b.curl b = 0, hence B*par = |B| for every v_par.
          CheckNear(label + " vacuum b.curl b", Dot(kernel_b, kernel_curl), 0.0L, 6.0L * G / absB,
                    worst_vacuum);
          CheckNear(label + " vacuum B*par = |B|", r.Bstar_par, geo.absB, S_star, worst_vacuum);
        }
        if (kind == kHelical) {
          // Twist b.curl b = k B1^2/|B|^2 (nonzero): the parallel-current term of B*par.
          CheckNear(label + " helical b.curl b", Dot(kernel_b, kernel_curl),
                    p.kz * p.B1 * p.B1 / (absB * absB), 6.0L * G / absB, worst_twist);
        }
      }
  Metric(id, "max_fixture_gradB_error_over_G", worst_fixture, kLimit);
  Metric(id, "max_absB_error_over_absB", worst_abs, kLimit);
  Metric(id, "max_b_error", worst_b, kLimit);
  Metric(id, "max_grad_absB_error_over_3G", worst_grad, kLimit);
  Metric(id, "max_grad_absB_complex_step_error_over_3G", worst_grad_cs, kLimit);
  Metric(id, "max_curl_b_error_over_6G_per_B", worst_curl, kLimit);
  Metric(id, "max_curl_b_complex_step_error_over_6G_per_B", worst_curl_cs, kLimit);
  Metric(id, "max_Bstar_error_over_S_star", worst_bstar, kLimit);
  Metric(id, "max_vacuum_error", worst_vacuum, kLimit);
  Metric(id, "max_helical_twist_error", worst_twist, kLimit);
}

// ---------------------------------------------------------------------------
// 5. Uniform-B limit: V_bar = v_bar b + E x b/|B| + v_pol,
//    v_pol = (m/(q|B|^2 theta dt))(I - bb)(E - E^n).
// ---------------------------------------------------------------------------
AMPS_TEST_CASE("GYRO-IMPLICIT-UNIFORM-LIMIT-001",
               "uniform B gives A=(q dt/2m)bb+X_b/B+P, V_bar=v_bar b+E x b/B+v_pol and v_pol=(m/(q B^2 theta dt))(I-bb)(E-E^n), B = abs(B)") {
  const char* id = "GYRO-IMPLICIT-UNIFORM-LIMIT-001";
  const int samples = 1000;
  Random random(UINT64_C(20261127105));
  double worst_A = 0.0, worst_a = 0.0, worst_V = 0.0, worst_vbar = 0.0, worst_pol = 0.0,
         worst_star = 0.0;
  int exact_checks = 0;
  for (int sample = 0; sample < samples; ++sample) {
    State s = RandomState(random, SampleUnits(sample), SampleSign(sample), true);
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) s.gradB[i][j] = 0.0;
    // Exercise backward Euler with finite E^n != E, as well as intermediate
    // theta values. The reference uses the formula for v_pol above.
    s.theta = sample % 3 == 0 ? 0.5 : (sample % 3 == 1 ? 1.0 : random.Uniform(0.5, 1.0));
    if (sample % 5 == 0) s.mu = 0.0;
    double E[3];
    RandomElectricField(random, s, E);
    const LD El[3] = {E[0], E[1], E[2]}, Enl[3] = {s.En[0], s.En[1], s.En[2]};
    const std::string label = SampleLabel(sample, s);
    GC::cResponse on, off, mu0;
    RequireSuccess(Respond(s, on), label);
    State s_off = s;
    s_off.polarization = false;
    RequireSuccess(Respond(s_off, off), label + " polarization off");
    State s_mu0 = s;
    s_mu0.mu = 0.0;
    RequireSuccess(Respond(s_mu0, mu0), label + " mu = 0");

    LD absB, b[3], gA[3], curlb[3];
    OracleGeometry(s.B, s.gradB, absB, b, gA, curlb);
    const LD k = static_cast<LD>(s.dt) * s.q / (2.0L * s.m);
    const LD cp = static_cast<LD>(s.m) / (static_cast<LD>(s.q) * absB * absB * s.theta * s.dt);
    const LD Xb[3][3] = {{0.0L, b[2], -b[1]}, {-b[2], 0.0L, b[0]}, {b[1], -b[0], 0.0L}};
    const LD S_A = std::fabs(k) + 1.0L / absB + std::fabs(cp);

    // p_hat = v_par^n exactly and mu has no effect (mu enters only through
    // products with grad|B| = 0); B* = B, B*par = |B|.
    Require(on.p_hat == s.v_par, label + ": p_hat differs from v_par^n with grad B = 0");
    Require(on.Bstar_par > 0.0, label + ": B*par not positive");
    for (int i = 0; i < 3; ++i) {
      Require(on.Bstar[i] == s.B[i], label + ": B* differs from B with grad B = 0");
      Require(on.a[i] == mu0.a[i] && on.V_hat[i] == mu0.V_hat[i] && on.p_hat == mu0.p_hat,
              label + ": mu changed the response with grad B = 0");
      for (int j = 0; j < 3; ++j)
        Require(on.A[i][j] == mu0.A[i][j], label + ": mu changed A with grad B = 0");
      ++exact_checks;
    }
    CheckNear(label + " B*par", on.Bstar_par, absB, absB, worst_star);

    LD PEn[3] = {0.0L, 0.0L, 0.0L};
    for (int i = 0; i < 3; ++i) {
      CheckNear(label + " " + Index("a", i), on.a[i], k * b[i], std::fabs(k), worst_a);
      for (int j = 0; j < 3; ++j) {
        const LD projector = (i == j ? 1.0L : 0.0L) - b[i] * b[j];
        PEn[i] += cp * projector * Enl[j];
        const LD base = k * b[i] * b[j] + Xb[i][j] / absB;
        CheckNear(label + " " + Index("A", i, j), on.A[i][j], base + cp * projector, S_A, worst_A);
        CheckNear(label + " no-polarization " + Index("A", i, j), off.A[i][j], base, S_A, worst_A);
        CheckNear(label + " " + Index("A_on - A_off", i, j),
                  static_cast<LD>(on.A[i][j]) - off.A[i][j], cp * projector, S_A, worst_pol);
      }
    }

    double vbar_on, V_on[3], vbar_off, V_off[3];
    GC::Evaluate(on, E, vbar_on, V_on);
    GC::Evaluate(off, E, vbar_off, V_off);
    const LD vbar = static_cast<LD>(s.v_par) + k * Dot(b, El);
    LD Exb[3], vpol[3];
    Cross(El, b, Exb);
    const LD d[3] = {El[0] - Enl[0], El[1] - Enl[1], El[2] - Enl[2]};
    const LD bd = Dot(b, d);
    for (int i = 0; i < 3; ++i) vpol[i] = cp * (d[i] - b[i] * bd);
    const LD S_vbar = std::fabs(static_cast<LD>(s.v_par)) + 3.0L * std::fabs(k) * MaxAbs3(El);
    const LD S_V = S_vbar + 2.0L * MaxAbs3(El) / absB +
                   3.0L * std::fabs(cp) * (MaxAbs3(El) + MaxAbs3(Enl));
    const LD S_Vhat = std::fabs(static_cast<LD>(s.v_par)) + 3.0L * std::fabs(cp) * MaxAbs3(Enl);
    CheckNear(label + " v_par_bar", vbar_on, vbar, S_vbar, worst_vbar);
    CheckNear(label + " v_par_bar (polarization off)", vbar_off, vbar, S_vbar, worst_vbar);
    for (int i = 0; i < 3; ++i) {
      CheckNear(label + " " + Index("V_bar", i), V_on[i], vbar * b[i] + Exb[i] / absB + vpol[i], S_V,
                worst_V);
      CheckNear(label + " no-polarization " + Index("V_bar", i), V_off[i], vbar * b[i] + Exb[i] / absB,
                S_V, worst_V);
      CheckNear(label + " " + Index("v_pol = V_on - V_off", i), static_cast<LD>(V_on[i]) - V_off[i],
                vpol[i], S_V, worst_pol);
      CheckNear(label + " " + Index("V_hat_on - V_hat_off", i),
                static_cast<LD>(on.V_hat[i]) - off.V_hat[i], -PEn[i], S_Vhat, worst_pol);
    }
  }
  AMPS_EXPECT_EQ(exact_checks, 3 * samples);
  Metric(id, "max_A_error_over_S_A", worst_A, kLimit);
  Metric(id, "max_a_error_over_k", worst_a, kLimit);
  Metric(id, "max_vbar_error_over_S", worst_vbar, kLimit);
  Metric(id, "max_V_error_over_S_V", worst_V, kLimit);
  Metric(id, "max_polarization_error_over_S", worst_pol, kLimit);
  Metric(id, "max_Bstar_par_error_over_absB", worst_star, kLimit);
}

// ---------------------------------------------------------------------------
// 6. Typed rejection.  Expected statuses come from PHASE1_DESIGN.md section 3,
//    the kernel's Status documentation and the K1 work-package contract.
// ---------------------------------------------------------------------------
namespace {

// Collects every status mismatch of a case before failing, so one report
// lists all misclassified inputs.
class StatusLedger {
 public:
  void Expect(Status observed, std::initializer_list<Status> allowed, const std::string& what) {
    ++checked_;
    for (Status value : allowed)
      if (observed == value) return;
    std::string expected;
    for (Status value : allowed) expected += (expected.empty() ? "" : " or ") + std::string(StatusName(value));
    failures_.push_back(what + ": got " + StatusName(observed) + ", expected " + expected);
  }
  void Fail(const std::string& what) {
    ++checked_;
    failures_.push_back(what);
  }
  void Finish(const char* id) const {
    std::printf("METRIC %s status_checks=%d mismatches=%d\n", id, checked_,
                static_cast<int>(failures_.size()));
    for (const std::string& failure : failures_) std::printf("MISMATCH %s %s\n", id, failure.c_str());
    if (!failures_.empty()) {
      std::ostringstream out;
      out << failures_.size() << " of " << checked_ << " status checks mismatched; first: "
          << failures_.front();
      throw AMPS::Test::Failure(out.str());
    }
  }
  int Checked() const { return checked_; }

 private:
  int checked_ = 0;
  std::vector<std::string> failures_;
};

// A valid reference marker (NORM-like) used by the rejection cases.
struct BaseInputs {
  double B[3] = {0.3, -0.2, 1.0};
  double gradB[3][3] = {{0.01, 0.02, -0.03}, {0.015, -0.02, 0.01}, {0.005, -0.01, 0.01}};
  double v_par = 0.05, mu = 2.0e-3, q = -1.0, m = 1.0 / 1836.0, dt = 0.1, theta = 0.5;
  double En[3] = {1.0e-3, -2.0e-3, 5.0e-4};
  Status Respond(bool polarization, GC::cResponse& r, const double* En_override = nullptr,
                 bool null_En = false) const {
    return GC::ComputeImplicitResponse(B, gradB, v_par, mu, q, m, dt, theta,
                                       null_En ? nullptr : (En_override ? En_override : En),
                                       polarization, r);
  }
};

bool ResponseFinite(const GC::cResponse& r) {
  bool finite = std::isfinite(r.p_hat) && std::isfinite(r.Bstar_par) &&
                std::isfinite(r.geo.absB);
  for (int i = 0; i < 3; ++i) {
    finite = finite && std::isfinite(r.a[i]) && std::isfinite(r.V_hat[i]) &&
             std::isfinite(r.Bstar[i]) && std::isfinite(r.geo.b[i]) &&
             std::isfinite(r.geo.grad_absB[i]) && std::isfinite(r.geo.curl_b[i]);
    for (int j = 0; j < 3; ++j) finite = finite && std::isfinite(r.A[i][j]);
  }
  return finite;
}

bool GeometryFinite(const GC::cLocalGeometry& g) {
  bool finite = std::isfinite(g.absB);
  for (int i = 0; i < 3; ++i)
    finite = finite && std::isfinite(g.b[i]) && std::isfinite(g.grad_absB[i]) &&
             std::isfinite(g.curl_b[i]);
  return finite;
}

}  // namespace

AMPS_TEST_CASE("GYRO-IMPLICIT-REJECT-FIELD-001",
               "zero B returns ZeroMagneticField and B*par <= 0 (exact zero, negative, random helical states) returns NonPositiveBstarPar") {
  const char* id = "GYRO-IMPLICIT-REJECT-FIELD-001";
  StatusLedger ledger;
  const BaseInputs base;
  GC::cResponse r;
  GC::cLocalGeometry geo;

  // |B| = 0 with every signed-zero combination, zero and nonzero gradB.
  for (int pattern = 0; pattern < 8; ++pattern) {
    const double B[3] = {(pattern & 1) ? -0.0 : 0.0, (pattern & 2) ? -0.0 : 0.0,
                         (pattern & 4) ? -0.0 : 0.0};
    for (int gradient = 0; gradient < 2; ++gradient) {
      double gradB[3][3];
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) gradB[i][j] = gradient ? base.gradB[i][j] : 0.0;
      const std::string what = "B = signed zero pattern " + std::to_string(pattern) +
                               (gradient ? " gradB nonzero" : " gradB zero");
      ledger.Expect(GC::ComputeLocalGeometry(B, gradB, geo), {Status::ZeroMagneticField},
                    "ComputeLocalGeometry " + what);
      for (int polarization = 0; polarization < 2; ++polarization)
        ledger.Expect(GC::ComputeImplicitResponse(B, gradB, base.v_par, base.mu, base.q, base.m,
                                                  base.dt, base.theta, base.En, polarization != 0, r),
                      {Status::ZeroMagneticField},
                      "ComputeImplicitResponse " + what + (polarization ? " pol on" : " pol off"));
    }
  }

  // Dyadic helical state: B = (0,1,0), d_z B_x = 1 gives b = y, curl b = y
  // exactly, so B*par = 1 + (m v/q) is exact: zero, negative and positive.
  {
    const double B[3] = {0.0, 1.0, 0.0};
    const double gradB[3][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}};
    struct Probe { double q, m, v; Status expected; const char* what; };
    const Probe probes[] = {
        {-1.0, 1.0, 1.0, Status::NonPositiveBstarPar, "B*par = 0 exactly (q<0)"},
        {1.0, 1.0, -1.0, Status::NonPositiveBstarPar, "B*par = 0 exactly (q>0)"},
        {-1.0, 1.0, 2.0, Status::NonPositiveBstarPar, "B*par = -1 (q<0)"},
        {1.0, 2.0, -1.0, Status::NonPositiveBstarPar, "B*par = -1 (q>0)"},
        {-1.0, 1.0, 0.5, Status::Success, "B*par = 1/2 positive control"},
        {1.0, 1.0, 0.5, Status::Success, "B*par = 3/2 positive control"},
    };
    for (const Probe& probe : probes)
      for (int polarization = 0; polarization < 2; ++polarization) {
        const Status status = GC::ComputeImplicitResponse(B, gradB, probe.v, 0.0, probe.q, probe.m,
                                                          0.1, 0.5, base.En, polarization != 0, r);
        ledger.Expect(status, {probe.expected},
                      std::string(probe.what) + (polarization ? " pol on" : " pol off"));
        if (status == Status::Success && !(r.Bstar_par == 1.0 + probe.m * probe.v / probe.q))
          ledger.Fail(std::string(probe.what) + ": B*par not exact");
      }
  }

  // Random helical states with (m v/q) b.curl b = -lambda |B|: lambda > 1
  // must be rejected, lambda = 1/2 accepted.
  Random random(UINT64_C(20261127106));
  const double lambdas[] = {1.0 + 1.0e-6, 1.5, 10.0, 1.0e6, 0.5};
  for (int sample = 0; sample < 400; ++sample) {
    const int units = SampleUnits(sample);
    const double sign = SampleSign(sample);
    FieldParams p;
    p.kind = kHelical;
    double q, m;
    if (units == kNorm) {
      p.B0 = random.LogUniform(-1.0, 1.0); p.L = random.LogUniform(0.0, 2.0);
      q = sign; m = random.LogUniform(-3.3, 0.0);
    } else {
      p.B0 = random.LogUniform(-9.0, -4.0); p.L = random.LogUniform(5.0, 7.0);
      q = sign * kElementaryCharge; m = random.Uniform() < 0.5 ? kElectronMass : kProtonMass;
    }
    p.B1 = p.B0 * random.LogUniform(-0.5, 0.3);
    p.Bg = p.B0 * random.Uniform(-2.0, 2.0);
    p.kz = random.Sign() * random.LogUniform(-0.5, 0.5) / p.L;
    for (int k = 0; k < 3; ++k) p.M[k] = 0.0L;
    const LD x[3] = {0.0L, 0.0L, static_cast<LD>(p.L) * random.Uniform(-1.0, 1.0)};
    LD Bl[3], gl[3][3], absB, b[3], gA[3], curlb[3];
    FieldValue(p, x, Bl);
    FieldGradient(p, x, gl);
    FieldGeometry(p, x, absB, b, gA, curlb);
    double B[3], gradB[3][3];
    for (int i = 0; i < 3; ++i) {
      B[i] = static_cast<double>(Bl[i]);
      for (int j = 0; j < 3; ++j) gradB[i][j] = static_cast<double>(gl[i][j]);
    }
    const LD twist = Dot(b, curlb);  // k B1^2/|B|^2
    const double lambda = lambdas[sample % 5];
    const double v = static_cast<double>(-lambda * absB * q / (m * twist));
    const Status status = GC::ComputeImplicitResponse(B, gradB, v, 0.0, q, m,
                                                      1.0e-3 * m / (std::fabs(q) * static_cast<double>(absB)),
                                                      0.5, base.En, SamplePolarization(sample), r);
    ledger.Expect(status, {lambda > 1.0 ? Status::NonPositiveBstarPar : Status::Success},
                  "helical sample " + std::to_string(sample) + " lambda " + Num(lambda));
  }
  ledger.Finish(id);
  AMPS_EXPECT_EQ(ledger.Checked(), 8 * 2 * 3 + 6 * 2 + 400);
}

AMPS_TEST_CASE("GYRO-IMPLICIT-REJECT-ARGUMENT-001",
               "invalid local response arguments return InvalidArgument and finite theta>0 uses the supplied E^n with polarization") {
  const char* id = "GYRO-IMPLICIT-REJECT-ARGUMENT-001";
  StatusLedger ledger;
  const BaseInputs base;
  GC::cResponse r;
  GC::cLocalGeometry geo;
  const double tiny = std::numeric_limits<double>::denorm_min();

  ledger.Expect(GC::ComputeLocalGeometry(nullptr, base.gradB, geo), {Status::InvalidArgument},
                "ComputeLocalGeometry null B");
  ledger.Expect(GC::ComputeLocalGeometry(base.B, nullptr, geo), {Status::InvalidArgument},
                "ComputeLocalGeometry null gradB");
  for (int polarization = 0; polarization < 2; ++polarization) {
    const bool pol = polarization != 0;
    const std::string suffix = pol ? " (pol on)" : " (pol off)";
    ledger.Expect(GC::ComputeImplicitResponse(nullptr, base.gradB, base.v_par, base.mu, base.q, base.m,
                                              base.dt, base.theta, base.En, pol, r),
                  {Status::InvalidArgument}, "null B" + suffix);
    ledger.Expect(GC::ComputeImplicitResponse(base.B, nullptr, base.v_par, base.mu, base.q, base.m,
                                              base.dt, base.theta, base.En, pol, r),
                  {Status::InvalidArgument}, "null gradB" + suffix);
    for (double dt : {0.0, -0.0, -tiny, -1.0}) {
      BaseInputs in = base; in.dt = dt;
      ledger.Expect(in.Respond(pol, r), {Status::InvalidArgument}, "dt " + Num(dt) + suffix);
    }
    for (double theta : {0.0, -0.0, -tiny, -0.5}) {
      BaseInputs in = base; in.theta = theta;
      ledger.Expect(in.Respond(pol, r), {Status::InvalidArgument}, "theta " + Num(theta) + suffix);
    }
    for (double m : {0.0, -0.0, -tiny, -1.0}) {
      BaseInputs in = base; in.m = m;
      ledger.Expect(in.Respond(pol, r), {Status::InvalidArgument}, "m " + Num(m) + suffix);
    }
    for (double q : {0.0, -0.0}) {
      BaseInputs in = base; in.q = q;
      ledger.Expect(in.Respond(pol, r), {Status::InvalidArgument}, "q " + Num(q) + suffix);
    }
    for (double mu : {-tiny, -1.0}) {
      BaseInputs in = base; in.mu = mu;
      ledger.Expect(in.Respond(pol, r), {Status::InvalidArgument}, "mu " + Num(mu) + suffix);
    }
    // The local response has no upper theta limit. Only theta=1 in this list
    // is supported by the full ECSIM step.
    for (double theta : {0.25, 1.0, std::nextafter(1.0, 2.0), 2.0}) {
      BaseInputs in = base; in.theta = theta;
      ledger.Expect(in.Respond(pol, r), {Status::Success},
                    "theta " + Num(theta) + suffix);
    }
    // E^n is required only with polarization.
    ledger.Expect(base.Respond(pol, r, nullptr, true),
                  {pol ? Status::InvalidArgument : Status::Success}, "null E^n" + suffix);
    // Positive controls at the domain edges.
    {
      BaseInputs in = base; in.theta = std::nextafter(1.0, 0.0);
      ledger.Expect(in.Respond(pol, r), {Status::Success}, "theta just below 1" + suffix);
    }
    {
      BaseInputs in = base; in.mu = 0.0;
      ledger.Expect(in.Respond(pol, r), {Status::Success}, "mu = 0" + suffix);
      in.mu = -0.0;
      ledger.Expect(in.Respond(pol, r), {Status::Success}, "mu = -0 (not < 0)" + suffix);
    }
    {
      BaseInputs in = base; in.q = 1.0;
      ledger.Expect(in.Respond(pol, r), {Status::Success}, "q > 0" + suffix);
    }
    ledger.Expect(base.Respond(pol, r), {Status::Success}, "base state" + suffix);
  }
  ledger.Finish(id);
  AMPS_EXPECT_EQ(ledger.Checked(), 2 + 2 * (2 + 4 + 4 + 4 + 2 + 2 + 4 + 1 + 1 + 2 + 1 + 1));
}

AMPS_TEST_CASE("GYRO-IMPLICIT-REJECT-NONFINITE-INPUT-001",
               "NaN or infinite B, gradB, v_par, mu, q, m, dt, theta or E^n (with polarization) return NonFiniteInput") {
  // Contract: PHASE1_DESIGN.md section 3 and the K1 work package ("NaN/Inf
  // inputs -> NonFiniteInput"); the kernel documents InvalidArgument only for
  // "non-positive dt/theta, theta >= 1 with polarization, q == 0, m <= 0,
  // mu < 0", none of which a NaN satisfies.
  const char* id = "GYRO-IMPLICIT-REJECT-NONFINITE-INPUT-001";
  StatusLedger ledger;
  const BaseInputs base;
  GC::cResponse r;
  GC::cLocalGeometry geo;
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();
  const double values[3] = {nan, inf, -inf};
  const char* names[3] = {"NaN", "+Inf", "-Inf"};
  int overlaps = 0;

  for (int v = 0; v < 3; ++v) {
    const std::string value = names[v];
    // Field inputs of both functions.
    for (int k = 0; k < 3; ++k) {
      BaseInputs in = base; in.B[k] = values[v];
      ledger.Expect(GC::ComputeLocalGeometry(in.B, in.gradB, geo), {Status::NonFiniteInput},
                    "ComputeLocalGeometry B[" + std::to_string(k) + "] = " + value);
      for (int pol = 0; pol < 2; ++pol)
        ledger.Expect(in.Respond(pol != 0, r), {Status::NonFiniteInput},
                      "B[" + std::to_string(k) + "] = " + value + (pol ? " pol on" : " pol off"));
    }
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) {
        BaseInputs in = base; in.gradB[i][j] = values[v];
        const std::string what = Index("gradB", i, j) + " = " + value;
        ledger.Expect(GC::ComputeLocalGeometry(in.B, in.gradB, geo), {Status::NonFiniteInput},
                      "ComputeLocalGeometry " + what);
        for (int pol = 0; pol < 2; ++pol)
          ledger.Expect(in.Respond(pol != 0, r), {Status::NonFiniteInput},
                        what + (pol ? " pol on" : " pol off"));
      }
    for (int pol = 0; pol < 2; ++pol) {
      const bool on = pol != 0;
      const std::string suffix = on ? " pol on" : " pol off";
      // Inputs without a sign/range predicate: always NonFiniteInput.
      { BaseInputs in = base; in.v_par = values[v];
        ledger.Expect(in.Respond(on, r), {Status::NonFiniteInput}, "v_par = " + value + suffix); }
      { BaseInputs in = base; in.q = values[v];
        ledger.Expect(in.Respond(on, r), {Status::NonFiniteInput}, "q = " + value + suffix); }
      // Inputs with a positivity/range predicate (dt > 0, theta > 0, m > 0,
      // mu >= 0, theta < 1 with polarization).  NaN satisfies neither the
      // predicate nor its violation, and +Inf satisfies the positivity
      // predicates, so both are non-finite inputs: NonFiniteInput.  -Inf (and
      // theta = +Inf with polarization) violates a documented domain predicate
      // and is non-finite; the contract does not order the two rules, so either
      // typed status is accepted and the observed one is recorded.
      struct Scalar { const char* name; double BaseInputs::*field; };
      const Scalar scalars[] = {{"dt", &BaseInputs::dt}, {"theta", &BaseInputs::theta},
                                {"m", &BaseInputs::m}, {"mu", &BaseInputs::mu}};
      for (const Scalar& scalar : scalars) {
        BaseInputs in = base;
        in.*(scalar.field) = values[v];
        const bool domain_violation =
            values[v] < 0.0 || (on && std::string(scalar.name) == "theta" && values[v] >= 1.0);
        const Status observed = in.Respond(on, r);
        const std::string what = std::string(scalar.name) + " = " + value + suffix;
        if (domain_violation) {
          ++overlaps;
          std::printf("OBSERVED %s %s -> %s (InvalidArgument or NonFiniteInput accepted)\n", id,
                      what.c_str(), StatusName(observed));
          ledger.Expect(observed, {Status::InvalidArgument, Status::NonFiniteInput}, what);
        } else {
          ledger.Expect(observed, {Status::NonFiniteInput}, what);
        }
      }
      // E^n is read only with polarization.
      for (int k = 0; k < 3; ++k) {
        double En[3] = {base.En[0], base.En[1], base.En[2]};
        En[k] = values[v];
        const Status observed = base.Respond(on, r, En);
        ledger.Expect(observed, {on ? Status::NonFiniteInput : Status::Success},
                      "E^n[" + std::to_string(k) + "] = " + value + suffix);
        if (!on && observed == Status::Success && !ResponseFinite(r))
          ledger.Fail("E^n[" + std::to_string(k) + "] = " + value + " pol off: unused E^n leaked into outputs");
      }
    }
  }
  ledger.Finish(id);
  AMPS_EXPECT_EQ(overlaps, 2 * 4 + 1);
  AMPS_EXPECT_EQ(ledger.Checked(), 3 * (3 * 3 + 9 * 3 + 2 * (2 + 4 + 3)));
}

AMPS_TEST_CASE("GYRO-IMPLICIT-REJECT-NONFINITE-OUTPUT-001",
               "finite inputs whose results overflow return NonFiniteOutput; Success always comes with finite outputs and a unit b") {
  // Contract: PHASE1_DESIGN.md section 3 ("a non-finite input or output is a
  // typed Status") and the kernel's Status::NonFiniteOutput.  A Success must
  // therefore never carry a non-finite field, and a rejection must not name a
  // condition that does not hold.
  const char* id = "GYRO-IMPLICIT-REJECT-NONFINITE-OUTPUT-001";
  StatusLedger ledger;
  GC::cResponse r;
  GC::cLocalGeometry geo;
  const double zero[3][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
  const double En0[3] = {0.0, 0.0, 0.0};

  // Response probes; each input is finite and valid, and the exact result is
  // not representable in binary64.
  {  // P = m/(q|B|^2 theta dt) = 2e400.
    const double B[3] = {0.0, 0.0, 1.0e-100};
    ledger.Expect(GC::ComputeImplicitResponse(B, zero, 0.0, 0.0, 1.0, 1.0, 1.0e-200, 0.5, En0, true, r),
                  {Status::NonFiniteOutput}, "polarization tensor overflow");
  }
  {  // m v_par/q = 1e309 multiplies curl b = y.
    const double B[3] = {0.0, 1.0, 0.0};
    const double gradB[3][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}};
    ledger.Expect(GC::ComputeImplicitResponse(B, gradB, 1.0e308, 0.0, 1.0, 10.0, 0.1, 0.5, En0, false, r),
                  {Status::NonFiniteOutput}, "B* overflow");
  }
  {  // P E^n = 200 * 1e308.
    const double B[3] = {0.0, 0.0, 1.0};
    const double En[3] = {1.0e308, -1.0e308, 0.0};
    ledger.Expect(GC::ComputeImplicitResponse(B, zero, 0.0, 0.0, 1.0, 1.0, 0.01, 0.5, En, true, r),
                  {Status::NonFiniteOutput}, "V_hat overflow");
  }
  {  // (dt/2)(mu/m) B*.grad|B| / B*par = 5e310.
    const double B[3] = {0.0, 0.0, 1.0};
    const double gradB[3][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 1.0}};
    ledger.Expect(GC::ComputeImplicitResponse(B, gradB, 0.0, 1.0e308, 1.0, 1.0e-3, 1.0, 0.5, En0, false, r),
                  {Status::NonFiniteOutput}, "p_hat overflow");
  }
  // Geometry probe: d_i b_j = 1e200/1e-150 overflows.
  {
    const double B[3] = {0.0, 0.0, 1.0e-150};
    const double gradB[3][3] = {{0.0, 1.0e200, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
    ledger.Expect(GC::ComputeLocalGeometry(B, gradB, geo), {Status::NonFiniteOutput},
                  "ComputeLocalGeometry curl b overflow");
  }
  // |B| = 1e200 is representable but B.B = 1e400 is not.  The contract allows
  // either a correct Success (finite outputs, unit b) or NonFiniteOutput; a
  // Success with a non-finite or non-unit result, or a status naming a
  // condition that does not hold (|B| = 0, B*par <= 0), is a contract violation.
  for (double magnitude : {1.0e155, 1.0e200}) {
    const double B[3] = {magnitude, 0.0, 0.0};
    const std::string what = "|B| = " + Num(magnitude);
    const Status g = GC::ComputeLocalGeometry(B, zero, geo);
    ledger.Expect(g, {Status::Success, Status::NonFiniteOutput}, "ComputeLocalGeometry " + what);
    if (g == Status::Success &&
        !(GeometryFinite(geo) && std::fabs(geo.b[0] - 1.0) <= 4.0e-16 && geo.b[1] == 0.0 && geo.b[2] == 0.0))
      ledger.Fail("ComputeLocalGeometry " + what + ": Success with absB " +
                  Num(geo.absB) + " b[0] " + Num(geo.b[0]));
    for (int pol = 0; pol < 2; ++pol) {
      const Status s = GC::ComputeImplicitResponse(B, zero, 0.0, 0.0, 1.0, 1.0, 1.0, 0.5, En0, pol != 0, r);
      ledger.Expect(s, {Status::Success, Status::NonFiniteOutput},
                    "ComputeImplicitResponse " + what + (pol ? " pol on" : " pol off"));
      if (s == Status::Success && !ResponseFinite(r))
        ledger.Fail("ComputeImplicitResponse " + what + ": Success with non-finite outputs");
    }
  }

  // Invariant over randomized extreme-but-finite inputs: Success implies
  // every output field is finite.
  Random random(UINT64_C(20261127109));
  int successes = 0;
  for (int sample = 0; sample < 2000; ++sample) {
    double B[3], gradB[3][3], En[3];
    const double field_scale = random.LogUniform(-160.0, 160.0);
    for (int k = 0; k < 3; ++k) {
      B[k] = field_scale * random.Uniform(-1.0, 1.0);
      En[k] = random.LogUniform(-150.0, 300.0) * random.Uniform(-1.0, 1.0);
    }
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) gradB[i][j] = random.LogUniform(-160.0, 160.0) * random.Uniform(-1.0, 1.0);
    const double v = random.Sign() * random.LogUniform(-150.0, 300.0);
    const double mu = random.LogUniform(-150.0, 300.0);
    const double q = random.Sign() * random.LogUniform(-150.0, 150.0);
    const double m = random.LogUniform(-150.0, 150.0);
    const double dt = random.LogUniform(-150.0, 150.0);
    const bool pol = SamplePolarization(sample);
    const Status g = GC::ComputeLocalGeometry(B, gradB, geo);
    const Status s = GC::ComputeImplicitResponse(B, gradB, v, mu, q, m, dt, 0.5, En, pol, r);
    if (g == Status::Success && !GeometryFinite(geo))
      ledger.Fail("random sample " + std::to_string(sample) +
                  ": geometry Success with non-finite output (max|B_k| " + Num(MaxAbs3(B)) +
                  ", absB " + Num(geo.absB) + ")");
    if (s == Status::Success) {
      ++successes;
      if (!ResponseFinite(r))
        ledger.Fail("random sample " + std::to_string(sample) + ": response Success with non-finite output");
    }
  }
  std::printf("METRIC %s random_extreme_successes=%d of 2000\n", id, successes);
  ledger.Finish(id);
}

// ---------------------------------------------------------------------------
// 7. Evaluate() and the stored affine coefficients.
// ---------------------------------------------------------------------------
AMPS_TEST_CASE("GYRO-IMPLICIT-EVALUATE-001",
               "Evaluate equals p_hat + a.E and V_hat + A E, returns (p_hat, V_hat) at E = 0, and matches the direct section 2.2 evaluation; B*, B*par and geometry match the oracle") {
  const char* id = "GYRO-IMPLICIT-EVALUATE-001";
  const int samples = 1000;
  Random random(UINT64_C(20261127110));
  double worst_affine = 0.0, worst_direct = 0.0, worst_offset = 0.0, worst_star = 0.0,
         worst_geo = 0.0;
  int zero_checks = 0;
  for (int sample = 0; sample < samples; ++sample) {
    State s = RandomState(random, SampleUnits(sample), SampleSign(sample),
                          SamplePolarization(sample));
    double E[3];
    RandomElectricField(random, s, E);
    const std::string label = SampleLabel(sample, s);
    GC::cResponse r;
    RequireSuccess(Respond(s, r), label);
    Oracle o;
    BuildOracle(s, o);

    // Stored geometry and B*.
    CheckNear(label + " |B|", r.geo.absB, o.absB, o.absB, worst_geo);
    for (int k = 0; k < 3; ++k) {
      CheckNear(label + " " + Index("b", k), r.geo.b[k], o.b[k], 1.0L, worst_geo);
      CheckNear(label + " " + Index("grad|B|", k), r.geo.grad_absB[k], o.gA[k], 3.0L * o.G, worst_geo);
      CheckNear(label + " " + Index("curl b", k), r.geo.curl_b[k], o.curlb[k], 6.0L * o.G / o.absB,
                worst_geo);
      CheckNear(label + " " + Index("B*", k), r.Bstar[k], o.Bs[k], o.S_Bs, worst_star);
    }
    CheckNear(label + " B*par", r.Bstar_par, o.Bsp, o.S_Bs, worst_star);

    // E = 0 returns the stored offsets exactly; they equal the direct
    // evaluation at E = 0.
    const double zero[3] = {0.0, 0.0, 0.0};
    double v0, V0[3];
    GC::Evaluate(r, zero, v0, V0);
    Require(v0 == r.p_hat && V0[0] == r.V_hat[0] && V0[1] == r.V_hat[1] && V0[2] == r.V_hat[2],
            label + ": Evaluate(E = 0) differs from (p_hat, V_hat)");
    ++zero_checks;
    {
      const LD z[3] = {0.0L, 0.0L, 0.0L};
      LD vd, Vd[3];
      Direct(s, o, z, vd, Vd);
      CheckNear(label + " p_hat", r.p_hat, vd, ScaleVbar(s, o, z), worst_offset);
      for (int k = 0; k < 3; ++k)
        CheckNear(label + " " + Index("V_hat", k), r.V_hat[k], Vd[k], ScaleV(s, o, z), worst_offset);
    }

    for (int trial = 0; trial < 3; ++trial) {
      double Et[3];
      for (int k = 0; k < 3; ++k) Et[k] = E[k] * (trial == 0 ? 1.0 : (trial == 1 ? -0.37 : 1.0e3));
      const LD El[3] = {Et[0], Et[1], Et[2]};
      double vbar, V[3];
      GC::Evaluate(r, Et, vbar, V);
      // (a) Affine definition from the stored coefficients (dot-product bound gamma_4).
      LD affine_v = r.p_hat, scale_v = std::fabs(static_cast<LD>(r.p_hat));
      for (int j = 0; j < 3; ++j) {
        affine_v += static_cast<LD>(r.a[j]) * El[j];
        scale_v += std::fabs(static_cast<LD>(r.a[j]) * El[j]);
      }
      CheckNear(label + " Evaluate v_par_bar", vbar, affine_v, scale_v, worst_affine);
      for (int i = 0; i < 3; ++i) {
        LD affine = r.V_hat[i], scale = std::fabs(static_cast<LD>(r.V_hat[i]));
        for (int j = 0; j < 3; ++j) {
          affine += static_cast<LD>(r.A[i][j]) * El[j];
          scale += std::fabs(static_cast<LD>(r.A[i][j]) * El[j]);
        }
        CheckNear(label + " Evaluate " + Index("V_bar", i), V[i], affine, scale, worst_affine);
      }
      // (b) Direct section 2.2 evaluation.
      LD vd, Vd[3];
      Direct(s, o, El, vd, Vd);
      CheckNear(label + " direct v_par_bar", vbar, vd, ScaleVbar(s, o, El), worst_direct);
      for (int i = 0; i < 3; ++i)
        CheckNear(label + " direct " + Index("V_bar", i), V[i], Vd[i], ScaleV(s, o, El), worst_direct);
    }
  }
  AMPS_EXPECT_EQ(zero_checks, samples);
  Metric(id, "max_affine_error_over_term_sum", worst_affine, kLimit);
  Metric(id, "max_direct_error_over_S", worst_direct, kLimit);
  Metric(id, "max_offset_error_over_S", worst_offset, kLimit);
  Metric(id, "max_Bstar_error_over_S_Bs", worst_star, kLimit);
  Metric(id, "max_geometry_error_over_scale", worst_geo, kLimit);
}
