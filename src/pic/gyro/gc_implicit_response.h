#ifndef _AMPS_PIC_GYRO_GC_IMPLICIT_RESPONSE_H_
#define _AMPS_PIC_GYRO_GC_IMPLICIT_RESPONSE_H_

/*
 * Implicit linear response of a first-order guiding-centre (GC) marker for ECSIM.
 * Specification: src/pic/gyro/PHASE1_DESIGN.md section 2 (frozen 2026-11-27).
 *
 * Dependency-light (no AMPS headers): it is shared by
 *   - the ECSIM deposit (non-AVX ProcessCell), which builds the explicit current and the
 *     mass-matrix block of the marker from (V_hat, A), and
 *   - the GC push of the following time step (Mover_ECSIM_Implicit), which evaluates
 *     v_par_bar = p_hat + a.E and V_bar = V_hat + A E with E = E^{n+theta}.
 * Using one function for both makes the current assumed by the field solve and the current
 * produced by the push identical (to round-off), which is what extends the ECSIM energy
 * theorem to GC species.
 *
 * UNITS.  SI-form equations in the code units of the GC mover:
 *   NORM: q, m = picunits::si2no_q/si2no_m, normalized E, B, x, v;
 *   SI  : q [C], m [kg], E [V/m], B [T], x [m], v [m/s], mu [J/T].
 * (In NORM mode ECSIM's Gaussian system with c = 1 coincides with these SI-form equations.)
 *
 * EQUATIONS (Littlejohn 1983; Cary & Brizard 2009; linearized at v_par^n):
 *   |B| = sqrt(B.B),  b = B/|B|,  d_i|B| = b_j d_i B_j,  d_i b_j = (d_i B_j - b_j d_i|B|)/|B|,
 *   (curl b)_k = eps_kij d_i b_j,
 *   B*  = B + (m v_par^n/q) curl b,   B*par = b.B* (must be > 0),
 *   E*  = E - (mu/q) grad|B| - (m v_par^n/q) sdot,
 *   sdot = P_b [b^n(X) - b^{n-1}(X)]/dt in the optional Phase 2 lagged mode.
 *   v_par_bar = v_par^n + (dt/2)(q/m) (B*.E*)/B*par,
 *   V_bar     = v_par_bar B* /B*par + (E* x b)/B*par + v_pol,
 *   v_pol     = (m/(q|B|^2 theta dt)) (I - b b)(E - E^n)     (optional, default ON).
 * Affine form returned here (E = E^{n+theta}):
 *   v_par_bar = p_hat + a.E,     p_hat = v_par^n - (dt/2)(mu/m)(B*.grad|B|)/B*par
 *                                      - (dt/2) v_par^n (B*.sdot)/B*par,
 *                                a     = (dt/2)(q/m) B* /B*par,
 *   V_bar     = V_hat + A E,     V_hat = p_hat B* /B*par - (mu/q)(grad|B| x b)/B*par
 *                                      - (m v_par^n/q)(sdot x b)/B*par - P E^n,
 *                                A     = (B* /B*par) a^T + X_b/B*par + P,
 *   X_b E = E x b  (X_b[i][j] = eps_ijk b_k),   P = (m/(q|B|^2 theta dt)) (I - b b).
 * The stored sdot is independent of E, so it only contributes to p_hat and V_hat.
 * For V_gc = V_bar - v_pol the exact discrete identity is
 *   q E.V_gc = m v_par_bar (v_par^{n+1} - v_par^n)/dt
 *            + mu V_gc.grad|B| + m v_par^n sdot.V_gc.
 * A null sdot uses the frozen Phase 1 arithmetic.
 */

#include <cmath>
#include <limits>

#if defined(__CUDACC__)
#define AMPS_GC_IMPLICIT_HD __host__ __device__
#else
#define AMPS_GC_IMPLICIT_HD
#endif

namespace PIC { namespace GYROKINETIC { namespace Implicit {

// Polarization drift in the GC response (PHASE1_DESIGN.md section 2.2; proposal D8).  Default ON.
// Defined once in src/pic/gyro/gyro_mover.cpp; read by the ECSIM deposit and by the GC push, which must
// therefore always agree.
extern bool PolarizationEnabled;

enum class Status {
  Success=0,
  InvalidArgument,      // null required pointer, non-positive dt/theta, q == 0, m <= 0, mu < 0
  ZeroMagneticField,    // |B| == 0: b and mu are undefined
  NonPositiveBstarPar,  // B*par <= 0: the GC phase-space Jacobian is singular or negative
  NonFiniteInput,
  NonFiniteOutput,
  ReversedMagneticDirectionHistory  // two valid magnetic samples are antiparallel to binary64 resolution
};

// Local magnetic geometry at the marker.  gradB[i][j] = d B_j / d x_i.
struct cLocalGeometry {
  double absB;
  double b[3];
  double grad_absB[3];
  double curl_b[3];
};

struct cResponse {
  double p_hat, a[3];          // v_par_bar = p_hat + a.E
  double V_hat[3], A[3][3];    // V_bar = V_hat + A E,  A[i][j] = dV_i/dE_j
  double Bstar[3], Bstar_par;  // for the transport velocity V' = V_bar + (v_par^{n+1} - v_par_bar) B* /B*par
  cLocalGeometry geo;
};

AMPS_GC_IMPLICIT_HD inline bool finite3(const double v[3]) {
  return std::isfinite(v[0]) && std::isfinite(v[1]) && std::isfinite(v[2]);
}

// D22/G-2b tangent projection at the deposit position. A direct chord
// contains b^n dot (b^n-b^{n-1}) = O(dt^2), which would spuriously change
// parallel velocity even for uniform B and zero parallel electric force.
AMPS_GC_IMPLICIT_HD inline Status ComputeTangentDirectionRate(const double B[3],
    const double previousB[3],double dt,double rate[3]) {
  if (!B || !previousB || !rate) return Status::InvalidArgument;
  if (!finite3(B) || !finite3(previousB) || !std::isfinite(dt)) return Status::NonFiniteInput;
  if (!(dt>0.0)) return Status::InvalidArgument;
  const double magnitude=std::sqrt(B[0]*B[0]+B[1]*B[1]+B[2]*B[2]);
  const double previousMagnitude=std::sqrt(previousB[0]*previousB[0]+previousB[1]*previousB[1]+previousB[2]*previousB[2]);
  if (!std::isfinite(magnitude) || !std::isfinite(previousMagnitude)) return Status::NonFiniteOutput;
  if (!(magnitude>0.0) || !(previousMagnitude>0.0)) return Status::ZeroMagneticField;

  double b[3],previous[3],chord[3];
  for (int d=0;d<3;++d) {
    b[d]=B[d]/magnitude;
    previous[d]=previousB[d]/previousMagnitude;
    chord[d]=b[d]-previous[d];
  }

  // For antiparallel directions the chord is radial, so its tangent
  // projection returns an apparent zero rate. This cannot distinguish a
  // half-turn from a field null between samples. Detect an unresolved
  // antiparallel pair before taking the projection. Rescale by the largest
  // absolute component before testing the cross product so tiny but finite
  // inputs do not lose the angle through the squared-magnitude calculation.
  if (b[0]*previous[0]+b[1]*previous[1]+b[2]*previous[2]<0.0) {
    const double maxB=std::fmax(std::fmax(std::fabs(B[0]),std::fabs(B[1])),std::fabs(B[2]));
    const double maxPrevious=std::fmax(std::fmax(std::fabs(previousB[0]),std::fabs(previousB[1])),std::fabs(previousB[2]));
    double scaled[3],scaledPrevious[3];
    for (int d=0;d<3;++d) {
      scaled[d]=B[d]/maxB;
      scaledPrevious[d]=previousB[d]/maxPrevious;
    }
    // Each product has two divisions and one multiplication. Their
    // magnitudes are at most one, so subtraction of an exact zero cross
    // component is bounded by 8 binary64 roundoff units, including the
    // final subtraction. This threshold does not impose a physical angle cap.
    constexpr double crossResolution=4.0*std::numeric_limits<double>::epsilon();
    const double cross[3]={scaled[1]*scaledPrevious[2]-scaled[2]*scaledPrevious[1],
        scaled[2]*scaledPrevious[0]-scaled[0]*scaledPrevious[2],
        scaled[0]*scaledPrevious[1]-scaled[1]*scaledPrevious[0]};
    if (std::fabs(cross[0])<=crossResolution && std::fabs(cross[1])<=crossResolution &&
        std::fabs(cross[2])<=crossResolution) return Status::ReversedMagneticDirectionHistory;
  }
  const double parallel=b[0]*chord[0]+b[1]*chord[1]+b[2]*chord[2];
  for (int d=0;d<3;++d) rate[d]=(chord[d]-parallel*b[d])/dt;
  return finite3(rate) ? Status::Success : Status::NonFiniteOutput;
}

AMPS_GC_IMPLICIT_HD inline Status ComputeLocalGeometry(const double B[3],const double gradB[3][3],cLocalGeometry& g) {
  if (B==nullptr || gradB==nullptr) return Status::InvalidArgument;
  if (!finite3(B) || !finite3(gradB[0]) || !finite3(gradB[1]) || !finite3(gradB[2])) return Status::NonFiniteInput;

  g.absB=std::sqrt(B[0]*B[0]+B[1]*B[1]+B[2]*B[2]);
  // B.B overflows for |B_k| above ~1e154 (finite input, infinite |B|): a non-finite result, not a valid field
  if (!std::isfinite(g.absB)) return Status::NonFiniteOutput;
  if (!(g.absB>0.0)) return Status::ZeroMagneticField;

  for (int j=0;j<3;j++) g.b[j]=B[j]/g.absB;

  // d_i |B| = b_j d_i B_j
  for (int i=0;i<3;i++) g.grad_absB[i]=g.b[0]*gradB[i][0]+g.b[1]*gradB[i][1]+g.b[2]*gradB[i][2];

  // d_i b_j = (d_i B_j - b_j d_i|B|)/|B|
  double db[3][3];
  for (int i=0;i<3;i++) for (int j=0;j<3;j++) db[i][j]=(gradB[i][j]-g.b[j]*g.grad_absB[i])/g.absB;

  // (curl b)_k = eps_kij d_i b_j
  g.curl_b[0]=db[1][2]-db[2][1];
  g.curl_b[1]=db[2][0]-db[0][2];
  g.curl_b[2]=db[0][1]-db[1][0];

  if (!finite3(g.grad_absB) || !finite3(g.curl_b)) return Status::NonFiniteOutput;
  return Status::Success;
}

// q, m, mu, v_par_n, dt in the mover's code units; En = E^n at the marker (used only with polarization).
AMPS_GC_IMPLICIT_HD inline Status ComputeImplicitResponse(const double B[3],const double gradB[3][3],
    double v_par_n,double mu,double q,double m,double dt,double theta,
    const double En[3],bool polarization,cResponse& r,const double* sdot=nullptr) {

  // Finiteness first, so that a NaN/Inf scalar is reported as NonFiniteInput (and not as a domain error).
  if (!std::isfinite(v_par_n) || !std::isfinite(mu) || !std::isfinite(q) || !std::isfinite(m) ||
      !std::isfinite(dt) || !std::isfinite(theta)) return Status::NonFiniteInput;
  if (!(dt>0.0) || !(theta>0.0) || !(m>0.0) || q==0.0 || !(mu>=0.0)) return Status::InvalidArgument;
  // D15 supplies E^n independently of E^{n+1}. P depends on theta through
  // 1/theta only. The full ECSIM step separately constrains theta to [1/2,1].
  if (polarization && En==nullptr) return Status::InvalidArgument;
  if (polarization && !finite3(En)) return Status::NonFiniteInput;
  if (sdot && !finite3(sdot)) return Status::NonFiniteInput;

  Status s=ComputeLocalGeometry(B,gradB,r.geo);
  if (s!=Status::Success) return s;

  const double *b=r.geo.b;
  const double *gB=r.geo.grad_absB;

  // B* = B + (m v_par^n/q) curl b,  B*par = b.B*
  const double c_star=m*v_par_n/q;
  for (int k=0;k<3;k++) r.Bstar[k]=B[k]+c_star*r.geo.curl_b[k];
  r.Bstar_par=b[0]*r.Bstar[0]+b[1]*r.Bstar[1]+b[2]*r.Bstar[2];
  if (!std::isfinite(r.Bstar_par)) return Status::NonFiniteOutput;
  if (!(r.Bstar_par>0.0)) return Status::NonPositiveBstarPar;

  const double inv_Bsp=1.0/r.Bstar_par;
  double h[3];  // B* /B*par
  for (int k=0;k<3;k++) h[k]=r.Bstar[k]*inv_Bsp;

  // parallel: p_hat and a
  const double BstarDotGradB=r.Bstar[0]*gB[0]+r.Bstar[1]*gB[1]+r.Bstar[2]*gB[2];
  r.p_hat=v_par_n-0.5*dt*(mu/m)*BstarDotGradB*inv_Bsp;
  for (int k=0;k<3;k++) r.a[k]=0.5*dt*(q/m)*h[k];

  // polarization tensor P = (m/(q|B|^2 theta dt)) (I - b b)
  double P[3][3]={{0,0,0},{0,0,0},{0,0,0}};
  if (polarization) {
    const double cp=m/(q*r.geo.absB*r.geo.absB*theta*dt);
    for (int i=0;i<3;i++) for (int j=0;j<3;j++) P[i][j]=cp*((i==j ? 1.0 : 0.0)-b[i]*b[j]);
  }

  // X_b[i][j] = eps_ijk b_k  (X_b E = E x b)
  const double Xb[3][3]={{0.0, b[2],-b[1]},
                         {-b[2],0.0, b[0]},
                         { b[1],-b[0],0.0}};

  // grad|B| x b
  const double gBxb[3]={gB[1]*b[2]-gB[2]*b[1], gB[2]*b[0]-gB[0]*b[2], gB[0]*b[1]-gB[1]*b[0]};

  double bdotDrift[3];
  if (sdot) {
    // q e_s/m = -v_par^n sdot, where e_s is the prescribed addition to E*.
    // Use the full h = B*/B*par here. A lag tangent to b can still project
    // onto the spatial curl part of B* on a nonuniform magnetic field.
    const double hDotRate=h[0]*sdot[0]+h[1]*sdot[1]+h[2]*sdot[2];
    r.p_hat-=0.5*dt*v_par_n*hDotRate;
    const double scale=-c_star*inv_Bsp;
    bdotDrift[0]=scale*(sdot[1]*b[2]-sdot[2]*b[1]);
    bdotDrift[1]=scale*(sdot[2]*b[0]-sdot[0]*b[2]);
    bdotDrift[2]=scale*(sdot[0]*b[1]-sdot[1]*b[0]);
  }

  for (int i=0;i<3;i++) {
    double PEn=0.0;
    if (polarization) PEn=P[i][0]*En[0]+P[i][1]*En[1]+P[i][2]*En[2];

    r.V_hat[i]=r.p_hat*h[i]-(mu/q)*gBxb[i]*inv_Bsp-PEn;
    if (sdot) r.V_hat[i]+=bdotDrift[i];

    for (int j=0;j<3;j++) r.A[i][j]=h[i]*r.a[j]+Xb[i][j]*inv_Bsp+P[i][j];
  }

  if (!std::isfinite(r.p_hat) || !finite3(r.a) || !finite3(r.V_hat) ||
      !finite3(r.A[0]) || !finite3(r.A[1]) || !finite3(r.A[2])) return Status::NonFiniteOutput;
  return Status::Success;
}

// Evaluate the affine response at a given E (shared by the push and by verification tests).
AMPS_GC_IMPLICIT_HD inline void Evaluate(const cResponse& r,const double E[3],double& v_par_bar,double V_bar[3]) {
  v_par_bar=r.p_hat+r.a[0]*E[0]+r.a[1]*E[1]+r.a[2]*E[2];
  for (int i=0;i<3;i++) V_bar[i]=r.V_hat[i]+r.A[i][0]*E[0]+r.A[i][1]*E[1]+r.A[i][2]*E[2];
}

// The linear polarization contribution is stored separately from the D34
// committed GC velocity. Use the geometry and E snapshot of the actual
// transport branch. Callers only use this evaluator with polarization ON.
AMPS_GC_IMPLICIT_HD inline void EvaluatePolarizationVelocity(const cResponse& r,
    const double E[3],const double En[3],double q,double m,double dt,double theta,double velocity[3]) {
  const double* b=r.geo.b;
  const double cp=m/(q*r.geo.absB*r.geo.absB*theta*dt);
  for (int i=0;i<3;i++) {
    double row[3];
    for (int j=0;j<3;j++) row[j]=cp*((i==j ? 1.0 : 0.0)-b[i]*b[j]);
    const double half=row[0]*E[0]+row[1]*E[1]+row[2]*E[2];
    const double old=row[0]*En[0]+row[1]*En[1]+row[2]*En[2];
    velocity[i]=half-old;
  }
}

}}} // namespace PIC::GYROKINETIC::Implicit

#endif
