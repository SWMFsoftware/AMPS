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
 *   E*  = E - (mu/q) grad|B|            (the -(m v_par/q) db/dt term is omitted in Phase 1),
 *   v_par_bar = v_par^n + (dt/2)(q/m) (B*.E*)/B*par,
 *   V_bar     = v_par_bar B* /B*par + (E* x b)/B*par + v_pol,
 *   v_pol     = (m/(q|B|^2 theta dt)) (I - b b)(E - E^n)     (optional, default ON).
 * Affine form returned here (E = E^{n+theta}):
 *   v_par_bar = p_hat + a.E,     p_hat = v_par^n - (dt/2)(mu/m)(B*.grad|B|)/B*par,  a = (dt/2)(q/m) B* /B*par
 *   V_bar     = V_hat + A E,     V_hat = p_hat B* /B*par - (mu/q)(grad|B| x b)/B*par - P E^n
 *                                A     = (B* /B*par) a^T + X_b/B*par + P,
 *   X_b E = E x b  (X_b[i][j] = eps_ijk b_k),   P = (m/(q|B|^2 theta dt)) (I - b b).
 * Exact identity without polarization (verified by the kernel tests):
 *   q E.V_bar = m v_par_bar (v_par^{n+1} - v_par^n)/dt + mu V_bar.grad|B|,   v_par^{n+1} = 2 v_par_bar - v_par^n.
 */

#include <cmath>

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
  InvalidArgument,      // null pointer, non-positive dt/theta, theta >= 1 with polarization, q == 0, m <= 0, mu < 0
  ZeroMagneticField,    // |B| == 0: b and mu are undefined
  NonPositiveBstarPar,  // B*par <= 0: the GC phase-space Jacobian is singular or negative
  NonFiniteInput,
  NonFiniteOutput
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
    const double En[3],bool polarization,cResponse& r) {

  // Finiteness first, so that a NaN/Inf scalar is reported as NonFiniteInput (and not as a domain error).
  if (!std::isfinite(v_par_n) || !std::isfinite(mu) || !std::isfinite(q) || !std::isfinite(m) ||
      !std::isfinite(dt) || !std::isfinite(theta)) return Status::NonFiniteInput;
  if (!(dt>0.0) || !(theta>0.0) || !(m>0.0) || q==0.0 || !(mu>=0.0)) return Status::InvalidArgument;
  if (polarization && (!(theta<1.0) || En==nullptr)) return Status::InvalidArgument;
  if (polarization && !finite3(En)) return Status::NonFiniteInput;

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

  for (int i=0;i<3;i++) {
    double PEn=0.0;
    if (polarization) PEn=P[i][0]*En[0]+P[i][1]*En[1]+P[i][2]*En[2];

    r.V_hat[i]=r.p_hat*h[i]-(mu/q)*gBxb[i]*inv_Bsp-PEn;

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

}}} // namespace PIC::GYROKINETIC::Implicit

#endif
