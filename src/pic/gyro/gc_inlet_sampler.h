#ifndef AMPS_GC_INLET_SAMPLER_H
#define AMPS_GC_INLET_SAMPLER_H

#include "gc_implicit_response.h"

namespace PIC::GYROKINETIC::Inlet {

// D32. The caller certifies a common velocity window over the whole
// inlet. Rate and Sample also validate its endpoints on each sampled
// face geometry, where the defect is affine in v_parallel.
inline constexpr double MaxTorsionDefect=0.1;

struct Face {
  double B[3],gradB[3][3],E[3],outward[3];
};

// D26/D33 use static or fixed homogeneous FD/B0 face fields. Density is
// that of the full upstream bi-Maxwellian in transported coordinates.
// Temperatures are energies in the mover's code units. The velocity
// mean parallel to B is bulk dot b. The perpendicular frame is the
// local E-cross-B frame. bulk_perp does not enter the drift law.
struct Reservoir {
  double density,bulk[3],temperatureParallel,temperaturePerpendicular;
  double q,m,dt,theta;
};

struct Window {
  double vMin,vMax,muMax;  // vMin <= v_parallel <= vMax, 0 <= mu <= muMax
};

struct SampledMarker {
  double vParallel,mu,velocity[3];
};

enum class Status {
  Success,
  InvalidInput,
  InvalidField,
  OutOfSupport,
  KernelFailure,
  NumericalFailure,
  NoInflux,
  RateUnresolved,
  InvalidRandom,
  BoundViolation,
  SamplingExhausted
};

struct Result {
  Status status=Status::Success;
  Implicit::Status kernelStatus=Implicit::Status::Success;
  explicit operator bool() const { return status==Status::Success; }
};

const char* StatusName(Status status);

// signedEpsilon = B*parallel/|B|-1 in exact arithmetic. For a local or
// routable endpoint call after geometry/routing are settled. E is
// validated here before testing the torsion, as required by D36.
Result CheckTorsion(const Face& face,double q,double m,double vParallel,double& signedEpsilon);
Result Transport(const Face& face,const Reservoir& plasma,double vParallel,double mu,double (&velocity)[3]);

// Physical number crossing a unit area per unit time. No conditional
// normalization of the window mass. Success with zero flux represents
// a non-inflow face/window combination. absoluteTolerance must be
// positive in the same units as the returned flux. estimatedError is the
// quadrature error estimate plus any explicitly bounded tail removed
// within the caller's tolerance.
Result Rate(const Face& face,const Reservoir& plasma,const Window& window,
    double absoluteTolerance,double relativeTolerance,double& flux,double& estimatedError);

using Uniform=double (*)(void*);
// Independent uniform draws in [0,1). This samples the joint law
// [-outward dot V_D33]_+ f_parallel f_mu restricted to the same window
// as Rate. The callback owns the generator's state and parallel keys.
Result Sample(const Face& face,const Reservoir& plasma,const Window& window,
    Uniform uniform,void* context,SampledMarker& marker);

}

#endif
