#include "gc_implicit_response.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>

namespace {

using PIC::GYROKINETIC::Implicit::ComputeImplicitResponse;
using PIC::GYROKINETIC::Implicit::ComputeTangentDirectionRate;
using PIC::GYROKINETIC::Implicit::Evaluate;
using PIC::GYROKINETIC::Implicit::EvaluatePolarizationVelocity;
using PIC::GYROKINETIC::Implicit::Status;
using PIC::GYROKINETIC::Implicit::cResponse;
using Vector=std::array<long double,3>;

void Require(bool condition,const char* message) {
  if (!condition) {
    std::fprintf(stderr,"GCV-17 kernel FAIL: %s\n",message);
    std::exit(1);
  }
}

long double Dot(const Vector& a,const Vector& b) {
  return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}

Vector Cross(const Vector& a,const Vector& b) {
  return {a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]};
}

void CheckHistory() {
  constexpr double dt=0.25,angle=0.25;
  const double field[3]={2,0,0};
  const double rotated[3]={3*std::cos(angle),-3*std::sin(angle),0};
  const double zero[3]={0,0,0};
  const double invalid[3]={std::numeric_limits<double>::quiet_NaN(),0,0};
  const double oblique[3]={2,-3,7},reversed[3]={-10,15,-35};
  const double resolvable[3]={-2,0x1p-42,0};
  double rate[3];
  Require(ComputeTangentDirectionRate(field,field,dt,rate)==Status::Success &&
      rate[0]==0 && rate[1]==0 && rate[2]==0,"constant direction must have zero rate");
  Require(ComputeTangentDirectionRate(field,rotated,dt,rate)==Status::Success &&
      std::abs(rate[1]-std::sin(angle)/dt)<1.0e-15,"resolved regular planar turn");
  Require(ComputeTangentDirectionRate(oblique,reversed,dt,rate)==Status::ReversedMagneticDirectionHistory,
      "oblique reversal with unequal magnitudes");
  Require(ComputeTangentDirectionRate(field,zero,dt,rate)==Status::ZeroMagneticField,"zero previous field");
  Require(ComputeTangentDirectionRate(field,invalid,dt,rate)==Status::NonFiniteInput,"nonfinite previous field");
  Require(ComputeTangentDirectionRate(field,resolvable,dt,rate)==Status::Success && rate[1]!=0.0,
      "distinguish a resolvable near-antiparallel pair from the arithmetic reversal guard");
  std::puts("GCV-17 kernel magnetic history PASS");
}

void CheckResponse(bool polarization) {
  constexpr double dt=0.17,theta=0.5,q=-1.3,m=0.8,v=0.65,mu=0.23;
  const double B[3]={0,0,2}, previousB[3]={-3,0,4};
  const double gradB[3][3]={{0,0.6,0},{0,0,0.4},{0,0.9,0}};
  const double En[3]={0.09,-0.08,0.07}, E[3]={-0.12,0.11,-0.21};
  double sdot[3];
  Require(ComputeTangentDirectionRate(B,previousB,dt,sdot)==Status::Success,"tangent rate");
  Require(sdot[2]==0.0 && sdot[1]==0.0 && std::abs(sdot[0]-0.6/dt)<1.0e-15,"tangent projection");
  cResponse lag,off;
  Require(ComputeImplicitResponse(B,gradB,v,mu,q,m,dt,theta,En,polarization,lag,sdot)==Status::Success,
      "active response");
  Require(ComputeImplicitResponse(B,gradB,v,mu,q,m,dt,theta,En,polarization,off)==Status::Success,
      "disabled response");
  for (int i=0;i<3;++i) {
    Require(lag.a[i]==off.a[i],"lag changed parallel electric coefficient");
    for (int j=0;j<3;++j) Require(lag.A[i][j]==off.A[i][j],"lag changed velocity electric matrix");
  }

  // This divergence-free local field has grad|B|=(0,0.4,0)
  // and curl(b)=(-0.45,0,0.3). A tangent sdot points in x, so
  // sdot dot B* is nonzero even though sdot dot b is exactly zero.
  const long double omega=static_cast<long double>(q)/m;
  const Vector b={0,0,1},gradAbsB={0,0.4L,0},electric={E[0],E[1],E[2]},rate={0.6L/dt,0,0};
  const long double bstarParallel=2+0.3L*v/omega;
  const Vector line={-0.45L*v/(omega*bstarParallel),0,1};
  Vector effective=electric;
  for (int i=0;i<3;++i) effective[i]-=(static_cast<long double>(mu)/q)*gradAbsB[i]+(v/omega)*rate[i];
  const long double expectedMean=v+0.5L*dt*omega*Dot(line,effective);
  const Vector drift=Cross(effective,b);
  double mean,velocity[3],vpol[3]={};
  Evaluate(lag,E,mean,velocity);
  Require(std::abs(lag.p_hat-off.p_hat)>1.0e-3,"nonuniform fixture lost its parallel direction signal");
  Require(std::abs(mean-expectedMean)<2.0e-15L,"implicit parallel mean");
  if (polarization) EvaluatePolarizationVelocity(lag,E,En,q,m,dt,theta,vpol);
  Vector gc;
  long double velocityError=0;
  for (int i=0;i<3;++i) {
    const long double expectedPol=(polarization && i<2) ? (electric[i]-En[i])/(4*omega*theta*dt) : 0;
    Require(std::abs(vpol[i]-expectedPol)<2.0e-15L,"polarization subtraction");
    gc[i]=velocity[i]-vpol[i];
    velocityError=std::max(velocityError,std::abs(gc[i]-expectedMean*line[i]-drift[i]/bstarParallel));
  }
  Require(velocityError<2.0e-15L,"effective electric velocity");
  const long double kinetic=static_cast<long double>(m)*mean*2*(mean-v)/dt;
  const long double absoluteResidual=std::abs(q*Dot(electric,gc)-kinetic-mu*Dot(gradAbsB,gc)-m*v*Dot(rate,gc));
  Require(absoluteResidual<2.0e-15L,"discrete particle work");
  const double corruptRate[]={std::numeric_limits<double>::quiet_NaN(),0,0};
  Require(ComputeImplicitResponse(B,gradB,v,mu,q,m,dt,theta,En,polarization,lag,corruptRate)==Status::NonFiniteInput,
      "nonfinite lag input status");
  std::printf("GCV-17 kernel polarization=%s PASS velocity_error=%.3Le work_residual=%.3Le\n",
      polarization ? "ON" : "OFF",velocityError,absoluteResidual);
}

}

int main() {
  CheckHistory();
  CheckResponse(false);
  CheckResponse(true);
}
