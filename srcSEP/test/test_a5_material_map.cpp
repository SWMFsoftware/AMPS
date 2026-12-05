#include "sep_a5_material_map.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace {
namespace A5=SEP::Validation::FiniteWaveEnergy::A5;
namespace T=SEP::Transport;
using Particle=T::ResonantCollision::Particle;
using Flow=A5::MaterialFlow;
using Real=long double;
constexpr double C = 299792458.0;
constexpr double Mass = 1.67262192369e-27;
constexpr double Charge = 1.602176565e-19;

void Require(bool ok, const char* message) {
  if (!ok) throw std::runtime_error(message);
}

Particle MakeParticle(double mu) {
  Particle p;
  p.massKg=Mass;
  p.chargeC=Charge;
  const double momentum=9.7e-21; // nonnominal development cohort, plasma-frame kg m/s
  p.parallelMomentumKgMPerS=momentum*mu;
  p.perpendicularMomentumKgMPerS=momentum*std::sqrt((1-mu)*(1+mu));
  return p;
}

void CheckMap(const A5::MaterialMapResult& r) {
  Require(r.status.ok(), r.status.message.c_str());
  Require(r.providerEvaluations==1 && r.randomDraws==0, "material step sampled a random stream or wrong number of coefficients");
  Require(r.particle.massKg==Mass && r.particle.chargeC==Charge, "material step changed species");
}

// The analytic flow acts on the *components* in contrast with the core
// integrator's (ln p,mu). At tau=0 both functions reproduce the input.
// Evaluate v_parallel = p_parallel/(gamma m) in SI, without calling the
// production kinematics helpers. The exact displacement is its time integral.
struct Momentum { Real parallel, perpendicular; };
Momentum Exact(const Particle& input, Flow flow, Real rate, Real begin, Real tau) {
  if (flow==Flow::Static) return {input.parallelMomentumKgMPerS,input.perpendicularMomentumKgMPerS};
  if (flow==Flow::PerpendicularExpansion)
    return {input.parallelMomentumKgMPerS,input.perpendicularMomentumKgMPerS*std::exp(-rate*tau)};
  const Real ratio=1+rate*tau/(1+rate*begin);
  return {input.parallelMomentumKgMPerS/ratio,input.perpendicularMomentumKgMPerS*std::sqrt(ratio)};
}

Real Velocity(Momentum p) {
  return p.parallel/(Mass*std::sqrt(1+std::pow(std::hypot(p.parallel,p.perpendicular)/(Mass*Real(C)),2)));
}

void StaticStreaming() {
  for (double mu : {-1.,-.57,0.,.37,1.}) {
    const auto p=MakeParticle(mu);
    const auto r=A5::MapMaterialHalfStep(p,Flow::Static,0,13,3.75,C);
    CheckMap(r);
    Require(r.particle.parallelMomentumKgMPerS==p.parallelMomentumKgMPerS &&
            r.particle.perpendicularMomentumKgMPerS==p.perpendicularMomentumKgMPerS,
            "stationary momentum lost its exact stored value");
    const Real distance=3.75L*Velocity(Exact(p,Flow::Static,0,0,0));
    Require(std::abs(r.displacementM-distance)<=2.e-15L*std::abs(distance),
            "incorrect signed static displacement");
  }
  std::cout<<"PASS A5 material static streaming\n";
}

Real ExactDisplacement(const Particle& p, Flow mode, Real rate, Real begin, Real duration) {
  // Composite Simpson in physical time on the analytic momentum path; a
  // different quadrature and different variables from the mover trapezoid.
  const int panels=128;
  Real sum=0;
  for (int i=0;i<=panels;++i) {
    const int coefficient=(i==0 || i==panels) ? 1 : ((i%2)==1 ? 4 : 2);
    sum+=coefficient*Velocity(Exact(p,mode,rate,begin,duration*i/panels));
  }
  return sum*duration/(3*panels);
}

void SmoothMaps() {
  const double begin=3.0, fullDuration=11.;
  for (auto flow : {Flow::PerpendicularExpansion, Flow::IncompressibleExtension}) {
    const double rate=flow==Flow::PerpendicularExpansion ? .009 : .0125;
    for (double pitch : {-.53,.37}) {
      const Particle p=MakeParticle(pitch);
      Real lastPar=0, lastPerp=0, lastDistance=0;
      // Fix the development orbit and test local third-order momentum and
      // displacement defects. The accumulated error of a second-order map
      // on a fixed time window decreases quadratically. The nonzero start
      // time in X catches use of a0 instead of a(t_mid).
      for (int count : {4,8,16,32,64,128}) {
        const double dt=fullDuration/(2*count);
        const auto r=A5::MapMaterialHalfStep(p,flow,rate,begin,dt,C);
        CheckMap(r);
        const auto exact=Exact(p,flow,rate,begin,dt);
        const Real par=std::abs(r.particle.parallelMomentumKgMPerS/exact.parallel-1);
        const Real perp=std::abs(r.particle.perpendicularMomentumKgMPerS/exact.perpendicular-1);
        const Real distance=std::abs(r.displacementM-ExactDisplacement(p,flow,rate,begin,dt));
        // Use an absolute displacement error to measure O(dt^3); dividing by
        // distance changes the expected local exponent by one.
        if (lastPar>0) {
          for (Real ratio : {lastPar/par,lastPerp/perp}) {
            const Real order=std::log2(ratio);
            Require(order>2.80L && order<3.20L,"single-call material error does not converge cubically");
          }
        }
        // For P, p_parallel is constant and v_parallel changes only via
        // gamma; its O(dt^3) trapezoid truncation can cancel the O(dt^4)
        // term from the computed final p_parallel on coarse intervals.
        // Test the declared trapezoid outright at every cut and check the
        // cubic asymptote at two additional shorter intervals.
        const Momentum final{r.particle.parallelMomentumKgMPerS,r.particle.perpendicularMomentumKgMPerS};
        const Real trap=dt*(Velocity(Exact(p,flow,rate,begin,0))+Velocity(final))/2;
        Require(std::abs(r.displacementM-trap)<16*std::numeric_limits<double>::epsilon()*std::abs(trap),
                "mover displacement differs from signed endpoint velocity trapezoid");
        if (count>=64) {
          const Real order=std::log2(lastDistance/distance);
          Require(order>2.80L && order<3.20L,"refined displacement does not converge cubically");
        }
        std::cout<<std::setprecision(10)<<"material="<<(flow==Flow::PerpendicularExpansion ? "P" : "X")
                 <<" pitch="<<pitch<<" half_dt_s="<<dt<<" relative_parallel_error="<<double(par)
                 <<" relative_perpendicular_error="<<double(perp)<<" displacement_error_m="<<double(distance)<<'\n';
        lastPar=par; lastPerp=perp; lastDistance=distance;
      }
    }
    // On an axis the pitch stays fixed. Include +/-1 and 0 explicitly so
    // recovering p_perp or assigning a sign to p_parallel cannot introduce
    // a spurious component. X still has a midpoint-time quadrature error.
    for (double pitch : {-1.,0.,1.}) {
      const auto p=MakeParticle(pitch);
      const auto r=A5::MapMaterialHalfStep(p,flow,rate,begin,.01,C);
      CheckMap(r);
      const auto ref=Exact(p,flow,rate,begin,.01);
      Require(std::abs(r.particle.parallelMomentumKgMPerS-ref.parallel)<=1e-12L*std::abs(ref.parallel) &&
              std::abs(r.particle.perpendicularMomentumKgMPerS-ref.perpendicular)<=1e-12L*std::abs(ref.perpendicular),
              "axis orbit disagrees with exact adiabatic map");
    }
  }
  std::cout<<"PASS A5 material expansion and strain\n";
}

void Refusals() {
  const auto p=MakeParticle(-.43);
  for (const auto& bad : {A5::MapMaterialHalfStep(p,Flow::Static,1,2,1,C),
                           A5::MapMaterialHalfStep(p,Flow::IncompressibleExtension,-1,0,2,C),
                           A5::MapMaterialHalfStep(p,Flow::Static,0,0,-2,C)}) {
    Require(!bad.status.ok() && bad.providerEvaluations==0 && bad.randomDraws==0 && bad.displacementM==0 &&
            bad.particle.parallelMomentumKgMPerS==p.parallelMomentumKgMPerS &&
            bad.particle.perpendicularMomentumKgMPerS==p.perpendicularMomentumKgMPerS,
            "rejected material input changed");
  }
  auto near=MakeParticle(1);
  near.perpendicularMomentumKgMPerS=1e-12*near.parallelMomentumKgMPerS;
  const auto staticNear=A5::MapMaterialHalfStep(near,Flow::Static,0,0,1,C);
  CheckMap(staticNear);
  Require(staticNear.particle.perpendicularMomentumKgMPerS==near.perpendicularMomentumKgMPerS,
          "static orbit lost a representable transverse component");
  const auto unresolved=A5::MapMaterialHalfStep(near,Flow::PerpendicularExpansion,.1,0,1,C);
  Require(unresolved.status.code==T::StatusCode::UnresolvedCoefficient &&
          unresolved.particle.perpendicularMomentumKgMPerS==near.perpendicularMomentumKgMPerS,
          "pitch decoding silently removed transverse momentum");
  std::cout<<"PASS A5 material refusals\n";
}
}
int main() {
  try { StaticStreaming(); SmoothMaps(); Refusals(); }
  catch (const std::exception& e) { std::cerr<<"A5.4 material probe: "<<e.what()<<'\n'; return 1; }
  return 0;
}
