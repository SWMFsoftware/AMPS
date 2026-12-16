#include "sep_coronal_cme/matched_shock_transport.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {

namespace CME = SEP::CoronalCME;

// Controlled SI fixtures. No event measurements enter these tests.
constexpr double particleMass = 1.67262192369e-27;
constexpr double lightSpeed = 299792458;
constexpr double pMin = 2e-21;
constexpr double cellWidth = 2e5;

CME::PlanarShockGrid Grid(std::size_t n, std::size_t np, double dx = cellWidth) {
  CME::PlanarShockGrid result;
  for (std::size_t i=0; i<=n; ++i)
    result.positionFacesM.push_back((static_cast<double>(i)-static_cast<double>(n/2)-0.5)*dx);
  for (std::size_t j=0; j<=np; ++j)
    result.momentumFacesSI.push_back(pMin*std::exp2(2.*j/np));
  return result;
}

CME::PlanarShockStep Step() {
  CME::PlanarShockStep s;
  s.durationS = 0.5;
  s.u1MPerS = 4e5;
  s.u2MPerS = 1e5;
  s.precursorM = 6e5;
  s.transitionM = 4e5;
  s.bohmUpstreamPerJ = 4e25;
  s.bohmDownstreamPerJ = 2e25;
  s.exteriorKappaAtPivotM2PerS = 4e11;
  s.exteriorPivotMomentumSI = pMin;
  return s;
}

void Require(bool valid, const std::string& reason) {
  if (!valid) throw std::runtime_error(reason);
}

// Compute stored energy independently from velocity and gamma of the
// representative momentum. Cell volumes are dx times the fixed tube area,
// already absorbed in the solver's number-per-metre unknown.
struct Inventory { long double number = 0; long double joules = 0; };
Inventory Sum(const CME::PlanarShockGrid& g, const std::vector<double>& density,
              std::size_t last) {
  const auto nx = g.positionFacesM.size()-1;
  Inventory result;
  for (std::size_t j=0; j+1<g.momentumFacesSI.size(); ++j) {
    const long double p = std::sqrt(g.momentumFacesSI[j]*g.momentumFacesSI[j+1]);
    const auto z = p/(particleMass*lightSpeed);
    const auto gamma = std::hypot(1.L,z);
    const long double joules = p*p/(particleMass*(gamma+1));
    for (std::size_t i=0; i<last; ++i) {
      const auto n = density[j*nx+i]*(g.positionFacesM[i+1]-g.positionFacesM[i]);
      result.number += n;
      result.joules += n*joules;
    }
  }
  return result;
}

double CheckFlux() {
  long double maxError = 0;
  // Set f0 and finite fD from a constant-current solution with a prescribed
  // flux. The three solutions include net escape, exact balance and return.
  for (double optical : {1e-5,0.01,0.5,1.,10.,100.}) {
    for (double current : {-1.,0.,1.,2.}) {
      const long double fd = 2;
      const long double f0 = fd + (fd+current)*std::expm1(static_cast<long double>(optical));
      const auto answer = CME::PlanarUpstreamCurrent(3,optical,fd,f0);
      Require(answer.ok(),answer.status.message);
      maxError = std::max(maxError,std::abs(answer.value-3.L*current)/(3*f0));
    }
  }
  const auto constant = CME::PlanarUpstreamCurrent(15,1e-150,2,2);
  Require(constant.ok() && constant.value == -30,"missed pure advection of equal densities");
  Require(!CME::PlanarUpstreamCurrent(3,0,1,1).ok(),"admitted a zero optical depth");
  Require(maxError <= 1e-8,"signed current fails the analytic limit");
  return static_cast<double>(maxError);
}

double CheckPartition() {
  auto g = Grid(161,32);
  const auto nx = g.positionFacesM.size()-1;
  auto s = Step();
  std::vector<double> mono(nx*32);
  // Start with an exterior pulse. The closest split sees a return, and the
  // seed pulse then also reaches the exterior. Change the split face while
  // the state is occupied. This changes only the algebraic partition.
  mono[60] = 1/cellWidth;
  auto split = mono;
  long double maxError = 0;
  long double maxBalance = 0;
  bool sawReturn = false;
  bool sawEscape = false;
  double downstream = 0;
  double upstream = 0;
  for (int t=0; t<260; ++t) {
    s.seedProtonsPerS = (t>=10 && t<50) || (t>=160 && t<200) ? 2. : 0.;
    // Time-dependent confinement at fixed interface ranges.
    s.bohmUpstreamPerJ = t>=120 ? 8e25 : 4e25;
    const bool cessation = t>=100 && t<160;
    s.u2MPerS = cessation ? s.u1MPerS : 1e5;
    s.splitFace = 0;
    const auto a = CME::AdvancePlanarShock(g,s,mono);
    Require(a.ok(),a.status.message);
    s.splitFace = t%2 ? 61 : 69;
    const auto b = CME::AdvancePlanarShock(g,s,split);
    Require(b.ok(),b.status.message);
    const auto prior = Sum(g,split,nx);
    const auto after = Sum(g,b.value.numberPerM,nx);
    const auto leftBefore = Sum(g,split,s.splitFace);
    const auto leftAfter = Sum(g,b.value.numberPerM,s.splitFace);
    const auto& ledger = b.value.balance;
    long double splitSum = 0;
    Require(a.value.interfaceByMomentum.empty() && b.value.interfaceByMomentum.size() == 32,
            "missing directional numerical transfers");
    for (const auto& exchange : b.value.interfaceByMomentum)
      splitSum += static_cast<long double>(exchange.towardUpstream)-exchange.towardDownstream;
    Require(std::abs(splitSum-ledger.splitUpstreamNet)<=1e-12L,
            "per-bin transfers do not reproduce the signed interface current");
    if (cessation)
      Require(ledger.shockWorkJ == 0 && ledger.seeds == 0,
              "an equal-flow pause supplied particles or shock work");
    const auto input = prior.number+ledger.seeds;
    const auto output = after.number+ledger.upstreamExit+ledger.downstreamExit+ledger.momentumExit;
    const auto energyIn = prior.joules+ledger.seedEnergyJ+ledger.shockWorkJ;
    const auto energyOut = after.joules+ledger.upstreamEnergyJ+ledger.downstreamEnergyJ+
        ledger.momentumExitEnergyJ;
    sawReturn = sawReturn || ledger.splitUpstreamNet < -1e-5;
    sawEscape = sawEscape || ledger.splitUpstreamNet > 1e-5;
    downstream += ledger.downstreamExit;
    upstream += ledger.upstreamExit;
    maxBalance = std::max({maxBalance,
        std::abs(input-output)/input, std::abs(energyIn-energyOut)/energyIn,
        std::abs(leftAfter.number-leftBefore.number+ledger.upstreamExit-ledger.splitUpstreamNet)/input,
        std::abs(leftAfter.joules-leftBefore.joules+ledger.upstreamEnergyJ-ledger.splitUpstreamNetJ)/energyIn});
    // Compare all cell averages and the whole-volume ledger. Normalize the
    // L1 state difference by the current total population rather than
    // amplifying roundoff in individually tiny tail cells.
    long double difference = 0;
    for (std::size_t i=0; i<mono.size(); ++i)
      difference += cellWidth*std::abs(a.value.numberPerM[i]-b.value.numberPerM[i]);
    maxError = std::max(maxError,difference/after.number);
    mono = a.value.numberPerM;
    split = b.value.numberPerM;
  }
  Require(sawReturn && sawEscape && downstream > 0 && upstream > 0,
          "fixture lacked two-way flux or remote losses");
  Require(maxBalance <= 1e-8,"state and boundary ledgers do not close");
  Require(maxError <= 1e-12,"moving the partition changed the controlled solution");
  s.splitFace = nx/2;
  const auto rejected = CME::AdvancePlanarShock(g,s,split);
  Require(!rejected.ok() && rejected.value.numberPerM.empty(),"invalid split published a state");
  s.splitFace = 0;
  s.u2MPerS = s.u1MPerS;
  s.seedProtonsPerS = 1;
  Require(!CME::AdvancePlanarShock(g,s,split).ok(),"seeded an equal-flow slice");
  std::cout << " ledger_error=" << static_cast<double>(maxBalance);
  return static_cast<double>(maxError);
}

struct SteadyError { double slope; double work; };
SteadyError SteadySpectrum(std::size_t np) {
  // With the remote boundary fully separated in diffusion lengths, the
  // converged shock trace has dN/dlnp proportional to p^(3-q). Far-downstream
  // density is spatially flat. A large implicit step approximates steady
  // balance while retaining small positive storage in the matrix.
  const auto g = Grid(401,np);
  const auto nx = g.positionFacesM.size()-1;
  const auto shock = nx/2;
  auto s = Step();
  s.precursorM = 3.5e7;
  s.transitionM = 4e6;
  s.durationS = 1e9;
  s.seedProtonsPerS = 1;
  const auto result = CME::AdvancePlanarShock(g,s,std::vector<double>(nx*np));
  Require(result.ok(),result.status.message);
  const auto& f = result.value.numberPerM;
  const auto q = 3*s.u1MPerS/(s.u1MPerS-s.u2MPerS);
  const auto a = f[shock+nx*(np/4)];
  const auto b = f[shock+nx*(3*np/4)];
  const auto spectralError = std::abs(std::log(b/a)/std::log(2.)-(3-q));
  Require(std::abs(f[shock+1+nx*(3*np/4)]/b-1)<1e-5,
          "steady downstream did not recover the zero-gradient solution");
  // Reconstruct the continuous pressure work independently of the
  // discrete energy differences used in the ledger. With the area
  // included in f, it is (u1-u2)*dt*integral(p*v*f dlnp)/3.
  long double work = 0;
  for (std::size_t j=0; j<np; ++j) {
    const auto p = std::sqrt(g.momentumFacesSI[j]*g.momentumFacesSI[j+1]);
    const auto v = p/std::hypot(particleMass,p/lightSpeed);
    work += p*v*f[shock+nx*j];
  }
  work *= (s.u1MPerS-s.u2MPerS)*s.durationS/3;
  return {spectralError,static_cast<double>(std::abs(result.value.balance.shockWorkJ/work-1))};
}

double CheckSteady() {
  const auto coarse = SteadySpectrum(64);
  const auto fine = SteadySpectrum(256);
  Require(fine.slope < 0.006 && fine.slope <= 0.4*coarse.slope,
          "compression spectrum did not converge to DSA limit");
  Require(fine.work < 0.01 && fine.work <= 0.4*coarse.work,
          "discrete shock work did not converge to the pressure integral");
  std::cout << " pressure_work_error=" << fine.work;
  return fine.slope;
}

double ExteriorPulse(std::size_t refinement) {
  // The exact unbounded solution for the exterior with constant u and
  // kappa is a Gaussian translated by u*t with variance sigma0²+2*k*t.
  // Integrate it over cells because the solver stores cell averages.
  // The layer and remote absorber lie more than eight standard deviations
  // from the pulse throughout the test, so their effect is negligible
  // compared with the declared discrete error allocation.
  auto g = Grid(400*refinement+1,1,cellWidth/refinement);
  g.momentumFacesSI = {pMin/1.001,pMin*1.001};
  const auto nx = g.positionFacesM.size()-1;
  auto s = Step();
  const auto nsteps = 16*refinement;
  s.durationS = 4./nsteps;
  const auto exact = [&](double time, std::size_t i) {
    const double mean = -17e6+s.u1MPerS*time;
    const double scale = std::sqrt(2*(3e5*3e5+2*s.exteriorKappaAtPivotM2PerS*time));
    return 0.5*(std::erf((g.positionFacesM[i+1]-mean)/scale)-
                std::erf((g.positionFacesM[i]-mean)/scale));
  };
  std::vector<double> state(nx);
  for (std::size_t i=0; i<nx; ++i)
    state[i] = exact(0,i)/(g.positionFacesM[i+1]-g.positionFacesM[i]);
  for (std::size_t t=0; t<nsteps; ++t) {
    const auto next = CME::AdvancePlanarShock(g,s,state);
    Require(next.ok(),next.status.message);
    state = next.value.numberPerM;
  }
  long double error = 0;
  for (std::size_t i=0; i<nx; ++i)
    error += std::abs(state[i]*(g.positionFacesM[i+1]-g.positionFacesM[i])-exact(4,i));
  return static_cast<double>(error);
}

double CheckTransient() {
  const auto coarse = ExteriorPulse(1);
  const auto fine = ExteriorPulse(4);
  Require(fine <= 0.015 && fine <= 0.4*coarse,
          "transient transport did not converge to the independent cell-integrated solution");
  return fine;
}

double CheckProfile() {
  // Deliberately bring the absorbing *remote* boundary close enough to
  // control the steady profile. There is no absorbing condition at either
  // end of the transition in kappa. Integrate the optical depth directly
  // by midpoint quadrature on a distinct mesh.
  const auto g = Grid(81,128,25000);
  const auto nx = g.positionFacesM.size()-1;
  const auto shock = nx/2;
  auto s = Step();
  s.durationS = 1e9;
  s.seedProtonsPerS = 1;
  const auto result = CME::AdvancePlanarShock(
      g,s,std::vector<double>(nx*(g.momentumFacesSI.size()-1)));
  Require(result.ok(),result.status.message);
  double maxError = 0;
  constexpr int intervals = 10000;
  for (std::size_t j : {5,31,63,85}) {
    const auto p = std::sqrt(g.momentumFacesSI[j]*g.momentumFacesSI[j+1]);
    const auto speed = [](double pSI) { return pSI/std::hypot(particleMass,pSI/lightSpeed); };
    const auto bohm = s.bohmUpstreamPerJ*p*speed(p);
    const auto exterior = s.exteriorKappaAtPivotM2PerS*speed(p)/speed(pMin)*std::cbrt(p/pMin);
    const auto integrate = [&](double x0, double x1) {
      const auto dx = (x1-x0)/intervals;
      double sum = 0;
      for (int i=0; i<intervals; ++i) {
        const auto w = std::clamp((-(x0+(i+0.5)*dx)-s.precursorM)/s.transitionM,0.,1.);
        const auto blend = w*w*(3-2*w);
        sum += s.u1MPerS/bohm*std::pow(bohm/exterior,blend);
      }
      return dx*sum;
    };
    const auto xLeft = g.positionFacesM.front();
    const auto total = integrate(xLeft,0);
    const auto trace = result.value.numberPerM[j*nx+shock];
    for (std::size_t i : {3,12,21,32}) {
      const auto x = (g.positionFacesM[i]+g.positionFacesM[i+1])/2;
      const auto integral = integrate(xLeft,x);
      const auto expected = std::expm1(integral)/std::expm1(total);
      maxError = std::max(maxError,std::abs(result.value.numberPerM[j*nx+i]/trace-expected));
    }
  }
  Require(maxError <= 1e-7,"near-shock profile disagrees with independent spatial resistance");
  return maxError;
}

CME::ShockTubeMetric RadialMetric(const CME::PlanarShockGrid& grid, double radius,
                                  double volumeRatio = 1, double divergence = 0) {
  CME::ShockTubeMetric metric;
  metric.shockNormalAreaM2 = 1;
  for (double x : grid.positionFacesM) {
    const auto r = radius-x;
    metric.faceAreaM2.push_back(r*r/(radius*radius));
    metric.faceRelativeVelocityMPerS.push_back(0);
  }
  for (std::size_t i=0; i+1<grid.positionFacesM.size(); ++i) {
    const auto lo = radius-grid.positionFacesM[i+1];
    const auto hi = radius-grid.positionFacesM[i];
    const auto volume = (hi-lo)*(hi*hi+hi*lo+lo*lo)/(3*radius*radius);
    metric.beginVolumeM3.push_back(volume);
    metric.endVolumeM3.push_back(volume*volumeRatio);
    metric.smoothDivergencePerS.push_back(divergence);
  }
  return metric;
}

double RadialPulse(std::size_t refinement) {
  // For A=(r/R)^2 and constant kappa, r*g satisfies the heat equation.
  // A Gaussian in r*g remains Gaussian with variance sigma0^2+2*kappa*t.
  // Integrate r times this Gaussian to compare represented cell counts
  // rather than evaluating a point value at each cell center.
  const double radius = 2.5*6.957e8;
  auto g = Grid(240*refinement+1,1,4e6/refinement);
  g.momentumFacesSI = {pMin/1.001,pMin*1.001};
  const auto metric = RadialMetric(g,radius);
  const auto nx = metric.beginVolumeM3.size();
  auto s = Step();
  s.u2MPerS = s.u1MPerS;
  s.precursorM = 1e8;
  s.transitionM = 1e8;
  const double r0 = radius+2.4e8;
  const double kappa = 2e11;
  const double width0 = 2e7;
  const double pivotSpeed = pMin/std::hypot(particleMass,pMin/lightSpeed);
  s.bohmUpstreamPerJ = s.bohmDownstreamPerJ = kappa/(pMin*pivotSpeed);
  s.exteriorKappaAtPivotM2PerS = kappa;
  const auto steps = 8*refinement;
  s.durationS = 2400./steps;
  const auto exact = [&](double t,std::size_t i) {
    const auto sigma = std::sqrt(width0*width0+2*kappa*t);
    const auto primitive = [&](double r) {
      const auto z = (r-r0)/sigma;
      return 0.5*std::erfc(-z/std::sqrt(2.))-
          (sigma/r0)*std::exp(-z*z/2)/std::sqrt(2*std::acos(-1.));
    };
    return primitive(radius-g.positionFacesM[i])-primitive(radius-g.positionFacesM[i+1]);
  };
  std::vector<double> state(nx);
  for (std::size_t i=0; i<nx; ++i) state[i] = exact(0,i)/metric.beginVolumeM3[i];
  for (std::size_t t=0; t<steps; ++t) {
    const auto next = CME::AdvanceTubeShock(g,s,metric,state);
    Require(next.ok(),next.status.message);
    state = next.value.numberPerM3;
  }
  double error = 0;
  for (std::size_t i=0; i<nx; ++i)
    error += std::abs(metric.endVolumeM3[i]*state[i]-exact(2400,i));
  return error;
}

double CheckRadialPulse() {
  const auto coarse = RadialPulse(1);
  const auto fine = RadialPulse(4);
  Require(fine < 0.02 && fine <= 0.4*coarse,
          "tube pulse did not converge to the spherical diffusion solution");
  return fine;
}

double CheckSmoothWork() {
  // An expanding material cell with plasma comoving faces has volume
  // ratio exp(theta*dt). A chosen shift of one full logarithmic bin
  // yields independent counts and energy for p ~ rho^(1/3), including
  // cooling out of the lowest modeled momentum bin.
  const auto g = Grid(51,8);
  auto s = Step();
  s.u2MPerS = s.u1MPerS;
  s.exteriorKappaAtPivotM2PerS = 1e-12;
  s.bohmUpstreamPerJ = s.bohmDownstreamPerJ = 1e-2;
  const auto period = std::log(g.momentumFacesSI[2]/g.momentumFacesSI[1]);
  const auto metric = RadialMetric(g,2.5*6.957e8,std::exp(3*period),3*period/s.durationS);
  const auto nx = metric.beginVolumeM3.size();
  const auto i = nx/2;
  std::vector<double> state(nx*8);
  state[2*nx+i] = 2/metric.beginVolumeM3[i];
  state[i] = 1/metric.beginVolumeM3[i];
  const auto next = CME::AdvanceTubeShock(g,s,metric,state);
  Require(next.ok(),next.status.message);
  const auto& b = next.value.balance;
  const auto count = metric.endVolumeM3[i]*next.value.numberPerM3[nx+i];
  const auto error = std::max(std::abs(count-2),std::abs(b.smoothLowerExit-1));
  const auto energy = [](double p) {
    return p*p/(particleMass*(1+std::hypot(1.,p/(particleMass*lightSpeed))));
  };
  const auto e0 = energy(std::sqrt(g.momentumFacesSI[0]*g.momentumFacesSI[1]));
  const auto e1 = energy(std::sqrt(g.momentumFacesSI[1]*g.momentumFacesSI[2]));
  const auto e2 = energy(std::sqrt(g.momentumFacesSI[2]*g.momentumFacesSI[3]));
  const auto expectedWork = 2*(e1-e2)+energy(g.momentumFacesSI.front())-e0;
  Require(error < 1e-10 && b.shockWorkJ == 0 &&
          std::abs(b.smoothWorkJ/expectedWork-1) < 1e-10,
          "volume, momentum shift or smooth work ledger is inconsistent");
  auto invalid = metric;
  invalid.endVolumeM3[i] = 0;
  Require(!CME::AdvanceTubeShock(g,s,invalid,state).ok(),"degenerate swept volume admitted");
  return error;
}

double CheckSpatialDiffusion() {
  // Manufacture a one-step solution with spatially varying kappa=c*r
  // (c in m/s, r in metres) and zero advective flux. The independent face
  // conductance is A*c/ln(r_right/r_left). Assemble the old density from
  // the exact backward-Euler balance for a chosen new profile.
  const CME::PlanarShockGrid grid{{-4e6,-2e6,-1e5,3e5,4e5}, {pMin,2*pMin,4*pMin}};
  CME::PlanarShockStep step;
  step.durationS = 0.025;
  step.u1MPerS = step.u2MPerS = 4e5;
  step.precursorM = step.transitionM = 1e6;
  const double centers[] = {-4e6,-3e6,-1.05e6,0,3.5e5};
  const std::vector<double> target{2,3,4,5,6,4,2,1};
  auto initial = target;
  CME::ShockTubeMetric metric;
  metric.shockNormalAreaM2 = 2;
  metric.faceAreaM2 = {1,1.5,1.8,2,2.5};
  metric.faceRelativeVelocityMPerS.assign(5,0);
  metric.smoothDivergencePerS.assign(4,0);
  for (std::size_t i=0; i<4; ++i) {
    const double dx = grid.positionFacesM[i+1]-grid.positionFacesM[i];
    metric.beginVolumeM3.push_back(dx*(metric.faceAreaM2[i]+metric.faceAreaM2[i+1])/2);
  }
  metric.endVolumeM3 = metric.beginVolumeM3;
  for (std::size_t j=0; j<2; ++j) {
    const double c = 1e5*(j+1);
    double current[5] = {};
    for (std::size_t i=0; i<4; ++i) {
      const double resistance = std::log((5e6+centers[i+1])/(5e6+centers[i]))/c;
      metric.diffusionResistanceSPerM.push_back(resistance);
      const double left = i ? target[j*4+i-1] : 0;
      current[i] = metric.faceAreaM2[i]*(left-target[j*4+i])/resistance;
    }
    for (std::size_t i=0; i<4; ++i)
      initial[j*4+i] += step.durationS*(current[i+1]-current[i])/metric.beginVolumeM3[i];
  }
  const auto updated = CME::AdvanceTubeShock(grid,step,metric,initial);
  Require(updated.ok(),updated.status.message);
  double error = 0;
  for (std::size_t i=0; i<target.size(); ++i)
    error = std::max(error,std::abs(updated.value.numberPerM3[i]-target[i]));
  Require(error < 1e-12 && updated.value.balance.upstreamExit > 0,
          "spatial resistance profile failed the manufactured finite-volume balance");
  metric.diffusionResistanceSPerM.back() = 0;
  Require(!CME::AdvanceTubeShock(grid,step,metric,initial).ok(),
          "invalid resistance silently fell back to the pivot coefficient");
  return error;
}

double CheckAbsorbingTubeEnd() {
  // A pulse in the last cell of a tube with an outward-moving end. Areas
  // are m^2, face speeds m/s relative to the mesh, and weights are numbers
  // of protons. Use the stationary optical-depth solution for the
  // independent ratio of terminal flux to the accepted last-cell density.
  auto g=Grid(5,1);
  auto s=Step();
  s.precursorM=s.transitionM=1e5;
  s.u2MPerS=s.u1MPerS;
  const std::vector<double> n{0,0,0,0,1};
  CME::ShockTubeMetric m;
  m.beginVolumeM3.assign(5,cellWidth);
  m.endVolumeM3=m.beginVolumeM3;
  m.endVolumeM3.back()+=1500*s.durationS;
  m.faceAreaM2.assign(6,1.);
  m.faceRelativeVelocityMPerS.assign(6,s.u1MPerS);
  m.faceRelativeVelocityMPerS.back()-=1500;
  m.smoothDivergencePerS.assign(5,0);
  m.shockNormalAreaM2=1.;
  m.diffusionResistanceSPerM.assign(5,1.e-6);
  const auto outflow=CME::AdvanceTubeShock(g,s,m,n);
  Require(outflow.ok(),outflow.status.message);
  const double u=m.faceRelativeVelocityMPerS.back();
  const double resistance=2.e-7;
  m.absorbingEndResistanceSPerM={resistance};
  const auto absorbed=CME::AdvanceTubeShock(g,s,m,n);
  Require(absorbed.ok(),absorbed.status.message);
  const double expected=u*s.durationS*absorbed.value.numberPerM3.back()
                           /(1-std::exp(-u*resistance));
  const double residual=std::abs(absorbed.value.balance.downstreamExit/expected-1);
  Require(residual<1.e-12 && absorbed.value.balance.downstreamExit>
      outflow.value.balance.downstreamExit,"bad fitted absorbing-end flux");
  // A stationary inner boundary in outward wind sees negative downstream
  // relative velocity. Only the explicit empty-exterior mode may admit it.
  m.faceRelativeVelocityMPerS.back()=-u;
  Require(!CME::AdvanceTubeShock(g,s,m,n).ok(),"implicit downstream inflow accepted");
  m.emptyDownstreamInflow=true;
  const auto inward=CME::AdvanceTubeShock(g,s,m,n);
  Require(inward.ok(),inward.status.message);
  const double inwardFlux=u*s.durationS*inward.value.numberPerM3.back()/std::expm1(u*resistance);
  Require(std::abs(inward.value.balance.downstreamExit/inwardFlux-1)<1.e-12,
          "absorber failed to preserve the signed drift against a vacuum");
  m.absorbingEndResistanceSPerM.clear();
  const auto vacuum=CME::AdvanceTubeShock(g,s,m,n);
  Require(vacuum.ok() && vacuum.value.balance.downstreamExit==0.,
          "zero-gradient inner cap supplied SEP inflow");
  m.absorbingEndResistanceSPerM={0};
  Require(!CME::AdvanceTubeShock(g,s,m,n).ok(),"invalid end diffusion was accepted");
  return residual;
}

double CheckSeedAndShockCurrent() {
  // For one compressed cell, the upward face crosses p_{j+1} at the
  // bin-integrated density divided by its width in log momentum. Keep
  // smooth divergence off to make this check independent of remapping.
  auto g=Grid(21,3);
  auto s=Step();
  s.seedProtonsPerS=5.;
  s.upperSeedFraction=.25;
  CME::ShockTubeMetric m;
  m.beginVolumeM3.assign(21,cellWidth);
  m.endVolumeM3=m.beginVolumeM3;
  m.faceAreaM2.assign(22,1.);
  m.faceRelativeVelocityMPerS.assign(22,s.u1MPerS);
  std::fill(m.faceRelativeVelocityMPerS.begin()+11,m.faceRelativeVelocityMPerS.end(),s.u2MPerS);
  m.smoothDivergencePerS.assign(21,0);
  m.shockNormalAreaM2=1.;
  const std::vector<double> initial(63,0.);
  const auto update=CME::AdvanceTubeShock(g,s,m,initial);
  Require(update.ok(),update.status.message);
  const auto kinetic=[](double p){
    return p*p/(particleMass*(1+std::hypot(1.,p/(particleMass*lightSpeed))));
  };
  const double seedEnergy=s.seedProtonsPerS*s.durationS*
      (.75*kinetic(std::sqrt(g.momentumFacesSI[0]*g.momentumFacesSI[1]))
       +.25*kinetic(std::sqrt(g.momentumFacesSI[1]*g.momentumFacesSI[2])));
  Require(std::abs(update.value.balance.seedEnergyJ/seedEnergy-1)<1.e-12,
          "seed energy was not split between the momentum centres");
  double err=0;
  for (std::size_t j=0;j<3;++j) {
    const double expected=s.durationS*(s.u1MPerS-s.u2MPerS)*update.value.numberPerM3[21*j+10]/
        (3*std::log(g.momentumFacesSI[j+1]/g.momentumFacesSI[j]));
    Require(expected>0,"fixture did not accelerate an occupied bin");
    err=std::max(err,std::abs(update.value.shockUpwardNumber.at(j)/expected-1));
  }
  Require(err<1.e-12,"momentum-face counts omit shock compression");
  // With a mark at face 2 the population below the face is unchanged.
  // The copy stops before entering the final bin, which has no seeds.
  s.markedShockMomentumFace=2;
  const auto marked=CME::AdvanceTubeShock(g,s,m,initial);
  Require(marked.ok(),marked.status.message);
  Require(std::abs(marked.value.balance.markedShockExit/
                   update.value.shockUpwardNumber[1]-1)<1.e-12 &&
          marked.value.shockUpwardNumber[2]==0. &&
          marked.value.balance.markedShockExitEnergyJ>0.,
          "first-crossing copy did not stop at the marked shock momentum face");
  return err;
}

double CheckVolumeRemap() {
  // The new middle cell overlaps volumes 2, 4 and 1 of the three old
  // cells. Check a constant momentum bin and a nonconstant bin, with
  // reference weights from direct piecewise-constant integration.
  const std::vector<double> oldEdges{0,3,7,10}, newEdges{0,1,8,10};
  const std::vector<double> oldDensity{2,2,2, 1,5,3};
  const auto remap = CME::RemapShockTubeVolumes(oldEdges,newEdges,oldDensity);
  Require(remap.ok(),remap.status.message);
  const std::vector<double> expected{2,2,2, 1,25./7,3};
  double error = 0;
  for (std::size_t i=0; i<expected.size(); ++i)
    error = std::max(error,std::abs(remap.value[i]-expected[i]));
  Require(error <= 1e-13,"volume overlap lost a constant or redistributed the wrong weight");
  const auto rejected = CME::RemapShockTubeVolumes(oldEdges,{0,2,9},oldDensity);
  Require(!rejected.ok() && rejected.value.empty(),"rezone silently changed the physical domain");
  return error;
}

double AccelerationTimeError(int refine) {
  // For constant kappa_i/u_i² = b/4 on both sides, stationary planar DSA
  // gives exp[-a(sqrt(1+b*s)-1)] for the Laplace transform of the
  // normalized acceleration-time density. This is inverse Gaussian with
  // mean a*b/2 and shape a²*b/2. Compare the step-source shock spectrum
  // against that CDF, including times below the mean acceleration time.
  constexpr double dx=.5, u1=4., u2=1.1428571428571429, tau=1.;
  const std::size_t nx=241*refine-((refine%2)==0), np=96*refine;
  const auto g=Grid(nx,np,dx/refine);
  const auto shock=nx/2, seed=np/8, sample=5*np/8;
  const auto momentum=[&](std::size_t j) { return std::sqrt(g.momentumFacesSI[j]*g.momentumFacesSI[j+1]); };
  auto s=Step();
  s.durationS=.25/refine;
  s.u1MPerS=u1;
  s.u2MPerS=u2;
  s.precursorM=1.;
  s.transitionM=1.;
  s.seedProtonsPerS=1.;
  s.seedBin=seed;
  CME::ShockTubeMetric m;
  m.beginVolumeM3.assign(nx,dx/refine);
  m.endVolumeM3=m.beginVolumeM3;
  m.faceAreaM2.assign(nx+1,1.);
  m.faceRelativeVelocityMPerS.assign(nx+1,u1);
  std::fill(m.faceRelativeVelocityMPerS.begin()+shock+1,m.faceRelativeVelocityMPerS.end(),u2);
  m.smoothDivergencePerS.assign(nx,0.);
  m.shockNormalAreaM2=1.;
  for (std::size_t j=0;j<np;++j)
    for (std::size_t i=0;i<nx;++i) {
      const double u=i<=shock?u1:u2;
      m.diffusionResistanceSPerM.push_back(dx/refine/(tau*u*u)*(i==0?.5:1.));
    }
  const double b=4*tau, logSpan=std::log(momentum(sample)/momentum(seed));
  const double a=1.5*(u1+u2)*logSpan/(u1-u2), mu=a*b/2, lambda=a*a*b/2;
  const auto cdf=[&](double t) {
    const double z=std::sqrt(lambda/t), scale=std::sqrt(2.);
    return .5*std::erfc(-z*(t/mu-1)/scale)+std::exp(2*lambda/mu)*.5*std::erfc(z*(t/mu+1)/scale);
  };
  std::vector<double> state(nx*np,0.);
  double samples[3]{};
  for (int step=1;step<=128*refine;++step) {
    auto result=CME::AdvanceTubeShock(g,s,m,state);
    Require(result.ok(),result.status.message);
    state=std::move(result.value.numberPerM3);
    if (step==12*refine) samples[0]=state[sample*nx+shock];
    if (step==24*refine) samples[1]=state[sample*nx+shock];
    if (step==48*refine) samples[2]=state[sample*nx+shock];
  }
  double error=0.;
  for (int i=0;i<3;++i)
    error=std::max(error,std::abs(samples[i]/state[sample*nx+shock]-cdf(3.*(1<<i))/cdf(32.)));
  return error;
}

double CheckAccelerationTimeTail() {
  const double coarse=AccelerationTimeError(1), fine=AccelerationTimeError(2);
  std::cout<<" coarse_cdf_error="<<coarse<<" refined_cdf_error="<<fine;
  Require(fine<.04 && fine<.8*coarse,"step-source acceleration tail missed the analytic CDF or failed to converge");
  return fine;
}

}  // namespace

int main(int argc, char** argv) {
  struct Case { const char* name; double (*run)(); };
  const Case cases[] = {{"BDAY-P01",CheckFlux},{"BDAY-P02",CheckPartition},
                        {"BDAY-P03",CheckSteady},{"BDAY-P04",CheckTransient},
                        {"BDAY-P05",CheckProfile},{"BDAY-P06",CheckRadialPulse},
                        {"BDAY-P07",CheckSmoothWork},{"BDAY-P08",CheckSpatialDiffusion},
                        {"BDAY-P09",CheckVolumeRemap},{"BDAY-P10",CheckAbsorbingTubeEnd},
                        {"BDAY-P11",CheckSeedAndShockCurrent},{"BDAY-P12",CheckAccelerationTimeTail}};
  if (argc != 2) return 2;
  bool selected = false;
  bool failed = false;
  for (const auto& item : cases) {
    if (std::string(argv[1]) != "--all" && std::string(argv[1]) != item.name) continue;
    selected = true;
    const auto start = std::chrono::steady_clock::now();
    try {
      const auto metric = item.run();
      const auto elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
      std::cout << "\n[" << item.name << "] PASS metric=" << std::setprecision(10)
                << metric << " wall_s=" << elapsed << '\n';
    } catch (const std::runtime_error& failure) {
      std::cout << "\n[" << item.name << "] FAIL " << failure.what() << '\n';
      failed = true;
    }
  }
  return selected ? (failed ? 1 : 0) : 2;
}
