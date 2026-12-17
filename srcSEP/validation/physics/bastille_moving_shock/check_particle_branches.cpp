// Controlled finite-volume continuation through a 64-minute window, on
// either the original plane or a prescribed curved, evolving tube.
#include "sep_coronal_cme/constants.h"
#include "sep_coronal_cme/matched_shock_transport.h"
#include "curved_spacecraft_observer.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {
namespace CME = SEP::CoronalCME;
namespace K = CME::Constants;

constexpr int joinS = 90;
constexpr int endS = joinS + 64*60;
constexpr int exposureS = 300;
constexpr double areaM2 = 1e6, spacingM = 3e7, seedRate = 1e5;
constexpr double upstreamMPerS = 1.2e6, downstreamMPerS = 4e5;
constexpr double passiveKappaM2PerS = 1.5e14, shockKappaM2PerS = 4e13;
constexpr double initialRadiusM = 1e10, centreSpeedMPerS = 1.55e6;
constexpr double expansionPerS = 1.e-4, observerSpeedRelativeMPerS = 2.e4;
constexpr double crossingS = 653.25;
using Position = Bastille::CurvedSpacecraftStep::Position;
// Moving through a stationary particle frame is represented by fixed cell
// geometry in shock coordinates and prescribed face-relative advection.
enum class Arm { Passive, Existing, Combined, Fresh, Reassembled };
enum Ledger {
  Seeds, SpatialExit, MomentumExit, SeedJ, ShockJ, SpatialExitJ, MomentumExitJ,
  SmoothJ, SmoothExit, SmoothExitJ, LedgerSize
};
using Budget = std::array<double, LedgerSize>;

void Require(bool ok, const char* message) {
  if (!ok) throw std::runtime_error(message);
}

bool Nonnegative(double value) { return std::isfinite(value) && value >= 0.; }

struct State {
  int elapsedS = 0;
  std::vector<double> density, partial, fluence;
  Budget ledger{};
  // Covered time in lower and upper radius, for completed and unfinished
  // exposures. The physical history can remain at one side for a whole cut.
  std::array<double,4> coverage{};
};

// Sample bin-integrated concentration [m^-3]. The curved fixture uses
// the same chord exposure operator as the coronal material-tube check.
// Fluence here is concentration integrated in time [s m^-3] for the two
// radial sides. It is the input to a detector response transformation.
struct Tube {
  CME::PlanarShockGrid grid;
  CME::ShockTubeMetric active, passive;
  std::vector<double> energyJ;
  std::size_t cells = 49, bins = 24, observer = 27;
  int stepS;
  bool curved;
  std::vector<Position> referenceFaces;

  explicit Tube(int step,bool moving=false) : stepS(step),curved(moving) {
    Require(stepS == 15 || stepS == 30, "step must be 15 or 30 seconds");
    for (std::size_t i = 0; i <= cells; ++i)
      grid.positionFacesM.push_back((static_cast<double>(i)-24.5)*spacingM);
    for (std::size_t j = 0; j <= bins; ++j)
      grid.momentumFacesSI.push_back(1e-21*std::pow(2.,static_cast<double>(j)/4.));
    constexpr double restJ = K::kProtonMassKg*K::kSpeedOfLightMPerS*K::kSpeedOfLightMPerS;
    for (std::size_t j = 0; j < bins; ++j) {
      const double pc = std::sqrt(grid.momentumFacesSI[j]*grid.momentumFacesSI[j+1])*
                        K::kSpeedOfLightMPerS;
      energyJ.push_back((pc*pc)/(std::hypot(pc,restJ)+restJ));
    }
    if (curved) {
      // Build equal-length chords in outward radial order with the centre
      // of chord 24 at the origin. The central chords are radial so the
      // moving observer lies on the line with an analytically known shock
      // passage even while its neighbours slide across the sight line.
      // Rotate the outer chords through two transverse directions.
      referenceFaces.push_back({-24.5*spacingM,0.,0.});
      for (std::size_t i=0; i<cells; ++i) {
        const int offset=static_cast<int>(i)-24;
        const double y=std::abs(offset)<=3?0.:.024*(std::abs(offset)-3);
        const double z=.5*y*std::sin(.2*offset);
        const auto& a=referenceFaces.back();
        referenceFaces.push_back({a[0]+spacingM*std::sqrt(1-y*y-z*z),
                                  a[1]+spacingM*y,a[2]+spacingM*z});
      }
      const auto centre=referenceFaces[24];
      for (auto& x : referenceFaces) {
        x[0]-=centre[0]+spacingM/2;
        x[1]-=centre[1];
        x[2]-=centre[2];
      }
    }
    for (auto* metric : {&active,&passive}) {
      metric->beginVolumeM3.assign(cells,areaM2*spacingM);
      metric->endVolumeM3 = metric->beginVolumeM3;
      metric->faceAreaM2.assign(cells+1,areaM2);
      metric->smoothDivergencePerS.assign(cells,0.);
      metric->faceRelativeVelocityMPerS.assign(cells+1,upstreamMPerS);
      metric->shockNormalAreaM2 = areaM2;
    }
    for (std::size_t i = 25; i <= cells; ++i)
      active.faceRelativeVelocityMPerS[i] = downstreamMPerS;
    // Full face resistance is integral(ds/kappa) in s/m. The absorbing
    // upstream cap uses one half cell and the far downstream face has
    // zero diffusive gradient in every arm. The active layer replaces
    // the ambient diffusivity on the faces adjacent to the shock.
    for (std::size_t j = 0; j < bins; ++j) {
      for (std::size_t i = 0; i < cells; ++i) {
        const double distanceM = (i == 0 ? .5 : 1.)*spacingM;
        active.diffusionResistanceSPerM.push_back(distanceM/
            ((i >= 20 && i <= 28) ? shockKappaM2PerS : passiveKappaM2PerS));
        passive.diffusionResistanceSPerM.push_back(distanceM/passiveKappaM2PerS);
      }
    }
  }

  State Empty(int t) const {
    const auto channels=curved?2*bins:bins;
    return {t,std::vector<double>(cells*bins),std::vector<double>(channels),
            std::vector<double>(channels),{},{}};
  }

  double Scale(double t) const { return curved ? 1+expansionPerS*t : 1.; }
  double Volume(double t) const {
    const double a=Scale(t);
    return areaM2*spacingM*a*a*a;
  }
  std::vector<Position> Faces(double t) const {
    auto x=referenceFaces;
    for (auto& face : x) {
      for (double& value : face) value*=Scale(t);
      face[0]+=initialRadiusM+centreSpeedMPerS*t;
    }
    return x;
  }
  Position Observer(double t) const {
    return {initialRadiusM+centreSpeedMPerS*t+observerSpeedRelativeMPerS*(crossingS-t),0.,0.};
  }

  std::string Identity() const {
    // Serialized identity binds the replay to the fixture profile, grid,
    // transport coefficients and sample cadence. This deterministic tube
    // has one flux label and owns no stochastic random stream.
    std::ostringstream out;
    out<<std::setprecision(std::numeric_limits<double>::max_digits10)
       <<"bastille-controlled-tube-v1 "<<joinS<<' '<<endS<<' '<<stepS<<' '
       <<exposureS<<' '<<observer<<' '<<seedRate<<' '<<cells<<' '<<bins<<' '
       <<upstreamMPerS<<' '<<downstreamMPerS<<' '<<areaM2;
    for (const auto* values : {&grid.positionFacesM,&grid.momentumFacesSI,
         &active.faceRelativeVelocityMPerS,&active.diffusionResistanceSPerM,
         &passive.diffusionResistanceSPerM})
      for (double value : *values) out<<' '<<value;
    if (curved) {
      out<<" curved-v1 "<<initialRadiusM<<' '<<centreSpeedMPerS<<' '<<expansionPerS
         <<' '<<observerSpeedRelativeMPerS<<' '<<crossingS;
      for (const auto& face : referenceFaces)
        for (double coordinate : face) out<<' '<<coordinate;
    }
    return out.str();
  }

  std::pair<double,double> Inventory(const State& state) const {
    long double count = 0, energy = 0;
    for (std::size_t j = 0; j < bins; ++j) {
      for (std::size_t i = 0; i < cells; ++i) {
        const auto n = static_cast<long double>(state.density[j*cells+i])*Volume(state.elapsedS);
        count += n;
        energy += n*energyJ[j];
      }
    }
    return {static_cast<double>(count),static_cast<double>(energy)};
  }

  CME::ShockTubeMetric MovingMetric(const CME::ShockTubeMetric& base,double begin,
                                    double end) const {
    auto metric=base;
    const double a=Scale((begin+end)/2);
    // The tube expands homologously: ds=a ds0, A=a² A0, V=a³ V0.
    // With B=B0/a² magnetic flux through each cross-section is fixed.
    // Relative flow is uniform along each smooth side and has zero
    // divergence there. Use the interval integral ln(V_end/V_begin)
    // for smooth momentum work and the separate shock area for the jump.
    std::fill(metric.beginVolumeM3.begin(),metric.beginVolumeM3.end(),Volume(begin));
    std::fill(metric.endVolumeM3.begin(),metric.endVolumeM3.end(),Volume(end));
    std::fill(metric.faceAreaM2.begin(),metric.faceAreaM2.end(),areaM2*a*a);
    std::fill(metric.smoothDivergencePerS.begin(),metric.smoothDivergencePerS.end(),
              3*std::log(Scale(end)/Scale(begin))/(end-begin));
    metric.shockNormalAreaM2=areaM2*a*a;
    // The flow in the solar (downstream) portion slows after the jump.
    // Vary its prescribed diffusion resistance with the field dilution
    // there. This models a smooth prescribed plasma history for this
    // test. The rigid seed and loss interventions share that history.
    for (std::size_t j=0; j<bins; ++j) {
      for (std::size_t face=0; face<cells; ++face) {
        const bool sheath=&base==&active && face>=25;
        metric.diffusionResistanceSPerM[j*cells+face]*=sheath?1./a:a;
      }
    }
    return metric;
  }

  std::vector<double> OutwardOrder(const std::vector<double>& density) const {
    auto result=density;
    for (std::size_t j=0; j<bins; ++j)
      std::reverse(result.begin()+j*cells,result.begin()+(j+1)*cells);
    return result;
  }

  void Record(State& state,double next,Arm arm,const std::vector<double>& arrival) const {
    const double dt=next-state.elapsedS;
    if (!curved) {
      for (std::size_t j=0; j<bins; ++j) {
        const auto idx=j*cells+observer;
        state.partial[j]+=.5*dt*(state.density[idx]+arrival[idx]);
      }
      return;
    }
    const auto first=Faces(state.elapsedS), last=Faces(next);
    // Solver order is toward downstream (inward). The sampler uses
    // outward HCI order and the common trace at the shock-cell midpoint.
    // For R0 use the smooth reconstruction and one unsplit fluence. Its
    // total covers the same interval as the sum of the two active sides.
    const auto from=OutwardOrder(state.density),to=OutwardOrder(arrival);
    const Bastille::CurvedSpacecraftStep path(first,last,Observer(state.elapsedS),
                                              Observer(next),10.,0,
                                              arm==Arm::Passive?0:24);
    const auto data=path.Integrate(0,1,dt,from,to,bins);
    Require(data.Complete() && std::abs(data.coveredSeconds-dt)<1.e-9,
            "observer lost coverage on the controlled material line");
    state.coverage[2]+=data.lowerSeconds;
    state.coverage[3]+=data.upperSeconds;
    for (std::size_t j=0; j<bins; ++j) {
      state.partial[j]+=data.lowerFluence[j];
      state.partial[bins+j]+=data.upperFluence[j];
    }
  }

  void CloseExposure(State& state,int next) const {
    if (next%exposureS) return;
    for (std::size_t j=0; j<state.partial.size(); ++j) {
      state.fluence[j]+=state.partial[j];
      state.partial[j]=0.;
    }
    for (std::size_t side=0; side<2; ++side) {
      state.coverage[side]+=state.coverage[side+2];
      state.coverage[side+2]=0.;
    }
  }

  int NextStep(int now,int finish) const {
    return std::min({finish,now+stepS,(now/exposureS+1)*exposureS});
  }

  void Evolve(State& state, int finish, Arm arm) const {
    Require(state.elapsedS <= finish && finish <= endS, "invalid advance interval");
    while (state.elapsedS < finish) {
      const int next=NextStep(state.elapsedS,finish);
      const double dt = next-state.elapsedS;
      CME::PlanarShockStep step;
      step.durationS = dt;
      step.u1MPerS = upstreamMPerS;
      step.u2MPerS = downstreamMPerS;
      step.precursorM = spacingM;
      step.transitionM = spacingM;
      step.seedProtonsPerS = arm == Arm::Combined || arm == Arm::Fresh ? seedRate : 0.;
      const auto& base=arm==Arm::Passive?passive:active;
      auto metric=curved?MovingMetric(base,state.elapsedS,next):base;
      auto geometry=grid;
      if (curved)
        for (double& face : geometry.positionFacesM) face*=Scale((state.elapsedS+next)/2.);
      auto update = arm == Arm::Passive
          ? CME::AdvanceSmoothTube(geometry,dt,metric,state.density)
          : CME::AdvanceTubeShock(geometry,step,metric,state.density);
      if (!update.ok()) throw std::runtime_error(update.status.message);

      // Accumulate the exposure only after the transport candidate has
      // passed number and energy checks. Copy neither losses nor sources
      // into another cohort. The cumulative exit ledger stays branch-local.
      Record(state,next,arm,update.value.numberPerM3);
      CloseExposure(state,next);
      const auto& b = update.value.balance;
      state.ledger[Seeds] += b.seeds;
      state.ledger[SpatialExit] += b.upstreamExit+b.downstreamExit;
      state.ledger[MomentumExit] += b.momentumExit;
      state.ledger[SeedJ] += b.seedEnergyJ;
      state.ledger[ShockJ] += b.shockWorkJ;
      state.ledger[SpatialExitJ] += b.upstreamEnergyJ+b.downstreamEnergyJ;
      state.ledger[MomentumExitJ] += b.momentumExitEnergyJ;
      state.ledger[SmoothJ] += b.smoothWorkJ;
      state.ledger[SmoothExit] += b.smoothLowerExit+b.smoothUpperExit;
      state.ledger[SmoothExitJ] += b.smoothExitEnergyJ;
      state.density = std::move(update.value.numberPerM3);
      state.elapsedS = next;
    }
  }

  void EvolveReassembled(State& state) const {
    Require(curved && state.elapsedS==joinS,"reassembled control requires curved prefix");
    auto old=state,fresh=Empty(joinS);
    while (state.elapsedS<endS) {
      const int next=NextStep(state.elapsedS,endS);
      Evolve(old,next,Arm::Existing);
      Evolve(fresh,next,Arm::Fresh);
      // The positive observation reconstruction has nonlinear limiters.
      // Sum the independently transported populations before applying
      // those limiters. This compares to sampling R2's combined solve
      // while preserving the two cohorts' independent evolution.
      auto together=old.density;
      for (std::size_t i=0; i<together.size(); ++i) together[i]+=fresh.density[i];
      Record(state,next,Arm::Combined,together);
      CloseExposure(state,next);
      for (std::size_t i=0; i<state.ledger.size(); ++i)
        state.ledger[i]=old.ledger[i]+fresh.ledger[i];
      state.density=std::move(together);
      state.elapsedS=next;
    }
  }
};

void CheckObserver() {
  const Tube tube(30,true);
  constexpr double begin=640.,end=670.,trace=9.,growth=.05;
  const auto first=tube.Faces(begin),last=tube.Faces(end);
  const Bastille::CurvedSpacecraftStep path(first,last,tube.Observer(begin),
                                            tube.Observer(end),10.,0,24);
  std::vector<double> left(tube.cells,trace-2.),right(tube.cells);
  // Represent a continuous spatial ramp with two derivatives in units
  // of concentration per reference chord. Supply exact cell means in
  // outward order. The observer stays within the shock cell throughout.
  left[24]=trace+(4.-2.)/8;
  std::fill(left.begin()+25,left.end(),trace+4.);
  std::transform(left.begin(),left.end(),right.begin(),[](double value) {
    return value+growth*(end-begin);
  });
  const auto actual=path.Integrate(0,1,end-begin,left,right,1);
  const auto integrate=[&](long double a,long double b,double slope) {
    // The sampled density is the trace plus a time-linear offset and
    // slope*(crossingS-t)*v_rel/(a(t)*ds0). Its exact primitive has a
    // logarithm for the evolving chord width and a linear term.
    constexpr long double e=expansionPerS;
    const auto seconds=b-a;
    const auto offset=(crossingS+1/e)/e*std::log1p(e*seconds/(1+e*a))-seconds/e;
    return static_cast<double>(seconds*(trace+growth*((a+b)/2-begin))+
                               slope*observerSpeedRelativeMPerS/spacingM*offset);
  };
  const auto expectedUpper=integrate(begin,crossingS,4.);
  const auto expectedLower=integrate(crossingS,end,2.);
  const double error=std::max(std::abs(actual.lowerFluence.at(0)/expectedLower-1.),
                              std::abs(actual.upperFluence.at(0)/expectedUpper-1.));
  Require(actual.Complete() && std::abs(actual.lowerSeconds-(end-crossingS))<1.e-9 &&
          std::abs(actual.upperSeconds-(crossingS-begin))<1.e-9 && error<1.e-10,
          "analytic curved shock passage or one-sided fluence mismatch");

  // Assert that incomplete geometry is exposed rather than replacing
  // absent connectivity with zero intensity. A detector shifted off the
  // radial chord by 10 km exceeds the 10 m declared tube support.
  auto offFirst=tube.Observer(begin),offLast=tube.Observer(end);
  offFirst[1]+=10000.;
  offLast[1]+=10000.;
  const Bastille::CurvedSpacecraftStep unconnected(first,last,offFirst,offLast,10.,0,24);
  const auto missing=unconnected.Integrate(0,1,end-begin,left,right,1);
  Require(!missing.Complete() && missing.coveredSeconds==0. &&
          missing.lowerFluence.at(0)==0. && missing.upperFluence.at(0)==0.,
          "off-tube detector acquired exposure");
  // At a tangency the detector touches the shock at a single instant.
  // A Cartesian transverse translation gives r_shock^2=11^2+(4t-2)^2
  // for normalized time t. The shock radius exceeds the fixed detector
  // radius except at t=1/2. That equality must receive zero duration.
  const std::vector<Position> grazingStart{{8,-2,0},{10,-2,0},{12,-2,0},{14,-2,0}};
  auto grazingEnd=grazingStart;
  for (auto& face : grazingEnd) face[1]=2.;
  const Bastille::CurvedSpacecraftStep grazing(grazingStart,grazingEnd,
                                               {11,0,0},{11,0,0},3.,0,1);
  const std::vector<double> uniform(3,4.);
  const auto grazingExposure=grazing.Integrate(0,1,20,uniform,uniform,1);
  Require(grazingExposure.Complete() && grazingExposure.upperSeconds==0. &&
          grazingExposure.lowerSeconds==20. && grazingExposure.upperFluence.at(0)==0. &&
          std::abs(grazingExposure.lowerFluence.at(0)-80.)<1.e-10,
          "zero-duration shock tangency changed side or fluence");
  std::cout<<std::setprecision(17)
           <<"[BDAY-CURVED-BRANCH03] PASS relative_fluence_error="<<error
           <<" upper_s="<<actual.upperSeconds<<" lower_s="<<actual.lowerSeconds
           <<" grazing_upper_s="<<grazingExposure.upperSeconds<<'\n';
}

template<class Range> void WriteRow(std::ostream& out,const Range& data) {
  for (double value : data) out<<value<<' ';
  out<<'\n';
}

void Write(const std::filesystem::path& path,const Tube& tube,const State& state) {
  // Publish only a complete record after closing a temporary file beside
  // its destination. Each process has a distinct output path.
  const auto temp = path.string()+".tmp";
  Require(!std::filesystem::exists(path) && !std::filesystem::exists(temp),
          "output already exists");
  std::ofstream out(temp);
  out<<std::setprecision(std::numeric_limits<double>::max_digits10)
     <<tube.Identity()<<'\n'<<state.elapsedS<<'\n';
  if (tube.curved) WriteRow(out,state.ledger);
  else WriteRow(out,std::array<double,7>{state.ledger[Seeds],state.ledger[SpatialExit],
      state.ledger[MomentumExit],state.ledger[SeedJ],state.ledger[ShockJ],
      state.ledger[SpatialExitJ],state.ledger[MomentumExitJ]});
  WriteRow(out,state.density);
  WriteRow(out,state.partial);
  WriteRow(out,state.fluence);
  auto [number,kineticJ] = tube.Inventory(state);
  WriteRow(out,std::array<double,2>{number,kineticJ});
  if (tube.curved) WriteRow(out,state.coverage);
  out.close();
  Require(static_cast<bool>(out),"failed to publish controlled tube state");
  std::filesystem::rename(temp,path);
}

template<class Range> void ReadRow(std::istream& in,Range& data) {
  for (double& value : data)
    Require(static_cast<bool>(in>>value) && Nonnegative(value),"invalid checkpoint operand");
}

State ReadPrefix(const std::filesystem::path& path,const Tube& tube) {
  std::ifstream in(path);
  std::string identity,trailing;
  Require(static_cast<bool>(std::getline(in,identity)) && identity==tube.Identity(),
          "checkpoint tube or configuration changed");
  auto state = tube.Empty(joinS);
  Require(static_cast<bool>(in>>state.elapsedS) && state.elapsedS==joinS,
          "checkpoint is outside the branch epoch");
  for (std::size_t i=0; i<(tube.curved?LedgerSize:SmoothJ); ++i) {
    auto& value=state.ledger[i];
    Require(static_cast<bool>(in>>value) && std::isfinite(value) &&
            (i==SmoothJ || value>=0.),"invalid checkpoint operand");
  }
  ReadRow(in,state.density);
  ReadRow(in,state.partial);
  ReadRow(in,state.fluence);
  std::array<double,2> stored{};
  ReadRow(in,stored);
  if (tube.curved) {
    ReadRow(in,state.coverage);
    Require(state.coverage[0]==0. && state.coverage[1]==0. &&
            state.coverage[2]==0. && std::abs(state.coverage[3]-joinS)<1.e-9,
            "checkpoint exposure inconsistent with prefix");
  }
  const auto [n,j] = tube.Inventory(state);
  Require(n==stored[0] && j==stored[1] && !(in>>trailing),
          "checkpoint inventory or trailing data changed");
  return state;
}

Arm ParseArm(const std::string& text) {
  if (text=="R0") return Arm::Passive;
  if (text=="R1") return Arm::Existing;
  if (text=="R2") return Arm::Combined;
  if (text=="fresh") return Arm::Fresh;
  if (text=="reassembled") return Arm::Reassembled;
  throw std::runtime_error("unrecognized history");
}
}  // namespace

int main(int argc, char** argv) {
  try {
    const bool curved=argc>1 && std::string(argv[1])=="--curved";
    if (curved) {
      --argc;
      ++argv;
    }
    if (curved && argc==2 && std::string(argv[1])=="observer") {
      CheckObserver();
      return 0;
    }
    Require(argc==5 || argc==6,"usage: particle-branches MODE STEP ARM OUTPUT [PREFIX]");
    const std::string mode = argv[1];
    Require(std::string(argv[2])=="15" || std::string(argv[2])=="30","invalid step");
    const Tube tube(std::stoi(argv[2]),curved);
    const auto arm = ParseArm(argv[3]);
    auto state = tube.Empty(0);
    if (mode=="resume") {
      Require(argc==6,"resume requires prefix");
      state = ReadPrefix(argv[5],tube);
    } else {
      Require(argc==5 && (mode=="prefix" || mode=="direct"),"unrecognized mode or arguments");
      tube.Evolve(state,joinS,Arm::Combined);
    }
    if (mode != "prefix") {
      if (arm == Arm::Fresh) state = tube.Empty(joinS);
      if (arm==Arm::Reassembled) tube.EvolveReassembled(state);
      else tube.Evolve(state,endS,arm);
    }
    Write(argv[4],tube,state);
  } catch (const std::exception& error) {
    std::cerr<<error.what()<<'\n';
    return 1;
  }
}
