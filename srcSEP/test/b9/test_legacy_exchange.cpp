#include "sep_b9_legacy_exchange.h"
#include "legacy_exchange_oracle.h"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>

namespace E=SEP::Turbulence::LegacyExchange;
namespace R=SEP::Turbulence::LegacyRates;

namespace {
void Require(bool ok,const char* message) {
  if (!ok) {std::cerr<<message<<'\n'; std::exit(1);}
}

void TestSampler(const E::Frame& frame,const E::Orbit& orbit) {
  E::PitchMesh mesh;
  Require(E::BuildPitchMesh(frame,orbit.momentum,0.025,&mesh).ok(),"B9 mesh construction");
  E::FrozenWaves wave;
  wave.volumeM3=1e15;
  wave.magneticJ[0]=1;
  std::vector<E::LinkRates> table;
  Require(E::RateTable(frame,mesh,wave,&table).ok(),"B9 rate evaluation");
  int walls=0, interfaces=0;
  for (std::size_t i=1;i+1<mesh.pitch.size();++i) {
    const bool left=mesh.linkBin[i-1]>=0, right=mesh.linkBin[i]>=0;
    if (left!=right) ++walls;
    if (left && right && mesh.linkBin[i-1]!=mesh.linkBin[i]) ++interfaces;
    Require((table[i].leftPerS>0)==left && (table[i].rightPerS>0)==right,
        "B9 gap wall has nonzero outward or missing inward rate");
  }
  Require(walls==2 && interfaces>4,"B9 fixture must resolve gap and spectral edges");
  std::size_t start=0;
  while (mesh.pitch[start]<0.6L) ++start;
  // Read both outgoing rates before the wave-clock signal can be lost
  // in rounded wave energy or ensemble averaging.
  const auto expectedRates=B9Oracle::ExpectedRates(frame.plasma,mesh,wave,start);
  Require(std::abs(table[start].leftPerS/expectedRates.leftPerS-1)<B9Oracle::RateRelativeTolerance &&
      std::abs(table[start].rightPerS/expectedRates.rightPerS-1)<B9Oracle::RateRelativeTolerance,
      "B9 link rate disagrees with independent physical clocks");
  // A primed isotropic population has host node mass h/a. Each occupied
  // link then has equal flux in both directions despite unequal rates.
  const long double c=frame.plasma.lightSpeedMPerS;
  const long double restEnergy=frame.plasma.protonMassKg*c*c;
  const long double primedEnergy=std::hypot(restEnergy,orbit.momentum*c);
  auto equilibrium=[&](std::size_t i) {
    const long double mu=mesh.pitch[i];
    const auto left=i>0 && mesh.linkBin[i-1]>=0 ? mu-mesh.pitch[i-1] : 0;
    const auto right=i+1<mesh.pitch.size() && mesh.linkBin[i]>=0 ? mesh.pitch[i+1]-mu : 0;
    return (left+right)/2*frame.gamma*(1+frame.alfven*orbit.momentum*mu/primedEnergy);
  };
  for (std::size_t i=0;i<mesh.linkBin.size();++i) {
    if (mesh.linkBin[i]<0) continue;
    const auto outgoing=equilibrium(i)*table[i].rightPerS;
    const auto incoming=equilibrium(i+1)*table[i+1].leftPerS;
    Require(outgoing>0 && std::abs(outgoing-incoming)<=1e-13L*outgoing,
            "B9 frozen wave-frame isotropic flux does not balance");
  }
  SEP::Transport::KeyedRandomStream random(901,44,8,0);
  auto moved=E::Scatter(frame,mesh,table,start,1e11,800,random);
  Require(moved.status.ok() && moved.events>0 && mesh.pitch[moved.state]>0,
          "B9 nonempty scattering trajectory or connected pitch domain");
  long double work=0;
  for (const auto change:moved.magneticChangeJ) work+=change;
  const auto expected=-1e11L*frame.gamma*frame.alfven*orbit.momentum*
      (mesh.pitch[moved.state]-mesh.pitch[start])/2;
  Require(std::abs(work-expected)<1e-18L,"B9 telescoping energy and bin attribution");
  SEP::Transport::KeyedRandomStream splitStream(901,44,8,0);
  const auto half=E::Scatter(frame,mesh,table,start,1e11,317,splitStream);
  const auto rest=E::Scatter(frame,mesh,table,half.state,1e11,483,splitStream,
                             half.remainingOpticalDepth);
  Require(half.status.ok() && rest.status.ok() && rest.state==moved.state &&
      half.events+rest.events==moved.events &&
      std::abs(half.displacementM+rest.displacementM-moved.displacementM)<1e-8L,
      "B9 split frozen interval changed stochastic chronology");

  // With matched slab fractions both representations must use the same
  // link coefficient. Moving wave energy out of a bin extinguishes only
  // its own resolved links.
  auto spectral=wave;
  spectral.resolved=true;
  const auto total=R::SupportedSlabBand(-1).shapeIntegralPerM;
  for (std::size_t j=0;j<spectral.magneticJ.size();++j)
    spectral.magneticJ[j]=static_cast<double>(R::SupportedSlabBand(j).shapeIntegralPerM/total);
  std::vector<E::LinkRates> resolved;
  Require(E::RateTable(frame,mesh,spectral,&resolved).ok(),"B9 resolved rate evaluation");
  for (std::size_t i=0;i<table.size();++i)
    Require(std::abs(resolved[i].rightPerS-table[i].rightPerS)<=5e-15L*table[i].rightPerS &&
            std::abs(resolved[i].leftPerS-table[i].leftPerS)<=5e-15L*table[i].leftPerS,
            "B9 matched spectral shape does not reproduce integrated rates");
  const auto j=std::size_t(mesh.linkBin[start]);
  Require(j<spectral.magneticJ.size(),"B9 resonant interior link");
  spectral.magneticJ[j]=0;
  Require(E::RateTable(frame,mesh,spectral,&resolved).ok() && resolved[start].rightPerS==0,
          "B9 resolved coefficient ignores an exhausted bin");
}

void TestPitchEndpoints(const E::Frame& frame,long double momentum,double weight) {
  const double seed=1e-5;
  const auto initial=E::Encode(frame,momentum,0.6L);
  auto unchanged=[&](const E::Exchange& result) {
    return result.magneticJ==seed && result.velocity.parallel==initial.parallel &&
        result.velocity.normal==initial.normal;
  };
  // Positive pitch decreases for growth. The high k edge of resolved
  // bin 34 maps to its excluded lower pitch endpoint. Reuse the scored
  // capacity as an operand to exercise *exact* comparison in long double.
  const auto tile=E::Propose(frame,initial,weight,34,seed,1e-8L);
  Require(tile.outcome==E::Outcome::Applied && tile.growthCapacityJ>0,
          "B9 open spectral pitch endpoint fixture");
  const auto open=E::Propose(frame,initial,weight,34,seed,tile.growthCapacityJ);
  Require(open.outcome==E::Outcome::Unresolved && unchanged(open),
          "B9 open spectral pitch endpoint was accepted");

  // Integrated damping with ample wave energy may reach the physical
  // pole mu'=+1. At the exact closed endpoint the transverse velocity
  // is zero. The next larger request exceeds the directional capacity.
  const auto band=E::Propose(frame,initial,weight,-1,seed,-1e-8L);
  const auto closed=E::Propose(frame,initial,weight,-1,seed,-band.dampingCapacityJ);
  const auto beyond=E::Propose(frame,initial,weight,-1,seed,
      -std::nextafter(band.dampingCapacityJ,std::numeric_limits<long double>::infinity()));
  E::Orbit pole;
  Require(band.outcome==E::Outcome::Applied && closed.outcome==E::Outcome::Applied &&
          E::Decode(frame,closed.velocity,&pole).ok() && pole.pitch==1 && closed.velocity.normal==0 &&
          2*std::abs(static_cast<long double>(closed.magneticJ)-seed+band.dampingCapacityJ/2)<=closed.toleranceJ &&
          beyond.outcome==E::Outcome::Unresolved && unchanged(beyond),
          "B9 closed pitch endpoint or its exterior neighbor is wrong");

  // The positive request is physically admissible, but its magnetic
  // half is smaller than one storage ulp at the frozen seed.
  const long double tiny=std::numeric_limits<double>::epsilon()*seed/4;
  const auto rounded=E::Propose(frame,initial,weight,-1,seed,tiny);
  Require(tiny>0 && tiny<band.growthCapacityJ && static_cast<double>(seed+tiny/2)==seed &&
          rounded.status.ok() && rounded.outcome==E::Outcome::Resolution && unchanged(rounded),
          "B9 sub-ulp admissible transfer is not a transactional Resolution");
}
}

int main() {
  R::Background plasma;
  double velocityBound,pitchBound,capacityBound;
  int count;
  Require(bool(std::cin>>plasma.magneticFieldT>>plasma.massDensityKgPerM3>>plasma.protonMassKg>>
      plasma.protonChargeC>>plasma.permeability>>plasma.lightSpeedMPerS>>
      velocityBound>>pitchBound>>capacityBound>>count) && count==48,"B9 fixture header");
  for (int i=0;i<count;++i) {
    int bin,branch,orientation;
    E::Velocity incoming,expected;
    long double request,pitch,capacityGrowth,capacityDamping;
    double seed,wave,weight;
    Require(bool(std::cin>>bin>>branch>>orientation>>incoming.parallel>>incoming.normal>>
        expected.parallel>>expected.normal>>request>>pitch>>capacityGrowth>>capacityDamping>>
        seed>>wave>>weight),"B9 fixture row");
    E::Frame frame;
    Require(E::PrepareFrame(plasma,branch,orientation,&frame).ok(),"B9 frame");
    auto proposed=E::Propose(frame,incoming,weight,bin,seed,request);
    Require(proposed.status.ok() && proposed.outcome==(request==0 ? E::Outcome::Zero : E::Outcome::Applied),
            "B9 signed transfer failed the independent orbit oracle");
    Require(std::abs(proposed.velocity.parallel-expected.parallel)<=velocityBound &&
            std::abs(proposed.velocity.normal-expected.normal)<=velocityBound &&
            std::abs(proposed.magneticJ-wave)<=1e-19,
            "B9 signed transfer disagrees with independent state");
    E::Orbit decoded;
    Require(E::Decode(frame,proposed.velocity,&decoded).ok() &&
            std::abs(decoded.pitch-pitch)<=pitchBound,"B9 decoded pitch disagrees with independent state");
    if (request!=0) {
      Require(std::abs(proposed.growthCapacityJ-capacityGrowth)<=capacityBound &&
              std::abs(proposed.dampingCapacityJ-capacityDamping)<=capacityBound,
              "B9 independent directional capacity bounds");
      const auto impossible=E::Propose(frame,incoming,weight,bin,seed,2*capacityGrowth);
      Require(impossible.outcome==E::Outcome::Unresolved && impossible.magneticJ==seed &&
              impossible.velocity.parallel==incoming.parallel && impossible.velocity.normal==incoming.normal,
              "B9 oversized request changed particle or wave");
      const auto wrongBin=E::Propose(frame,incoming,weight,15,seed,request);
      Require(wrongBin.outcome==E::Outcome::Unresolved,"B9 wrong recipient bin accepted");
      const auto floor=E::Propose(frame,incoming,weight,bin,seed,request,
                    static_cast<double>(2*decoded.kinetic));
      Require(floor.outcome==E::Outcome::Unresolved,"B9 kinetic floor was ignored");
      if (request>0) {
        const auto split=E::Propose(frame,incoming,weight/2,bin,seed/2,request/2);
        Require(split.outcome==E::Outcome::Applied && split.velocity.parallel==proposed.velocity.parallel &&
                split.velocity.normal==proposed.velocity.normal,"B9 coincident split changes per-particle work");
      }
    }
    if (i==5) {
      // The wave amount is exactly representable by construction as twice
      // its binary64 energy. The physical upward capacity exceeds it.
      const double small=2e-8;
      const auto exact=E::Propose(frame,incoming,weight,-1,small,-2*small);
      const auto above=E::Propose(frame,incoming,weight,-1,small,
          -std::nextafter(2*small,std::numeric_limits<double>::infinity()));
      const auto below=E::Propose(frame,incoming,weight,-1,small,-std::nextafter(2*small,0.0));
      Require(exact.outcome==E::Outcome::Applied && exact.magneticJ==0 &&
          above.outcome==E::Outcome::Unresolved && above.magneticJ==small &&
          below.outcome==E::Outcome::Applied && below.magneticJ>0,"B9 exact damping and binary64 neighbors");
      TestPitchEndpoints(frame,decoded.momentum,weight);
      TestSampler(frame,decoded);
    }
  }
  std::cout<<"PASS B9 independent signed exchange, capacity, gap and native rate laws\n";
}
