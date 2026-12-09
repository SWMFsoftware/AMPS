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

void TestMixedFrame(const E::Frame& frame,long double momentum) {
  // Each branch receives a different fraction of the same physical slab.
  // Reconstruct the opposite orbit independently via plasma-frame velocity.
  // Compare its rates with quadrature of the continuum coefficient on the
  // two true sublinks, then independently decode the kinetic-energy payment.
  std::array<E::FrozenWaves,2> waves;
  for (int k=0;k<2;++k) {
    waves[k].resolved=true;
    waves[k].volumeM3=1e15;
    for (std::size_t j=0;j<R::SpectralBins;++j)
      waves[k].magneticJ[j]=(k==0 ? .75 : .25)*R::SupportedSlabBand(j).shapeIntegralPerM/
          R::SupportedSlabBand(-1).shapeIntegralPerM;
  }
  const double spacing=.025,weight=1e11;
  const auto initial=E::Encode(frame,momentum,.614L);
  E::Orbit before;
  Require(E::Decode(frame,initial,&before).ok(),"two-frame initial phase");
  E::SlabGenerator generator;
  Require(E::BuildSlabGenerator(frame,momentum,.614L,weight,spacing,waves,&generator).ok(),
          "two-frame generator construction");
  long double total=0;
  for(int k=0;k<2;++k) {
    E::Frame firing;
    Require(E::PrepareFrame(frame.plasma,k==0?1:-1,frame.orientation,&firing).ok(),"branch boost");
    E::Orbit orbit;
    Require(E::Decode(firing,initial,&orbit).ok(),"opposite phase decode");
    E::PitchMesh mesh;
    Require(E::BuildPitchMesh(firing,orbit.momentum,spacing,&mesh).ok(),"opposite reference mesh");
    const auto it=std::upper_bound(mesh.pitch.begin(),mesh.pitch.end(),orbit.pitch);
    Require(it!=mesh.pitch.begin() && it!=mesh.pitch.end(),"interior test preparation");
    const auto i=std::size_t(it-mesh.pitch.begin());
    const int bin=mesh.linkBin[i-1];
    Require(bin>=0,"mixed-frame preparation must exercise four positive rates");
    E::PitchMesh local;
    local.momentum=orbit.momentum;
    local.pitch={mesh.pitch[i-1],orbit.pitch,mesh.pitch[i]};
    local.linkBin={bin,bin};
    const auto oracle=B9Oracle::ExpectedRates(firing.plasma,local,waves[k],1);
    for(int d=0;d<2;++d) {
      const auto& mark=generator.marks[2*k+d];
      const auto expected=d==0 ? oracle.leftPerS : oracle.rightPerS;
      Require(expected>0 && mark.branch==firing.branch && mark.link.magneticBin==bin &&
        std::abs(mark.link.hostRatePerS/expected-1)<1e-12L,"two-frame mark rate or resonant bin");
      E::Orbit after;
      Require(E::Decode(firing,E::Encode(firing,mark.momentum,mark.link.destinationPitch),&after).ok(),
              "two-frame destination phase");
      Require(std::abs(2*mark.magneticJ+weight*(after.kinetic-before.kinetic))<=
              E::ReadbackAllowance(weight,before,after,std::abs(mark.magneticJ)),
              "two-frame independent work readback");
      total+=expected;
    }
  }
  Require(std::abs(generator.totalPerS/total-1)<1e-12L,"two-frame total hazard");
  // Use an independently normalized power law on a different support.
  // The magnetic variance density is proportional to k. Scaling every
  // ordinate by seven must not change D or any rate after bin normalization.
  // This exercises the descriptor's actual edges, both boosts, and the
  // reconstruction W'_h(k')=E_B S(k)/(gamma_A V integral_bin S dk).
  const auto edges=R::SpectralEdgesPerM();
  const double low=2.1e-8,high=7.2e-7;
  const std::vector<double> knots{low,3e-7,high};
  std::shared_ptr<const E::ResolvedShape> shape,scaledShape;
  Require(E::ResolvedShape::Prepare(edges,knots,knots,&shape).ok() &&
          E::ResolvedShape::Prepare(edges,knots,{7*low,7*3e-7,7*high},&scaledShape).ok(),
          "resolved branch shape preparation");
  auto supplied=waves;
  for (auto& branch:supplied) {
    branch.shape=shape;
    for (std::size_t j=0;j<R::SpectralBins;++j) {
      const long double l=std::max(low,edges[j]),r=std::min(high,edges[j+1]);
      const long double expected=r>l ? (r-l)*(r+l)/2 : 0;
      Require(std::abs(shape->integral(j)-expected)<=1e-15L*expected,
              "clipped spectral cell did not integrate S(k)=k");
      branch.magneticJ[j]=static_cast<double>(expected/((high-low)*(high+low)/2));
    }
  }
  E::SlabGenerator shaped,scaled;
  Require(E::BuildSlabGenerator(frame,momentum,.614L,weight,spacing,supplied,&shaped).ok(),
          "supplied physical spectrum rejected");
  for(auto& branch:supplied) branch.shape=scaledShape;
  Require(E::BuildSlabGenerator(frame,momentum,.614L,weight,spacing,supplied,&scaled).ok(),
          "scaled physical spectrum rejected");
  for(int j=0;j<4;++j) {
    const auto& mark=shaped.marks[j];
    Require(mark.link.hostRatePerS>0 &&
            std::abs(mark.link.hostRatePerS/scaled.marks[j].link.hostRatePerS-1)<1e-14L,
            "shape units changed physical scattering");
    // For this preparation both test supports contain the same interior bin
    // and native pitch nodes. D is linear in its local magnetic density;
    // the ratio for any one link therefore has no untested clock factors.
    const auto& original=generator.marks[j];
    E::Frame firing;
    E::Orbit orbit;
    Require(E::PrepareFrame(frame.plasma,mark.branch,frame.orientation,&firing).ok() &&
            E::Decode(firing,initial,&orbit).ok(),"physical shape orbit");
    const long double k=2*frame.gamma*frame.plasma.protonChargeC*frame.plasma.magneticFieldT/
        (orbit.momentum*std::abs(orbit.pitch+mark.link.destinationPitch));
    const long double densityRatio=k*R::SupportedSlabBand(-1).shapeIntegralPerM/
        (((high-low)*(high+low)/2)*R::PhysicalSlabShape(k)*(j<2 ? .75L : .25L));
    Require(mark.link.destinationPitch==original.link.destinationPitch &&
            std::abs(mark.link.hostRatePerS/original.link.hostRatePerS/densityRatio-1)<1e-12L,
            "local branch power at the firing link");
  }
  supplied[0].magneticJ[0]=1;
  Require(!E::BuildSlabGenerator(frame,momentum,.614L,weight,spacing,supplied,&scaled).ok(),
          "positive energy outside declared shape was admitted");
  E::SlabBatch baseline;
  baseline.waves=waves;
  E::SlabParticle particle(SEP::Transport::KeyedRandomStream(20220831,17,9,0));
  particle.branch=frame.branch;
  particle.weight=weight;
  particle.pitch=.614L;
  particle.momentum=momentum;
  particle.opticalDepth=generator.totalPerS; // one plasma second to first event
  baseline.particles.push_back(particle);
  auto live=baseline;
  Require(E::AdvanceSlabBatch(frame.plasma,frame.orientation,spacing,1,false,&live).ok() &&
          live.events==0 && live.particles.front().due,"slab right cut consumed pending event");
  auto frozen=live;
  auto infeasible=live;
  // With identical input keys and waves both arms must realize identical
  // marks WITHIN the first paid interval. Wave feedback starts at the
  // next host cut, not immediately after the first particle's mark.
  Require(E::AdvanceSlabBatch(frame.plasma,frame.orientation,spacing,100,false,&live).ok() &&
          E::AdvanceSlabBatch(frame.plasma,frame.orientation,spacing,100,true,&frozen).ok() &&
          live.events>0 && live.events==frozen.events &&
          live.magneticChangeJ==frozen.magneticChangeJ,"slab live/frozen batch chronology");
  Require(live.externalHoldingJ==0 && frozen.actualMagneticChangeJ==0 &&
          std::abs(live.particleChangeJ)>16*live.allowanceJ &&
          std::abs(frozen.externalHoldingJ)>16*frozen.allowanceJ &&
          std::abs(live.residualJ)<=live.allowanceJ && std::abs(frozen.residualJ)<=frozen.allowanceJ,
          "unresolved live or frozen independent work receipt");
  long double paid=0;
  for (int k=0;k<2;++k) {
    Require(frozen.waves[k].magneticJ==baseline.waves[k].magneticJ,"frozen slab wave publication");
    for(std::size_t j=0;j<R::SpectralBins;++j)
      paid+=static_cast<long double>(live.waves[k].magneticJ[j])-baseline.waves[k].magneticJ[j];
  }
  const auto& end=live.particles.front();
  E::Frame endFrame;
  E::Orbit finalOrbit;
  Require(E::PrepareFrame(frame.plasma,end.branch,frame.orientation,&endFrame).ok() &&
          E::Decode(endFrame,E::Encode(endFrame,end.momentum,end.pitch),&finalOrbit).ok() &&
          std::abs(weight*(finalOrbit.kinetic-before.kinetic)+2*paid)<=
          E::ReadbackAllowance(weight,before,finalOrbit,2.0L),"mixed slab decoded batch ledger");
  // Search BOTH deterministic single-event directions using independent
  // stream keys. An oversized damping payment overdraws exactly one bin.
  // Check the initial particle, RNG counter, both stores and receipts on
  // the first infeasible candidate (growth remains physically feasible).
  bool refused=false;
  for (int seed=1;seed<=32 && !refused;++seed) {
    auto candidate=infeasible;
    auto& tag=candidate.particles.front();
    tag.random=SEP::Transport::KeyedRandomStream(seed,17,9,0);
    tag.weight=1e29;
    const auto initialKey=tag.random.SaveState();
    E::SlabDebitFailure debit;
    const auto status=E::AdvanceSlabBatch(frame.plasma,frame.orientation,spacing,1e-12L,false,&candidate,&debit);
    if (status.code!=SEP::Transport::StatusCode::OutOfDomain) continue;
    refused=true;
    // Replay the identical clock and mark with the waves held fixed. The
    // refused live batch must identify the exact branch, bin and joules
    // of this independent publication witness, without losing the particle.
    auto replay=infeasible;
    replay.particles.front()=tag;
    Require(E::AdvanceSlabBatch(frame.plasma,frame.orientation,spacing,1e-12L,true,&replay).ok()
            && replay.events==1 && (debit.branch==1 || debit.branch==-1) &&
            debit.bin>=0 && static_cast<std::size_t>(debit.bin)<R::SpectralBins,
            "infeasible slab has no localized witness");
    const int branch=debit.branch==1 ? 0 : 1;
    Require(debit.beforeJ==waves[branch].magneticJ[debit.bin] &&
            debit.requestedChangeJ==replay.magneticChangeJ[branch][debit.bin] &&
            debit.beforeJ+debit.requestedChangeJ<0,"wrong rejected magnetic account");
    Require(candidate.events==0 && tag.due && tag.pitch==particle.pitch &&
            tag.random.SaveState().integerState==initialKey.integerState &&
            candidate.waves[0].magneticJ==waves[0].magneticJ &&
            candidate.waves[1].magneticJ==waves[1].magneticJ &&
            candidate.magneticChangeJ==infeasible.magneticChangeJ,"slab refusal leaked staged state");
  }
  Require(refused,"missing infeasible slab batch witness");
  waves[0].magneticJ.fill(0);
  Require(E::BuildSlabGenerator(frame,momentum,.614L,weight,spacing,waves,&generator).ok() &&
          generator.marks[0].link.hostRatePerS==0 && generator.marks[1].link.hostRatePerS==0 &&
          generator.totalPerS>0,"two-frame single powered branch");
  // A canonical firing wall belongs to the saved branch orbit. The same
  // represented pitch reconstructed from a foreign orbit with an error
  // interval straddling the wall must refuse, without snapping its phase.
  E::PitchMesh mesh;
  Require(E::BuildPitchMesh(frame,momentum,spacing,&mesh).ok(),"slab edge fixture");
  std::size_t wall=1;
  while (wall<mesh.linkBin.size() && mesh.linkBin[wall-1]==mesh.linkBin[wall]) ++wall;
  Require(wall<mesh.linkBin.size(),"slab physical edge missing");
  E::BranchJumps edge;
  Require(E::OutgoingSlabJumps(frame,momentum,mesh.pitch[wall],spacing,waves[1],&edge).ok() &&
          E::OutgoingSlabJumps(frame,momentum,mesh.pitch[wall],spacing,waves[1],&edge,
              64*std::numeric_limits<long double>::epsilon()).code==
              SEP::Transport::StatusCode::UnresolvedCoefficient,"ambiguous slab wall admission");
  // Even with the same magnetic bin on both sides of a numerical node,
  // a foreign boost that straddles it cannot identify the short link.
  // Its rate scales as 1/|x-x_node| and the nearest mark reverses direction
  // across the node. Keep both resolvable sides and the authoritative native
  // node, and leave the caller's last valid result untouched on refusal.
  std::size_t knot=1;
  while (knot<mesh.linkBin.size() && (mesh.linkBin[knot-1]<0 ||
         mesh.linkBin[knot-1]!=mesh.linkBin[knot] ||
         waves[1].magneticJ[mesh.linkBin[knot]]==0)) ++knot;
  Require(knot<mesh.linkBin.size(),"powered interior knot fixture");
  const auto xk=mesh.pitch[knot];
  const auto dx=64*std::numeric_limits<long double>::epsilon();
  Require(E::OutgoingSlabJumps(frame,momentum,xk,spacing,waves[1],&edge).ok(),
          "canonical interior knot");
  for (int side : {-1,1}) {
    Require(E::OutgoingSlabJumps(frame,momentum,xk+side*4*dx,spacing,waves[1],&edge,dx).ok() &&
            (side>0 ? edge.left : edge.right).destinationPitch==xk,
            "resolved foreign knot neighbor");
    const auto saved=edge;
    Require(E::OutgoingSlabJumps(frame,momentum,xk+side*dx/2,spacing,waves[1],&edge,dx).code==
            SEP::Transport::StatusCode::UnresolvedCoefficient &&
            edge.left.hostRatePerS==saved.left.hostRatePerS &&
            edge.right.hostRatePerS==saved.right.hostRatePerS,
            "ambiguous boosted interior knot");
  }
  const auto saved=generator.totalPerS;
  auto emptyCell=baseline;
  emptyCell.particles.clear();
  emptyCell.waves[1].magneticJ[0]=1;
  Require(!E::AdvanceSlabBatch(frame.plasma,frame.orientation,spacing,1,false,&emptyCell).ok() &&
          emptyCell.waves[1].magneticJ[0]==1,"unrepresented spectrum in empty cell");
  waves[1].magneticJ[0]=-1;
  Require(!E::BuildSlabGenerator(frame,momentum,.614L,weight,spacing,waves,&generator).ok() &&
          generator.totalPerS==saved,"two-frame refusal changed published generator");
  std::cout<<"PASS SO mixed-frame marks and work"<<std::endl;
}

void TestIntegratedClockEnvelope(const R::Background& plasma) {
  // Qualification pilot: a homogeneous proton slab with 16 midpoint
  // wave-frame speeds, 1e15 m^3, and 100 s host batches. The development
  // weight and pitch receipts place the exact endpoint magnetic credit
  // below 6.28 J including the seed. Probe the source rate table through
  // a wider 7 J envelope and use a ceiling of 0.512 s^-1 in the clock
  // analysis, per particle over all accessible pitch nodes.
  constexpr double hostInterval=100;
  constexpr double upperMagneticJ=7;
  constexpr long double upperHazard=.512L;
  for (const int branch:{-1,1}) {
    E::Frame frame;
    Require(E::PrepareFrame(plasma,branch,1,&frame).ok(),"B9 clock envelope frame");
    const long double c=frame.plasma.lightSpeedMPerS;
    for (int i=0;i<16;++i) {
      const long double speed=2e6L+2e5L*(-1+2.0L*(i+0.5L)/16);
      const long double p=plasma.protonMassKg*speed/std::sqrt(1-(speed/c)*(speed/c));
      E::PitchMesh mesh;
      Require(E::BuildPitchMesh(frame,p,.025,&mesh).ok(),"B9 clock envelope pitch mesh");
      E::FrozenWaves wave;
      wave.volumeM3=1e15;
      std::vector<E::LinkRates> zero, unit, high;
      Require(E::RateTable(frame,mesh,wave,&zero).ok(),"B9 clock envelope zero owner");
      wave.magneticJ[0]=1;
      Require(E::RateTable(frame,mesh,wave,&unit).ok(),"B9 clock envelope seed owner");
      wave.magneticJ[0]=upperMagneticJ;
      Require(E::RateTable(frame,mesh,wave,&high).ok(),"B9 clock envelope upper owner");
      for (std::size_t j=0;j<mesh.pitch.size();++j) {
        const long double rate=unit[j].leftPerS+unit[j].rightPerS;
        const long double hazard=high[j].leftPerS+high[j].rightPerS;
        Require(zero[j].leftPerS==0 && zero[j].rightPerS==0 && hazard<=upperHazard,
                "B9 clock envelope owner rate exceeds the bound");
        Require(std::abs(hazard-upperMagneticJ*rate)<=1e-15L*hazard,
                "B9 clock envelope loses proportional owner scaling");
      }
    }
    // Even the largest attainable open uniform gives a strictly positive
    // fresh wait. An arbitrarily small *positive* carried depth has no
    // corresponding floor. Exercise that refusal directly against Scatter
    // without changing the native random stream or its arithmetic guard.
    const long double p=plasma.protonMassKg*2e6L;
    E::PitchMesh mesh;
    Require(E::BuildPitchMesh(frame,p,.025,&mesh).ok(),"B9 clock guard pitch mesh");
    std::vector<E::LinkRates> rates(mesh.pitch.size());
    rates[0].rightPerS=upperHazard;
    double greatestUniform=0;
    Require(SEP::Transport::UniformOpen01FromBits(std::numeric_limits<std::uint64_t>::max(),&greatestUniform),
            "B9 largest open uniform rejected");
    const long double fresh=-std::log(static_cast<long double>(greatestUniform));
    const long double ulp=std::nextafter(static_cast<long double>(hostInterval),
        std::numeric_limits<long double>::infinity())-hostInterval;
    // This safety argument is specific to a wider-than-binary64 clock.
    if (std::numeric_limits<long double>::digits>=64)
      Require(fresh/upperHazard>ulp,"B9 fresh clock can stall 100 s subtraction");
    SEP::Transport::KeyedRandomStream rng(7,1,8,0);
    const auto before=rng.SaveState();
    const auto carried=E::Scatter(frame,mesh,rates,0,1,hostInterval,rng,upperHazard*ulp/16);
    Require(carried.status.code==SEP::Transport::StatusCode::StepUnderflow && carried.events==0 &&
            rng.SaveState().integerState==before.integerState,
            "B9 non-advancing carried clock did not refuse before consuming a mark");
  }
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
  // Prefix work for a nearest-neighbor path telescopes in each bin.
  // Independently assign crossed links by the midpoint resonance.
  // This detects a fixed shift of every debit even though the summed
  // particle and magnetic work above would still close.
  std::array<long double,R::SpectralBins> perBin{};
  const auto edges=R::SpectralEdgesPerM();
  const long double kappa=frame.gamma*std::abs(frame.plasma.protonChargeC)*
      frame.plasma.magneticFieldT/orbit.momentum;
  const auto low=std::min(start,moved.state),high=std::max(start,moved.state);
  Require(low<high,"B9 bin-payment seed must move its endpoint");
  for (auto i=low;i<high;++i) {
    const long double mid=(mesh.pitch[i]+mesh.pitch[i+1])/2;
    const auto index=std::upper_bound(edges.begin(),edges.end(),kappa/std::abs(mid))-edges.begin()-1;
    Require(index>=0 && static_cast<std::size_t>(index)<perBin.size(),
            "B9 independent resonant bin");
    perBin[static_cast<std::size_t>(index)] -=
        (moved.state>start ? 1 : -1)*1e11L*frame.gamma*frame.alfven*
        orbit.momentum*(mesh.pitch[i+1]-mesh.pitch[i])/2;
  }
  for (std::size_t j=0;j<perBin.size();++j)
    Require(std::abs(perBin[j]-moved.magneticChangeJ[j])<1e-18L,
            "B9 independent resolved terminal bin work");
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
    Require(frame.branch==branch && frame.orientation==orientation,
            "B9 frame changed prescribed propagation or line orientation");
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
      TestMixedFrame(frame,decoded.momentum);
    }
  }
  TestIntegratedClockEnvelope(plasma);
  std::cout<<"PASS B9 independent signed exchange, capacity, gap and native rate laws\n";
}
