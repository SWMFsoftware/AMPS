// Finite-time source-kernel regression for one physical proton in a frozen,
// homogeneous two-branch slab. Hold the noise realization fixed and solve its
// marked waiting-time law independently at each visited phase point. This
// tests actual finite-time histories; ensemble convergence to a kinetic PDE
// and distributed host ownership have their own qualification experiments.
#include "legacy_exchange_oracle.h"

#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace E = SEP::Turbulence::LegacyExchange;
namespace R = SEP::Turbulence::LegacyRates;
namespace T = SEP::Transport;
namespace {
constexpr double Spacing = .025;
constexpr double Weight = 1e11;
using Waves = std::array<E::FrozenWaves,2>;
using BinWork = std::array<E::WorkByBin,2>;
struct Phase { int branch; long double p, x; };
struct Mark { Phase end; long double rate, work; int bin; };
using Marks = std::array<Mark,4>;

void Check(bool ok, const char* why) {
  if (!ok) throw std::runtime_error(why);
}

struct PlasmaBoost {
  long double c, mass, vA, gammaA;
  explicit PlasmaBoost(const R::Background& b)
      : c(b.lightSpeedMPerS), mass(b.protonMassKg),
        vA(b.magneticFieldT/std::sqrt((long double)b.permeability*b.massDensityKgPerM3)),
        gammaA(1/std::sqrt(1-vA*vA/(c*c))) {}

  // One boost from a branch-aligned primed momentum into plasma components,
  // followed by a second boost into the requested branch. Carry transverse
  // momentum unchanged. In particular, do not quantize the incoming pitch
  // to the next branch's mesh. Energy is total relativistic energy in joules.
  Phase InFrame(const Phase& q,int sigma) const {
    if (q.branch==sigma) return q;
    const long double energy=std::hypot(mass*c*c,q.p*c);
    const long double plasmaE=gammaA*(energy+vA*q.p*q.x);
    const long double plasmaP=q.branch*gammaA*(q.p*q.x+vA*energy/(c*c));
    const long double parallel=gammaA*(sigma*plasmaP-vA*plasmaE/(c*c));
    const long double p=std::hypot(parallel,q.p*std::sqrt((1-q.x)*(1+q.x)));
    return {sigma,p,parallel/p};
  }
};

Marks ReferenceMarks(const R::Background& b,const PlasmaBoost& boost,const Phase& q,
                     const Waves& waves) {
  Marks marks{};
  for (int side=0;side<2;++side) {
    const int sigma=side==0 ? 1 : -1;
    const Phase local=boost.InFrame(q,sigma);
    E::Frame frame;
    E::PitchMesh mesh;
    Check(E::PrepareFrame(b,sigma,1,&frame).ok() &&
          E::BuildPitchMesh(frame,local.p,Spacing,&mesh).ok(),"reference mesh setup");
    // The test shares the declared discrete node positions. Its independent
    // Simpson integral and dual-cell rates are in legacy_exchange_oracle.h.
    // Use the actual point as the middle node when the foreign phase is
    // between nodes. Both pieces then have the same physical k-bin ID.
    auto pos=std::lower_bound(mesh.pitch.begin(),mesh.pitch.end(),local.x);
    Check(pos!=mesh.pitch.begin() && pos!=mesh.pitch.end(),"witness needs interior pitch");
    const std::size_t i=static_cast<std::size_t>(pos-mesh.pitch.begin());
    if (*pos!=local.x) {
      const int bin=mesh.linkBin[i-1];
      mesh.pitch.insert(pos,local.x);
      mesh.linkBin.insert(mesh.linkBin.begin()+i,bin);
    }
    Check(i+1<mesh.pitch.size(),"witness needs a right neighbor");
    const auto rates=B9Oracle::ExpectedRates(b,mesh,waves[side],i);
    for (int d=0;d<2;++d) {
      const long double x=mesh.pitch[d==0 ? i-1 : i+1];
      // At fixed p' the signed plasma work is gamma_A v_A p' dx.
      // Magnetic energy is one half of total wave energy in this model.
      marks[2*side+d]={{sigma,local.p,x}, d==0 ? rates.leftPerS : rates.rightPerS,
                       -Weight*boost.gammaA*boost.vA*local.p*(x-local.x)/2,
                       mesh.linkBin[d==0 ? i-1 : i]};
    }
  }
  return marks;
}

long double Total(const Marks& marks) {
  long double sum=0;
  for (const auto& m:marks) sum+=m.rate;
  Check(std::isfinite(sum) && sum>0,"witness lost both scattering branches");
  return sum;
}

int Pick(const Marks& marks,long double target) {
  for (int i=0;i<4;++i) {
    target-=marks[i].rate;
    if (target<0) return i;
  }
  throw std::runtime_error("reference mark selection overflow");
}

// With exactly one accepted jump in a host batch, only its firing bin
// can change. Estimate the reference's encoded store from the independent
// branch-frame work. Two binary64 spacings accommodate local rate-oracle
// arithmetic at an encoding boundary. Every untouched bin must match exactly.
void CheckPublication(const Waves& before,const Mark& m,const E::SlabBatch& got) {
  for (std::size_t side=0;side<before.size();++side) {
    for (std::size_t j=0;j<R::SpectralBins;++j) {
      const double old=before[side].magneticJ[j];
      const bool paid=static_cast<int>(side)==(m.end.branch==1 ? 0 : 1) &&
                      static_cast<int>(j)==m.bin;
      const double expected=paid ? static_cast<double>(old+m.work) : old;
      const double bound=paid ? 2*(std::nextafter(expected,std::numeric_limits<double>::infinity())-expected) : 0;
      Check(std::abs(got.waves[side].magneticJ[j]-expected)<=bound,
            "live published magnetic store");
    }
  }
}

long double largestRelativeToWorkOperands=0;
struct ExpectedWork {
  std::array<long double,2> joules{}, operandScale{};
  void Hold(const Marks& marks,long double time) {
    // Integrate the independently evaluated marked-bin rates and SI frame
    // energies along the reference trajectory. Opposite signs can cancel
    // at one phase, so retain an absolute operand scale for each branch.
    for (const auto& mark:marks) {
      const int side=mark.end.branch==1 ? 0 : 1;
      const long double term=time*mark.rate*mark.work;
      joules[side]+=term;
      operandScale[side]+=std::abs(term);
    }
  }
  void Verify(const std::array<long double,2>& measured) const {
    for (int s=0;s<2;++s) {
      const long double error=std::abs(measured[s]-joules[s]);
      Check(error<=2e-12L*operandScale[s],"finite-time predictable branch work");
      if (operandScale[s]>0)
        largestRelativeToWorkOperands=std::max(largestRelativeToWorkOperands,error/operandScale[s]);
    }
  }
};

void TestPopulationWork(const R::Background& b,const PlasmaBoost& boost,const Waves& waves,
                        const Phase& positive) {
  // Two surviving particles in different firing frames each contribute to
  // both branches. Set their positive residual depths above the full host
  // exposure, so that realized exchange is exactly zero while the summed
  // conditional work on each branch is independently known.
  E::SlabBatch batch;
  batch.waves=waves;
  std::array<Phase,2> phases{{positive,{-1,positive.p,-.575L}}};
  ExpectedWork expected;
  for (std::size_t i=0;i<phases.size();++i) {
    const auto& q=phases[i];
    const auto marks=ReferenceMarks(b,boost,q,waves);
    E::SlabParticle particle(T::KeyedRandomStream(20220831,200+i,9,0));
    particle.branch=q.branch;
    particle.momentum=q.p;
    particle.pitch=q.x;
    particle.opticalDepth=2*Total(marks)+1; // more than one second of hazard
    particle.weight=Weight;
    batch.particles.push_back(particle);
    expected.Hold(marks,1);
  }
  std::array<long double,2> measured{{-1,1}};
  auto status=E::AdvanceSlabBatch(b,1,Spacing,1,false,&batch,nullptr,&measured);
  Check(status.ok(),status.message.c_str());
  Check(batch.events==0 && batch.actualMagneticChangeJ==0,"no-kick population witness");
  expected.Verify(measured);
  status=E::AdvanceSlabBatch(b,1,Spacing,0,false,&batch,nullptr,&measured);
  Check(status.ok() && measured[0]==0 && measured[1]==0,"zero-duration predictable work");
}

void TestDueAndRefusal(const R::Background& b,const PlasmaBoost& boost,const Waves& waves,
                       const Phase& q0,const E::SlabParticle& initial) {
  // A checkpoint may hold a mark due exactly at the left cut: no fresh
  // exponential draw before selection, no time spent at the pre-jump
  // phase. Only the post-jump residence contributes to predictable work.
  E::SlabBatch atCut;
  atCut.waves=waves;
  atCut.particles.push_back(initial);
  atCut.particles.front().due=true;
  auto random=initial.random;
  const auto marks=ReferenceMarks(b,boost,q0,waves);
  const auto& first=marks[Pick(marks,random.UniformOpen01()*Total(marks))];
  const auto after=ReferenceMarks(b,boost,first.end,waves);
  const long double time=-std::log((long double)random.UniformOpen01())/(2*Total(after));
  ExpectedWork work;
  work.Hold(after,time);
  std::array<long double,2> reported{{-9,7}};
  auto accepted=atCut;
  const auto status=E::AdvanceSlabBatch(b,1,Spacing,time,true,&accepted,nullptr,&reported);
  Check(status.ok(),status.message.c_str());
  Check(accepted.events==1 && accepted.particles.front().branch==first.end.branch,"due mark replay");
  work.Verify(reported);

  // An invalid second record refuses the entire candidate after the first
  // particle's private contribution has been accumulated. Publishing a
  // partial integral would bias any ensemble estimate after retry.
  auto refused=atCut;
  auto invalid=initial;
  invalid.weight=-1;
  refused.particles.push_back(invalid);
  const auto prior=reported;
  Check(!E::AdvanceSlabBatch(b,1,Spacing,time,true,&refused,nullptr,&reported).ok() &&
        reported==prior && refused.events==0 && refused.particles.front().due &&
        refused.particles.front().random.SaveState().integerState==initial.random.SaveState().integerState,
        "predictable work escaped a refused batch");
}

void TestLivePublication(const R::Background& b,const PlasmaBoost& boost,const Waves& initial,
                         const Phase& q0,const E::SlabParticle& particle,long double& contrast) {
  // Isolate feedback at a host boundary. The first cut is halfway through
  // the holding interval AFTER the first jump. When the live energy is
  // committed, the remaining optical depth H/2 persists but its consumption
  // rate changes. A frozen-wave control would retain the old rate. Inspect
  // both the second waiting interval and the bin hit by the second jump.
  auto random=particle.random;
  const auto marks0=ReferenceMarks(b,boost,q0,initial);
  const long double rate0=Total(marks0);
  const long double t1=-std::log((long double)random.UniformOpen01())/rate0;
  const auto m1=marks0[Pick(marks0,random.UniformOpen01()*rate0)];
  const auto firstHold=ReferenceMarks(b,boost,m1.end,initial);
  const long double coldRate=Total(firstHold);
  const long double halfDepth=-std::log((long double)random.UniformOpen01())/2;
  E::SlabBatch start;
  start.waves=initial;
  start.particles.push_back(particle);
  std::array<long double,2> reported{};
  const auto first=E::AdvanceSlabBatch(b,1,Spacing,t1+halfDepth/coldRate,false,&start,nullptr,&reported);
  Check(first.ok(),first.message.c_str());
  Check(start.events==1,"live first event chronology");
  CheckPublication(initial,m1,start);
  ExpectedWork firstExpected;
  firstExpected.Hold(marks0,t1);
  firstExpected.Hold(firstHold,halfDepth/coldRate);
  firstExpected.Verify(reported);

  // Build the second frozen-in-step coefficient from the INDEPENDENTLY paid
  // spectrum. Readback of the actual published store is a separate check.
  Waves expected=initial;
  double& bin=expected[m1.end.branch==1 ? 0 : 1].magneticJ[m1.bin];
  bin=static_cast<double>(bin+m1.work);
  const auto marks1=ReferenceMarks(b,boost,m1.end,expected);
  const long double liveRate=Total(marks1);
  const long double t2=halfDepth/liveRate;
  auto noEvent=start;
  const auto mid=E::AdvanceSlabBatch(b,1,Spacing,t2/2,false,&noEvent,nullptr,&reported);
  Check(mid.ok(),mid.message.c_str());
  Check(noEvent.events==0 && std::abs(noEvent.particles.front().opticalDepth-halfDepth/2)
        <=2e-11L*(1+halfDepth),"live residual did not consume the published rate");
  ExpectedWork midExpected;
  midExpected.Hold(marks1,t2/2);
  midExpected.Verify(reported);
  contrast=std::max(contrast,std::abs((liveRate-coldRate)*t2/2));

  // Wave coefficients stay fixed until the second batch is published,
  // while the particle's rates change immediately at the second jump.
  const auto m2=marks1[Pick(marks1,random.UniformOpen01()*liveRate)];
  const long double thirdDepth=-std::log((long double)random.UniformOpen01());
  const auto marks2=ReferenceMarks(b,boost,m2.end,expected);
  const long double afterSecond=Total(marks2);
  const auto second=E::AdvanceSlabBatch(b,1,Spacing,t2+thirdDepth/(2*afterSecond),false,&start,nullptr,&reported);
  Check(second.ok(),second.message.c_str());
  const auto& q=start.particles.front();
  Check(start.events==1 && q.branch==m2.end.branch && std::abs(q.pitch-m2.end.x)<1e-13L &&
        std::abs(q.momentum/m2.end.p-1)<1e-13L &&
        std::abs(q.opticalDepth-thirdDepth/2)<=2e-11L*(1+thirdDepth),"live second event chronology");
  CheckPublication(expected,m2,start);
  ExpectedWork secondExpected;
  secondExpected.Hold(marks1,t2);
  secondExpected.Hold(marks2,thirdDepth/(2*afterSecond));
  secondExpected.Verify(reported);
}

void TestIntersectingKnots(const R::Background& b,const PlasmaBoost& boost,const Waves& waves) {
  // A path from the 0.01-spacing, 250 SEP/m³ frozen pilot alternated
  // between a + branch k-edge and a − branch subdivision. Reconstruct
  // the two node surfaces independently in kinetic-energy coordinates
  // y=(E'_+−mc²)/(m v0²), z=(E'_−−mc²)/(m v0²). A + mark preserves y
  // and a − mark preserves z. This witness is about the proposed discrete
  // generator's well-posedness even with unlimited arithmetic precision.
  const long double v0=2e6L, spacing=.01L, scale=v0*v0/(boost.c*boost.c);
  const long double relativeGamma=2*boost.gammaA*boost.gammaA-1;
  const long double offset=2*std::pow(boost.gammaA*boost.vA/v0,2);
  const long double d=2*boost.gammaA*boost.gammaA*boost.vA/v0;
  const long double edge=R::SpectralEdgesPerM()[30];
  const long double u=boost.gammaA*b.protonChargeC*b.magneticFieldT/(edge*boost.mass*v0);
  const auto p=[&](long double y){return std::sqrt(y*(2+scale*y));}; // p'/(m v0)
  // At the + node p'_+ x/(m v0)=u, so z=A(y). At the − node the
  // fourth of nine equal subdivisions from −1 to −u/p has parallel
  // momentum −(5p+4u)/9 in the same units. There y=B(z).
  const auto A=[&](long double y){return relativeGamma*y+offset+d*u;};
  const auto B=[&](long double z){return relativeGamma*z+offset-d*(5*p(z)+4*u)/9;};
  const auto derivative=[&](long double y){
    const auto z=A(y);
    return relativeGamma*(relativeGamma-5*d*(1+scale*z)/(9*p(z)));
  };
  long double low=.50913L,high=.50915L;
  Check(B(A(low))>low && B(A(high))<high,"two-mark intersection bracket");
  // On the WHOLE bracket dT/dy increases: (1+s z)/sqrt(z(2+s z))
  // has derivative −1/p(z)^3. Endpoint inequalities establish a strict
  // contraction, and verify the node identities throughout the bracket.
  for (long double y : {low,high}) {
    Check(derivative(y)>.973L && derivative(y)<.974L &&
          std::ceil((1-u/p(y))/spacing)==5 &&
          std::ceil((1-u/p(A(y)))/spacing)==9,
          "two-mark contraction and mesh topology");
  }
  for (unsigned i=0;i<64;++i) {
    const auto mid=(low+high)/2;
    if (B(A(mid))>mid) low=mid; else high=mid;
  }
  const long double root=(low+high)/2, initialY=root+1e-8L;
  auto momentum=boost.mass*v0*p(initialY);
  E::Frame frame;
  E::PitchMesh mesh;
  Check(E::PrepareFrame(b,1,1,&frame).ok() && E::BuildPitchMesh(frame,momentum,spacing,&mesh).ok(),
        "intersecting pitch meshes");
  // Recover the exact native + node by its bin sides, without rounding
  // a reconstruction of the physical resonance onto that node.
  std::size_t j=1;
  while (j<mesh.linkBin.size() &&
         !(mesh.pitch[j]>0 && mesh.linkBin[j-1]==30 && mesh.linkBin[j]==29)) ++j;
  Check(j<mesh.linkBin.size(),"positive k-edge witness");
  long double pitch=mesh.pitch[j], y=initialY, firstEscape=0, firstWait=0, lastEscape=0, lastWait=0;
  for (unsigned n=0;n<96;++n) {
    const long double z=A(y), expectedY=B(z);
    for (int sign : {-1,1}) {
      E::SlabGenerator generator;
      const auto status=E::BuildSlabGenerator(frame,momentum,pitch,1.,spacing,waves,&generator);
      Check(status.ok(),status.message.c_str());
      const auto largest=std::max_element(generator.marks.begin(),generator.marks.end(),
          [](const E::SlabMark& l,const E::SlabMark& r){return l.link.hostRatePerS<r.link.hostRatePerS;});
      Check(largest->branch==sign,"attracting path alternates physical marks");
      // Compare the compiled destination after each selected jump with the
      // predicted physical surfaces. Nonselected rates remain positive and
      // bounded. Record competing-mark probability without computing 1−p
      // by subtracting rounded nearly-equal numbers.
      long double escape=0;
      for (const auto& mark:generator.marks)
        if (&mark!=&*largest) escape+=mark.link.hostRatePerS/generator.totalPerS;
      momentum=largest->momentum;
      pitch=largest->link.destinationPitch;
      frame.branch=sign;
      const long double expectedPitch=sign<0 ? -(5+4*u/p(z))/9 : u/p(expectedY);
      const long double expectedP=p(sign<0 ? z : expectedY)*boost.mass*v0;
      Check(std::abs(pitch-expectedPitch)<1e-15L && std::abs(momentum/expectedP-1)<1e-15L,
            "compiled alternating node image");
      if (sign==-1) {
        lastWait=1/generator.totalPerS;
        lastEscape=escape;
        if (n==0) {firstWait=lastWait; firstEscape=escape;}
      }
    }
    y=expectedY;
  }
  // In the contraction neighbourhood |x-x_node| is proportional to
  // |y-y*|. Thus both E[wait] and the chance of leaving the alternating
  // path decay geometrically. In the ideal rate law this gives positive
  // probability of infinitely many marks in finite plasma time. These
  // finite samples measure the two scalings against the independent map.
  const long double shrink=std::pow(derivative(root),95);
  Check(firstWait>0 && firstEscape>0 && firstEscape<.01L &&
        std::abs(lastWait/(firstWait*shrink)-1)<.005L &&
        std::abs(lastEscape/(firstEscape*shrink)-1)<.005L,
        "finite-time accumulation in off-grid branching");
  // At the intersection the incoming + node is certified, but its
  // encoding in the other frame cannot distinguish the two sides of
  // that powered numerical subdivision. An earlier particle has already
  // processed a due event in the candidate. Require a typed refusal
  // and preservation of the previous physical state and both RNG streams.
  E::SlabBatch rejected;
  rejected.waves=waves;
  E::SlabParticle earlier(T::KeyedRandomStream(123,1,9,0));
  earlier.branch=1; earlier.momentum=boost.mass*v0*p(initialY); earlier.pitch=.614L;
  earlier.weight=1; earlier.due=true;
  rejected.particles.push_back(earlier);
  E::SlabParticle wall(T::KeyedRandomStream(123,2,9,0));
  wall.branch=1; wall.momentum=boost.mass*v0*p(root); wall.weight=1;
  frame.branch=1;
  Check(E::BuildPitchMesh(frame,wall.momentum,spacing,&mesh).ok(),"intersection mesh");
  const auto positive=std::find_if(mesh.pitch.begin(),mesh.pitch.end(),
      [&](long double x){return std::abs(x-u/p(root))<1e-15L;});
  Check(positive!=mesh.pitch.end(),"intersection positive node missing");
  wall.pitch=*positive;
  rejected.particles.push_back(wall);
  rejected.events=7;
  std::array<long double,2> diagnostic{{17,19}};
  const auto refused=E::AdvanceSlabBatch(b,1,spacing,1e-6L,false,&rejected,nullptr,&diagnostic);
  Check(refused.code==T::StatusCode::UnresolvedCoefficient && refused.message=="ambiguous boosted pitch subdivision" &&
        rejected.events==7 && rejected.particles.front().due && rejected.particles.front().pitch==earlier.pitch &&
        rejected.particles.back().pitch==wall.pitch && rejected.particles.back().opticalDepth==0 &&
        rejected.particles.front().random.SaveState().integerState==earlier.random.SaveState().integerState &&
        rejected.particles.back().random.SaveState().integerState==wall.random.SaveState().integerState &&
        rejected.waves[0].magneticJ==waves[0].magneticJ && rejected.waves[1].magneticJ==waves[1].magneticJ &&
        diagnostic[0]==17 && diagnostic[1]==19,"unresolved two-frame intersection changed the batch");
  std::cout<<std::setprecision(14)<<"two-frame attracting intersection y="<<root
           <<" derivative="<<derivative(root)<<" initial_wait_s="<<firstWait
           <<" terminal_wait_s="<<lastWait<<" initial_escape_probability="<<firstEscape
           <<" terminal_escape_probability="<<lastEscape<<" complete_pairs=96\n";
}

void Test(const R::Background& b) {
  const PlasmaBoost boost(b);
  const long double speed=2e6L;
  const Phase start={1,boost.mass*speed/std::sqrt(1-speed*speed/(boost.c*boost.c)),.614L};
  Waves waves;
  const auto full=R::SupportedSlabBand(-1).shapeIntegralPerM;
  for (std::size_t s=0;s<waves.size();++s) {
    waves[s].volumeM3=1e15;
    waves[s].resolved=true;
    for (std::size_t j=0;j<R::SpectralBins;++j)
      waves[s].magneticJ[j]=(s==0 ? .75 : .25)*R::SupportedSlabBand(j).shapeIntegralPerM/full;
  }
  TestPopulationWork(b,boost,waves,start);
  unsigned paths[2][2]={};
  long double maximumClockError=0,maximumCut=0,liveClockContrast=0;
  // Keys are fixed up front. Compare at the midpoint of each of the first
  // three holding intervals. These are bounded pathwise checks of
  // t_(n+1)=t_n-log(U)/sum(r_m) and Pr(mark=m)=r_m/sum(r), conditional on
  // common uniforms. All three independently initialized native batches
  // start at t=0 so the last check spans two jumps in a SINGLE host batch.
  for (unsigned id=1;id<=128;++id) {
    T::KeyedRandomStream random(20220831,id,9,0);
    E::SlabParticle initial(random);
    initial.branch=start.branch;
    initial.momentum=start.p;
    initial.pitch=start.x;
    initial.weight=Weight;
    Phase q=start;
    BinWork expected{};
    ExpectedWork past;
    long double time=0;
    int firstSide=-1;
    for (unsigned fired=0;fired<=2;++fired) {
      const auto marks=ReferenceMarks(b,boost,q,waves);
      const auto rate=Total(marks);
      const long double depth=-std::log((long double)random.UniformOpen01());
      const long double cut=time+depth/(2*rate);
      maximumCut=std::max(maximumCut,cut);
      E::SlabBatch state;
      state.waves=waves;
      state.particles.push_back(initial);
      std::array<long double,2> reported{};
      const auto status=E::AdvanceSlabBatch(b,1,Spacing,cut,true,&state,nullptr,&reported);
      Check(status.ok(),status.message.c_str());
      Check(state.events==fired,"finite-time event chronology");
      const auto& particle=state.particles.front();
      const auto clockError=std::abs(particle.opticalDepth-depth/2);
      maximumClockError=std::max(maximumClockError,clockError);
      // Mid-interval residual optical depth equals H/2; error budget is in
      // optical-depth units. Independent quadrature, boosts and summed
      // waiting times contribute to the binary floating-point difference.
      Check(clockError<=2e-11L*(1+depth),"finite-time event chronology");
      Check(particle.branch==q.branch && std::abs(particle.pitch-q.x)<1e-13L &&
            std::abs(particle.momentum/q.p-1)<1e-13L,"finite-time marked phase");
      Check(particle.random.SaveState().integerState==random.SaveState().integerState,
            "finite-time keyed stream position");
      for (int s=0;s<2;++s) {
        Check(state.waves[s].magneticJ==waves[s].magneticJ,"frozen wave store changed");
        for (std::size_t j=0;j<R::SpectralBins;++j) {
          // Untouched branches/bins have exact zero. The signed sum in
          // a repeated bin may cancel, hence scale its error to the largest
          // possible jump work for this orbit, in magnetic joules.
          const long double bound=2e-13L*Weight*boost.gammaA*boost.vA*start.p;
          Check(std::abs(state.magneticChangeJ[s][j]-expected[s][j])<=bound &&
                (expected[s][j]!=0 || state.magneticChangeJ[s][j]==0),
                "finite-time work attribution");
        }
      }
      ExpectedWork atCut=past;
      atCut.Hold(marks,depth/(2*rate));
      atCut.Verify(reported);
      if (fired==2) break;
      past.Hold(marks,depth/rate);
      time+=depth/rate;
      const int next=Pick(marks,random.UniformOpen01()*rate);
      const int side=next/2;
      const auto& mark=marks[next];
      Check(mark.bin>=0,"reference event in a gap");
      expected[side][mark.bin]+=mark.work;
      if (fired==0) firstSide=side;
      else ++paths[firstSide][side];
      q=mark.end;
    }
    TestLivePublication(b,boost,waves,start,initial,liveClockContrast);
    TestDueAndRefusal(b,boost,waves,start,initial);
  }
  Check(liveClockContrast>1e-8L,"live fixture could not resolve feedback in the optical clock");
  TestIntersectingKnots(b,boost,waves);
  std::cout<<std::setprecision(12)<<"paths (++,+-,-+,--)";
  for (const auto& row:paths) for (unsigned n:row) {
    Check(n>0,"missing physical branch pair");
    std::cout<<" "<<n;
  }
  std::cout<<" max_absolute_optical_depth_error="<<maximumClockError
           <<" maximum_live_frozen_clock_shift="<<liveClockContrast
           <<" max_compensator_error_relative_to_operands="<<largestRelativeToWorkOperands
           <<" largest_frozen_reference_cut_s="<<maximumCut<<"\n";
}
} // namespace

int main() {
  try {
    R::Background b;
    // Input is the signed B9 reference packet header in SI units. The
    // following single-transfer reference rows belong to the B9 suite.
    Check(bool(std::cin>>b.magneticFieldT>>b.massDensityKgPerM3>>b.protonMassKg
                       >>b.protonChargeC>>b.permeability>>b.lightSpeedMPerS),
          "missing B9 plasma constants");
    Test(b);
  } catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
  }
}
