// FWE31 item 7. Compare the staged AMPS two-cell chronology before rejection
// with a separate particle/rate replay, using identical random inputs only.
#include "sep_a5_chronology.h"
#include "fwe31_x1_reference.h"
#include "../util/sep_finite_wave_a5_simulator.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
namespace F=SEP::Validation::FiniteWaveEnergy;
namespace A=F::A5;
namespace E=F::A4;
namespace S=F::A5Simulator;
using Values=std::map<std::string,long double>;
int RunChronologyX1(std::istream&,std::ostream&,
  void (*)(const A::ChronologyState&,const A::ChronologyState&),
  void (*)(const A::ChronologyState&,Values&));
std::string Fwe31StateImage(const A::ChronologyState&);

namespace {
void Require(bool ok,const std::string& message) {if(!ok)throw std::runtime_error("FWE31 X1 "+message);}
constexpr long double tolerance=1e-12L;
void Compare(long double x,long double y,long double tol,const std::string& k) {
  if(!std::isfinite(x)||!std::isfinite(y)||std::fabs(x-y)>tol*std::fabs(y)) {
    std::ostringstream s;s<<std::setprecision(18)<<k<<" "<<x<<" vs "<<y<<" relative allowance "<<tol;
    Require(false,s.str());
  }
}
void CompleteRollback(const A::ChronologyState& before,const A::ChronologyState& after) {
  Require(Fwe31StateImage(before)==Fwe31StateImage(after),"rollback changed committed bytes");
}
std::array<double,2> Draw(std::uint64_t seed,std::uint64_t key,std::uint64_t index) {
  // Initialization consumes the waiting-time draw even when the study then
  // imposes a unit initial optical depth. Its mark uses the second uniform.
  SEP::Transport::KeyedRandomStream stream(seed,key,E::OperatorId,index);
  const double waiting=stream.UniformOpen01();
  return {{waiting,stream.UniformOpen01()}};
}
Values Flatten(const S::X1Sequence& seq) {
  Values v;
  v["count"]=seq.events.size();
  for(std::size_t n=0;n<seq.events.size();++n) {
    const auto& e=seq.events[n];
    const auto p="event/"+std::to_string(n)+"/";
    v[p+"key"]=e.key;v[p+"index"]=e.index;v[p+"mark"]=e.mark;
    v[p+"component"]=e.component;v[p+"cell"]=e.cell;v[p+"bin"]=e.bin;
    v[p+"uniform"]=e.uniform;v[p+"new_depth"]=e.newDepth;v[p+"time_s"]=e.timeS;
    for(std::size_t j=0;j<e.boundaries.size();++j)v[p+"cdf/"+std::to_string(j)]=e.boundaries[j];
    for(unsigned cell=0;cell<2;++cell)for(unsigned b=0;b<2;++b)
      v[p+"magnetic_J/"+std::to_string(cell)+"/"+std::to_string(b)]=e.magneticJ[cell][b];
    v[p+"waiting/count"]=e.waitingKeys.size();
    for(std::size_t j=0;j<e.waitingKeys.size();++j)v[p+"waiting/"+std::to_string(j)]=e.waitingKeys[j];
    for(unsigned key=1;key<=4;++key) {
      const auto reader=p+"reader/"+std::to_string(key)+"/";
      v[reader+"rate_per_s"]=e.totalByKey[key-1];
      for(unsigned j=0;j<4;++j)v[reader+std::to_string(j)]=e.ratesByKey[key-1][j];
    }
  }
  for(unsigned key=1;key<=4;++key)v["depth/"+std::to_string(key)]=seq.residualByKey[key-1];
  v["m2_position_over_L"]=seq.m2PositionOverL;
  return v;
}
bool Exact(const std::string& key) {
  const auto end=key.substr(key.rfind('/')+1);
  return end=="count"||end=="key"||end=="index"||end=="mark"||end=="cell"||end=="bin"||
      end=="component"||end=="uniform"||key.find("/waiting/")!=std::string::npos;
}
void FixedDestination(const A::ChronologyState& state,Values& audits) {
  // Fix both cell spectra while crossing. Only ownership can request a
  // full Rebase; the arrival's source orbit/rates must not remain cached.
  auto cells=state.engines;
  const auto source=cells[0].particles.at(0);
  auto findArrival=[&]()->const E::ParticleState& {return cells.at(1).particles.at(0);};
  std::vector<A::MappedPosition> positions;
  const double L=4e7;
  for(std::size_t cell=0;cell<2;++cell)for(const auto& p:cells[cell].particles) {
    const double x=state.positionM.at(p.input.key);
    positions.push_back({p.input.key,cell,x,p.input.key==1?1.1*L:x});
  }
  std::vector<A::MigrationReceipt> transfers;
  Require(A::TransferMappedParticles(&cells,{0,L,2*L},positions,0,&transfers).status.ok(),"fixed migration rejected");
  const auto& moved=findArrival();
  Require(transfers.size()==1&&moved.input.key==1&&moved.arrivalNeedsPreparation&&
          moved.eventIndex==source.eventIndex&&moved.random.keyIdentity==source.random.keyIdentity&&
          moved.random.integerState==source.random.integerState&&moved.random.schema==source.random.schema&&
          moved.random.hasSpareNormal==source.random.hasSpareNormal&&moved.random.spareNormal==source.random.spareNormal&&
          moved.clock.anchorOpticalDepth==source.clock.anchorOpticalDepth&&moved.clock.deadlineS==source.clock.deadlineS&&
          transfers[0].residualOpticalDepth==1,"fixed migration lost key, residual or random state");
  for(unsigned b=0;b<2;++b)
    Require((moved.branches[b].activity==E::BranchActivity::Stopped)==
            (source.branches[b].activity==E::BranchActivity::Stopped),"fixed migration changed a stop latch");
  for(auto& c:cells) {
    E::RebaseReceipt rb;
    std::vector<E::ParticleUpdate> unchanged;
    for(const auto& p:c.particles)unchanged.push_back({p.input.key,p.particle.parallelMomentumKgMPerS,
                                                       p.particle.perpendicularMomentumKgMPerS});
    Require(E::Rebase(&c,c.spectrum,0,2,unchanged,0,&rb).status.ok()&&rb.reseeded,
            "identical numeric spectrum hid an arrival or a departure");
    for(unsigned h=0;h<4;++h) {
      std::vector<std::size_t> expected;
      for(std::size_t i=0;i<c.particles.size();++i) {
        const auto& branch=c.particles[i].branches[h/2];
        if(static_cast<unsigned>(branch.helicity)==h%2&&
           std::find(branch.readBins.begin(),branch.readBins.end(),0)!=branch.readBins.end())expected.push_back(i);
      }
      Require(c.readers[h][0]==expected,"rebuilt destination or source reader index is wrong");
    }
  }
  const auto& target=cells.at(1).spectrum;
  S::RateSpectrum bins;
  for(unsigned b=0;b<2;++b)bins[b]={target.kEdgesPerM[0],target.kEdgesPerM[1],target.magneticEnergyJ[2*b+1][0]};
  const auto ref=S::EvaluateRates({source.particle.parallelMomentumKgMPerS,source.particle.perpendicularMomentumKgMPerS},
      {target.alfvenSpeedMPerS,target.meanMagneticFieldT,target.volumeM3},bins,source.input.weight,source.input.maximumPitchStep);
  for(unsigned j=0;j<4;++j) {
    const auto coordinate="fixed_destination/rate/"+std::to_string(j);
    audits[coordinate]=findArrival().ratesPerS[j];
    Compare(audits[coordinate],ref[j].perS,128*std::numeric_limits<double>::epsilon(),coordinate);
  }
  auto duplicate=state.engines;
  duplicate[1].particles[0].input.key=1;
  const auto refusal=A::ValidateMigrationCells(duplicate);
  Require(refusal.status.code==F::JumpCode::InvalidInput&&refusal.particleKey==1,"duplicate ownership admitted");
  // Exercise the actual public driver initializer as well. With fixed cell
  // positions disabled the duplicate is refused specifically by the global
  // uniqueness guard, before any image is published.
  auto d=state.deck;d.movePositions=false;
  std::vector<std::vector<E::ParticleInput>> inputs(2);
  for(unsigned i=0;i<2;++i)for(const auto& p:duplicate[i].particles)inputs[i].push_back(p.input);
  A::ChronologyState kept=state;
  const auto bad=A::InitializeChronology(d,state.origin,state.origin,state.engines[0].seed,inputs,{},&kept);
  Require(bad.status.code==F::JumpCode::InvalidInput&&bad.particleKey==1,"driver admitted duplicate key");
  CompleteRollback(state,kept);
}
}
int RunFwe31X1(std::uint64_t seed,const std::string& directory) {
  S::X1Sequence sequence;
  try {sequence=S::ReplayX1(seed,Draw);}
  catch(const std::runtime_error& e){throw std::domain_error(std::string("X1 reference precondition: ")+e.what());}
  const auto expected=Flatten(sequence);
  std::ofstream csv(directory+"/FWE31-X1.csv");
  csv.exceptions(std::ios::badbit|std::ios::failbit);
  csv<<"seed,comparison,coordinate,observed,expected,relative_allowance\n"
     <<std::setprecision(std::numeric_limits<long double>::max_digits10);
  auto score=[&](const char* group,const std::string& k,long double a,long double b,long double tol) {
    csv<<seed<<','<<group<<','<<k<<','<<a<<','<<b<<','<<tol<<'\n';
    Compare(a,b,tol,k);
  };
  if(seed==20261129) {
    Require(expected.size()==sizeof(Fwe31X1Ref::Canonical)/sizeof(*Fwe31X1Ref::Canonical),
            "canonical event field count differs");
    for(const auto& r:Fwe31X1Ref::Canonical)
      score("256bit",r.key,expected.at(r.key),r.value,Exact(r.key)?0:tolerance);
  }
  std::istringstream input(std::to_string(seed)+" "+Fwe31X1Ref::Inputs);
  std::ostringstream output;
  Require(RunChronologyX1(input,output,CompleteRollback,FixedDestination)==0,"trajectory refused");
  std::istringstream stream(output.str());
  std::string group,key;long double val; Values trace,audit;
  while(stream>>group>>key>>val) {
    Require(group=="event_trace"||group=="audit","unknown result group");
    Require((group=="event_trace"?trace:audit).emplace(key,val).second,"duplicate measured field");
  }
  Require(stream.eof()&&expected.size()==trace.size(),"incomplete assembled event trace");
  for(const auto& e:expected)
    score("candidate",e.first,trace.at(e.first),e.second,Exact(e.first)?0:tolerance);
  for(const auto& e:Fwe31X1Ref::Audit)score("migration",e.key,audit.at(e.key),e.value,tolerance);
  // Evolve signed upwind faces independently. Right-hand bins are uniform
  // in each fixed cell; f=v_A tau/L=0.01 in each one-second material half.
  // Rates come from A5.7, never the production preparation. At step 2 a
  // forced +h on the fork is an elastic displacement on that same orbit.
  auto bins=sequence.initialSpectra;
  auto rate=[&](){ return S::EvaluateRates(sequence.initialPhases[0],{4e5,5e-9,1e6},bins[1],1e6,1./32); };
  for(unsigned half=0;half<=3;++half) {
    if(half) {
      const auto old=bins;
      bins[0][0].magneticJ+=.01*(sequence.initialSpectra[0][0].magneticJ-old[0][0].magneticJ);
      bins[0][1].magneticJ+=.01*(old[1][1].magneticJ-old[0][1].magneticJ);
      bins[1][0].magneticJ+=.01*(old[0][0].magneticJ-old[1][0].magneticJ);
      bins[1][1].magneticJ+=.01*(sequence.initialSpectra[1][1].magneticJ-old[1][1].magneticJ);
    }
    auto rates=rate();
    if(half<3) {
      const std::string p=half==0?"fixed_destination/rate/":(half==1?"migration/4/rate/":"migration/1/rate/");
      for(unsigned j=0;j<4;++j)score("mark_rate",p+std::to_string(j),audit.at(p+std::to_string(j)),
                                    rates[j].perS,128*std::numeric_limits<double>::epsilon());
    } else {
      score("forced_orbit","parallel",audit.at("migration/1/forced_parallel"),rates[1].target.parallel,tolerance);
      score("forced_orbit","perpendicular",audit.at("migration/1/forced_perpendicular"),rates[1].target.perpendicular,tolerance);
    }
  }
  for(unsigned step=0;step<2;++step)for(unsigned i=0;i<2;++i) {
    const auto p="outer/"+std::to_string(step)+"/"+std::to_string(i)+"/";
    const long double residual=audit.at(p+"residual"),bound=audit.at(p+"bound");
    Require(std::isfinite(bound)&&bound>=0,"invalid cell ledger bound");
    score("cell_ledger",p+"within_bound",std::fabs(residual)<=bound,1,0);
  }
  csv.close();
  return 0;
}
