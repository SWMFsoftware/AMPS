// Independent sensitivity and rejection controls for the population
// charge diagnostic. Exact dyadic fixtures keep analytic expectations
// separate from any measured solver output.
#include "replay_transport.h"
#include <iostream>
#include <cstdlib>
#include <iomanip>
#include <random>

namespace {
using namespace PIC::ParticlePopulation;
using namespace PIC::ParticlePopulation::Charge;
int checks=0;
void Test(bool result,const char* label) {
  if(!result) throw std::runtime_error(label);
  ++checks;
  std::cout<<"PASS "<<label<<'\n';
}
template<class Call>
void Reject(Call call,const char* reason) {
  try {call();}
  catch(const std::invalid_argument& error) {
    Test(std::string(error.what())==reason,reason);
    return;
  }
  throw std::runtime_error(std::string("missed rejection ")+reason);
}
Leaf Cube() {
  Leaf leaf;
  leaf.width=1;
  for(unsigned c=0;c<8;++c) leaf.trace[c].emplace_back(c,1);
  return leaf;
}

void Transport() {
  // A single positive unit charge traverses one quarter cell in one
  // solver time. The current is constant in time for this linear test.
  // Deposit the laboratory signed corner moments at the old position.
  auto leaf=Cube();
  Field initial(8),next(8),current(8),birth(8),zero(8);
  Corners old{},now{};
  leaf.Deposit(old,{.25,0,0},Bound(1));
  leaf.Deposit(now,{.5,0,0},Bound(1));
  leaf.Scatter(initial,1,old);
  leaf.Scatter(next,1,now);
  Current lab{};
  lab[0][0]=.1875;
  lab[1][0]=.0625;
  auto transport=leaf.WeakTransport(lab,Bound(1));
  leaf.Scatter(current,1,transport);
  Test(transport[0].x==-.25 && transport[1].x==.25,"unit positive translation");
  auto residual=Defect(initial,next,current,zero);
  for(auto& row:residual)
    Require(row[1].x==0 && row[1].lo<=0 && row[1].hi>=0,"inexact translation");
  Test(true,"unit flow and interval");
  // Birth at the left face adds one unit before moving to x=1/4.
  // The initial inventory of this test is empty.
  birth[0][1]=Bound(1);
  Test(Defect(zero,initial,current,birth)[0][1].x==0 &&
       Defect(zero,initial,current,birth)[1][1].x==0,"signed inlet impulse");
  birth[0][1]=Bound(-1);
  Test(Defect(zero,initial,current,birth)[0][1].x==2,"wrong inlet sign detected");
  Test(Defect(initial,next,zero,zero)[0][1].x==-.25,"omitted bulk transport detected");
  Reject([&]{Defect(initial,next,{},zero);},"missing or inconsistent continuity inputs");
  Reject([&]{leaf.Deposit(old,{1.1,0,0},Bound(1));},"outside charge leaf");

  // On a side-1/2 cube, sample x,y,z fractions (1/2,1/4,3/4).
  // grad S_000 = (-3/8,-1/4,-3/4). Set qwv=(-2,1,3), dt=1/2.
  // This checks charge sign, all transverse factors and a non-unit width.
  leaf.width=.5;
  Current j{};
  for(int i=0;i<8;++i) {
    const Real w=.5L*(i&2?.25L:.75L)*(i&4?.75L:.25L);
    j[i]={-2*w,w,3*w};
  }
  auto contribution=leaf.WeakTransport(j,Bound(.5));
  Test(contribution[0].x==-.875L,"full transverse derivative and units");
  Real net=0;
  for(auto q:contribution) net+=q.x;
  Test(net==0,"constant test function annihilates weak transport");

  // Coarse master 0 receives contributions from several leaves. Half
  // of the hanging-node charge lies on master 0, the rest on master 1.
  // A cell-local maximum would miss the contribution from its neighbor.
  leaf.trace[0]={{0,.5},{1,.5}};
  Field q(8);
  Corners source{};
  source[0]=Bound(1);
  leaf.Scatter(q,0,source);
  Cube().Scatter(q,0,source);
  Test(q[0][0].x==1.5 && q[1][0].x==.5,"shared and constrained masters");
  History h(8,1);
  h.Advance(1,q);
  Test(h.Maximum(leaf.Support(8),0).peak.x==1.5,"external contribution in support");
  leaf.trace[0].push_back({0,.25});
  Reject([&]{leaf.Support(8);},"duplicate trace");
  leaf.trace[0]={{0,.5}};
  Reject([&]{leaf.Support(8);},"missing or incomplete trace");
  // Non-dyadic rational 1/10 must be enclosed on the host. Full interval
  // controls for propagated non-dyadic data are in charge_interval.py.
  const auto tenth=Bound(1).divided(10);
  Test(tenth.lo*10<1 && tenth.hi*10>1,"outward rounding");
}

void PrefixCases() {
  Field jump(2);
  History all(2,1),late(2,2);
  for(int k=1;k<=3;++k) {
    // Opposite master signs keep total cell charge unchanged. Electrons
    // cancel protons on both masters. Compute all three channels explicitly.
    const int sign=k==3?-2:1;
    jump[0]={Bound(sign),Bound(-sign)};
    jump[1]={Bound(-sign),Bound(sign)};
    all.Advance(k,jump);
    if(k>=2) late.Advance(k,jump);
  }
  Test(all.At(0,0).signedSum.x==0 && all.At(0,0).absoluteSum.x==4 &&
       all.Maximum({0,1},0).peak.x==2 && all.At(0,0).largest.push==2,"past peak remains after cancellation");
  Test(all.Maximum({0,1},2).peak.x==0,"sum signs before maximum");
  Test(late.Maximum({0,1},0).peak.x==1,"window restarts its own prefix");
  Reject([&]{late.Advance(5,jump);},"charge history discontinuity");
  Test(Forecast(Bound(),Bound()).outcome==Outcome::Within,"no edits with zero denominator");
  Test(Forecast(Bound(1),Bound()).outcome==Outcome::Excess,"positive exposure with zero denominator");
  Test(Forecast(Bound(1),Bound(11)).outcome==Outcome::Within,"below provisional ceiling");
  Test(Forecast(Bound(1),Bound(9)).outcome==Outcome::Excess,"above provisional ceiling");
  Test(Forecast(Bound(1),Bound(10)).outcome==Outcome::Unresolved,"unresolved threshold withheld");
}

void EventCases() {
  Record ion{1,{.25,.5,.75},{.125,0,0},2.,1,false};
  OffTape tape;
  tape.Marker(42,ion,1);
  tape.Marker(43,ion,1);
  tape.Complete();
  tape.Event(1,1,42,"hit",1,2.);
  Reject([&]{tape.Event(1,1,42,"hit",1,2.);},"duplicate transport event");
  Reject([&]{tape.Event(1,2,42,"hit",1,2.);},"stale contact or physical weight");
  tape.Event(1,3,44,"in",1,2.);
  tape.Event(1,4,44,"out",1,2.);
  tape.Event(1,5,45,"in",1,2.);
  // Original slot is reused, but the arrival has a fresh trajectory.
  tape.Marker(43,ion,.125);
  ion.arrival=true;
  tape.Marker(45,ion,1);
  tape.Complete();
  Test(tape.count()==2,"rim, absorption, transferred owner and arrival");
  Reject([&]{tape.Complete();},"trajectory lost without boundary event");
  Reject([&]{tape.Event(0,6,45,"in",1,2.);},"recycled trajectory");
  ion.arrival=false;
  Reject([&]{tape.Marker(46,ion,1);},"missing predecessor");
}

void OrbitFaults() {
  const Record old{1,{.25,.5,.75},{.125,0,0},2.,1,false};
  auto survivor=old;
  survivor.w=3.;
  Test(OrbitCorrection(old,survivor,2.5)==3./2.5,"stored weight change keeps the recorded orbit");
  auto wrong=survivor;
  wrong.x[0]=std::nextafter(old.x[0],1.);
  Reject([&]{OrbitCorrection(old,wrong,2.5);},"orbit-changing edit cannot use fixed-field tape");
  wrong=survivor;
  wrong.v[0]=std::nextafter(old.v[0],1.);
  Reject([&]{OrbitCorrection(old,wrong,2.5);},"orbit-changing edit cannot use fixed-field tape");
  wrong=survivor;
  wrong.species=0;
  Reject([&]{OrbitCorrection(old,wrong,2.5);},"orbit-changing edit cannot use fixed-field tape");
  wrong=survivor;
  wrong.arrival=true;
  Reject([&]{OrbitCorrection(old,wrong,2.5);},"orbit-changing edit cannot use fixed-field tape");
  wrong=survivor;
  wrong.w=0;
  Reject([&]{OrbitCorrection(old,wrong,2.5);},"unsafe storage conversion");
}

// Exercise the actual phase-space selector using the same 64+1-marker
// coarse fixture as the owner integration test. The tape prescribes
// stationary paths to isolate population history from physical transport.
// No current or self-consistent field is inferred from this example.
void PersistentEdits() {
  constexpr Id seed=8054;
  std::mt19937 engine(seed); // Site zero, PIC ion ID zero.
  auto random=[&] {return (engine()+.5)*0x1p-32;};
  Work records;
  IdList lineage;
  for(int i=0;i<65;++i) {
    Record p;
    p.key=i+1; p.species=1; p.w=1.25; // Owner stores correction 0.5 on a 2.5 base.
    p.arrival=(i==64);
    for(unsigned d=0;d<3;++d) {
      p.x[d]=6.5+.9*(random()-.5);
      p.v[d]=(random()+random()+random()-1.5)/8;
    }
    records.push_back(p);
    lineage.push_back(1000+i);
  }
  auto leaf=Cube();
  leaf.low.fill(6);
  CellView view{{0,6,6,6},leaf.low,{7,7,7},2.5,1,records.data(),records.size()};
  MergeTape frozen(Scope::DownstreamCoarse,false,seed,0),evolving(Scope::DownstreamCoarse,true,seed,0);
  std::size_t priorRemoved=0;
  for(int step=1;step<=3;++step) {
    Counts a{},b{};
    Field first(8),second(8);
    frozen.Sweep(view,lineage,leaf,step!=2,step,Bound(1),a,first);
    evolving.Sweep(view,lineage,leaf,step!=2,step,Bound(1),b,second);
    if(step==1) {
      Test(a.removed==6 && b.removed==6 && a.draws==27 &&
           b.ions==59 && b.arrivals==1,"real planner first fast sweep");
      Real net=0,peak=0;
      for(std::size_t i=0;i<8;++i) {
        Require(first[i][1].x==second[i][1].x,"different starting forecast");
        net+=first[i][1].x;
        peak=std::max(peak,std::abs(first[i][1].x));
      }
      Test(std::abs(net)<1.e-12L && peak>1.e-4L,"zero net within rounding and resolved charge jump");
      Test(frozen.modified()==0 && evolving.modified()>0,"frozen and evolving histories separate");
      records.back().arrival=false;
      view.base=.3125;
    }
    if(step==2)
      Test(a.ions==65 && b.ions==59 && b.removed==0,"old edits carried through masked fine-weight owner");
    if(step==3)
      Test(a.ions==65-a.removed && b.ions==65-b.removed-priorRemoved,"evolving recount");
    Test(std::abs(b.weight-81.25L)<1.e-12L,"retained and removed weights balance");
    priorRemoved+=b.removed;
  }
  view.cell.level=1;
  Reject([&]{ Counts c; Field f(8); evolving.Sweep(view,lineage,leaf,true,4,Bound(1),c,f); },
         "fine leaf accidentally selected");
}
// Allow the independent Python rational oracle to supply exact binary64
// stress values. Emit hexadecimal long doubles without losing endpoints
// to decimal reformatting. This mode accepts no trajectory input.
void Intervals() {
  std::cout<<std::hexfloat;
  auto read=[](const std::string& text) {
    char* end=nullptr;
    const double value=std::strtod(text.c_str(),&end);
    Require(!text.empty() && *end==0 && std::isfinite(value),"invalid interval fixture");
    return value;
  };
  auto value=[&]() {
    std::string text;
    Require(bool(std::cin>>text),"missing interval input");
    return read(text);
  };
  std::string width;
  while(std::cin>>width) {
    auto cell=Cube();
    cell.width=read(width);
    const auto dt=value(),weight=value();
    const Vec x{value(),value(),value()};
    Current j;
    for(auto& node:j) for(auto& d:node) d=value();
    Corners q{};
    cell.Deposit(q,x,Bound(weight));
    const auto f=cell.WeakTransport(j,Bound(dt));
    for(int c=0;c<8;++c) {
      const auto answer=q[c]-f[c];
      std::cout<<answer.lo<<' '<<answer.x<<' '<<answer.hi<<'\n';
    }
  }
}
} // anonymous namespace
int main(int argc,char** argv) {
  try {
    if(argc==2 && std::string(argv[1])=="--interval") { Intervals(); return 0; }
    Require(argc==1,"invalid control argument");
    Transport();
    PrefixCases();
    EventCases();
    OrbitFaults();
    PersistentEdits();
    std::cout<<"CHARGE_CONTROLS_PASS "<<checks<<'\n';
    return 0;
  } catch(const std::exception& e) {
    std::cerr<<"FAIL "<<e.what()<<'\n';
    return 1;
  }
}
