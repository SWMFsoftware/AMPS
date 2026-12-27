// Common numerical banks. This adapter builds an immutable parent sample,
// calls the same per-species Plan as the owner, and applies versioned edits
// only to a private vector. No allocator, AMPS list or field is modified.
#include "population_amps.h"
#include "population_policy.h"
#include "population_statistics.h"
#include "population_weights.h"
#include <fstream>
#include <iostream>
#include <iomanip>
#include <random>
#include <set>
#include <sstream>
#include <tuple>
using namespace PIC::ParticlePopulation;
using namespace PIC::ParticlePopulation::Statistics;
using Word=std::uint64_t;
using Refusals=std::map<std::string,std::size_t>;
constexpr unsigned masks[]={1,2,4,7};
constexpr int checkpoints[]={1,2,5,10,60};

namespace {
void check(bool ok,const std::string& why) {
  if(!ok) throw std::runtime_error(why);
}

// Common random numbers for bank generation and mixing are disjoint from
// the production selection draws. Each cell owns an independent substream.
// A draw for a surviving particle is keyed to its original slot, never the
// number of markers removed or a mutable vector index.
Word mix(Word state,Word key) {
  auto z=state+0x9e3779b97f4a7c15ULL+key;
  z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;
  z=(z^(z>>27))*0x94d049bb133111ebULL;
  return z^(z>>31);
}
double uniform(Word bits) {return double(bits>>11)*0x1p-53;}
Vec position(Word seed,Word index) {
  Vec value{};
  for(int d=0;d<3;++d) value[d]=uniform(mix(mix(seed,index),d));
  return value;
}

Work bank(std::string kind,int n,int species,Word seed,double weight=1) {
  std::mt19937_64 gen(mix(seed,11));
  std::normal_distribution<double> normal;
  Work rows;
  for(int i=0;i<n;++i) {
    Record r;
    r.key=i+1; r.species=species; r.w=weight;
    r.x=position(mix(seed,1),r.key);
    r.v={normal(gen),normal(gen),normal(gen)};
    if(kind=="anisotropic") r.v[0]*=std::sqrt(2.);
    else if(kind=="beams") {
      // Equal streams in the ensemble. Randomize the extra sign when
      // the marker count is odd. Each component has unit thermal spread.
      r.v[1]+=((i^(seed>>3))&1) ? 2 : -2;
    } else if(kind=="correlated") {
      // x and vx have a known positive correlation. Preserve the parent
      // velocity variance because Var[x-1/2]=1/12 for this bank.
      r.v[0]=.6*r.v[0]+.8*std::sqrt(12.)*(r.x[0]-.5);
    } else if(kind=="stratified") {
      // C16 coarse cell = 2^3 fine tiles, each with 2^3 octants.
      // This numerical analogue checks stratification separately from
      // the actual scheduler's read-only production launch export.
      check(n==64,"stratified bank requires 64 markers");
      for(int d=0;d<3;++d) r.x[d]=(r.x[d]+((i>>(2*d))&3))/4;
    } else check(kind=="isotropic","unrecognized population");
    rows.push_back(r);
  }
  return rows;
}
CellView view(const Work& w,unsigned i=0) {
  CellView cell;
  cell.cell.i=i; cell.high={1,1,1}; cell.records=w.data(); cell.size=w.size();
  return cell;
}
Moments stats(const Work& w) { return measure(view(w)); }

Policy rules(const std::string& arm,int species) {
  Policy p;
  p.species=species==1 ? Species::Ions : Species::Electrons;
  p.baseParticlesPerCell=arm=="fast8" || arm=="local8" ? 8 : 27;
  if(arm=="legacy") p.locality=Locality::Legacy;
  else if(arm=="fast" || arm=="strict" || arm=="accurate" || arm=="fast8" ||
          arm=="charge" || arm=="diagonal") {
    p.backend=Backend::PhaseSpace;
    if(arm=="accurate") p.mergeMethod=MergeMethod::Accurate;
    else {
      if(arm=="charge") p.mergeMethod=MergeMethod::Charge;
      else if(arm=="diagonal") p.mergeMethod=MergeMethod::ChargeDiagonal;
      else p.mergeMethod=MergeMethod::Fast;
      p.mergeOld=16; p.mergeNew=p.mergeMethod==MergeMethod::Fast ? 10 : 15; p.mergeTries=3;
      p.mergeRatioMax=arm=="strict" ? 1.5 : 4.;
    }
  }
  else check(arm=="none" || arm=="local" || arm=="five" || arm=="local8","unknown method");
  return p;
}

// Preserve the slot ancestry for the remix. A merge's first p inputs own
// its p output slots. Key aliases are resolved only after the full plan,
// because an output of one AMPS triplet may be reused by another triplet.
void applyEdits(Work& w,const CellPlan& plan,bool fixedSurvivors) {
  if(plan.edits.empty()) return;
  std::map<RecordKey,std::size_t> slots;
  for(std::size_t i=0;i<w.size();++i) slots.emplace(w[i].key,i);
  for(const auto& e:plan.edits) {
    check(e.stage==Stage::Merge && e.inputs.size()>e.outputs.size(),"non-merge edit");
    for(std::size_t j=0;j<e.inputs.size();++j) {
      const auto index=slots.at(e.inputs[j]);
      slots.erase(e.inputs[j]);
      if(j<e.outputs.size()) {
        // The charge method may permute its inputs to choose a deletion.
        // Ensure the retained input carries its own state into the remix.
        if(fixedSurvivors)
          check(w[index].x==e.outputs[j].x && w[index].v==e.outputs[j].v,"moved charge survivor");
        const auto lineage=w[index].key;
        w[index]=e.outputs[j];
        check(slots.emplace(w[index].key,index).second,"duplicate survivor");
        w[index].key=lineage;
      } else w[index].key=0;
    }
  }
  w.erase(std::remove_if(w.begin(),w.end(),[](const Record& r){return r.key==0;}),w.end());
  check(slots.size()==w.size(),"stale slot");
}

// This diagnostic selects the extra five-bin arm already exposed by the
// production AMPS sweep. There is no corresponding input key or live arm.
// Using the same ordering and represented unit weights isolates the effect
// of the spatial-octant restriction from the velocity grid floor.
void floorOnly(Work& w,int goal,KeyedDraws& draws,Refusals& reasons) {
  std::sort(w.begin(),w.end(),[](const Record& a,const Record& b){
    return std::tie(a.x,a.v,a.w,a.key)<std::tie(b.x,b.v,b.w,b.key);
  });
  const auto accept=[&](const AmpsTuple& in,AmpsTuple& out) {
    const Work before(in.records.begin(),in.records.begin()+in.size);
    const Work after(out.records.begin(),out.records.begin()+out.size);
    const auto error=CheckTuple(before,after,1);
    if(!error.empty()) { ++reasons[error]; return false; }
    for(std::size_t j=0;j<out.size;++j) out.records[j].key=in.records[j].key;
    return true;
  };
  const auto draw=[&](Word g,Word a) {
    return std::array<double,2>{draws.Uniform(Stage::Merge,g,a,0),draws.Uniform(Stage::Merge,g,a,1)};
  };
  const auto error=SweepAmps(w,AmpsSweep{AmpsSearch::VelocityFloorTriplet,goal},accept,draw,&reasons);
  check(error.empty(),error);
}

struct History {
  Refusals refusal;
  int attempts=0,changed=0,firstBelow=0,draws=0;
  bool active=false;
};

void sweep(Work& w,const Policy& p,const std::string& arm,int species,
           Word seed,CellKey key,Step step,History& h,double base=1) {
  const auto t=BuildTarget(p,key.level,false);
  const auto eligible=std::count_if(w.begin(),w.end(),[](const Record& r){return !r.arrival;});
  if(arm=="none" || eligible<=t.mergeMax) return;
  ++h.attempts;
  const auto before=w.size();
  KeyedDraws draws(seed,key,species,step);
  if(arm=="five") {
    check(std::size_t(eligible)==before && base==1,"five-bin control is for numerical banks");
    floorOnly(w,int(t.nominal),draws,h.refusal);
  } else {
    auto cell=view(w);
    cell.cell=key;
    cell.base=base;
    auto plan=Plan(p,t,cell,species,step,draws);
    check(plan.error.empty(),plan.error);
    for(const auto& entry:plan.refusals) h.refusal[entry.first]+=entry.second;
    const bool fixed=p.mergeMethod==MergeMethod::Charge || p.mergeMethod==MergeMethod::ChargeDiagonal;
    applyEdits(w,plan,fixed);
    check(plan.afterMerge+before-eligible==w.size(),"bad output count");
  }
  h.draws+=int(draws.count());
  if(before!=w.size()) ++h.changed;
  if(h.attempts==1) h.active=before!=w.size();
  if(eligible-int(before-w.size())<=t.mergeMax && !h.firstBelow) h.firstBelow=int(step.push);
}

void summaryHeader() {
  std::cout<<"case\tsweep\tactive\ttriggered\tchanged\tfirst_below\tdraws\tcount\tneff\tcoincident"
           <<"\tG\tredraw_G\tw_min\tw_max\tw_mean\tw_q10\tw_q50\tw_q90\treasons";
  for(const char* label:{"old","post","fresh"}) {
    for(const char* k:{"x","y","z","xyz","ax","ay","xx","yy","zz","xy","xz","yz",
                       "minus_W","minus_v","minus_sd","minus_peak","plus_W","plus_v","plus_sd","plus_peak"})
      std::cout<<'\t'<<label<<'_'<<k;
    if(std::string(label)=="old") continue;
    for(const char* k:{"q","jx","jy","jz"}) for(int j=0;j<8;++j) std::cout<<'\t'<<label<<'_'<<k<<j;
  }
  std::cout<<'\n';
}
void emit(const Moments& m,int species,bool noise) {
  for(const auto d:masks) std::cout<<'\t'<<m.response(d);
  std::cout<<'\t'<<m.anisotropy(0)<<'\t'<<m.anisotropy(1);
  for(auto ij:{0,4,8,1,2,5}) std::cout<<'\t'<<m.covariance[ij/3][ij%3];
  for(auto s:{0,1}) {
    auto& beam=m.beam[s];
    std::cout<<'\t'<<beam.weight/m.W<<'\t'<<(beam.weight?beam.mean:std::numeric_limits<Wide>::quiet_NaN())
             <<'\t'<<beam.spread()<<'\t'<<beam.peak(s?1:-1);
  }
  if(noise) {
    // Charge and current per unit represented weight, for signed unit
    // charge. Count and density factors are common to the matched redraw.
    const auto factor=(species==1?1:-1)/m.W;
    for(auto x:m.number) std::cout<<'\t'<<x*factor;
    for(const auto& row:m.flux) for(auto x:row) std::cout<<'\t'<<x*factor;
  }
}
void run(int n,const std::string& kind,const std::string& arm,int species,
         bool remix,int maxCells,Word seed,int minCells) {
  const auto p=rules(arm,species);
  summaryHeader();
  int active=0;
  for(int id=0;id<maxCells;++id) {
    // Extend only if the initial active cohort is too small. Every arm
    // sees exactly the same first 400 cells. Extended samples are
    // deterministic prefixes, never refiltered by a measured distortion.
    if(id>=minCells && active>=200) break;
    auto key=mix(mix(mix(seed,n),species),id);
    Work original=bank(kind,n,species,key), w=original;
    History hist;
    for(int j=1;j<=60;++j) {
      if(remix && j>1) {
        for(auto& r:original) r.x=position(mix(key,j+100),r.key);
        for(auto& r:w) r.x=original.at(r.key-1).x;
      }
      sweep(w,p,arm,species,seed,{0,unsigned(id),unsigned(n),0},{Word(j)},hist);
      if(j==1 && hist.active) ++active;
      if(std::find(std::begin(checkpoints),std::end(checkpoints),j)==std::end(checkpoints)) continue;
      const auto before=stats(original),after=stats(w);
      check(std::abs(before.W-after.W)<=before.W*2e-13L,"weight drift");
      // For a remixed position-correlated launch, velocities retain their
      // original marginal and the new positions are independent of them.
      // A non-cubic achieved count cannot exactly match 4^3 strata.
      const auto freshKind=(kind=="stratified" && (w.size()!=64 || (remix && j>1))) ?
                           std::string("isotropic") : kind;
      auto control=bank(freshKind,int(w.size()),species,mix(key,1000+j),double(before.W/w.size()));
      if(kind=="correlated" && remix && j>1)
        for(auto& r:control) r.x=position(mix(key,j+500),r.key);
      const auto fresh=stats(control);
      std::vector<double> weights;
      for(auto& r:w) weights.push_back(r.w);
      std::sort(weights.begin(),weights.end());
      std::cout<<id<<'\t'<<j<<'\t'<<hist.active<<'\t'<<hist.attempts<<'\t'<<hist.changed
               <<'\t'<<hist.firstBelow<<'\t'<<hist.draws<<'\t'<<after.count<<'\t'<<after.effective()
               <<'\t'<<after.coincident<<'\t'<<relativeChange(before,after)<<'\t'<<relativeChange(before,fresh)
               <<'\t'<<weights.front()<<'\t'<<weights.back()<<'\t'<<after.W/w.size();
      for(double q:{.1,.5,.9}) std::cout<<'\t'<<weights[std::size_t(q*(w.size()-1))];
      std::cout<<'\t';
      for(const auto& [label,count]:hist.refusal) std::cout<<label<<':'<<count<<';';
      emit(before,species,false); emit(after,species,true); emit(fresh,species,true);
      std::cout<<'\n';
    }
  }
}

// Independent controls use exact moments or population identities. They
// exercise the executable before any scientific ensemble is classified.
void controls() {
  const Work empty;
  check(stats(empty).effective()==0,"empty count");
  Work witness;
  for(int axis:{0,1,2,0,0,0}) for(int sign:{-1,1}) {
    Record r;
    r.key=witness.size()+1;
    r.x={.5,witness.size()<6?.5:(sign>0?.1:.9),.5};
    r.v[axis]=sign; r.w=1; witness.push_back(r);
  }
  for(int j=0;j<4;++j) witness.push_back({Word(13+j),{.5,.5,.5},{},1,0,false});
  auto post=witness;
  post.erase(post.begin()+6,post.begin()+12);
  for(unsigned i=0;i<6;++i) post[i].w=2;
  const auto old=stats(witness),now=stats(post);
  check(CheckTuple(witness,post,1).empty() && old.W==now.W && now.W==16,"five moments");
  check(old.W*old.covariance[0][0]==8 && now.W*now.covariance[0][0]==4 &&
        old.W*old.covariance[1][1]==2 && now.W*now.covariance[1][1]==4 &&
        old.W*old.covariance[2][2]==2 && now.W*now.covariance[2][2]==4 &&
        old.anisotropy(0)==3 && now.anisotropy(0)==0,"pressure trace witness");
  check(std::abs(old.W*old.response(2)-3.84L)<1e-14L && now.response(2)==0 &&
        now.coincident==10 && relativeChange(old,now)>.2,"alternating loss");
  std::cout<<"PASS witness 3.84 -> 0, diagonal 8/2/2 -> 4/4/4\n";

  // E[(1-2x)^2]=1/3 and E[(1-2x)^4]=1/5. For fixed unequal
  // weights, independent positions scale Var[Y] by 1/N_eff. Choose
  // weights 1,2,3,4. Uniform independent draws obeying this formula
  // form a numerical implementation check, never application data.
  constexpr int cells=20000;
  for(unsigned mask:{1,7}) {
    Wide sum=0,sum2=0;
    const int d=mask==1?1:3;
    for(int i=0;i<cells;++i) {
      auto w=bank("isotropic",4,1,mix(85861,i));
      for(unsigned k=0;k<w.size();++k) w[k].w=k+1;
      const auto m=stats(w);
      check(std::abs(m.effective()-100.L/30)<1e-16L,"effective count");
      Wide exact=0;
      for(const auto& r:w) {
        Wide z=1;
        for(int k=0;k<d;++k) z*=1-2*Wide(r.x[k]);
        exact+=r.w*z*z;
      }
      const auto y=m.response(mask);
      check(std::abs(y-exact/m.W)<1e-16L,"quadratic form");
      sum+=y; sum2+=y*y;
    }
    const Wide mu=std::pow(3.L,-d), v=(std::pow(5.L,-d)-mu*mu)*.3L;
    // Sample variance has a wide right tail, especially for d=3.
    // Compute its standard error from the exact fourth central moment
    // of the independent weighted sum, not a Gaussian approximation.
    const auto fourth=std::pow(9.L,-d)-4*mu*std::pow(7.L,-d)+
                      6*mu*mu*std::pow(5.L,-d)-3*std::pow(mu,4);
    const auto v1=v/.3L;
    const auto m4=3*v*v+(fourth-3*v1*v1)*354.L/10000;
    const auto avg=sum/cells,var=(sum2-sum*sum/cells)/(cells-1);
    check(std::abs(avg-mu)<6*std::sqrt(v/cells) &&
          std::abs(var-v)<6*std::sqrt((m4-(cells-3.L)/(cells-1)*v*v)/cells),"noise moments");
    std::cout<<"PASS d="<<d<<" mean="<<avg<<" expected="<<mu<<" variance="<<var<<" expected="<<v<<'\n';
  }

  // A compact duplicate pair plus four affinely independent lifted
  // velocity columns gives a full-rank five-column survivor matrix.
  // Combining the identical pair is strictly positive. Velocity outliers
  // set the common RMS scale outside the central bin. Moving just this
  // group to opposite cell corners must trip the 0.6 proximity guard.
  Work group;
  for(int i=0;i<41;++i) {
    Record r; r.key=i+1; r.species=1; r.w=1; r.x={.5,.5,.5};
    if(i<6) {
      if(i>1 && i<5) r.v[i-2]=.002;
      if(i==5) r.v[0]=-.002;
    } else {
      r.v[(i-6)%3]=i%2?6:-6;
    }
    group.push_back(r);
  }
  for(int test=0;test<2;++test) {
    auto copy=group;
    if(test) for(int i=0;i<6;++i) copy[i].x.fill(i%2?.1:.9);
    History h;
    sweep(copy,rules("accurate",1),"accurate",1,8054,{},Step{1},h);
    if(!test) check(copy.size()==40 && CheckTuple(group,copy,1).empty(),"active accurate solve");
    else check(copy.size()==41 && h.refusal.count("merge_proximity"),"proximity control");
  }
  for(const auto& name:{"strict","fast"}) for(int zero=0;zero<=1;++zero) {
    auto w=bank("isotropic",64,1,101);
    for(auto& r:w) r.v[2]=zero ? 0.0 : r.v[0]; // rank at most four
    History h;
    sweep(w,rules(name,1),name,1,8054,{},Step{1},h);
    // Removing a direction entirely gives a zero normalization norm.
    // Duplicating it survives row scaling but fails rank-revealing QR.
    check(w.size()==64 && h.refusal.count(zero?"singular constraint":"rank deficient"),
          "flat velocity rank rejection");
  }
  std::cout<<"PASS active accurate, proximity, two rank-deficient fast limits\n";
  // Exact marker identity and input ordering differ. The production
  // planner sorts eligible records. The result must agree by identity.
  for(auto name:{"local","legacy","accurate","strict","fast","five"}) {
    auto first=bank("isotropic",64,1,6628),other=first;
    std::reverse(other.begin(),other.end());
    History a,b;
    for(auto pair:{std::make_pair(&first,&a),std::make_pair(&other,&b)}) {
      sweep(*pair.first,rules(name,1),name,1,8054,{},Step{1},*pair.second);
      std::sort(pair.first->begin(),pair.first->end(),[](const auto& u,const auto& v){return u.key<v.key;});
    }
    check(first.size()==other.size() && a.refusal==b.refusal && a.draws==b.draws,"permutation selector");
    for(std::size_t i=0;i<first.size();++i)
      check(first[i].key==other[i].key && first[i].x==other[i].x && first[i].v==other[i].v &&
            first[i].w==other[i].w,"permutation result");
  }
  std::cout<<"PASS fixed input permutation on six search paths\n";
}
} // namespace

int main(int argc,char** argv) {
  try {
    std::cout<<std::setprecision(12);
    if(argc==2 && std::string(argv[1])=="controls") { controls(); return 0; }
    // A bank can be archived once for every shared population instead
    // of repeating the same launch arrays in every method's result file.
    // Hexadecimal floats permit exact storage-level reproduction. The
    // output row order and key are the initial occurrence permutation.
    if(argc==7 && std::string(argv[1])=="sources") {
      const int n=std::stoi(argv[2]),species=std::stoi(argv[4]),cells=std::stoi(argv[5]);
      const Word seed=std::stoull(argv[6]);
      check(n>0 && n<=96 && (species==0 || species==1) && cells>0 && cells<=20000,"source request");
      std::cout<<"cell\tkey\tx\ty\tz\tvx\tvy\tvz\tw\n"<<std::hexfloat;
      for(int id=0;id<cells;++id) {
        const Word key=mix(mix(mix(seed,n),species),id);
        for(const auto& r:bank(argv[3],n,species,key)) {
          std::cout<<id<<'\t'<<r.key;
          for(auto x:r.x) std::cout<<'\t'<<x;
          for(auto v:r.v) std::cout<<'\t'<<v;
          std::cout<<'\t'<<r.w<<'\n';
        }
      }
      check(std::cout.good(),"source stream failure");
      return 0;
    }
    check(argc==8 || argc==9,"usage: ensemble N distribution method species frozen|remixed max-cells seed [min-cells]");
    const int count=std::stoi(argv[1]),species=std::stoi(argv[4]),limit=std::stoi(argv[6]);
    std::string mode=argv[5];
    check(count>0 && count<=96 && (species==0 || species==1) && limit>0 && limit<=20000 &&
          (mode=="frozen" || mode=="remixed"),"invalid bank specification");
    const int minimum=argc==9 ? std::stoi(argv[8]) : std::min(400,limit);
    check(minimum>0 && minimum<=limit,"invalid minimum bank size");
    run(count,argv[2],argv[3],species,mode=="remixed",limit,std::stoull(argv[7]),minimum);
    check(std::cout.good(),"measurement stream failure");
  } catch(const std::exception& e) {
    std::cerr<<"ERROR "<<e.what()<<'\n';
    return 1;
  }
}
