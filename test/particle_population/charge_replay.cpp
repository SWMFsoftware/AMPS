// Offline, read-only adapter for population_*_v1 files emitted by the
// bounded lunar driver. This program links the AMPS production planner.
// It never starts a solver, modifies a particle list or estimates a field
// response from cell means. See charge_replay.md for the scope of the tape.
#include "replay_transport.h"
#include "particle_population/population_geometry.h"

#include <charconv>
#include <cstdlib>
#include <type_traits>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <sstream>

namespace {
namespace PP=PIC::ParticlePopulation;
namespace C=PP::Charge;
namespace fs=std::filesystem;
using C::Bound;
using C::Id;
using C::Real;
using C::Require;
using PP::Vec;
constexpr int digits=std::numeric_limits<Real>::max_digits10;

// Missing inputs make this diagnostic unavailable. A malformed record, an
// inconsistent generation or a partial file is an infrastructure error.
struct Missing:std::runtime_error {using std::runtime_error::runtime_error;};
std::string Tag(int rank) {return "-r"+std::to_string(rank);}
std::string StepTag(int rank,int step) {return Tag(rank)+"-s"+std::to_string(step);}
fs::path File(const fs::path& dir,const std::string& kind,const std::string& tag,bool binary=false) {
  return dir/("population_"+kind+"_v1"+tag+(binary?".bin":".tsv"));
}
std::ifstream Open(const fs::path& path) {
  if(!fs::exists(path)) throw Missing("missing "+path.string());
  std::ifstream input(path,std::ios::binary);
  if(!input) throw std::runtime_error("cannot open "+path.string());
  return input;
}
std::ofstream Output(const fs::path& path) {
  std::ofstream out;
  out.exceptions(std::ios::failbit|std::ios::badbit);
  out.open(path);
  out<<std::setprecision(digits);
  return out;
}

struct Rows {
  std::ifstream file;
  std::string context;
  std::map<std::string,std::size_t> index;
  std::vector<std::string> row;
  bool more;
  // Split on tabs, rejecting missing, duplicate or truncated columns.
  // Column order has no significance. Unused extra columns are allowed.
  bool Next() {
    std::string line;
    row.clear();
    more=bool(std::getline(file,line));
    if(!more) { Require(file.eof(),"TSV read error"); return false; }
    std::size_t first=0,end;
    do {
      end=line.find('\t',first);
      Require(first!=end && first<line.size(),"empty TSV field");
      row.emplace_back(line,first,end-first);
      first=end+1;
    } while(end!=std::string::npos);
    Require(index.empty() || row.size()==index.size(),"truncated TSV row");
    return true;
  }
  explicit Rows(const fs::path& p):file(Open(p)),context(p.string()) {
    Require(Next(),"missing TSV header");
    for(std::size_t i=0;i<row.size();++i)
      Require(index.emplace(row[i],i).second,"duplicate TSV field");
    Next();
  }
  const std::string& Get(const std::string& key) const {
    if(!more || !index.count(key)) throw std::invalid_argument(context+" missing "+key);
    return row.at(index.at(key));
  }
  template<class T=int> T Integer(const std::string& key) const {
    const auto& s=Get(key);
    T value{};
    auto last=s.data()+s.size();
    auto result=std::from_chars(s.data(),last,value);
    Require(result.ptr==last && result.ec==std::errc(),"bad integer field");
    return value;
  }
  template<class T=double> T Float(const std::string& key) const {
    const auto& s=Get(key);
    char* tail=nullptr;
    // The observer writes max_digits10 for each storage type. Parse to
    // that same type to avoid a double rounding through another format.
    T x;
    if constexpr(std::is_same_v<T,double>) x=std::strtod(s.c_str(),&tail);
    else x=std::strtold(s.c_str(),&tail);
    Require(tail==s.c_str()+s.size() && std::isfinite(x),"invalid real field");
    return x;
  }
  bool Flag(const std::string& key) const {
    const int x=Integer(key);
    Require(x==0 || x==1,"invalid flag");
    return x;
  }
};

struct Settings {
  int ranks,steps,base,ion,electron;
  Id seed;
  std::string method;
  double tick,dt,units,radius,patch,length,stepSeconds;
  Bound charge;
  explicit Settings(const fs::path& dir) {
    Rows table(File(dir,"config",Tag(0)));
    base=table.Integer("base_cells");
    patch=table.Float("patch_half");
    ranks=table.Integer("ranks");
    steps=table.Integer("steps");
    seed=table.Integer<Id>("seed");
    method=table.Get("method");
    ion=table.Integer("species_i");
    electron=table.Integer("species_e");
    Require((ion==0 && electron==1) || (ion==1 && electron==0),"missing species mapping");
    dt=table.Float("dt");
    units=table.Float("marker_weight_unit");
    length=table.Float("length_m");
    radius=table.Flag("body")?table.Float("radius"):0.;
    stepSeconds=table.Float("step_s");
    const double elementaryCharge=table.Float("charge_C");
    Require(ranks>0 && steps>0 && steps<=table.Integer("run_steps") &&
            base>0 && base<=256 && dt>0 && units>0 && length>0 && radius>=0 &&
            patch>=0 && patch<2 && elementaryCharge>0 && table.Integer("marker_bytes")==80 &&
            stepSeconds>0 && std::abs(stepSeconds*table.Float("speed_m_s")/length-dt)<=1.e-13*dt,
            "invalid lunar scales");
    tick=4./base/(patch>0?2:1);
    charge=Bound(elementaryCharge)*Bound(units);
    for(int i=0;i<ranks;++i) {
      Rows copy(File(dir,"config",Tag(i)));
      Require(copy.Integer("rank")==i && table.index==copy.index,"config rank or schema mismatch");
      for(const auto& entry:table.index)
        Require(entry.first=="rank" || copy.Get(entry.first)==table.Get(entry.first),"inconsistent configuration");
      Require(!copy.Next(),"duplicate configuration");
    }
  }
};

// The solver identifies leaves globally. The owner snapshots use local
// numbers. Match by the actual lower corner and width, never by file order.
using Key=std::array<int,3>;
struct Cell {
  C::Leaf leaf;
  int rank=-1;
  std::vector<std::size_t> support;
};
struct Mesh {
  std::vector<Cell> cells;
  std::map<Key,std::size_t> indices;
  std::size_t masters=0;
  double tick;
  Key KeyOf(Vec low) const {
    Key key;
    for(unsigned d=0;d<3;++d) {
      Require(low[d]>=0 && low[d]<4 && low[d]/tick==std::floor(low[d]/tick),"off-lattice leaf");
      key[d]=int(low[d]/tick);
    }
    return key;
  }
  Mesh(const fs::path& dir,const Settings& cfg):tick(cfg.tick) {
    const int n=std::lround(4/tick);
    Require(n>0 && tick*n==4,"misaligned lattice");
    for(int r=0;r<cfg.ranks;++r) {
      Rows t(File(dir,"trace",Tag(r)));
      for(;t.more;t.Next()) {
        const auto k=t.Integer<std::size_t>("leaf");
        const int c=t.Integer("corner"),h=t.Integer("width");
        const auto m=t.Integer<std::size_t>("master");
        const auto key=Key{t.Integer("i"),t.Integer("j"),t.Integer("k")};
        Require(k<std::size_t(n)*n*n && m<std::size_t(n+1)*(n+1)*(n+1) &&
                c>=0 && c<8 && (h==1 || h==2),"invalid trace index");
        for(auto i:key) Require(i>=0 && i<=n-h && i%h==0,"invalid trace box");
        if(k>=cells.size()) cells.resize(k+1);
        auto& cell=cells[k];
        auto& leaf=cell.leaf;
        if(cell.rank==-1) {
          cell.rank=r;
          leaf.width=tick*h;
          for(int d=0;d<3;++d) leaf.low[d]=tick*key[d];
          for(int i=0;i<h;++i) for(int j=0;j<h;++j) for(int z=0;z<h;++z)
            Require(indices.emplace(Key{key[0]+i,key[1]+j,key[2]+z},k).second,"overlapping leaf");
        }
        Require(cell.rank==r && KeyOf(leaf.low)==key && leaf.width==tick*h,"inconsistent trace ownership");
        leaf.trace[c].emplace_back(m,t.Float("factor"));
        masters=std::max(masters,m+1);
      }
    }
    Require(indices.size()==std::size_t(n)*n*n,"incomplete mesh coverage");
    std::vector<bool> seen(masters,false);
    for(auto& cell:cells) {
      cell.support=cell.leaf.Support(masters);
      for(auto m:cell.support) seen.at(m)=true;
    }
    Require(std::find(seen.begin(),seen.end(),false)==seen.end(),"missing independent master");
  }
  const C::Leaf& Incident(const Vec& x) const {
    Key key;
    for(unsigned d=0;d<3;++d) {
      Require(x[d]>=0 && x[d]<=4,"transport event outside box");
      key[d]=std::min(int(4/tick)-1,int(x[d]/tick));
    }
    // At an interface a conforming trilinear trace gives the same
    // weak charge from either side. Use a fixed half-open convention.
    return cells.at(indices.at(key)).leaf;
  }
};

struct VelocityCheck {
  std::array<C::Current,2> midpoint{},gross{};
  // The independent current witness uses only the archived velocities.
  // A full-orbit ECSIM push has v_mid=(v_old+v_new)/2, even for particles
  // that are removed after the velocity update. Include their full current
  // because that is exactly the model being diagnosed. Inlet births arrive
  // after the solve and do not contribute to this push's field source.
  void Add(const C::Leaf& leaf,const C::Orbit& p,const Vec& v) {
    const Real weight=(p.species?1:-1)*Real(p.weight);
    Real a[3];
    for(int d=0;d<3;++d) a[d]=(Real(p.x[d])-leaf.low[d])/leaf.width;
    for(unsigned c=0;c<8;++c) {
      Real factor=weight;
      for(int d=0;d<3;++d) factor*=((c>>d)&1) ? a[d] : 1-a[d];
      for(int d=0;d<3;++d) {
        midpoint[p.species][c][d]+=.5L*factor*(Real(p.v[d])+v[d]);
        gross[p.species][c][d]+=.5L*std::abs(factor)*(std::abs(p.v[d])+std::abs(v[d]));
      }
    }
  }
};
struct SnapshotRecord {
  Vec x,v;
  double weight;
  Id slot,cell;
  std::uint32_t species,arrival;
};
static_assert(sizeof(SnapshotRecord)==80 && offsetof(SnapshotRecord,slot)==56 &&
              offsetof(SnapshotRecord,species)==72,"unrecognized marker ABI");
struct Stream {
  Rows current,transport;
  Id serial=0;
  Stream(const fs::path& dir,int rank):current(File(dir,"current",Tag(rank))),
    transport(File(dir,"transport",Tag(rank))) {}
};
struct Trial {
  std::string name;
  C::MergeTape tape;
  C::Counts counts;
  C::Field jump;
  Trial(const std::string& label,PP::Scope scope,bool evolving,const Settings& cfg,const Mesh& mesh,
        PP::MergeMethod method):
    name(label),tape(scope,evolving,cfg.seed,cfg.ion,method),jump(mesh.masters) {}
};

struct Replay {
  const fs::path input;
  const Settings cfg;
  const Mesh mesh;
  const PP::MergeMethod method;
  std::vector<Stream> streams;
  std::vector<Trial> trials;
  C::OffTape baseline;
  std::vector<VelocityCheck> check;
  C::Field previous,defect;
  Real worstMidpoint=0;
  std::uint64_t events=0;
  Replay(const fs::path& dir,PP::MergeMethod merge):input(dir),cfg(dir),mesh(dir,cfg),method(merge),
    check(mesh.cells.size()),previous(mesh.masters) {
    const std::uint16_t endian=1;
    Require(*reinterpret_cast<const unsigned char*>(&endian)==1 && std::numeric_limits<double>::is_iec559,
            "unsupported marker ABI");
    for(int r=0;r<cfg.ranks;++r) streams.emplace_back(dir,r);
    for(bool combined:{false,true}) for(bool evolve:{false,true})
      trials.emplace_back(std::string(combined?"M2b":"M1b")+(evolve?"-evolving":"-reset"),
          combined?PP::Scope::DownstreamLateralCoarse:PP::Scope::DownstreamCoarse,evolve,cfg,mesh,method);
  }
  void CheckVelocity(Id id,const Vec& v) {
    if(const auto* old=baseline.Find(id)) check[old->leaf].Add(mesh.cells[old->leaf].leaf,*old,v);
  }
  void Events(int step,C::Field& flux) {
    for(int r=0;r<cfg.ranks;++r) {
      auto& stream=streams[r];
      auto& t=stream.transport;
      for(;t.more && t.Integer("step")==step;t.Next()) {
        const auto s=t.Integer("species");
        const auto id=t.Integer<Id>("id"),e=t.Integer<Id>("event");
        const Vec x{t.Float("x"),t.Float("y"),t.Float("z")};
        const Vec v{t.Float("vx"),t.Float("vy"),t.Float("vz")};
        const auto kind=t.Get("kind");
        const auto weight=t.Float("weight");
        const int face=t.Integer("face");
        Require(e==++stream.serial && t.Float("fraction")>=0 && t.Float("fraction")<=1,
                "event order or contact clock");
        if(kind=="hit") {
          Real radius2=0;
          for(auto p:x) radius2+=(p-2)*(p-2);
          Require(cfg.radius>0 && face==-1 && std::abs(radius2-cfg.radius*cfg.radius)<1.e-12L,
                  "inconsistent trajectory impact");
        } else {
          Require(face>=0 && face<6 && x[face/2]==(face%2?4.:0.),"inconsistent outer face");
          Require((face%2?1:-1)*v[face/2]*(kind=="in"?-1:1)>0,"wrong boundary crossing sign");
        }
        if(kind!="in") CheckVelocity(id,v);
        baseline.Event(r,e,id,kind,s,weight);
        for(auto& trial:trials) trial.tape.Terminate(id,kind=="hit",trial.counts);
        // An ion inlet and an electron loss both add positive plasma
        // charge. A collected ion removes positive plasma charge. The
        // stationary opposite body deposit belongs in its own ledger.
        const auto& leaf=mesh.Incident(x);
        C::Corners local{};
        leaf.Deposit(local,x,cfg.charge*Bound((s==1?1:-1)*(kind=="in"?1:-1)*weight));
        leaf.Scatter(flux,s,local);
        ++events;
      }
      Require(!t.more || t.Integer("step")>step,"out of order transport record");
    }
  }
  C::Field Snapshot(int step,std::ostream* activity) {
    C::Field inventory(mesh.masters);
    std::vector<bool> owned(mesh.cells.size());
    for(int rank=0;rank<cfg.ranks;++rank) {
      const auto tag=StepTag(rank,step);
      Rows cells(File(input,"cells",tag));
      auto particles=Open(File(input,"particles",tag,true));
      auto ids=Open(File(input,"ids",tag,true));
      SnapshotRecord row{};
      auto next=[&]() {
        if(particles.read(reinterpret_cast<char*>(&row),sizeof(row))) return true;
        Require(particles.eof() && !particles.gcount(),"truncated particle record");
        return false;
      };
      bool more=next();
      Id serial=0;
      std::unordered_set<Id> slots;
      for(;cells.more;cells.Next(),++serial) {
        Require(cells.Integer<Id>("cell")==serial,"duplicate or stale local cell");
        const Vec lower{cells.Float("x0"),cells.Float("y0"),cells.Float("z0")};
        const auto key=mesh.KeyOf(lower);
        const auto l=mesh.indices.at(key);
        const auto& cell=mesh.cells.at(l);
        const auto& leaf=cell.leaf;
        const double h=leaf.width;
        Require(!owned[l] && cell.rank==rank && leaf.low==lower && cells.Float("h")==h,
                "missing or incorrect leaf ownership");
        owned[l]=true;
        Vec low{},high{},origin{};
        for(int d=0;d<3;++d) {
          low[d]=lower[d]-2.;
          high[d]=low[d]+h;
          origin[d]=lower[d]+h;
        }
        const bool coarse=cfg.patch>0 && h==4./cfg.base;
        const auto region=coarse?PP::CoarseRegions(low,high,cfg.patch,h):PP::RegionMask{};
        Require(region.downstream==cells.Flag("downstream") && region.lateral==cells.Flag("lateral"),
                "scope differs from recorded scope");
        const double bases[2]={cells.Float("base_e"),cells.Float("base_i")};
        const bool protectedCell=cells.Flag("protected");
        Require(bases[0]>0 && bases[1]>0 && (!cells.Flag("body_overlap") || protectedCell),
                "missing weight or surface exclusion");
        std::array<C::Corners,2> local{};
        PP::Work ions;
        C::IdList lineage;
        while(more && row.cell==serial) {
          Id id;
          Require(bool(ids.read(reinterpret_cast<char*>(&id),sizeof(id))),"incomplete ID sidecar");
          Require(row.species<2 && row.arrival<2 && slots.insert(row.slot).second,"invalid slot or species");
          for(int d=0;d<3;++d)
            Require(std::isfinite(row.v[d]) && row.x[d]>=lower[d] && row.x[d]<origin[d],
                    "nonfinite or misplaced marker");
          const int s=int(row.species);
          PP::Record marker{row.slot,row.x,row.v,row.weight,s,row.arrival!=0};
          CheckVelocity(id,row.v);
          baseline.Marker(id,marker,bases[s],l);
          leaf.Deposit(local[s],row.x,cfg.charge*Bound(s?row.weight:-row.weight));
          if(s) { ions.push_back(marker); lineage.push_back(id); }
          more=next();
        }
        for(int s=0;s<2;++s) leaf.Scatter(inventory,s,local[s]);
        if(!step) continue;
        const auto ticks=static_cast<unsigned>(std::lround(h/cfg.tick));
        const PP::CellKey cellKey{unsigned(!coarse && cfg.patch>0),unsigned(key[0])/ticks,
                                  unsigned(key[1])/ticks,unsigned(key[2])/ticks};
        // One fixed, explicitly normalized NORM velocity unit is used
        // throughout this AMPS-only experiment. No cross-code small-speed
        // branch equivalence is inferred from these records.
        const PP::CellView view{cellKey,lower,origin,bases[1],std::pow(h*cfg.length,3),
                                ions.data(),ions.size(),cfg.units,1.};
        for(auto& trial:trials) {
          const bool eligible=!protectedCell &&
              (trial.tape.combined()?region.combined():region.downstream);
          const auto before=trial.counts;
          trial.tape.Sweep(view,lineage,leaf,eligible,step,cfg.charge,trial.counts,trial.jump);
          if(activity && eligible) {
            const auto& after=trial.counts;
            *activity<<step<<'\t'<<trial.name<<'\t'<<l<<'\t'<<ions.size()
                     <<'\t'<<after.arrivals-before.arrivals<<'\t'<<after.attempts-before.attempts
                     <<'\t'<<after.groups-before.groups<<'\t'<<after.removed-before.removed
                     <<'\t'<<after.draws-before.draws<<'\t'<<after.refusals-before.refusals<<'\n';
          }
        }
      }
      Require(!more && ids.peek()==std::char_traits<char>::eof() && ids.eof(),"extra marker or ID");
    }
    Require(std::find(owned.begin(),owned.end(),false)==owned.end(),"missing owner leaf");
    baseline.Complete();
    return inventory;
  }

  C::Field Lab(int step) {
    C::Field out(mesh.masters);
    struct Raw {
      std::array<C::Current,2> j{};
      std::array<unsigned,2> corners{};
    };
    std::vector<Raw> raw(mesh.cells.size());
    for(int rank=0;rank<cfg.ranks;++rank) {
      auto& in=streams[rank].current;
      for(;in.more && in.Integer("step")==step;in.Next()) {
        const auto leaf=in.Integer<std::size_t>("leaf");
        const auto physical=in.Integer<int>("species");
        Require(physical==cfg.ion || physical==cfg.electron,"unknown current species");
        const unsigned s=physical==cfg.ion?1:0,c=in.Integer<unsigned>("corner");
        Require(leaf<mesh.cells.size() && mesh.cells[leaf].rank==rank && c<8 && s<2,
                "invalid current index");
        auto& entry=raw[leaf];
        Require(!(entry.corners[s]&(1u<<c)),"duplicate current corner");
        entry.corners[s]|=1u<<c;
        // Do not subtract g: j is the full laboratory midpoint. The gap
        // columns only explain the difference from the comoving field RHS.
        auto& lab=entry.j[s][c];
        lab={in.Float<Real>("jx"),in.Float<Real>("jy"),in.Float<Real>("jz")};
      }
      Require(!in.more || in.Integer("step")>step,"stale current generation");
    }
    const auto unit=cfg.charge*Bound(cfg.dt);
    for(std::size_t l=0;l<mesh.cells.size();++l) {
      const auto& leaf=mesh.cells[l].leaf;
      for(int s=0;s<2;++s) {
        if(raw[l].corners[s]!=255) throw Missing("incomplete laboratory current");
        const auto& j=raw[l].j[s];
        // Cross-check with independently recorded velocities. Use the
        // gross absolute component sum over the local vector. A magnetic
        // rotation can produce a tiny component by cancellation, so its
        // own signed magnitude is not a valid floating-point scale.
        for(unsigned c=0;c<8;++c) {
          const auto& w=check[l].gross[s][c];
          const Real scale=w[0]+w[1]+w[2];
          for(int d=0;d<3;++d) {
            const Real diff=std::abs(j[c][d]-check[l].midpoint[s][c][d]);
            if(diff>2.e-11L*scale) {
              std::cerr<<"midpoint mismatch push="<<step<<" leaf="<<l<<" species="<<s
                       <<" corner="<<c<<" axis="<<d<<" deposited="<<j[c][d]
                       <<" trajectory="<<check[l].midpoint[s][c][d]<<" gross="<<scale<<'\n';
              throw std::domain_error("laboratory current mismatch");
            }
            if(scale) worstMidpoint=std::max(worstMidpoint,diff/scale);
          }
        }
        leaf.Scatter(out,s,leaf.WeakTransport(j,unit));
      }
    }
    return out;
  }
  void Advance(int step,std::ostream* activity) {
    for(auto& trial:trials) {
      trial.counts={};
      std::fill(trial.jump.begin(),trial.jump.end(),C::Pair{});
    }
    std::fill(check.begin(),check.end(),VelocityCheck{});
    C::Field flux(mesh.masters);
    if(step) Events(step,flux);
    auto current=Snapshot(step,activity);
    if(step) defect=C::Defect(previous,current,Lab(step),flux);
    previous.swap(current);
    if(step==cfg.steps)
      for(auto& stream:streams) Require(!stream.current.more && !stream.transport.more,"unscored tail");
  }
};

// A new History is started at the first push of each declared window.
// Publish maps by cell and species. Offending master indices and clocks
// identify the precise packets to recover from the immutable inputs.
struct Window {
  int first;
  C::History off;
  std::vector<C::History> edits;
  Window(int k,const Replay& replay):first(k),off(replay.mesh.masters,k) {
    for(std::size_t j=0;j<replay.trials.size();++j) edits.emplace_back(replay.mesh.masters,k);
  }
  void Advance(int step,const Replay& replay) {
    if(step<first) return;
    off.Advance(step,replay.defect);
    for(std::size_t i=0;i<edits.size();++i) edits[i].Advance(step,replay.trials[i].jump);
  }
  void Emit(const Replay& replay,const fs::path& path,std::ostream& summary) const {
    // Per-master detail is separate so users can inspect a short, strong
    // signed excursion even where a neighboring master sets the cell max.
    // In particular the absolute increment sum remains visible when the
    // endpoint and the signed species sum both happen to vanish.
    auto nodes=Output(path/("charge-masters-from-"+std::to_string(first)+".tsv"));
    nodes<<"series\tmaster\tchannel\tfinal_C\tabs_sum_C\tpeak_C\tpeak_error_C\tstep\n";
    auto dump=[&](const std::string& label,const C::History& history) {
      for(std::size_t i=0;i<replay.mesh.masters;++i) for(unsigned s=0;s<3;++s) {
        const auto& p=history.At(i,s);
        nodes<<label<<'\t'<<i<<'\t'<<s<<'\t'<<p.signedSum.x<<'\t'<<p.absoluteSum.x
             <<'\t'<<p.largest.peak.x<<'\t'<<p.largest.peak.error()<<'\t'<<p.largest.push<<'\n';
      }
    };
    dump("OFF",off);
    for(std::size_t i=0;i<edits.size();++i) dump(replay.trials[i].name,edits[i]);
    nodes.close();
    auto map=Output(path/("charge-cells-from-"+std::to_string(first)+".tsv"));
    map<<"trial\tleaf\tchannel\tP_C\tP_master\tP_step\tP_abs_C\tD_C\tD_master\tD_step\tD_abs_C"
         "\tu_C\tlower_ratio\tdiagnostic";
    // Keep the original fast tables byte-compatible with the Phase 2
    // evidence. Candidate maps additionally expose the interval endpoints
    // behind every leaf decision, including zero reference denominators.
    const bool audit=replay.method!=PP::MergeMethod::Fast;
    if(audit) map<<"\tP_lo_C\tP_hi_C\tD_lo_C\tD_hi_C\tbudget_lo_C\tbudget_hi_C";
    map<<'\n';
    for(std::size_t t=0;t<edits.size();++t) for(unsigned s=0;s<3;++s) {
      const auto& trial=replay.trials[t];
      const auto& change=edits[t];
      std::vector<Real> ratios;
      std::size_t zero=0,zeroExcess=0,excess=0,unresolved=0,relativeExcess=0;
      Real peakP=0,peakD=0;
      for(std::size_t l=0;l<replay.mesh.cells.size();++l) {
        const auto& support=replay.mesh.cells[l].support;
        const auto p=change.Maximum(support,s),d=off.Maximum(support,s);
        const auto result=C::Forecast(p.peak,d.peak);
        const bool over=result.outcome==C::Outcome::Excess;
        const bool uncertain=result.outcome==C::Outcome::Unresolved;
        excess+=over;
        unresolved+=uncertain;
        peakP=std::max(peakP,p.peak.x);
        peakD=std::max(peakD,d.peak.x);
        if(d.peak.x==0) { ++zero; zeroExcess+=over; }
        else { ratios.push_back(result.required); relativeExcess+=result.required>.1L; }
        map<<trial.name<<'\t'<<l<<'\t'<<s<<'\t'<<p.peak.x<<'\t'<<p.master<<'\t'<<p.push<<'\t'
           <<change.At(p.master,s).absoluteSum.x<<'\t'<<d.peak.x<<'\t'<<d.master<<'\t'<<d.push<<'\t'
           <<off.At(d.master,s).absoluteSum.x<<'\t'<<result.u<<'\t'<<result.required<<'\t'
           <<(uncertain?"UNRESOLVED":over?"EXCESS":"WITHIN");
        if(audit) {
          const auto budget=d.peak.divided(10);
          map<<'\t'<<p.peak.lo<<'\t'<<p.peak.hi<<'\t'<<d.peak.lo<<'\t'<<d.peak.hi
             <<'\t'<<budget.lo<<'\t'<<budget.hi;
        }
        map<<'\n';
      }
      std::sort(ratios.begin(),ratios.end());
      // Nearest rank quantiles. A zero-D cell is never included in the
      // positive reference distribution, even for an exact no-op.
      auto quantile=[&](unsigned percent) {
        return ratios.empty()?std::numeric_limits<Real>::quiet_NaN():
            ratios[(percent*ratios.size()+99)/100-1];
      };
      const Real fraction=ratios.empty()?std::numeric_limits<Real>::quiet_NaN():
                                        Real(relativeExcess)/ratios.size();
      summary<<first<<'\t'<<trial.name<<'\t'<<s<<'\t'<<peakP<<'\t'<<peakD<<'\t'
             <<ratios.size()<<'\t'<<zero<<'\t'<<zeroExcess<<'\t'<<quantile(50)<<'\t'
             <<quantile(95)<<'\t'<<quantile(99)<<'\t'<<quantile(100)<<'\t'<<fraction<<'\t'
             <<excess<<'\t'<<unresolved<<'\n';
    }
    map.close();
  }
};

// Reinitialize every push to separate same-push behavior from cumulative
// effects without retaining a trial field history. Report the raw jump and
// the baseline on *the same support*, including cells outside the active
// region that share incident masters. Always keep a zero denominator apart.
void SinglePush(int step,const Replay& replay,std::ostream& output) {
  C::History off(replay.mesh.masters,step);
  off.Advance(step,replay.defect);
  for(const auto& trial:replay.trials) {
    C::History single(replay.mesh.masters,step);
    single.Advance(step,trial.jump);
    for(unsigned s=0;s<3;++s) {
      std::size_t exposed=0,excess=0,zeroExcess=0,unresolved=0;
      Real worst=0;
      std::size_t where=0;
      for(std::size_t l=0;l<replay.mesh.cells.size();++l) {
        const auto& keys=replay.mesh.cells[l].support;
        const auto p=single.Maximum(keys,s).peak,d=off.Maximum(keys,s).peak;
        const auto result=C::Forecast(p,d);
        exposed+=p.x>p.error();
        const bool over=result.outcome==C::Outcome::Excess;
        excess+=over;
        zeroExcess+=over && d.x==0;
        unresolved+=result.outcome==C::Outcome::Unresolved;
        if(result.required>worst) {worst=result.required;where=l;}
      }
      output<<step<<'\t'<<trial.name<<'\t'<<s<<'\t'<<exposed<<'\t'<<excess<<'\t'
            <<zeroExcess<<'\t'<<unresolved<<'\t'<<worst<<'\t'<<where<<'\n';
    }
  }
}

Real MaxSingle(const C::Field& f) {
  Real m=0;
  for(const auto& node:f) m=std::max(m,std::abs(node[0].x+node[1].x));
  return m;
}
void Score(const fs::path& input,const fs::path& output,int window,PP::MergeMethod method) {
  Replay replay(input,method);
  Require(window>0 && window<=replay.cfg.steps,"unavailable scoring window");
  Require(fs::create_directories(output),"output already exists");
  auto series=Output(output/"charge-steps.tsv");
  auto summary=Output(output/"charge-summary.tsv");
  auto byPush=Output(output/"charge-single.tsv");
  std::ofstream activity;
  const bool audit=method!=PP::MergeMethod::Fast;
  if(audit) {
    activity=Output(output/"charge-activity.tsv");
    activity<<"step\ttrial\tleaf\tions_OFF\tarrivals\tattempts\taccepted_groups\tremoved\tdraws\trefusals\n";
  }
  byPush<<"step\ttrial\tchannel\texposed_cells\texcess_cells\tzero_D_excess\tunresolved_cells"
          "\tmax_ratio\tleaf\n";
  series<<"step\ttrial\tmarkers_OFF\tions\teligible_cells\tattempts\taccepted_groups\tremoved"
          "\tdraws\trefusals\tarrivals\tsuppressed_hits\tsuppressed_exits\tion_weight_norm"
          "\tD_step_max_signed_C\tP_step_max_signed_C\tmax_midpoint_disagreement\n";
  summary<<"start\ttrial\tchannel\tmax_P_C\tmax_D_C\tpositive_D\tzero_D\tzero_D_excess"
           "\tq50\tq95\tq99\tmax_ratio\tfraction_over_0.10\texcess_cells\tunresolved_cells\n";
  std::vector<Window> windows;
  windows.emplace_back(1,replay);
  if(window>1) windows.emplace_back(window,replay);
  for(int step=0;step<=replay.cfg.steps;++step) {
    replay.Advance(step,audit?&activity:nullptr);
    if(!step) continue;
    for(auto& w:windows) w.Advance(step,replay);
    SinglePush(step,replay,byPush);
    for(const auto& trial:replay.trials) {
      const auto& c=trial.counts;
      series<<step<<'\t'<<trial.name<<'\t'<<replay.baseline.count()<<'\t'<<c.ions<<'\t'<<c.selected
            <<'\t'<<c.attempts<<'\t'<<c.groups<<'\t'<<c.removed<<'\t'<<c.draws<<'\t'<<c.refusals
            <<'\t'<<c.arrivals<<'\t'<<c.deadHits<<'\t'<<c.deadExits<<'\t'<<c.weight<<'\t'
            <<MaxSingle(replay.defect)<<'\t'<<MaxSingle(trial.jump)<<'\t'<<replay.worstMidpoint<<'\n';
    }
    series.flush();
  }
  for(const auto& w:windows) w.Emit(replay,output,summary);
  byPush.close();
  summary.close();
  series.close();
  if(audit) activity.close();
  std::cout<<"REPLAY_COMPLETE method="<<replay.cfg.method<<" ranks="<<replay.cfg.ranks
           <<" seed="<<replay.cfg.seed<<" body="<<(replay.cfg.radius>0)
           <<" pushes="<<replay.cfg.steps<<" leaves="<<replay.mesh.cells.size()
           <<" masters="<<replay.mesh.masters<<" events="<<replay.events
           <<" max_midpoint_error="<<replay.worstMidpoint<<" allocation=PROVISIONAL";
  if(audit) std::cout<<(method==PP::MergeMethod::Charge?" merge=charge":" merge=diagonal");
  std::cout<<'\n';
}
} // anonymous namespace

int main(int argc,char** argv) {
  try {
    if(argc<3 || argc>5)
      throw std::invalid_argument("usage: charge_replay INPUT NEW_OUTPUT [WINDOW_START [fast|charge|diagonal]]");
    PP::MergeMethod merge=PP::MergeMethod::Fast;
    if(argc==5) {
      const std::string method=argv[4];
      if(method=="charge") merge=PP::MergeMethod::Charge;
      else if(method=="diagonal") merge=PP::MergeMethod::ChargeDiagonal;
      else Require(method=="fast","unsupported tape merge method");
    }
    Score(argv[1],argv[2],argc>=4?std::stoi(argv[3]):1,merge);
    return 0;
  } catch(const Missing& e) {std::cerr<<"SKIPPED "<<e.what()<<'\n';return 77;}
    catch(const std::domain_error& e) {std::cerr<<"FAIL "<<e.what()<<'\n';return 1;}
    catch(const std::exception& e) {std::cerr<<"ERROR "<<e.what()<<'\n';return 2;}
}
