// Frozen-field sensitivity on a real merged owner snapshot. This is an
// offline replay, not a field step. Read all owners into one process so
// that there is no MPI reduction or feedback from candidate fields. Use
// the ordinary AMPS mixed-chart drift and level-local B reconstruction,
// then compare the charged-particle response at the SAME midpoint E.
// Neither the old field state nor the saved owner records are modified.
#include "pic.h"
#include "ecsim/bounded_field_storage.h"
#include "ecsim/bounded_magnetic.h"
#include "ecsim/compatible_field_gather.h"
#include "particle_population/population_response.h"

#include <iostream>
#include <numeric>
#include <sstream>

namespace A=PIC::ParticlePopulation::Response;
namespace ECS=PIC::FieldSolver::Electromagnetic::ECSIM;
namespace N=ECS::CompositeNodal;
namespace B=ECS::BoundedMagnetic;
namespace P=LinkedCochainParticleWork;

namespace {
using Vec=N::Vector;
using N::Values;
using Catalogue=std::vector<N::Leaf>;
namespace BoundedOpenMP=ECS::BoundedOpenMP;
namespace BoundedFieldStorage=ECS::BoundedFieldStorage;
void Check(bool valid,const char* why) {A::Require(valid,why);}
#include "ecsim/composite_nodal_drift.h"

struct Record {
  Vec x,v;
  double w;
  std::uint64_t slot,cell;
  std::uint32_t s,arrival;
};
static_assert(sizeof(Record)==80 && offsetof(Record,s)==72,"unexpected observer ABI");

using Fields=std::map<std::string,std::string>;
template<class Consumer>
void Read(const std::string& file,Consumer accept) {
  std::ifstream stream(file);
  std::string line,word;
  A::Require(bool(std::getline(stream,line)),"missing table");
  std::istringstream header(line);
  std::vector<std::string> columns;
  while(std::getline(header,word,'\t')) columns.push_back(word);
  while(std::getline(stream,line)) {
    Fields row;
    std::istringstream input(line);
    for(const auto& key:columns) {
      A::Require(bool(std::getline(input,word,'\t')) && row.emplace(key,word).second,"bad columns");
    }
    A::Require(!std::getline(input,word,'\t'),"trailing fields");
    accept(row);
  }
  A::Require(stream.eof(),"short file");
}

struct SavedCell {
  N::Leaf leaf{};
  Vec b{};
  std::vector<Record> input,edited;
  bool downstream=false,protectedCell=false;
};
struct Snapshot {
  int extent=0,stage=0;
  double tick=0,dt=0;
  std::array<double,2> masses{};
  Vec imf{},wind{};
  A::Triple lift{};
  std::vector<SavedCell> cells;
  Catalogue leaves;
  std::vector<A::Chart> recorded;
  std::size_t before=0,after=0;
  explicit Snapshot(const std::string& pre,const std::string& post,int state):stage(state+1) {
    Fields cfg;
    Read(pre+"/population_config_v1-r0.tsv",[&](const auto& row){cfg=row;});
    const auto number=[&](const char* key){return std::stod(cfg.at(key));};
    A::Require(number("body")==0 && number("patch_half")>0 && number("steps")>=stage &&
               number("marker_bytes")==80,"requires a body-free AMR snapshot followed by a solve");
    extent=2*std::stoi(cfg.at("base_cells"));
    tick=4./extent;
    dt=number("dt");
    masses={number("mass_e_kg")/number("mass_i_kg"),1};
    imf={number("imf_x"),number("imf_y"),number("imf_z")};
    // The reference incident velocity sets the two chart boundary
    // conditions. Infer no value from the perturbed downstream sample.
    std::ifstream deck(pre+"/run.in");
    std::string line;
    int seen=0;
    while(std::getline(deck,line)) {
      std::string key,equal,mode;
      std::istringstream input(line);
      if(!(input>>key>>equal) || equal!="=") continue;
      if(key=="wind_km_s") {
        A::Require(bool(input>>wind[0]>>wind[1]>>wind[2]),"missing wind velocity");
        for(auto& x:wind) x*=1000/number("speed_m_s");
        seen|=1;
      } else if(key=="boundary" && (input>>mode) && mode=="prescribed") seen|=2;
      else if(key=="reconstruction" && (input>>mode) && mode=="level-local") seen|=4;
    }
    A::Require(seen==7,"unsupported wind or magnetic reconstruction");

    const int ranks=std::stoi(cfg.at("ranks"));
    for(int r=0;r<ranks;++r) {
      const auto tag="-r"+std::to_string(r)+"-s"+std::to_string(state);
      const auto first=cells.size();
      Read(pre+"/population_cells_v1"+tag+".tsv",[&](const auto& row) {
        A::Require(first+std::stoull(row.at("cell"))==cells.size(),"owner ordering");
        auto& c=cells.emplace_back();
        for(int d=0;d<3;++d) {
          c.leaf.lower[d]=std::lround(std::stod(row.at(std::string(1,"xyz"[d])+"0"))/tick);
          c.b[d]=std::stod(row.at(std::string("b")+"xyz"[d]))-imf[d];
        }
        c.leaf.width=std::lround(std::stod(row.at("h"))/tick);
        c.downstream=std::stoi(row.at("downstream"));
        c.protectedCell=std::stoi(row.at("protected"));
      });
      for(int changed=0;changed<=1;++changed) {
        std::ifstream input((changed ? post : pre)+"/population_particles_v1"+tag+".bin",
                            std::ios::binary);
        Record particle{};
        while(input.read(reinterpret_cast<char*>(&particle),sizeof particle)) {
          auto& c=cells.at(first+particle.cell);
          A::Require(particle.w>0 && particle.s<2,"bad shadow marker");
          (changed ? c.edited : c.input).push_back(particle);
        }
        A::Require(input.eof() && !input.gcount(),"incomplete particle records");
      }
    }
    // The solver sorts physical leaf keys in z,y,x order, whereas the
    // storage used by the wind sampler traverses AMPS owner-local lists.
    std::sort(cells.begin(),cells.end(),[](const auto& left,const auto& right) {
      const auto& x=left.leaf.lower;
      const auto& y=right.leaf.lower;
      return std::tie(x[2],x[1],x[0])<std::tie(y[2],y[1],y[0]);
    });
    for(const auto& c:cells) {
      leaves.push_back(c.leaf);
      before+=c.input.size(); after+=c.edited.size();
      // Both response exports delete or reweight fixed phase-space
      // records. Arrivals, electrons and excluded ions are immutable.
      std::map<std::uint64_t,Record> retained;
      for(const auto& p:c.edited) A::Require(retained.emplace(p.slot,p).second,"duplicate slot");
      for(const auto& p:c.input) {
        const auto it=retained.find(p.slot);
        const bool allowed=c.downstream && !c.protectedCell && p.s==1 && !p.arrival;
        if(it==retained.end()) A::Require(allowed,"removed protected marker");
        else {
          const auto& q=it->second;
          A::Require(p.x==q.x && p.v==q.v && p.arrival==q.arrival && p.s==q.s &&
                     (allowed || p.w==q.w),"edited protected marker");
          retained.erase(it);
        }
      }
      A::Require(retained.empty(),"unexpected birth");
    }
    A::Require(after<before,"no shadow exposure");
    Read(pre+"/population_response_v1-r0.tsv",[&](const auto& row) {
      if(std::stoi(row.at("step"))==stage)
        for(int d=0;d<3;++d) lift[d]=std::stold(row.at(std::string("E")+"xyz"[d]+"_lift"));
    });
    recorded.resize(cells.size());
    std::vector<char> vertexSeen(8*cells.size());
    for(int r=0;r<ranks;++r) {
      Read(pre+"/population_vertices_v1-r"+std::to_string(r)+".tsv",[&](const auto& row) {
        if(std::stoi(row.at("step"))!=stage) return;
        const auto i=std::stoull(row.at("leaf"));
        const auto c=std::stoull(row.at("corner"));
        A::Require(c<8 && !vertexSeen.at(8*i+c),"duplicate vertex");
        vertexSeen[8*i+c]=1;
        auto& out=recorded.at(i)[c];
        for(int d=0;d<3;++d) {
          auto value=[&](const std::string& key){return std::stold(row.at(key+"xyz"[d]));};
          out.b[d]=value("b");
          out.drift[d]=value("u");
          out.motional[d]=value("em");
          out.mid[d]=value("de");
        }
      });
    }
    A::Require(std::find(vertexSeen.begin(),vertexSeen.end(),0)==vertexSeen.end(),"missing vertex");
  }
};

struct Result {
  using Array=std::vector<A::Real>;
  Array charge,lab,relative,drift,ionCharge,ionLab;
  std::array<Array,3> response;
  explicit Result(std::size_t n):charge(n/3),lab(n),relative(n),drift(n),ionCharge(n/3),ionLab(n) {
    for(auto& action:response) action.resize(n);
  }
};

void Replay(const Snapshot& s) {
  N::Operator mesh(s.leaves,s.tick,2);
  B::Plan reconstruction({B::AllFaces,B::Reconstruction::LevelLocal},mesh,s.leaves,s.extent);
  Values b;
  for(const auto& cell:s.cells) b.insert(b.end(),cell.b.begin(),cell.b.end());
  const auto oldB=reconstruction.Prepare(mesh,b,s.imf);
  const auto size=mesh.volume.size();
  std::vector<std::size_t> free(size);
  std::iota(free.begin(),free.end(),0);
  const auto tests=A::Probes(mesh.nodes,free,s.extent);
  BoundedComoving estimator(mesh,s.leaves,s.extent,true,s.wind);
  Values midpoint(size);
  auto evaluate=[&](bool useEdits,bool refresh) {
    if(refresh) {
      estimator.Begin();
      // Sum all raw moments from the saved physical owners, then
      // run the production two-chart smoothing and motional rebuild.
      // Input order can differ from an MPI reduction. Require the
      // replayed original to match all recorded vertices first.
      for(std::size_t l=0;l<s.cells.size();++l) {
        const auto& cell=s.cells[l];
        for(const auto& p:useEdits ? cell.edited : cell.input)
          for(auto [node,shape]:mesh.Shape(l,cell.leaf,p.x))
            estimator.Add(node,p.w*s.masses[p.s]*shape,p.v);
      }
      estimator.Derive(oldB,false);
    }
    Result out(size);
    std::copy(estimator.velocity.begin(),estimator.velocity.end(),out.drift.begin());
    A::Error error;
    for(std::size_t l=0;l<s.cells.size();++l) {
      const auto& cell=s.cells[l];
      const auto& trace=mesh.CornerTrace(l);
      A::Chart chart{};
      A::Actions actions{};
      std::array<A::Corners,2> moments{};
      for(unsigned c=0;c<8;++c) {
        const auto& original=s.recorded[l][c];
        auto& vertex=chart[c];
        vertex=A::Project(trace[c],oldB,&estimator.velocity,midpoint,tests,reconstruction.InterfaceField(l,c));
        vertex.mid=original.mid;
        vertex.midGross=A::Norm1(original.mid);
        if(!useEdits) {
          error.Vector(original.b,vertex.b,vertex.bGross);
          error.Vector(original.drift,vertex.drift,vertex.driftGross);
          error.Vector(original.motional,vertex.motional,vertex.motionalGross);
        }
      }
      for(const auto& p:useEdits ? cell.edited : cell.input) {
        A::Triple xi{},v{};
        for(int d=0;d<3;++d) {
          xi[d]=(A::Real(p.x[d])/s.tick-cell.leaf.lower[d])/cell.leaf.width;
          v[d]=p.v[d];
        }
        const int sign=p.s==0 ? -1 : 1;
        A::Accumulate(chart,A::Weights(xi),v,s.lift,p.w*sign,
                      sign*.5L*s.dt/s.masses[p.s],moments[p.s],actions);
      }
      for(unsigned c=0;c<8;++c) for(auto [i,w]:trace[c]) {
        // Store both the net and ion-only denominators. An apparently
        // large relative disturbance of a nearly cancelled signal is
        // not a large fractional error in the ion density or flux.
        const auto& ion=moments[1][c];
        const auto& electron=moments[0][c];
        out.charge[i]+=w*(ion.charge+electron.charge);
        out.ionCharge[i]+=w*ion.charge;
        for(unsigned d=0;d<3;++d) {
          out.ionLab[3*i+d]+=w*ion.lab[d];
          out.lab[3*i+d]+=w*(ion.lab[d]+electron.lab[d]);
          out.relative[3*i+d]+=w*(ion.lab[d]-ion.gap[d]+electron.lab[d]-electron.gap[d]);
          for(unsigned j=0;j<3;++j)
            out.response[j][3*i+d]+=w*actions[c].value[j][d];
        }
      }
    }
    if(!useEdits) {
      std::cout<<"original_vertex_defect "<<error.worst<<'\n';
      A::Require(error.Pass(),"replayed velocity or magnetic reconstruction missed baseline");
    }
    return out;
  };
  const auto before=evaluate(false,true);
  const auto frozen=evaluate(true,false);
  const auto rebuilt=evaluate(true,true);
  // Refresh only changes the background subtraction. The physical
  // charge, lab push and linearized plasma response must be identical
  // for both calculations on the same edited list and fixed E and B.
  A::Require(before.drift==frozen.drift && rebuilt.lab==frozen.lab && rebuilt.charge==frozen.charge &&
             rebuilt.response==frozen.response,"drift leaked into particle dynamics");
  const auto change=[](const char* what,const Result::Array& a,const Result::Array& b) {
    A::Real rms=0,diff=0,peak=0;
    for(std::size_t i=0;i<a.size();++i) {
      rms+=a[i]*a[i];
      diff+=(b[i]-a[i])*(b[i]-a[i]);
      peak=std::max(peak,std::abs(b[i]-a[i]));
    }
    A::Require(std::isfinite(diff) && std::isfinite(rms) && rms>0,"unresolved response scale");
    std::cout<<what<<" rel_l2 "<<std::sqrt(diff/rms)<<" abs_peak "<<peak<<'\n';
  };
  std::cout<<"before "<<s.before<<" after "<<s.after<<" removed "<<s.before-s.after<<'\n';
  change("net_charge",before.charge,rebuilt.charge);
  change("ion_charge",before.ionCharge,rebuilt.ionCharge);
  change("drift",before.drift,rebuilt.drift);
  change("laboratory",before.lab,rebuilt.lab);
  change("ion_laboratory",before.ionLab,rebuilt.ionLab);
  change("relative_frozen",before.relative,frozen.relative);
  change("relative_refreshed",before.relative,rebuilt.relative);
  for(unsigned l=0;l<3;++l)
    change(l==0 ? "constant" : (l==1 ? "affine" : "alternating"),before.response[l],rebuilt.response[l]);
}
}
int main(int argc,char** argv) {
  if(argc!=4) return 2;
  try {
    std::cout<<std::setprecision(18);
    Replay(Snapshot(argv[1],argv[2],std::stoi(argv[3])));
    std::cout<<"PASS frozen and reconstructed response replay\n";
  } catch(const std::exception& error) {
    std::cerr<<error.what()<<'\n';
    return 1;
  }
}
