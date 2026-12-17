// Standalone test of the production mesh, input reader and two magnetic
// gathers. No solver output is used as the reference for the new stencil.
// Coordinates below are measured in units of the finest spacing.
#include "ecsim/bounded_magnetic.h"
#include "ecsim/bounded_magnetic_input.h"
#include <iostream>
#include <tuple>

namespace {
namespace F=PIC::FieldSolver::Electromagnetic::ECSIM;
namespace M=F::BoundedMagnetic;
namespace N=F::CompositeNodal;
using P=N::Point;
using V=N::Vector;

void Require(bool ok,const char* reason) {
  if(!ok) throw std::runtime_error(reason);
}

bool Parse(const std::string& body,M::Settings& policy) {
  AMPS::Input::Document doc;
  return AMPS::Input::ParseText("#begin bounded_magnetic: ecsim\n"+body+
      "\n#end bounded_magnetic\n","check.in",".",&doc).ok() &&
      M::ParseBlock(doc.root.blocks.at(0),policy).ok();
}

void Inputs() {
  M::Settings s;
  Require(s.IsDefault(),"defaults");
  Require(Parse("boundary = x-min y-max z-max",s) && s.prescribedFaces==41,"face mask");
  Require(Parse("reconstruction = level-local",s) && !s.prescribedFaces &&
          s.reconstruction==M::Reconstruction::LevelLocal,"omitted boundary");
  Require(Parse("boundary = prescribed",s) && s.prescribedFaces==63 &&
          s.reconstruction==M::Reconstruction::Constrained,"omitted reconstruction");
  for(auto bad:{"","boundary = x-min x-min","boundary = x-max\nboundary = y-max",
                "boundary = prescribed z-min","reconstruction = coarse","velocity = 0",
                "boundary = x-min\nreconstruction = on","#begin sub\nx = 1\n#end sub"})
    Require(!Parse(bad,s) && s.prescribedFaces==63 &&
            s.reconstruction==M::Reconstruction::Constrained,"invalid or partial setting accepted");
  Require(Parse("boundary = interior-average\nreconstruction = constrained",s) &&
          s.IsDefault(),"explicit defaults");
}

struct Box {
  int extent;
  P lo,hi; // aligned, half-open patch. An empty interval means uniform.
  bool Fine(P p) const {
    for(int d=0;d<3;++d) if(p[d]<lo[d] || p[d]>=hi[d]) return false;
    return true;
  }
  bool Interface(P p) const {
    bool on=false;
    for(int d=0;d<3;++d) {
      if(hi[d]<=lo[d] || p[d]<lo[d] || p[d]>hi[d]) return false;
      on|=p[d]==lo[d] || p[d]==hi[d];
    }
    return on;
  }
  std::vector<N::Leaf> Leaves() const {
    std::vector<N::Leaf> cells;
    for(int x=0;x<extent;++x) for(int z=0;z<extent;++z) for(int y=0;y<extent;++y) {
      if(Fine({x,y,z})) cells.push_back({{x,y,z},1});
      else if((x|y|z)%2==0) cells.push_back({{x,y,z},2});
    }
    return cells;
  }
};

// Start with constant and affine data (exact reproduction), then a
// curved perturbation whose two one-sided traces should actually differ.
// Dyadic coefficients make wrong indexing easy to separate from roundoff.
V Field(double x,double y,double z,int mode) {
  if(mode==0) return {2.,-1.,.5};
  V v={x-y+z,2.*y+z,-x+2.*z};
  if(mode==2) {v[0]+=x*x+y*z; v[1]-=y*y; v[2]+=z*z+x*y;}
  return v;
}

// A deliberately dense reference. Restrict by integrating over finest
// voxels in a coarse cell. Interpolate to a missing fine centre by
// evaluating physical hat functions over the *whole* coarse lattice.
// This never uses the production parity rule, cache or donor table.
V Reference(const Box& box,const std::map<P,V>& coarse,P point,int h,int mode,V guide) {
  for(int i:{-1,1}) for(int j:{-1,1}) for(int k:{-1,1}) {
    const double x=point[0]+i*h*.5,y=point[1]+j*h*.5,z=point[2]+k*h*.5;
    V centre{};
    if(h==1 && box.Fine({int(x),int(y),int(z)})) centre=Field(x,y,z,mode);
    else for(const auto& [p,b]:coarse) {
      const auto hat=[](double dx){return std::max(0.,1.-std::abs(dx)/2.);};
      const double w=hat(x-p[0])*hat(y-p[1])*hat(z-p[2]);
      for(int d=0;d<3;++d) centre[d]+=w*b[d];
    }
    for(int d=0;d<3;++d) guide[d]+=centre[d]/8.;
  }
  return guide;
}

void CheckBox(const Box& box) {
  const auto cells=box.Leaves();
  const N::Operator mesh(cells,1.,2);
  const V guide={-.25,.75,1.};
  M::Plan legacy({},mesh,cells,box.extent);
  M::Plan local({1u|8u|16u,M::Reconstruction::LevelLocal},mesh,cells,box.extent);
  M::Plan all({M::AllFaces},mesh,cells,box.extent);
  // Reuse the plan across different fields, including returning to a
  // constant after a curved field, to catch stale virtual-centre values.
  for(int mode:{0,1,2,0}) {
    N::Values b;
    std::map<P,V> coarse;
    for(const auto& leaf:cells) {
      const auto& p=leaf.lower;
      const double r=leaf.width*.5;
      const V sample=Field(p[0]+r,p[1]+r,p[2]+r,mode);
      b.insert(b.end(),sample.begin(),sample.end());
      auto& parent=coarse[{p[0]|1,p[1]|1,p[2]|1}];
      for(int d=0;d<3;++d) parent[d]+=r*r*r*sample[d];
    }
    const auto initial=b;
    const auto old=mesh.MagneticNodes(b),base=legacy.Prepare(mesh,b,guide);
    const auto masked=local.Prepare(mesh,b,guide),full=all.Prepare(mesh,b,guide);
    Require(initial==b,"gather wrote to Maxwell field");
    std::size_t selected=0,walls=0;
    for(std::size_t n=0;n<mesh.nodes.size();++n) {
      const P p=mesh.nodes[n];
      const bool pin=p[0]==0 || p[1]==box.extent || p[2]==0;
      const bool wall=pin || p[0]==box.extent || p[1]==0 || p[2]==box.extent;
      selected+=pin;
      walls+=wall;
      for(int d=0;d<3;++d) {
        const double expected=old[3*n+d]+guide[d];
        Require(base[3*n+d]==expected && masked[3*n+d]==(pin ? guide[d] : expected) &&
                full[3*n+d]==(wall ? guide[d] : expected),"wall or legacy gather mismatch");
      }
    }
    Require(local.PinnedCount()==selected && all.PinnedCount()==walls,"wall count");
    std::map<std::pair<int,P>,V> traces;
    bool split=false;
    for(std::size_t l=0;l<cells.size();++l) for(unsigned c=0;c<8;++c) {
      const P p=N::Corner(cells[l],c);
      const V* actual=local.InterfaceField(l,c);
      Require(bool(actual)==box.Interface(p) && !legacy.InterfaceField(l,c) &&
              !all.InterfaceField(l,c),"incorrect level selection");
      if(!actual) continue;
      const int h=cells[l].width;
      auto [it,fresh]=traces.emplace(std::make_pair(h,p),*actual);
      Require(it->second==*actual,"same-level traces disagree");
      if(!fresh) continue;
      const auto reference=Reference(box,coarse,p,h,mode,guide);
      const auto affine=Field(p[0],p[1],p[2],mode);
      for(int d=0;d<3;++d) {
        Require((*actual)[d]==reference[d],"hat interpolation mismatch");
        if(mode!=2) Require((*actual)[d]==affine[d]+guide[d],"lost affine reproduction");
      }
      auto other=traces.find({3-h,p});
      split|=other!=traces.end() && other->second!=*actual;
    }
    Require(traces.size()==local.InterfaceCount(),"missing or duplicate level trace");
    Require(split==(mode==2 && !traces.empty()),"wrong trace separation");
  }
  std::cout<<"PASS leaves="<<cells.size()<<" selected="<<local.PinnedCount()
           <<" level_samples="<<local.InterfaceCount()<<"\n";
}
} // namespace

int main() {
  try {
    Inputs();
    CheckBox({8,{0,0,0},{0,0,0}});
    CheckBox({8,{2,2,2},{6,6,6}});
    CheckBox({16,{4,2,6},{12,8,14}});
    const auto cells=Box{8,{0,2,2},{4,6,6}}.Leaves();
    const N::Operator mesh(cells,1.,2);
    try {
      M::Plan invalid({0,M::Reconstruction::LevelLocal},mesh,cells,8);
      throw std::runtime_error("missing collar accepted");
    } catch(const N::UnsupportedNodalHierarchy& error) {
      Require(std::string(error.what())=="ECSIM_MAGNETIC_REQUIRES_COARSE_COLLAR","wrong refusal");
    }
    std::cout<<"PASS parser and geometry guards\n";
  } catch(const std::exception& e) {
    std::cerr<<"FAIL "<<e.what()<<"\n";
    return 1;
  }
}
