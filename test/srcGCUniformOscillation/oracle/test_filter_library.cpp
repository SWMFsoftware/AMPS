// Stand-alone checks of the actual catalogue, AMPS block owner and kernels.
// No solver, MPI state, or AMPS-generated configuration is required here.
#include "ecsim/filter_input.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <numeric>
#include <stdexcept>

namespace F=PIC::FieldSolver::Electromagnetic::ECSIM::SpatialFilter;
namespace L=F::Library;
void require(bool ok,const char* reason) { if (!ok) throw std::runtime_error(reason); }

void input_checks() {
  for (const std::string& body : std::vector<std::string>{
      "", "filter = flta-seam", "filter = flat-seam", "filter = flat-seam\nseam_axis = w",
      "filter = bounded-body\nseam_axis = x", "filter = full-periodic\nseam_axis = x", "filter = off\nseam_axis = z",
      "filter = off\nfilter = off", "filter = full-periodic\npasses = 2",
      "filter = off\n#begin other\n#end other"}) {
    AMPS::Input::Document doc;
    auto result=AMPS::Input::ParseText("#begin field_solver: ecsim\n"+body+"\n#end field_solver\n","fixture.in",".",&doc);
    F::Settings settings{F::Kind::FlatSeam,F::Axis::Z};
    if (result.ok()) result=F::ParseBlock(doc.root.blocks.at(0),settings);
    require(!result.ok() && result.message.find("fixture.in:")!=std::string::npos,"bad input accepted or no source line");
    require(settings.kind==F::Kind::FlatSeam && settings.axis==F::Axis::Z,"partial assignment on error");
  }
  require(L::Validate({static_cast<F::Kind>(-1)})!=nullptr &&
          L::Validate({F::Kind::FlatSeam,static_cast<F::Axis>(3)})!=nullptr,"invalid typed settings accepted");
}

void operator_check(F::Settings selection) {
  const auto& entry=*L::Find(selection.kind);
  std::string input="#begin field_solver: ecsim\nfilter = "+std::string(entry.name)+"\n";
  if (selection.axis!=F::Axis::None) input+="seam_axis = "+std::string(L::AxisName(selection.axis))+"\n";
  AMPS::Input::Document doc;
  F::Settings parsed;
  require(AMPS::Input::ParseText(input+"#end field_solver\n","valid.in",".",&doc).ok() &&
          F::ParseBlock(doc.root.blocks.front(),parsed).ok(),"valid input rejected");
  require(parsed.kind==selection.kind && parsed.axis==selection.axis && !L::Validate(parsed),"API/input disagree");
  if (selection.kind==F::Kind::Off) {
    require(!entry.apply,"off must use native ECSIM");
    return;
  }
  const L::Shape n{8,10,12};
  const int size=3*n[0]*n[1]*n[2];
  L::Field inputField(size),output(size),first(size),temp(size),v(size),fv(size);
  const int axis=static_cast<int>(selection.axis);
  const double pi=std::acos(-1.0);
  // Periodic modes and the half-site cosine mode on a reflecting filter
  // interval diagonalize S independently. Start from a mixed three-axis
  // mode so an erroneous cut normal or a dropped tangential pass is visible.
  double wave[3],s=1.0;
  for (int d=0;d<3;++d) {
    wave[d]=(d==axis ? pi : 2*pi)*(d+1)/n[d];
    s*=std::pow(std::cos(wave[d]/2),2);
  }
  for (int z=0;z<n[2];++z) for (int y=0;y<n[1];++y) for (int x=0;x<n[0];++x) {
    const int index=3*(x+n[0]*(y+n[1]*z));
    const int coord[3]={x,y,z};
    double mode=1;
    for (int d=0;d<3;++d) mode*=std::cos(wave[d]*(coord[d]+0.5));
    for (int d=0;d<3;++d) {
      inputField[index+d]=(d+1)*mode;
      v[index+d]=std::sin(0.24*(index+d));
    }
  }
  entry.apply(n,selection.axis,inputField,output,first,temp);
  entry.apply(n,selection.axis,v,fv,first,temp);
  double error=0;
  for (int i=0;i<size;++i) error=std::max(error,std::abs(output[i]-(2*s-s*s)*inputField[i]));
  require(error<2e-14,"wrong compensated mode gain");
  const long double a=std::inner_product(inputField.begin(),inputField.end(),fv.begin(),0.0L);
  const long double b=std::inner_product(output.begin(),output.end(),v.begin(),0.0L);
  require(std::abs(a-b)<2e-13,"gather/scatter transpose mismatch");
  // A field that is uniform on each component is an exact fixed point.
  for (int i=0;i<size;++i) inputField[i]=0.12345*(1+i%3);
  entry.apply(n,selection.axis,inputField,output,first,temp);
  require(inputField==output,"constant field changed");
  if (axis>=0) {
    // At site 0 and the next site, test the normal checkerboard, a purely
    // tangential checkerboard and the normal ramp simultaneously. All
    // source values and expected coefficients are exactly dyadic.
    const int stride=axis==0 ? 1 : (axis==1 ? n[0] : n[0]*n[1]);
    for (int z=0;z<n[2];++z) for (int y=0;y<n[1];++y) for (int x=0;x<n[0];++x) {
      const int coord[3]={x,y,z},i=3*(x+n[0]*(y+n[1]*z));
      inputField[i]=(coord[axis]%2 ? -1 : 1);
      inputField[i+1]=(coord[(axis+1)%3]%2 ? -1 : 1);
      inputField[i+2]=coord[axis];
    }
    entry.apply(n,selection.axis,inputField,output,first,temp);
    require(output[0]==0.625 && output[3*stride]==-0.125 && output[1]==0 &&
            output[2]==0.0625 && output[3*stride+2]==0.9375,"wrong partial-cube closure");
  }
}
// Check both staggerings, protected rows, reverse weights and an actual
// exterior-exterior segment that cuts/touches a small sphere. In the empty
// box its coefficient is the known bulk binomial weight. Sites immediately
// inside the sphere must retain the identity even next to active plasma.
void bounded_checks() {
  const auto* entry=L::Find("bounded-body");
  require(entry && entry->buildGraph && entry->assembly==L::Assembly::OrderedAdjoint,"bounded filter dispatch");
  AMPS::Input::Document doc;
  F::Settings parsed;
  require(AMPS::Input::ParseText("#begin field_solver: ecsim\nfilter = bounded-body\n#end field_solver\n",
      "bounded.in",".",&doc).ok() && F::ParseBlock(doc.root.blocks.front(),parsed).ok() &&
      parsed.kind==F::Kind::BoundedBody && parsed.axis==F::Axis::None,"bounded input/API mismatch");
  const L::Shape n{16,12,12};
  const L::Position lo{-2,-2,-2},h{1,1,1};
  auto id=[&](int i,int j,int k){return i+n[0]*(j+n[1]*k);};
  auto weight=[](const L::Graph& g,int i,int j) {
    for (const auto& e:g[i]) if (e.target==j) return e.weight;
    return 0.;
  };
  for (double s:{0.,0.5}) {
    const auto open=entry->buildGraph(n,lo,h,s,{});
    int a=id(6,6,6),b=id(7,6,6);
    require(weight(open,a,b)==1./16,"wrong bulk coefficient");
    for (double offset:{0.,0.25,0.375}) {
      // Endpoints are always exterior. The horizontal link pierces the
      // sphere at offset zero, is tangent at R, and clears it at 3R/2.
      const L::Sphere sphere{{4.5+s,4+s+offset,4+s},0.25};
      const auto g=entry->buildGraph(n,lo,h,s,sphere);
      require((weight(g,a,b)>0)==(offset>sphere.radius),"wrong chord visibility");
      require(weight(g,a,id(6,5,6))>0,"lost exterior tangential smoothing");
      require(g[id(0,6,6)].empty() && g[id(15,6,6)].empty(),"outer boundary modified");
      for (unsigned i=0;i<g.size();++i) {
        double sum=0;
        for (const auto& e:g[i]) {
          require(e.weight>0 && weight(g,e.target,i)==e.weight,"spherical graph lost adjointness");
          sum+=e.weight;
        }
        require(sum<=1,"negative central binomial weight");
      }
    }
    const auto solid=entry->buildGraph(n,lo,h,s,{{4+s,4+s,4+s},1.0});
    require(solid[a].empty() && solid[b].empty(),"interior or surface field changed");
  }
}

int main() {
  input_checks();
  bounded_checks();
  operator_check({F::Kind::Off});
  operator_check({F::Kind::FullPeriodic});
  for (auto axis:{F::Axis::X,F::Axis::Y,F::Axis::Z}) operator_check({F::Kind::FlatSeam,axis});
  std::cout<<"PASS runtime grammar, typed configuration, periodic symbol, three seam normals, adjoints, constants, bounded rows and sphere chord geometry\n";
}
