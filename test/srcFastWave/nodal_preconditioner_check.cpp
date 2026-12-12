// Export the AMPS constrained nodal operator on two small, bounded 2:1
// meshes for an independent sparse oracle. The Maxwell mesh extends
// through the sphere. Zero plasma density is a material coefficient,
// never a reason to remove a field component. PEC tangential components
// are eliminated by the downstream oracle. Coordinates are Gaussian NORM.
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include "nodal_point_preconditioner.h"

int main(int argc,char** argv) {
  if(argc<3 || argc>5) return 2;
  const std::string patch=argc>=4 ? argv[3] : "central";
  const bool chargeStudy=argc==5 && std::string_view(argv[4])=="--charge-study";
  if(argc==5 && !chargeStudy) return 2;
  if(patch!="central" && patch!="wall" && patch!="uniform" &&
     !(chargeStudy && (patch=="shifted" || patch=="fine"))) return 2;
  const int n=std::stoi(argv[1]);
  if(n<4 || n%4) return 2;
  namespace N=NodalStudy::N;
  std::vector<N::Leaf> leaves;
  const double tick=16./n;
  const int width=patch=="fine" ? 1 : 2;
  for(int x=-n;x<n;x+=width) for(int y=-n;y<n;y+=width) for(int z=-n;z<n;z+=width) {
    const int xlo=patch=="wall" ? -n : patch=="shifted" ? 0 : -n/2;
    const int xhi=patch=="wall" ? 0 : n/2;
    if(width==2 && patch!="uniform" && x>=xlo && x<xhi && y>=-n/2 && y<n/2 && z>=-n/2 && z<n/2) {
      for(int i=0;i<2;++i) for(int j=0;j<2;++j) for(int k=0;k<2;++k)
        leaves.push_back({{x+i,y+j,z+k},1});
    } else leaves.push_back({{x,y,z},width});
  }
  const N::Operator mesh(leaves,tick,width);
  // An affine field must reproduce its value at the actual geometric
  // node even on wall edges, corners and the wall/AMR intersection.
  // Also evaluate a smooth nonlinear field against the Taylor remainder,
  // which includes the absolute weights of a one-sided extrapolation.
  // The charge/hold oracle reads geometry alone. It uses the same
  // production traces and integrated nodal volumes as the existing
  // bounded preconditioner fixture, with no magnetic gather or plasma.
  const auto rows=chargeStudy ? std::vector<N::Row>{} : mesh.AffineMagneticProjection(leaves,{});
  double moment=0.,worst=0.,maxL1=0.;
  for(std::size_t i=0;i<rows.size();++i) {
    N::Vector first{};
    double total=0.,l1=0.,value=0.,remainder=0.;
    const auto p=mesh.nodes[i];
    const double phase=(p[0]+2*p[1]+3*p[2])*.125;
    for(auto [l,w]:rows[i]) {
      double dp=0.;
      for(int j=0;j<3;++j) {
        const double dx=leaves[l].lower[j]+.5*leaves[l].width-p[j];
        first[j]+=w*dx;
        dp+=dx*(j+1)*.125;
      }
      total+=w; l1+=std::abs(w); value+=w*std::sin(phase+dp);
      remainder+=.5*std::abs(w)*dp*dp;
    }
    maxL1=std::max(maxL1,l1); moment=std::max(moment,std::abs(total-1));
    for(double f:first) moment=std::max(moment,std::abs(f));
    worst=std::max(worst,std::abs(value-std::sin(phase))/(remainder+2e-13));
  }
  std::cout<<"masters="<<rows.size()<<" affine_moment="<<moment<<" max_L1="<<maxL1
           <<" smooth_error_over_bound="<<worst<<'\n';
  if(moment>2e-13 || worst>1.) return 1;
  std::ofstream out(argv[2]);
  out<<std::setprecision(17);
  for(std::size_t n=0;n<mesh.nodes.size();++n) {
    auto x=mesh.nodes[n];
    out<<"N "<<x[0]<<' '<<x[1]<<' '<<x[2]<<' '<<mesh.volume[3*n]<<'\n';
  }
  for(std::size_t l=0;l<leaves.size();++l) {
    auto x=leaves[l].lower;
    out<<"L "<<x[0]<<' '<<x[1]<<' '<<x[2]<<' '<<leaves[l].width<<'\n';
    for(int c=0;c<8;++c) for(auto [i,w]:mesh.CornerTrace(l)[c])
      out<<"P "<<8*l+c<<' '<<i<<' '<<w<<'\n';
    for(int d=0;d<3;++d) for(auto [i,w]:mesh.CurlRows(l)[d])
      if(w!=0.) out<<"C "<<3*l+d<<' '<<i<<' '<<w<<'\n';
  }
  if(chargeStudy) {
    out.close();
    return out ? 0 : 2;
  }
  // Compare the local factors to independently assembled principal blocks.
  // Use a non-axis-aligned SPD tensor to exercise all cross components.
  // This probe tests complete blocks prior to tangential row elimination.
  std::vector<NodalStudy::Block> plasma(leaves.size());
  const N::Vector t={.75,-.25,1.};
  for(std::size_t l=0;l<leaves.size();++l) for(int i=0;i<3;++i) for(int j=0;j<3;++j)
    plasma[l][i][j]=mesh.CellVolume(l)*((i==j)+t[i]*t[j]);
  NodalStudy::PointInverse inverse(NodalStudy::Arm::Point,mesh,leaves.size(),.5,plasma);
  for(int j=0;j<3;++j) {
    N::Values rhs(mesh.volume.size());
    for(std::size_t i=j;i<rhs.size();i+=3) rhs[i]=1.;
    auto x=inverse.Apply(rhs);
    for(std::size_t i=0;i<x.size();++i) out<<"I "<<i<<' '<<j<<' '<<x[i]<<'\n';
  }
  out.close();
  return out ? 0 : 2;
}
