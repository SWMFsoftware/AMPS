#include "pic/ecsim/composite_nodal.h"

#include <iostream>
#include <numeric>
#include <string_view>

// Exercise the real nodal operator with a deterministic geometric
// reference. The fixture's unit-tile catalogue and expected master
// counts are independent of the operator's coarse-corner lookup.
// Positions are integer or dyadic fractions of a unit tick so the
// trace and transpose identities can be checked with exact comparisons.
namespace N=PIC::FieldSolver::Electromagnetic::ECSIM::CompositeNodal;
using Keys=PIC::FieldSolver::Electromagnetic::ECSIM::PeriodicFieldKeys;

namespace {

void Check(bool condition,const char* reason) {
  if (!condition) throw std::runtime_error(reason);
}

std::vector<N::Leaf> Patch(bool nested, bool cutSeam=false) {
  // Tile [0,32)^3 with width-four cells. The ordinary width-two patch
  // occupies [8,24)^3. The nested variant divides the cells in [12,20)^3
  // again to exercise both 2:1 changes. The seam variant moves the
  // width-two patch to x in [0,16), where the fine face at x = 0 joins
  // the coarse face at x = 32 under periodic identification.
  std::vector<N::Leaf> leaves;
  for (int i=0;i<32;i+=4) for (int j=0;j<32;j+=4) for (int k=0;k<32;k+=4) {
    const int left=cutSeam ? 0 : 8;
    if (i<left || i>=left+16 || j<8 || j>=24 || k<8 || k>=24) {
      leaves.push_back({{i,j,k},4});
      continue;
    }
    for (int a=i;a<i+4;a+=2) for (int b=j;b<j+4;b+=2) for (int c=k;c<k+4;c+=2) {
      if (nested && a>=12 && a<20 && b>=12 && b<20 && c>=12 && c<20) {
        for (int x=a;x<a+2;++x) for (int y=b;y<b+2;++y) for (int z=c;z<c+2;++z)
          leaves.push_back({{x,y,z},1});
      } else leaves.push_back({{a,b,c},2});
    }
  }
  return leaves;
}

void Refuses(const std::vector<N::Leaf>& leaves,int coarseWidth,
             std::string_view reason,const Keys& keys={}) {
  // Require the solver's typed geometry exception and the intended reason.
  // An exception from an unrelated failure cannot satisfy this control.
  try {
    N::Operator op(leaves,1.,coarseWidth,keys);
  } catch (const N::UnsupportedNodalHierarchy& e) {
    Check(std::string_view(e.what()).find(reason)!=std::string_view::npos,"wrong refusal reason");
    return;
  }
  throw std::runtime_error("invalid hierarchy was accepted");
}

int Tile(const N::Point& p) {
  return (p[0]*32+p[1])*32+p[2];
}

N::Row Nonzero(N::Row row) {
  // Shape assembles a sum over all eight corners. At an exact face
  // coordinate some CIC factors vanish, so the two equivalent sparse
  // rows can contain different explicit zero entries.
  for (auto it=row.begin();it!=row.end();)
    if (it->second==0.) it=row.erase(it);
    else ++it;
  return row;
}

void CheckMesh(const std::vector<N::Leaf>& leaves,const Keys& keys,
               std::size_t expectedMasters=0) {
  const N::Operator op(leaves,1.,4,keys);
  Check(!expectedMasters || op.nodes.size()==expectedMasters,"incorrect independent master count");
  // Expand each physical leaf to the finest possible unit tiles. Every
  // unit tile must be covered by exactly one leaf. This cell-based
  // reference also identifies both sides of every interface without
  // relying on the nodal operator's neighbour search.
  std::vector<int> owner(32*32*32,-1);
  // The bounded manufactured field is
  // E = (y + 2x, z + 2y, x + 2z), evaluated at electric masters.
  // Trilinear interpolation must reproduce it everywhere, including at
  // hanging corners, and its geometric divergence is 2 + 2 + 2 = 6.
  // Use it for the affine test on the bounded chart, where it is smooth
  // across the entire domain.
  N::Values affine(op.volume.size());
  for (std::size_t i=0;i<op.nodes.size();++i)
    for (int d=0;d<3;++d) affine[3*i+d]=op.nodes[i][(d+1)%3]+2.*op.nodes[i][d];
  for (std::size_t i=0;i<leaves.size();++i) {
    const auto& leaf=leaves[i];
    const auto p=leaf.lower;
    for (int a=0;a<leaf.width;++a) for (int b=0;b<leaf.width;++b) for (int c=0;c<leaf.width;++c) {
      int& cell=owner[Tile({p[0]+a,p[1]+b,p[2]+c})];
      Check(cell<0,"duplicated cell in the reference tiling");
      cell=static_cast<int>(i);
    }
    // An asymmetric interior point samples all corners and exercises the
    // three coordinate directions. Nonnegative weights summing to one
    // verify that a uniform electric field is gathered without change.
    const N::Vector x{p[0]+.25*leaf.width,p[1]+.5*leaf.width,p[2]+.75*leaf.width};
    const auto shape=op.Shape(i,leaf,x);
    double sum=0.;
    for (const auto& [master,w]:shape) {
      Check(w>=0. && master<op.nodes.size(),"invalid gather entry");
      sum+=w;
    }
    Check(sum==1.,"electric gather fails partition of unity");
    if (!keys.period[0])
      Check(op.Gather(shape,affine)==N::Vector{x[1]+2*x[0],x[2]+2*x[1],x[0]+2*x[2]},
            "affine reproduction failed");
  }

  // The four corners of each unit face tile determine the bilinear trace.
  // Compare sparse rows from opposite leaves to test every master basis
  // function at once, including the trace across the periodic seam. At
  // that seam evaluate each side in its own chart, x_d = 32 for one
  // leaf and x_d = 0 for its neighbour. An edge or corner shared by
  // several leaves participates through their incident face tiles.
  std::size_t joins=0;
  for (int i=0;i<32;++i) for (int j=0;j<32;++j) for (int k=0;k<32;++k) {
    const N::Point p{i,j,k};
    const int left=owner[Tile(p)];
    Check(left>=0,"hole in the reference tiling");
    for (int d=0;d<3;++d) {
      auto neighbour=p;
      ++neighbour[d];
      const bool seam=neighbour[d]==32;
      if (seam && !keys.period[d]) continue;
      if (seam) neighbour[d]=0;
      const int right=owner[Tile(neighbour)];
      Check(right>=0,"hole in the reference tiling");
      if (left==right) continue;
      if (leaves[left].width!=leaves[right].width) ++joins;
      for (unsigned corner=0;corner<4;++corner) {
        N::Vector x{};
        x[d]=p[d]+1.;
        x[(d+1)%3]=p[(d+1)%3]+(corner&1u);
        x[(d+2)%3]=p[(d+2)%3]+(corner>>1u);
        const auto fromLeft=Nonzero(op.Shape(left,leaves[left],x));
        if (seam) x[d]=0.;
        Check(fromLeft==Nonzero(op.Shape(right,leaves[right],x)),"discontinuous face trace");
      }
    }
  }
  Check(joins>0,"mesh did not exercise a hanging trace");
  // The sum includes three copies of the physical volume because the
  // lumped electric metric stores a weight for each Cartesian component.
  Check(std::accumulate(op.volume.begin(),op.volume.end(),0.)==3.*32*32*32,
        "incorrect lumped electric volume");

  // With L the constrained curl and V_B the leaf-volume metric, check
  // the discrete work identity b^T V_B L e = e^T (L^T V_B b).
  // Small, nonconstant integer data keep the dyadic products and the
  // fixture's sums exact while probing different weights and signs.
  N::Values e(op.volume.size()),b(3*leaves.size());
  for (std::size_t i=0;i<e.size();++i) e[i]=static_cast<int>(i%17)-8;
  for (std::size_t i=0;i<b.size();++i) b[i]=static_cast<int>(i%11)-5;
  const auto curl=op.Curl(e);
  const auto adjoint=op.CurlTranspose(b);
  double primal=0.,dual=0.;
  for (std::size_t i=0;i<b.size();++i) primal+=curl[i]*b[i]*op.CellVolume(i/3);
  for (std::size_t i=0;i<e.size();++i) dual+=e[i]*adjoint[i];
  Check(primal==dual,"magnetic curl fails the volume-weighted work identity");
  // The bounded affine field provides the closed-form divergence
  // reference. Allow rounding in reconstructing h from the leaf volume.
  if (!keys.period[0])
    for (const double div:op.ElectricDivergence(affine))
      Check(std::abs(div-6.)<=2e-14,"geometric electric divergence of an affine field");
  std::cout<<"PASS masters="<<op.nodes.size()<<" leaves="<<leaves.size()
           <<" interface_tiles="<<joins<<'\n';
}

} // namespace

int main() {
  const Keys periodic{{32,32,32},{}};
  try {
    // The two fixed periodic master counts come from an independent
    // count of conforming corner keys for the review geometries.
    const auto nested=Patch(true);
    CheckMesh(nested,periodic,1144);
    CheckMesh(nested,{});
    CheckMesh(Patch(false),periodic,828);
    CheckMesh(Patch(false,true),periodic);
    // Check the coarsest-width contract, then a 4:1 neighbour jump on
    // an ordinary face and across a periodic seam. The remaining cases
    // probe double coverage and off-lattice geometry. They use small
    // catalogues so the failure is attributable to a single bad input.
    Refuses(nested,2,"inconsistent leaf width",periodic);
    Refuses({{{0,0,0},4},{{4,0,0},1}},4,"width jump");
    Refuses({{{0,0,0},4},{{15,0,0},1}},4,"width jump",Keys{{16,16,16},{}});
    Refuses({{{0,0,0},4},{{2,2,2},2}},4,"overlapping physical leaves");
    Refuses({{{0,0,0},4},{{0,0,0},4}},4,"duplicate physical leaf");
    Refuses({{{0,0,0},4},{{5,0,0},2}},4,"misaligned");
    std::cout<<"PASS six typed refusals\n";
  } catch (const std::exception& e) {
    std::cerr<<"FAIL "<<e.what()<<'\n';
    return 1;
  }
}
