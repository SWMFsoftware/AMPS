#include "ecsim/gauss_amr_fit.h"
#include <eigen3/Eigen/QR>

#include <iomanip>
#include <iostream>

namespace Fit=PIC::FieldSolver::Electromagnetic::ECSIM::GaussAMRFit;
namespace Mesh=PIC::FieldSolver::Electromagnetic::ECSIM::CompositeNodal;

namespace {
void Check(bool value,const char* message) {
  if (!value) throw std::runtime_error(message);
}

std::vector<Mesh::Leaf> Leaves(bool shifted) {
  std::vector<Mesh::Leaf> leaves;
  for (int k=0; k<8; k+=2) for (int j=0; j<8; j+=2) for (int i=0; i<8; i+=2) {
    const bool patch=(shifted ? i==4 : i>=2 && i<6) && j>=2 && j<6 && k>=2 && k<6;
    if (patch) {
      for (int c=0; c<8; ++c) leaves.push_back({{i+(c&1),j+(c>>1&1),k+(c>>2&1)},1});
    } else leaves.push_back({{i,j,k},2});
  }
  return leaves;
}

std::vector<Fit::Marker> Markers(const std::vector<Mesh::Leaf>& leaves,bool wake) {
  std::vector<Fit::Marker> samples;
  constexpr std::array<double,2> sites{.21132486540518711775,.78867513459481288225};
  for (std::size_t l=0; l<leaves.size(); ++l) {
    const auto& cell=leaves[l];
    const bool weak=wake && cell.lower[0]>=4 && cell.lower[1]>=2 && cell.lower[1]<6;
    if (weak) {
      // One marker of each sign per leaf, with a smaller empty core.
      // Preserve the intended volume density despite the lower count.
      if (cell.lower[0]>=5 && cell.lower[0]<=6 && cell.lower[1]>=3 &&
          cell.lower[1]<=4 && cell.lower[2]>=3 && cell.lower[2]<=4) continue;
      const double charge=.01*std::pow(cell.width,3);
      samples.push_back({l,{.3125,.625,.4375},-charge});
      samples.push_back({l,{.3125,.625,.4375},charge});
      continue;
    }
    const double charge=std::pow(cell.width,3)/8.;
    for (const double z:sites) for (const double y:sites) for (const double x:sites) {
      samples.push_back({l,{x,y,z},-charge});
      samples.push_back({l,{x,y,z},charge});
    }
  }
  return samples;
}

// An independent, signed accumulation uses the production scalar shape
// on the physical chart. For a small shift inside one leaf, a centred
// difference is exact for a one-coordinate derivative of trilinear data.
Fit::Vector Deposit(const Mesh::Operator& mesh,const std::vector<Mesh::Leaf>& leaves,
                    const std::vector<int>& free,const Fit::Vector& shift,
                    const std::vector<Fit::Marker>& markers,int rows) {
  Fit::Vector charge=Fit::Vector::Zero(rows);
  for (std::size_t p=0; p<markers.size(); ++p) {
    const auto& marker=markers[p];
    const auto& leaf=leaves.at(marker.leaf);
    Mesh::Vector pos{};
    for (int d=0; d<3; ++d)
      pos[d]=leaf.lower[d]+leaf.width*marker.relative[d]+shift[3*p+d];
    for (const auto& [master,weight]:mesh.Shape(marker.leaf,leaf,pos))
      if (free[master]>=0) charge[free[master]]+=marker.signedCharge*weight;
  }
  return charge;
}

void Spaces(const Mesh::Operator& mesh,const std::vector<int>& free,int n,
            Fit::Sparse& coarse,Fit::Sparse& fine) {
  std::map<Mesh::Point,int> coarseIndex;
  for (int z=2; z<8; z+=2) for (int y=2; y<8; y+=2) for (int x=2; x<8; x+=2)
    coarseIndex.emplace(Mesh::Point{x,y,z},coarseIndex.size());
  std::vector<Fit::Entry> c,f;
  for (std::size_t i=0; i<mesh.nodes.size(); ++i) if (free[i]>=0) {
    const auto& point=mesh.nodes[i];
    const bool fineOnly=point[0]%2 || point[1]%2 || point[2]%2;
    if (fineOnly) f.emplace_back(free[i],f.size(),1.);
    for (const auto& [key,column]:coarseIndex) {
      double weight=1.;
      for (int d=0; d<3; ++d)
        weight*=std::max(0.,1.-.5*std::abs(point[d]-key[d]));
      if (weight!=0.) c.emplace_back(free[i],column,weight);
    }
  }
  coarse.resize(n,coarseIndex.size());
  coarse.setFromTriplets(c.begin(),c.end());
  fine.resize(n,f.size());
  fine.setFromTriplets(f.begin(),f.end());
  Eigen::MatrixXd span(n,coarse.cols()+fine.cols());
  span << Eigen::MatrixXd(coarse),Eigen::MatrixXd(fine);
  Check(span.colPivHouseholderQr().rank()==n,"coarse and fine basis misses a charge row");
}

void CheckChart(bool shifted,bool wake) {
  const auto leaves=Leaves(shifted);
  const Mesh::Operator mesh(leaves,1.,2);
  const auto markers=Markers(leaves,wake);
  std::vector<int> free(mesh.nodes.size(),-1);
  int n=0;
  for (std::size_t i=0; i<free.size(); ++i)
    if (std::all_of(mesh.nodes[i].begin(),mesh.nodes[i].end(),[](int d){return d>0 && d<8;}))
      free[i]=n++;
  const auto tangent=Fit::Build(mesh,leaves,1.,free,markers);
  Fit::Sparse coarse,fine;
  Spaces(mesh,free,n,coarse,fine);
  Fit::Vector cap(3*markers.size()), planted(cap.size());
  for (std::size_t p=0; p<markers.size(); ++p)
    for (int d=0; d<3; ++d) {
      cap[3*p+d]=leaves[markers[p].leaf].width/64.;
      // Shift only one coordinate per marker. Exact Q1 differences
      // then match the linear action for this independent load.
      planted[3*p+d]=d==int(p%3) ? .25*cap[3*p+d]*std::cos(1.+double(p)) : 0.;
    }
  const Fit::Vector initial=Deposit(mesh,leaves,free,Fit::Vector::Zero(cap.size()),markers,n);
  const Fit::Vector request=Deposit(mesh,leaves,free,planted,markers,n)-initial;
  const double norm=tangent.inverseSqrtVolume.cwiseProduct(request).norm();
  Check((tangent.jacobian*planted-request).norm()<1.e-11*request.norm(),
        "tangent misses exact one-coordinate deposited charge");
  for (const auto method:{Fit::Inner::Direct,Fit::Inner::Identity,Fit::Inner::Jacobi,Fit::Inner::LevelSweep}) {
    Fit::Options settings;
    settings.inner=method;
    const auto result=Fit::Solve(tangent,request,-cap,cap,norm,0.,settings,coarse,fine);
    Check(result.outcome==Fit::Outcome::Feasible,"reachable global tangent was refused");
    Check((result.displacement.array().abs()<=cap.array()).all(),"trial exceeds cap");
    const Fit::Vector linear=request-tangent.jacobian*result.displacement;
    Check(tangent.inverseSqrtVolume.cwiseProduct(linear).norm()<=result.residualUpper,
          "independent linear residual exceeds certificate");
    // Test the actual nonlinear endpoint separately from the tangent.
    // Scratch motion stays inside the original leaves for all these loads.
    const Fit::Vector reached=Deposit(mesh,leaves,free,result.displacement,markers,n)-initial;
    const double endpoint=tangent.inverseSqrtVolume.cwiseProduct(request-reached).norm()/norm;
    Check(endpoint<.05,"feasible tangent misses nonlinear endpoint");
    int columns=0;
    for (const auto& check:result.checks) {
      Check(check.innerResidual<=check.innerTarget,"uncertified inner solve");
      columns+=check.columns;
    }
    std::cout << shifted << ' ' << wake << ' ' << int(method) << ' ' << n << ' '
              << result.iterations << ' ' << columns << ' ' << result.applications << ' '
              << result.preconditionerCalls << ' ' << result.factorizations << ' '
              << result.residualUpper/norm << ' ' << endpoint << '\n';
  }
  const auto refusal=Fit::Solve(tangent,request,Fit::Vector::Zero(cap.size()),
                               Fit::Vector::Zero(cap.size()),norm,0.);
  // A zero box can be certified before an inner solve.
  Check(refusal.outcome==Fit::Outcome::BoxExcluded,"zero box accepted a nonzero request");
  Fit::Options capped;
  capped.inner=Fit::Inner::Identity;
  capped.innerCap=1;
  const auto unresolved=Fit::Solve(tangent,request,-cap,cap,norm,0.,capped);
  Check(unresolved.outcome==Fit::Outcome::InnerUnresolved,"inner cap was not detected");
}

void CheckOuterCap() {
  // One exact coordinate with |d|<=4 and request 1. The shifted ADMM
  // update contracts the unconstrained error by 1-1.6/1.001. At column
  // six the result is inside 5% but outside the early 3.5% threshold.
  Fit::Tangent scalar;
  scalar.jacobian.resize(1,1);
  scalar.jacobian.insert(0,0)=1.;
  scalar.inverseSqrtVolume=Fit::Vector::Ones(1);
  scalar.sqrtCharge=Fit::Vector::Ones(1);
  Fit::Options options;
  options.outerCap=6;
  const Fit::Vector request=Fit::Vector::Ones(1);
  const Fit::Vector box=4.*request;
  const auto atCap=Fit::Solve(scalar,request,-box,box,1.,0.,options);
  Check(atCap.outcome==Fit::Outcome::Feasible && atCap.iterations==6 &&
        atCap.residualUpper>.035 && atCap.residualUpper<.05,"cap acceptance rule changed");
  options.outerCap=5;
  const auto refused=Fit::Solve(scalar,request,-box,box,1.,0.,options);
  Check(refused.outcome==Fit::Outcome::IterationLimit && refused.residualUpper>.05,
        "uncertified cap was accepted");
  std::cout << "outer_cap_pass " << atCap.residualUpper << ' ' << refused.residualUpper << '\n';
}
} // namespace

int main() {
  try {
    std::cout << std::setprecision(17)
              << "shifted wake method rows outer columns applications preconditioners factors "
                 "linear_relative endpoint_relative\n";
    CheckChart(false,false);
    CheckChart(false,true);
    CheckChart(true,true);
    CheckOuterCap();
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
