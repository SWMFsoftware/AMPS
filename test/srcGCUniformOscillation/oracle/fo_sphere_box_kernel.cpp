// Thin MPI adapter for the production GaussBox direction. The Python oracle
// supplies physical marker positions and signed represented charges from
// existing owner snapshots. This program uses the production derivative,
// box construction and solver, then writes displacements for independent
// re-deposition. No mesh state is fabricated or changed here.
#include "gauss_box_direction.h"
#include <cstdio>
#include <fstream>
#include <string>

namespace Box=PIC::FieldSolver::Electromagnetic::ECSIM::GaussBox;
namespace Tangent=PIC::FieldSolver::Electromagnetic::ECSIM::PeriodicGauss;
using Tangent::Vec;
std::ofstream iterates;
void Save(int,const std::vector<Vec>& z){
  iterates.write(reinterpret_cast<const char*>(z.data()),z.size()*sizeof(Vec));
}
void Check(bool ok){if(!ok) MPI_Abort(MPI_COMM_WORLD,2);}
template<class T> void Read(std::ifstream& f,T& v){
  Check(static_cast<bool>(f.read(reinterpret_cast<char*>(&v),sizeof(T))));
}

// Signed transfer between two adjacent centres is the one-dimensional
// limit of the CIC derivative. One marker can change (-rho,+rho) but
// cannot supply net charge or charge to a disconnected third cell.
// Assign this marker to rank zero only; empty ranks must still agree on
// each collective decision, even when the owner passes corrupt input.
void Controls(int rank) {
  const Vec h{1,1,1}, cap{1./64,1./64,1./64};
  const Box::Bounds unrestricted{Vec{-cap[0],-cap[1],-cap[2]},cap};
  std::vector<Tangent::Row> local;
  std::vector<Box::Bounds> bounds;
  if(rank==0) {
    Tangent::Row r{};
    for(int j=0;j<8;++j) r.centre[j]=j;
    r.gradient[0][0]=-1.;r.gradient[1][0]=1.;r.signedCharge=1.;
    local.push_back(r);bounds.push_back(unrestricted);
  }
  const std::vector<int> score(8,1);
  Tangent::Field b(8);
  auto expect=[&](const char* name,Box::Status expected,int iterations=1024) {
    auto result=Box::Solve(local,b,score,bounds,cap,1.,1.,0.,iterations,MPI_COMM_WORLD);
    if(result.status!=expected && !rank)
      std::fprintf(stderr,"%s expected=%d actual=%d\n",name,int(expected),int(result.status));
    Check(result.status==expected);
    if(!rank) std::printf("PASS %s status=%d\n",name,int(result.status));
    return result;
  };
  expect("zero-request",Box::Status::Feasible);
  b[0]=-.001;b[1]=.001;
  const auto accepted=expect("signed-two-centre-transfer",Box::Status::Feasible);
  if(!rank) Check(std::abs(accepted.displacement[0][0]-.001)<.05*.001);
  expect("uncertified-iteration-cap",Box::Status::Exhausted,1);
  if(!rank) bounds[0]={Vec{},Vec{}};
  expect("restricted-support-only",Box::Status::RestrictedBoxExcluded);
  if(!rank) bounds[0]=unrestricted;
  b[0]=b[1]=0;b[2]=.001;
  expect("disconnected-score-row",Box::Status::FullBoxExcluded);
  if(!rank) bounds[0][1][0]=std::numeric_limits<double>::quiet_NaN();
  expect("corrupt-single-owner-box",Box::Status::Invalid);

  // A marker just to the left of a centre knot can reach one new
  // centre with a positive x shift. Flag only that centre as protected
  // and verify the upper bound shrinks, while an unrestricted interior
  // marker retains the full cap in both directions.
  const Tangent::Index n{8,8,8};
  const Vec particle{3.4999,3.2,3.2};
  std::vector<int> mask(8*8*8,1);
  Check(Box::SupportBox(particle,Vec{},h,n,cap,mask)==unrestricted);
  mask[4+8*(2+8*2)]=0;
  const auto protectedBox=Box::SupportBox(particle,Vec{},h,n,cap,mask);
  Check(protectedBox[1][0]>0 && particle[0]+protectedBox[1][0]<3.5 &&
        protectedBox[0][0]==-cap[0]);
  if(!rank) std::puts("PASS protected-centre-knot");
}
int main(int argc,char** argv){
  MPI_Init(&argc,&argv);
  int rank=0,np=0;MPI_Comm_rank(MPI_COMM_WORLD,&rank);MPI_Comm_size(MPI_COMM_WORLD,&np);
  if(argc==2 && std::string(argv[1])=="--controls") {
    Controls(rank);MPI_Finalize();return 0;
  }
  Check(argc==3 || argc==4);
  constexpr int N=32;
  const Vec h{.5,.5,.5},origin{},cap{.5/64,.5/64,.5/64};
  const Tangent::Index n{N,N,N};
  std::ifstream in(argv[1],std::ios::binary);Check(in.good());
  double budget,error;int count=0;Read(in,count);Read(in,budget);Read(in,error);
  std::vector<int> active(N*N*N);Tangent::Field b(active.size());
  for(auto& v:active) Read(in,v);
  for(auto& v:b) Read(in,v);
  std::vector<Tangent::Row> rows;
  std::vector<Box::Bounds> bounds;
  for(int p=0;p<count;++p){
    Vec x{};double q=0;Read(in,x);Read(in,q);
    if(p%np!=rank) continue;
    Tangent::Row row{};
    Check(Tangent::BuildRow(x,origin,h,n,q,row,true)==Tangent::RowStatus::Ready);
    rows.push_back(row);
    bounds.push_back(Box::SupportBox(x,origin,h,n,cap,active));
  }
  Check(in.peek()==std::ifstream::traits_type::eof());
  const auto stem=std::string(argv[2])+".r"+std::to_string(rank);
  if(argc==4) iterates.open(stem+".history",std::ios::binary);
  MPI_Barrier(MPI_COMM_WORLD);
  const double start=MPI_Wtime();
  const auto s=Box::Solve(rows,b,active,bounds,cap,.125,budget,error,1024,MPI_COMM_WORLD,
      argc==4 ? Save : nullptr);
  double wall=MPI_Wtime()-start;
  MPI_Allreduce(MPI_IN_PLACE,&wall,1,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD);
  // The nonzero archived densities take one J action per update and one
  // extra J action per residual check. A dual test computes J^T v and
  // reduces its signed support once. Five startup reductions and two
  // end-of-feasible-solve motion reductions belong to the density solve.
  // Exclude the adapter's barrier and wall-clock maximum. Event four
  // includes the requested storage of every iterate in the measured time.
  const int forward=s.iterations+s.evaluations;
  const int dualChecks=s.reductions-5-forward-(s.status==Box::Status::Feasible ? 2:0);
  if(!rank) std::printf("status=%d rows=%d band=%d iterations=%d reductions=%d upper=%.17g full_lower=%.17g inner_lower=%.17g moved=%lld weighted_shift=%.17g J=%d JT=%d restarts=0 wall_seconds=%.9g\n",
    int(s.status),s.rows,s.bandwidth,s.iterations,s.reductions,s.upper,s.fullLower,s.restrictedLower,
    s.moved,s.weightedShift,forward,s.iterations+dualChecks,wall);
  if(s.status==Box::Status::Feasible){
    std::ofstream ds(stem+".bin",std::ios::binary);
    ds.write(reinterpret_cast<const char*>(s.displacement.data()),s.displacement.size()*sizeof(Vec));
    Check(ds.good());
  }
  MPI_Finalize();
  return s.status==Box::Status::Invalid || s.status==Box::Status::Exhausted ? 1 : 0;
}
