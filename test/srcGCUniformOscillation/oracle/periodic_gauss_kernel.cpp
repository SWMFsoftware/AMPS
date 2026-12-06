// Standalone MPI controls for the experimental shape solve. Compile with
// mpicxx -std=c++17 -Isrc/pic. Use the linked card for the actual AMPS deposit.
#include "ecsim/periodic_gauss_projection.h"
#include <cstdio>
namespace PG=PIC::FieldSolver::Electromagnetic::ECSIM::PeriodicGauss;
int main(int argc,char** argv) {
  MPI_Init(&argc,&argv);
  int rank,size;
  MPI_Comm_rank(MPI_COMM_WORLD,&rank); MPI_Comm_size(MPI_COMM_WORLD,&size);
  const PG::Vec origin{2,-4,.5},h{2,.5,1}; // V=1, translated lab coordinates
  const PG::Index n{4,4,4};
  const double q=-2, amplitude=1./128;
  PG::Field target(64);
  std::vector<PG::Row> rows;
  std::vector<PG::Vec> xs;
  std::vector<double> direction;
  int failures=0;
  for (int i=0;i<64;++i) {
    const int x=i%4,y=i/4%4,z=i/16;
    // For lambda_i = C + (-1)^x L, all transverse derivatives cancel.
    // d_x lambda = -2 (-1)^x L/h_x. Both the gauge C and the fractional
    // x offset drop out, and G lambda_i = 4 |Q| (-1)^x L/(V h_x²).
    const double value=(x%2 ? -1.:1.)*amplitude;
    target[i]=4*std::abs(q)*value/(h[0]*h[0]);
    if (i%size!=rank) continue;
    PG::Vec X{origin[0]+h[0]*(x+.75),origin[1]+h[1]*(y+.75),origin[2]+h[2]*(z+.75)};
    PG::Row row{};
    if (PG::BuildRow(X,origin,h,n,q,row)!=PG::RowStatus::Ready) { MPI_Abort(MPI_COMM_WORLD,2); }
    xs.push_back(X); rows.push_back(row);
    direction.push_back(2*value/h[0]); // negative charge reverses the gradient
  }
  auto solve=[&](const PG::Field& b,int budget) {
    return PG::Solve(rows,b,MPI_COMM_WORLD,1e-14,1e-10,budget);
  };
  auto sol=solve(target,8);
  failures+=!(sol.converged && sol.compatible);
  for (size_t p=0;p<xs.size();++p) {
    const auto& v=sol.displacement[p];
    failures+=std::abs(v[0]-direction[p])+std::abs(v[1])+std::abs(v[2])>1e-13;
  }
  failures+=solve(target,0).converged;
  const auto zero=solve(PG::Field(64,0.),8);
  failures+=!(zero.converged && zero.compatible && zero.iterations==0);
  const auto empty=PG::Solve({},target,MPI_COMM_WORLD,1e-14,1e-10,8);
  failures+=!(empty.converged && !empty.compatible && empty.relativeUnresolved==1);
  // A prescribed multiaxis proposal isolates the cap policy. In physical
  // units x is largest; measured in its own cell width y binds first.
  for (auto& v:sol.displacement) v={1./16,1./32,0};
  const auto capped=PG::PlanStep(sol,xs,origin,h,1./64,MPI_COMM_WORLD);
  failures+=!(capped.status==PG::Disposition::Applied && capped.scale==.25);
  for (size_t p=0;p<xs.size();++p)
    failures+=!(capped.endpoints[p][0]-xs[p][0]==1./64 && capped.endpoints[p][1]-xs[p][1]==1./128);
  PG::Row invalid{};
  failures+=PG::BuildRow(origin,origin,h,n,0,invalid)!=PG::RowStatus::InvalidInput;
  auto knot=origin; knot[0]+=.5*h[0];
  failures+=PG::BuildRow(knot,origin,h,n,q,invalid)!=PG::RowStatus::InitialKnot;
  MPI_Allreduce(MPI_IN_PLACE,&failures,1,MPI_INT,MPI_SUM,MPI_COMM_WORLD);
  if (!rank) std::printf("periodic Gauss kernel %d ranks %s (%d missed checks)\n",size,failures?"FAIL":"PASS",failures);
  MPI_Finalize();
  return failures!=0;
}
