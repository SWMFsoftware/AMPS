// Small matrix-action fixture for the actual charge-weighted Gauss solve.
// The independent scorer differentiates exact rational deposits and
// compares the charge image, allowing the multiplier gauge to be singular.
#include "periodic_gauss_projection.h"
#include "gauss_relocation_input.h"
#include <fstream>
#include <iomanip>
#include <string>

namespace PG=PIC::FieldSolver::Electromagnetic::ECSIM::PeriodicGauss;
namespace GC=PIC::FieldSolver::Electromagnetic::ECSIM::GaussCorrection;
using PG::Vec;
using PG::Field;

int main(int argc,char** argv) {
  MPI_Init(&argc,&argv);
  int rank=0,ranks=0;
  MPI_Comm_rank(MPI_COMM_WORLD,&rank);
  MPI_Comm_size(MPI_COMM_WORLD,&ranks);
  if(argc!=3) MPI_Abort(MPI_COMM_WORLD,2);
  std::ifstream input(argv[1]);
  std::ofstream output(std::string(argv[2])+"."+std::to_string(rank));
  size_t count=0;
  int n=0,wrap=0;
  if(!(input>>n>>wrap>>count) || n<2 || n>8 || (wrap!=0 && wrap!=1))
    MPI_Abort(MPI_COMM_WORLD,3);
  std::vector<PG::Row> selected;
  std::vector<size_t> owners;
  for(size_t p=0;p<count;++p){
    Vec x;
    double q=0;
    if(!(input>>x[0]>>x[1]>>x[2]>>q)) MPI_Abort(MPI_COMM_WORLD,3);
    if(p%ranks!=static_cast<size_t>(rank)) continue;
    PG::Row row{};
    if(PG::BuildRow(x,{0,0,0},{1,1,1},{n,n,n},q,row,!wrap)!=PG::RowStatus::Ready)
      MPI_Abort(MPI_COMM_WORLD,4);
    owners.push_back(p);
    selected.push_back(row);
  }
  Field b(n*n*n);
  for(auto& x:b) if(!(input>>x)) MPI_Abort(MPI_COMM_WORLD,3);
  const auto answer=PG::Solve(selected,b,MPI_COMM_WORLD,1.e-14,1.e-10,1024);
  if(!answer.converged || !output) MPI_Abort(MPI_COMM_WORLD,5);
  output<<std::setprecision(17)<<owners.size()<<'\n';
  // Export signed sparse columns. Duplicate entries at a normalized wall
  // represent the same row and must add before constructing the Gram matrix.
  for(size_t p=0;p<owners.size();++p){
    const auto& row=selected[p];
    output<<owners[p]<<'\n';
    for(int j=0;j<8;++j){
      output<<row.centre[j];
      for(int d=0;d<3;++d) output<<' '<<row.signedCharge*row.gradient[j][d];
      output<<'\n';
    }
    for(double x:answer.displacement[p]) output<<x<<' ';
    output<<'\n';
  }
  if(!rank){
    for(double x:answer.linearChange) output<<x<<' ';
    output<<'\n'<<answer.normalResidual<<'\n';
  }
  output.close();
  if(!output) MPI_Abort(MPI_COMM_WORLD,6);
  MPI_Finalize();
}
