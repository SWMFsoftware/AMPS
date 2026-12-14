// Independent manufactured solution for the library and SHARE adapter.
// One global tridiagonal matrix defines the oracle. The distributed
// action gathers its input once and evaluates only this rank's own rows.
#include "gmres/gmres.h"
#include "gmres/share_cycle.h"

#include <cassert>
#include <cstdio>
#include <cstring>
#include <stdexcept>

namespace G=AMPS::GMRES;

int main(int argc,char** argv) {
  int provided=0;
  MPI_Init_thread(&argc,&argv,MPI_THREAD_FUNNELED,&provided);
  int rank,ranks;
  MPI_Comm_rank(MPI_COMM_WORLD,&rank);
  MPI_Comm_size(MPI_COMM_WORLD,&ranks);
  constexpr int size=17;
  std::vector<int> offsets(ranks),counts(ranks);
  for(int i=0;i<ranks;++i) {
    offsets[i]=size*i/ranks;
    counts[i]=size*(i+1)/ranks-offsets[i];
  }
  const int first=offsets[rank],local=counts[rank];
  const auto exact=[](int i) {return (i%2 ? -1. : 1.)*(1.+i/16.);};
  G::Vector truth(local),rhs(local),global(size);
  for(int j=0;j<local;++j) {
    const int i=first+j;
    truth[j]=exact(i);
    rhs[j]=4.*exact(i)-(i>0 ? exact(i-1) : 0.)+(i+1<size ? .5*exact(i+1) : 0.);
  }
  const auto action=[&](const G::Vector& in,G::Vector& out) {
    MPI_Allgatherv(in.data(),local,MPI_DOUBLE,global.data(),counts.data(),offsets.data(),MPI_DOUBLE,MPI_COMM_WORLD);
    for(int j=0;j<local;++j) {
      const int i=first+j;
      out[j]=4.*global[i]-(i>0 ? global[i-1] : 0.)+(i+1<size ? .5*global[i+1] : 0.);
    }
  };
  const auto reduce=[](double* v,int n) {MPI_Allreduce(MPI_IN_PLACE,v,n,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);};
  const auto norm=[&](const G::Vector& v) {
    double square=G::DotLocal(v,v,G::DotOrder::Original);
    reduce(&square,1);
    return std::sqrt(square);
  };
  const auto require=[&](bool condition,const char* reason) {
    if(!condition) {
      std::fprintf(stderr,"rank=%d %s\n",rank,reason);
      MPI_Abort(MPI_COMM_WORLD,1);
    }
  };
  // Mixed magnitudes exercise both four-chunk grouping and a short tail.
  G::Vector values(5127);
  for(std::size_t i=0;i<values.size();++i) values[i]=std::sin(double(i))/(1+i);
  require(G::DotLocal(values,values,G::DotOrder::OrderedChunks)==
          G::DotLocal(values,values,G::DotOrder::Interleaved4),"chunk order changed");
  const double scale=norm(rhs),target=scale*1e-12;
  for(bool share:{false,true}) for(bool diagonal:{false,true}) for(int cap:{1,3,17}) {
    G::Options options;
    G::Workspace scratch;
    scratch.Prepare(local,cap,!diagonal);
    G::Vector x(local),residual(local),pc(local),delta(local);
    const auto inverse=[&](const G::Vector& in,G::Vector& out) {
      for(int i=0;i<local;++i) out[i]=diagonal ? in[i]/(2.+(first+i)/16.) : in[i];
    };
    const auto rightAction=[&](const G::Vector& in,G::Vector& out) {
      inverse(in,pc);
      action(pc,out);
    };
    int columns=0,calls=0;
    // Deliberately exercise the correction interface with a nonzero
    // first guess. Each short cycle continues from the last estimate.
    for(int i=0;i<local;++i) x[i]=-.25*truth[i];
    for(int k=0;k<(cap==3 ? 21 : 1);++k) {
      action(x,residual);
      for(int i=0;i<local;++i) residual[i]=rhs[i]-residual[i];
      const double beta=norm(residual);
      if(beta<=target) break;
      if(share) {
        columns+=G::ShareCycle(rightAction,residual,delta,cap,target/beta,MPI_COMM_WORLD);
        inverse(delta,pc);
        for(int i=0;i<local;++i) x[i]+=pc[i];
      } else {
        columns+=G::SolveCycle(residual,x,cap,target,options,!diagonal,
                               scratch,action,inverse,reduce,beta).columns;
      }
      ++calls;
    }
    action(x,residual);
    for(int i=0;i<local;++i) residual[i]=rhs[i]-residual[i];
    const double relative=norm(residual)/scale;
    for(int i=0;i<local;++i) x[i]-=truth[i];
    const double error=norm(x)/norm(truth);
    require(cap==1 ? relative>1e-12 : relative<=1e-12 && error<=3e-12,"unexpected linear-solve outcome");
    require(cap!=3 || calls>1,"short solve failed to exercise restart");
    if(!rank) std::printf("%s right_inverse=%d cap=%d calls=%d columns=%d residual=%.3g error=%.3g\n",
                          share ? "share" : "amps",diagonal,cap,calls,columns,relative,error);
  }

  // An exact start should accept a zero residual without applying A in
  // Arnoldi. Keep this explicit even on empty local vectors.
  G::Workspace scratch;
  scratch.Prepare(local,3,true);
  G::Vector x=truth,zero(local);
  const auto identity=[](const G::Vector& a,G::Vector& b) {b=a;};
  const auto forbidden=[&](const G::Vector&,G::Vector&) {require(false,"zero residual called the operator");};
  require(G::SolveCycle(zero,x,3,target,{},true,scratch,forbidden,identity,reduce).columns==0 &&
          x==truth,"zero residual changed the exact solution");
#ifdef _OPENMP
  require(provided>=MPI_THREAD_FUNNELED,"MPI did not provide funneled thread support");
  // Thirteen columns exercise several groups of four and a partial last
  // group. Use unequal lengths and several full update tiles. Different
  // ranks own disjoint tridiagonal blocks, so the collective norm and
  // projections still see all entries. Also test replicated vectors,
  // whose norms must use local sums only.
  const auto verifyThreads=[&](bool owned) {
    const std::size_t localLength=owned ? 16391+unsigned(rank)*517 : 16391;
    G::Vector seed(localLength),solution(localLength,0.);
    for(std::size_t i=0;i<localLength;++i) seed[i]=std::sin(double(i+1));
    const auto blockAction=[](const G::Vector& in,G::Vector& out) {
      for(std::size_t i=0;i<in.size();++i)
        out[i]=(2.5+double(i%31)/19.)*in[i]-(i ? .25*in[i-1] : 0.)+
            (i+1<in.size() ? .125*in[i+1] : 0.);
    };
    const auto sumOnPrimary=[&](double* values,int count) {
      // Call MPI only after checking the OpenMP identity. A nonprimary
      // worker may not even call MPI_Is_thread_main under FUNNELED.
      if(omp_get_thread_num()!=0) std::terminate();
      if(owned) reduce(values,count);
    };
    constexpr int length=13;
    scratch.Prepare(localLength,length,true);
    const auto serial=G::SolveCycle(seed,solution,length,0.,{},true,scratch,
                                    blockAction,identity,sumOnPrimary);
    const auto referenceBasis=scratch.basis;
    require(serial.columns==length,"thread witness stopped before exercising all columns");
    for(int count:{2,4}) {
      G::Options options;
      options.threads=count;
      G::Vector candidate(localLength);
      const auto result=G::SolveCycle(seed,candidate,length,0.,options,true,scratch,
                                      blockAction,identity,sumOnPrimary);
      require(result.workers==count && result.columns==serial.columns &&
              result.reductions==serial.reductions && result.coefficients==serial.coefficients &&
              result.projectedResidual==serial.projectedResidual && result.stop==serial.stop,
              "parallel Arnoldi changed its reduction or convergence history");
      require(std::memcmp(solution.data(),candidate.data(),localLength*sizeof(double))==0,
              "OpenMP changed the correction bits");
      for(std::size_t i=0;i<referenceBasis.size();++i)
        require(std::memcmp(referenceBasis[i].data(),scratch.basis[i].data(),localLength*sizeof(double))==0,
                "OpenMP changed the basis bits");
      if(!rank) std::printf("CGS2 %s workers=%d columns=%d bitwise PASS\n",
                            owned ? "owned" : "replicated",count,length);
    }
  };
  verifyThreads(false);
  verifyThreads(true);
#endif
  MPI_Finalize();
}
