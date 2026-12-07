#pragma once
#include "ecsim/gauss_correction.h"

// Optional numerical experiment for the periodic, uniform host pilot.
// The physical AMPS push has already finished and the frozen Gauss request b
// has been formed from the actual fields and centre charge. The only unknown
// here is an artificial displacement of the movable species; this step
// changes neither momentum nor field values. The ECSIM correction then
// evaluates the proposed endpoints against its original material, full-field
// and descent tests before any position is committed.
namespace FullOrbitGaussBox {
namespace GC=PIC::FieldSolver::Electromagnetic::ECSIM::GaussCorrection;
namespace PG=PIC::FieldSolver::Electromagnetic::ECSIM::PeriodicGauss;
using PG::Vec;
using PG::Field;
inline constexpr int MaxIterations=600;
inline constexpr double Interior=0.98;

inline bool Propose(const std::vector<PG::Row>& rows,const Field& b,
                    const std::vector<GC::Region>& regions,const Vec& h,
                    double cap,std::vector<Vec>& displacement) {
  const size_t n=b.size();
  const double rootV=std::sqrt(h[0]*h[1]*h[2]);
  Field target(n),rowWeight(n),rowSum(n),radii(regions.size());
  for(size_t i=0;i<n;++i) target[i]=rootV*b[i];
  // With target B=sqrt(V)b and z_pd=dx_pd/(cap h_d), the discrete density
  // Jacobian is A_ipd=(Q_p/sqrt(V))*dS_i/dx_pd*(cap h_d). For each
  // overlapping region r fit the distance of (B-Az)_r to its L2 ball.
  // The 2% interior margin belongs only to the proposal; actual interval
  // admission still sees the full frozen absolute and relative radii.
  for(size_t k=0;k<regions.size();++k){
    const auto& region=regions[k];
    double norm2=0.;
    for(int i:region.centres) norm2+=target[i]*target[i];
    radii[k]=Interior*std::min(region.budget,.05*std::sqrt(norm2));
    // A zero radius is an equality constraint outside this positive-radius
    // pilot. Report an unsupported request to production admission, with an
    // explicit receipt so the comparison cannot count this as a box trial.
    if(!(radii[k]>0.) || !std::isfinite(radii[k])){
      if(!PIC::ThisThread) std::printf("FO_GAUSS_BOX status=unsupported-zero-radius\n");
      return false;
    }
    for(int i:region.centres) rowWeight[i]+=1./(radii[k]*radii[k]);
  }
  using Moves=std::vector<Vec>;
  std::vector<std::array<Vec,8>> matrix(rows.size());
  Moves x(rows.size()),z(rows.size()),next(rows.size()),best(rows.size());
  double columnMax=0.;
  for(size_t p=0;p<rows.size();++p){
    const auto& row=rows[p];
    for(int d=0;d<3;++d){
      double columnSum=0.;
      x[p][d]=std::clamp(displacement[p][d]/(cap*h[d]),-1.,1.);
      for(int j=0;j<8;++j){
        const int i=row.centre[j];
        const double a=row.signedCharge/rootV*row.gradient[j][d]*(cap*h[d]);
        matrix[p][j][d]=a;
        const double w=std::abs(a)*std::sqrt(rowWeight[i]);
        columnSum+=w;rowSum[i]+=w;
      }
      columnMax=std::max(columnMax,columnSum);
    }
  }
  MPI_Allreduce(MPI_IN_PLACE,&columnMax,1,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(MPI_IN_PLACE,rowSum.data(),int(n),MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  // ||sqrt(W)A||_1 ||sqrt(W)A||_inf bounds the Lipschitz constant of
  // A^T grad F where F=1/2 sum_r max(||r_r||/radius_r-1,0)^2.
  // One globally reduced forward image sums each physical marker once.
  // Transpose products require only replicated centre fields and the
  // owner marker. No ghost particle contributes an extra source.
  const double lipschitz=columnMax * *std::max_element(rowSum.begin(),rowSum.end());
  if(!(lipschitz>0.) || !std::isfinite(lipschitz))
    exit(__LINE__,__FILE__,"pilot: invalid constrained tangent norm");
  Field image(n),gradient(n);
  auto evaluate=[&](const Moves& v,bool needGradient) {
    std::fill(image.begin(),image.end(),0.);
    for(size_t p=0;p<rows.size();++p) for(int j=0;j<8;++j){
      const auto& a=matrix[p][j];
      image[rows[p].centre[j]]+=a[0]*v[p][0]+a[1]*v[p][1]+a[2]*v[p][2];
    }
    MPI_Allreduce(MPI_IN_PLACE,image.data(),int(n),MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    if(needGradient) std::fill(gradient.begin(),gradient.end(),0.);
    double peak=0.;
    for(size_t k=0;k<regions.size();++k){
      double sum=0.;
      for(int i:regions[k].centres){
        const double residual=target[i]-image[i];
        sum+=residual*residual;
      }
      const double ratio=std::sqrt(sum)/radii[k];
      if(!std::isfinite(ratio)) exit(__LINE__,__FILE__,"pilot: nonfinite regional objective");
      peak=std::max(peak,ratio);
      if(needGradient && ratio>1.){
        const double weight=(1.-1./ratio)/(radii[k]*radii[k]);
        for(int i:regions[k].centres) gradient[i]+=weight*(target[i]-image[i]);
      }
    }
    return peak;
  };
  z=x;best=x;
  double bestPeak=evaluate(x,false);
  int iterations=0;
  double t=1.;
  for(int iter=1;iter<=MaxIterations;++iter){
    iterations=iter;
    evaluate(z,true);
    // Project on each displacement component separately. A saturated
    // marker therefore does not scale down physically reachable motion
    // elsewhere. Keep the best *feasible box iterate*, not the Nesterov
    // extrapolate z, which is allowed to extend outside the cube.
    for(size_t p=0;p<rows.size();++p){
      Vec step{};
      for(int j=0;j<8;++j) for(int d=0;d<3;++d)
        step[d]+=matrix[p][j][d]*gradient[rows[p].centre[j]];
      for(int d=0;d<3;++d) next[p][d]=std::clamp(z[p][d]+step[d]/lipschitz,-1.,1.);
    }
    const double peak=evaluate(next,false);
    if(peak<bestPeak){bestPeak=peak;best=next;}
    if(peak<=1.) break;
    const double nextT=.5*(1.+std::sqrt(1.+4.*t*t));
    for(size_t p=0;p<rows.size();++p) for(int d=0;d<3;++d)
      z[p][d]=next[p][d]+(t-1.)/nextT*(next[p][d]-x[p][d]);
    x.swap(next);t=nextT;
  }
  double peakFraction=0.;
  for(size_t p=0;p<rows.size();++p) for(int d=0;d<3;++d){
    displacement[p][d]=best[p][d]*(cap*h[d]);
    peakFraction=std::max(peakFraction,std::abs(displacement[p][d])/h[d]);
  }
  MPI_Allreduce(MPI_IN_PLACE,&peakFraction,1,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  // The reported iterations and normal residual on the primary event
  // remain those of the CGLS warm start. Record the separate box iteration
  // count, physical component bound, and worst original-budget ratio here.
  if(!PIC::ThisThread) std::printf("FO_GAUSS_BOX status=proposed iterations=%d iteration_cap=%d interior=%.17g cap=%.17g peak_fraction=%.17g peak_budget_ratio=%.17g\n",
      iterations,MaxIterations,Interior,cap,peakFraction,Interior*bestPeak);
  return true;
}
}
