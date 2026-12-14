// Matrix-free GMRES for real, rank-local vectors. The caller owns the
// operator, the physical scaling, and the true residual acceptance policy.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace AMPS::GMRES {

using Vector = std::vector<double>;
enum class Implementation { Share, Amps };
enum class Orthogonalization { Mgs2, Cgs2Block4 };
enum class DotOrder { Original, OrderedChunks, Interleaved4 };
enum class Stop { ProjectedTarget, ColumnLimit, Breakdown, NonFinite };

inline const char* Name(Implementation value) {
  return value==Implementation::Amps ? "amps" : "share";
}

inline const char* Name(Orthogonalization value) {
  return value==Orthogonalization::Mgs2 ? "mgs2" : "cgs2_block4";
}

inline const char* Name(DotOrder value) {
  switch (value) {
  case DotOrder::Original: return "original";
  case DotOrder::OrderedChunks: return "ordered_chunks";
  case DotOrder::Interleaved4: return "interleaved4";
  }
  return "invalid";
}

struct Options {
  Orthogonalization orthogonalization=Orthogonalization::Cgs2Block4;
  DotOrder dot=DotOrder::Original;
  // One worker retains the default. The application checks the actual
  // team size and its MPI thread support before starting the field solve.
  int threads=1;
};

struct CycleResult {
  int columns=0;
  double projectedResidual=0.;
  Stop stop=Stop::ColumnLimit;
  long long reductions=0;
  long long coefficients=0;
  int workers=1; // observed GMRES team, independent of the mover team
};

// All products enter long double before multiplication. In the chunked
// variants the chunk boundaries and merge order remain identical when
// four independent accumulators are interleaved on one CPU worker.
inline double DotLocal(const Vector& a,const Vector& b,DotOrder order) {
  if(order==DotOrder::Original) {
    long double sum=0.;
    for(std::size_t i=0;i<a.size();++i) sum+=static_cast<long double>(a[i])*b[i];
    return static_cast<double>(sum);
  }
  constexpr std::size_t chunk=1024;
  std::size_t start=0;
  long double sum=0.;
  if(order==DotOrder::Interleaved4) {
    for(;a.size()-start>=4*chunk;start+=4*chunk) {
      long double p0=0.,p1=0.,p2=0.,p3=0.;
      for(std::size_t i=start;i<start+chunk;++i) {
        p0+=static_cast<long double>(a[i])*b[i];
        p1+=static_cast<long double>(a[i+chunk])*b[i+chunk];
        p2+=static_cast<long double>(a[i+2*chunk])*b[i+2*chunk];
        p3+=static_cast<long double>(a[i+3*chunk])*b[i+3*chunk];
      }
      sum+=p0; sum+=p1; sum+=p2; sum+=p3;
    }
  }
  while(start<a.size()) {
    long double partial=0.;
    const std::size_t end=start+std::min(chunk,a.size()-start);
    for(;start<end;++start) partial+=static_cast<long double>(a[start])*b[start];
    sum+=partial;
  }
  return static_cast<double>(sum);
}

// Store only the orthonormal directions when P is the identity. Right
// preconditioning needs z_j=P^{-1}v_j as well as v_j, since the physical
// correction is the linear combination of z_j, even for a varying P_j.
struct Workspace {
  std::vector<Vector> basis,directions,h;
  Vector cs,sn,g,coeff;
  void Prepare(std::size_t localSize,int length,bool identity) {
    if(length<1 || length==std::numeric_limits<int>::max())
      throw std::invalid_argument("GMRES: invalid cycle length");
    const auto m=static_cast<std::size_t>(length);
    if(localSize>Vector{}.max_size()/(identity ? m+1 : 2*m+1) ||
       m>Vector{}.max_size()/(m+1))
      throw std::length_error("GMRES: workspace size overflow");
    basis.resize(m+1);
    for(auto& v:basis) v.resize(localSize);
    directions.resize(identity ? 0 : m);
    for(auto& v:directions) v.resize(localSize);
    h.resize(m);
    for(auto& row:h) row.resize(m+1);
    cs.resize(m); sn.resize(m); g.resize(m+1); coeff.resize(m);
  }
};

namespace Detail {

// Each group reads the *same* unmodified Arnoldi vector. Keeping each
// coefficient's product and sum order fixed allows a different worker
// to compute it without changing its value, even in a cancellation case.
inline void ProjectFour(const std::vector<Vector>& basis,const Vector& next,
                        Vector& coefficients,int count,int group) {
  const int i=4*group;
  if(count-i<4) {
    for(int col=i;col<count;++col)
      coefficients[col]=DotLocal(basis[col],next,DotOrder::Original);
    return;
  }

  const auto& v0=basis[i];
  const auto& v1=basis[i+1];
  const auto& v2=basis[i+2];
  const auto& v3=basis[i+3];
  long double a=0.,b=0.,c=0.,d=0.;
  for(std::size_t k=0;k<next.size();++k) {
    const long double value=next[k];
    a+=v0[k]*value; b+=v1[k]*value; c+=v2[k]*value; d+=v3[k]*value;
  }
  coefficients[i]=static_cast<double>(a); coefficients[i+1]=static_cast<double>(b);
  coefficients[i+2]=static_cast<double>(c); coefficients[i+3]=static_cast<double>(d);
}

// One writer owns each interval of the target vector throughout the
// update. Blocking the target keeps it in cache across the basis sweeps.
// The basis index remains the outer loop within each tile so every
// component receives the same ordered floating-point updates as before.
inline constexpr std::size_t vectorTileSize=4096;
inline std::size_t VectorTiles(std::size_t size) {
  return size/vectorTileSize+(size%vectorTileSize!=0);
}

inline void SubtractProjections(const std::vector<Vector>& basis,Vector& next,
                                const Vector& coefficients,int count,std::size_t tile) {
  const std::size_t first=tile*vectorTileSize;
  const std::size_t end=first+std::min(vectorTileSize,next.size()-first);
  for(int i=0;i<count;++i) {
    const double coefficient=-coefficients[i];
    const auto& direction=basis[i];
    for(std::size_t k=first;k<end;++k) next[k]+=coefficient*direction[k];
  }
}

template<class Sum>
int ClassicalPasses(Workspace& w,Vector& next,Vector& h,int count,int threads,const Sum& sum) {
  const int groups=count/4+(count%4!=0);
  const auto tiles=VectorTiles(next.size());
#ifdef _OPENMP
  if(threads>1) {
    int workers=1;
    // Keep one team across the two projection passes. Close the region
    // before the next operator or preconditioner invocation so those
    // callbacks can use their own execution policy without nesting.
    #pragma omp parallel num_threads(threads)
    {
      for(int pass=0;pass<2;++pass) {
        #pragma omp for schedule(static)
        for(int group=0;group<groups;++group) ProjectFour(w.basis,next,w.coeff,count,group);

        // The for above publishes all coefficients. The primary thread
        // is the calling thread, which owns MPI under MPI_THREAD_FUNNELED.
        #pragma omp master
        {
          workers=omp_get_num_threads();
          sum(w.coeff.data(),count);
          for(int i=0;i<count;++i) h[i]+=w.coeff[i];
        }
        #pragma omp barrier
        #pragma omp for schedule(static)
        for(std::size_t tile=0;tile<tiles;++tile)
          SubtractProjections(w.basis,next,w.coeff,count,tile);
        // The implicit barrier publishes the updated vector before the
        // next pass reads it. No per-thread field or basis copy is needed.
      }
    }
    return workers;
  }
#else
  (void)threads;
#endif
  for(int pass=0;pass<2;++pass) {
    for(int group=0;group<groups;++group) ProjectFour(w.basis,next,w.coeff,count,group);
    sum(w.coeff.data(),count);
    for(int i=0;i<count;++i) h[i]+=w.coeff[i];
    for(std::size_t tile=0;tile<tiles;++tile)
      SubtractProjections(w.basis,next,w.coeff,count,tile);
  }
  return 1;
}
} // namespace Detail

// The caller supplies r=b-Ax and the absolute threshold for the
// projected residual. Reduce sums unique owned contributions in MPI, or
// does nothing when each rank already has the whole vector. It must make
// all stop decisions identical across owners. Apply and precondition
// consume local vectors and overwrite equally sized outputs. Prepare
// workspace before entering any collective solve. This cycle changes x
// only after a finite triangular solve. The caller MUST check b-Ax
// independently and retain x across restarts.
template<class Apply,class Precondition,class Reduce>
CycleResult SolveCycle(const Vector& residual,Vector& x,int length,double target,
                       const Options& options,bool identity,Workspace& workspace,
                       const Apply& apply,const Precondition& precondition,const Reduce& reduce,
                       double suppliedNorm=-1.) {
  if(options.threads<1 ||
     (options.threads>1 && options.orthogonalization!=Orthogonalization::Cgs2Block4))
    throw std::invalid_argument("GMRES: threaded Arnoldi requires CGS2");
#ifdef _OPENMP
  if(options.threads>1 && (omp_get_level()!=0 || omp_get_dynamic()))
    throw std::invalid_argument("GMRES: threaded Arnoldi requires an unnested fixed team");
#else
  if(options.threads>1) throw std::invalid_argument("GMRES: OpenMP build required");
#endif
  auto& w=workspace;
  CycleResult result;
  const auto sum=[&](double* values,int count) {
    reduce(values,count);
    ++result.reductions;
    result.coefficients+=count;
  };
  const auto dot=[&](const Vector& a,const Vector& b) {
    double value=DotLocal(a,b,options.dot);
    sum(&value,1);
    return value;
  };
  const double beta=suppliedNorm>=0. ? suppliedNorm : std::sqrt(dot(residual,residual));
  result.projectedResidual=beta;
  if(!std::isfinite(beta)) {
    result.stop=Stop::NonFinite;
    return result;
  }
  if(beta<=target) {
    result.stop=Stop::ProjectedTarget;
    return result;
  }
  w.basis[0]=residual;
  for(double& value:w.basis[0]) value/=beta;
  w.g[0]=beta;
  for(int j=0;j<length;++j) {
    auto& next=w.basis[j+1];
    if(!identity) precondition(w.basis[j],w.directions[j]);
    apply(identity ? w.basis[j] : w.directions[j],next);
    ++result.columns;
    auto& h=w.h[j];
    std::fill_n(h.begin(),j+2,0.);
    if(options.orthogonalization==Orthogonalization::Mgs2) {
      for(int pass=0;pass<2;++pass)
        for(int i=0;i<=j;++i) {
          const double c=dot(w.basis[i],next);
          h[i]+=c;
          for(std::size_t k=0;k<next.size();++k) next[k]+=-c*w.basis[i][k];
        }
    } else {
      const int workers=Detail::ClassicalPasses(w,next,h,j+1,options.threads,sum);
      // The arithmetic is independent of the actual team size. Keep
      // the minimum observed team for receipts if the runtime changes it
      // after the caller's startup check.
      result.workers=result.columns==1 ? workers : std::min(result.workers,workers);
    }
    const double subdiag=std::sqrt(dot(next,next));
    h[j+1]=subdiag;
    for(int i=0;i<j;++i) {
      const double a=h[i],b=h[i+1];
      h[i]=w.cs[i]*a+w.sn[i]*b;
      h[i+1]=-w.sn[i]*a+w.cs[i]*b;
    }
    // Givens rotations maintain the least-squares residual without an
    // extra operator application or a normal-equation solve.
    const double norm=std::hypot(h[j],subdiag);
    if(!std::isfinite(norm) || !std::isfinite(subdiag)) {
      result.stop=Stop::NonFinite;
      return result;
    }
    if(norm==0.) {
      result.stop=Stop::Breakdown;
      return result;
    }
    w.cs[j]=h[j]/norm; w.sn[j]=subdiag/norm;
    h[j]=norm;
    w.g[j+1]=-w.sn[j]*w.g[j];
    w.g[j]*=w.cs[j];
    result.projectedResidual=std::abs(w.g[j+1]);
    if(result.projectedResidual<=target || subdiag==0.) {
      result.stop=subdiag==0. ? Stop::Breakdown : Stop::ProjectedTarget;
      break;
    }
    for(double& value:next) value/=subdiag;
  }
  // Back-substitute, then apply in reverse basis order to match the
  // existing bounded solver's rounding for the MGS2/original control.
  for(int j=result.columns-1;j>=0;--j) {
    for(int i=j+1;i<result.columns;++i) w.g[j]-=w.h[i][j]*w.g[i];
    w.g[j]/=w.h[j][j];
    if(!std::isfinite(w.g[j])) {
      result.stop=Stop::NonFinite;
      return result;
    }
  }
  for(int j=result.columns-1;j>=0;--j) {
    const auto& direction=identity ? w.basis[j] : w.directions[j];
    for(std::size_t k=0;k<x.size();++k) x[k]+=w.g[j]*direction[k];
  }
  return result;
}

} // namespace AMPS::GMRES
