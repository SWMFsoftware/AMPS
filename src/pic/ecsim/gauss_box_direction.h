#pragma once
#include "periodic_gauss_projection.h"
#include <climits>

// Small fixed-mesh full-orbit verification solver. The unknowns are extra
// *position shifts*, in physical solver length units, after the real push.
// Each MPI rank owns the three components of its own movable markers. The
// active density rows are replicated once. No field, charge slot, marker
// or particle list is written by this calculation.
namespace PIC::FieldSolver::Electromagnetic::ECSIM::GaussBox {
using PeriodicGauss::Field;
using PeriodicGauss::Vec;
using PeriodicGauss::Row;
using Bounds=std::array<Vec,2>;
enum class Status { Feasible, FullBoxExcluded, RestrictedBoxExcluded, Exhausted, Invalid };
struct Result {
  Status status=Status::Invalid;
  std::vector<Vec> displacement;
  int iterations=0, bandwidth=0, rows=0, evaluations=0, reductions=0;
  double upper=INFINITY, fullLower=0., restrictedLower=0.;
  double weightedShift=0.;long long moved=0;
};

// Each particle contributes a local eight-by-three block J_{ipd} =
// Q_p/V * partial_d S_i. It maps physical displacement to centre density.
// Gather = J^T times a replicated field, scatter = J times rank-local
// shifts. There is no artificial source in an unoccupied or frozen cell.
struct Marker {
  std::array<int,8> keys;
  std::array<Vec,8> gradient;
};

inline Bounds SupportBox(const Vec& x,const Vec& origin,const Vec& spacing,
                         const PeriodicGauss::Index& n,const Vec& cap,const std::vector<int>& active) {
  // If this marker's full displacement box can introduce a centre
  // outside the chosen score set, retain the original CIC support
  // by limiting its motion to the interior of its current centre
  // knots. A protected neighbour or an empty row cannot silently
  // acquire charge from that crossing. The final chord, routing and
  // actual weighted density are checked independently by Preflight.
  PeriodicGauss::Index low{},high{};
  for(int d=0;d<3;++d){
    low[d]=static_cast<int>(std::floor((x[d]-cap[d]-origin[d])/spacing[d]-.5));
    high[d]=static_cast<int>(std::floor((x[d]+cap[d]-origin[d])/spacing[d]-.5))+1;
  }
  bool restrict=false;
  for(int k=low[2];k<=high[2];++k) for(int j=low[1];j<=high[1];++j)
    for(int i=low[0];i<=high[0];++i)
      restrict|=i<0 || i>=n[0] || j<0 || j>=n[1] || k<0 || k>=n[2] ||
          !active[i+n[0]*(j+n[1]*k)];
  Bounds box{};
  for(int d=0;d<3;++d){
    box[0][d]=-cap[d];box[1][d]=cap[d];
    if(restrict){
      const double knot=origin[d]+spacing[d]*(std::floor((x[d]-origin[d])/spacing[d]-.5)+.5);
      const double guard=16*std::numeric_limits<double>::epsilon()*std::max(std::abs(x[d]),spacing[d]);
      box[0][d]=std::max(-cap[d],std::min(0.,knot+guard-x[d]));
      box[1][d]=std::min( cap[d],std::max(0.,knot+spacing[d]-guard-x[d]));
    }
  }
  return box;
}

inline double Inner(const Field& a,const Field& b) {
  long double value=0.;
  for(size_t i=0;i<a.size();++i) value+=static_cast<long double>(a[i])*b[i];
  return static_cast<double>(value);
}

inline Result Solve(const std::vector<Row>& local,const Field& b,const std::vector<int>& active,
    const std::vector<Bounds>& bounds,const Vec& cap,double volume,double absoluteAllowance,
    double requestError,int maxIterations,MPI_Comm comm,
    void (*observeIterate)(int,const std::vector<Vec>&)=nullptr,double fullRequestNorm=-1.) {
  Result out;
  // All input checks that depend on a local particle list are voted on
  // before any process can leave its peers inside a collective.
  int valid=local.size()==bounds.size() && b.size()==active.size() && volume>0. &&
    std::isfinite(volume) && std::isfinite(absoluteAllowance) && absoluteAllowance>0. &&
    std::isfinite(requestError) && requestError>=0 && maxIterations>0 &&
    (fullRequestNorm==-1. || (fullRequestNorm>=0 && std::isfinite(fullRequestNorm)));
  std::vector<int> key(b.size(),-1);
  Field rhs;
  for(size_t i=0;valid && i<b.size();++i) if(active[i]){
    valid&=std::isfinite(b[i]);
    key[i]=static_cast<int>(rhs.size());rhs.push_back(b[i]);
  }
  for(int d=0;d<3;++d) valid&=cap[d]>0 && std::isfinite(cap[d]);
  std::vector<Marker> J(local.size());
  int band=0,n=static_cast<int>(rhs.size());
  if(valid) for(size_t p=0;p<local.size();++p){
    for(int d=0;d<3;++d){
      const double lo=bounds[p][0][d],hi=bounds[p][1][d];
      valid&=lo>=-cap[d] && lo<=0 && hi>=0 && hi<=cap[d];
    }
    int low=n,high=-1;
    for(int j=0;j<8;++j){
      const int id=local[p].centre[j];
      if(id<0 || size_t(id)>=key.size()){valid=0;break;}
      const int row=key[id];
      J[p].keys[j]=row;
      if(row<0) continue;
      low=std::min(low,row);high=std::max(high,row);
      for(int d=0;d<3;++d){
        double g=local[p].signedCharge/volume*local[p].gradient[j][d];
        valid&=std::isfinite(g);J[p].gradient[j][d]=g;
      }
    }
    band=std::max(band,high-low);
  }
  MPI_Allreduce(MPI_IN_PLACE,&valid,1,MPI_INT,MPI_MIN,comm);
  if(!valid) return out;
  out.displacement.resize(local.size());
  const double norm=std::sqrt(Inner(rhs,rhs));
  if(norm==0){out.upper=0;out.status=Status::Feasible;return out;}
  // The production mass budget is in density*sqrt(volume), while the
  // workspace uses unscaled density on the uniform mesh. Widen both
  // sides for uncertain RHS data. Subsequent independent production
  // image and endpoint gates include charge-deposition uncertainties.
  const double error=requestError/std::sqrt(volume);
  // When solving an incremental relinearization, the physical allowance
  // still refers to the original request. Smaller incremental residuals
  // neither reset nor shrink that tolerance. All norms here are density
  // norms (the common sqrt(volume) is factored out).
  const double requested=fullRequestNorm>=0 ? fullRequestNorm : norm;
  const double targetLo=std::min(absoluteAllowance/std::sqrt(volume),.05*std::max(0.,requested-error));
  const double targetHi=std::min(absoluteAllowance/std::sqrt(volume),.05*(requested+error));
  MPI_Allreduce(MPI_IN_PLACE,&band,1,MPI_INT,MPI_MAX,comm);
  if(n<=0 || band<0 || size_t(n)>size_t(INT_MAX)/(band+1)) return out;
  out.rows=n;out.bandwidth=band;
  const size_t stride=size_t(band)+1;
  // Unique fixed-grid keys give a banded symmetric Gram matrix. Its
  // Cholesky factor has the same lower bandwidth, including fill. This
  // reference intentionally trades replicated row storage for a direct
  // inner solve without an external sparse linear-algebra dependency.
  Field gram(n*stride);
  auto entry=[&](int i,int j)->double& {return gram[i*stride+i-j];};
  for(const auto& p:J) for(int i=0;i<8;++i) if(p.keys[i]>=0)
    for(int j=0;j<8;++j) if(p.keys[j]>=0 && p.keys[j]<=p.keys[i]){
      for(int d=0;d<3;++d) entry(p.keys[i],p.keys[j])+=p.gradient[i][d]*p.gradient[j][d];
    }
  MPI_Allreduce(MPI_IN_PLACE,gram.data(),static_cast<int>(gram.size()),MPI_DOUBLE,MPI_SUM,comm);
  double diagonal=0.;
  for(int i=0;i<n;++i) diagonal=std::max(diagonal,entry(i,i));
  if(!(diagonal>0 && std::isfinite(diagonal))){
    if(diagonal==0 && norm-error>targetHi){out.fullLower=norm-error;out.status=Status::FullBoxExcluded;}
    return out;
  }
  // beta is an augmented-Lagrangian penalty, with units J^2. It changes
  // iteration speed only. The original unregularized charge residual is
  // always used for the physical certificate below.
  const double beta=.001*diagonal;
  for(int i=0;i<n;++i){
    entry(i,i)+=beta;
    const int first=std::max(0,i-band);
    for(int j=first;j<=i;++j){
      double v=entry(i,j);
      for(int k=first;k<j;++k) v-=entry(i,k)*entry(j,k);
      if(i==j){
        if(!(v>0 && std::isfinite(v))) return out;
        entry(i,i)=std::sqrt(v);
      }else entry(i,j)=v/entry(j,j);
    }
  }
  auto gather=[&](const Marker& p,const Field& f){
    Vec v{};
    for(int j=0;j<8;++j) if(p.keys[j]>=0)
      for(int d=0;d<3;++d) v[d]+=p.gradient[j][d]*f[p.keys[j]];
    return v;
  };
  // A residual norm recomputed in binary64 has rounding uncertainty from
  // scattering the feasible shifts. Its absolute 2-norm error is at most
  // the 1-norm bound computed with every unsigned cap contribution. This
  // also covers sums in a weak row with large cancellation. Use the full
  // cap so the same enclosure applies to every projected iterate.
  long double absoluteScatter=0.;
  for(const auto& p:J) for(int j=0;j<8;++j) if(p.keys[j]>=0)
    for(int d=0;d<3;++d) absoluteScatter+=std::abs(p.gradient[j][d])*cap[d];
  MPI_Allreduce(MPI_IN_PLACE,&absoluteScatter,1,MPI_LONG_DOUBLE,MPI_SUM,comm);
  long long markerCount=local.size();
  MPI_Allreduce(MPI_IN_PLACE,&markerCount,1,MPI_LONG_LONG_INT,MPI_SUM,comm);
  int ranks;MPI_Comm_size(comm,&ranks);
  out.reductions=5;
  const double mu=(64.L*markerCount+8.L*n+8.L*ranks+256)*std::numeric_limits<double>::epsilon();
  if(!(mu<.125)) return out;
  const double upperError=error+mu/(1-mu)*(norm+absoluteScatter);
  std::vector<Vec> z(local.size()),u(local.size()),w(local.size());
  Field residual(n),dual(n);
  auto formResidual=[&](const std::vector<Vec>& val){
    std::fill(residual.begin(),residual.end(),0.);
    for(size_t p=0;p<J.size();++p) for(int j=0;j<8;++j) if(J[p].keys[j]>=0)
      for(int d=0;d<3;++d) residual[J[p].keys[j]]+=J[p].gradient[j][d]*val[p][d];
    MPI_Allreduce(MPI_IN_PLACE,residual.data(),n,MPI_DOUBLE,MPI_SUM,comm);
    for(int i=0;i<n;++i) residual[i]=rhs[i]-residual[i];
    ++out.reductions;
  };
  for(int it=1;it<=maxIterations;++it){
    out.iterations=it;
    // ADMM splits the unconstrained density fit d from the feasible box
    // iterate z. For w=z-u the exact least-squares update is
    // d=w+J^T (JJ^T+beta I)^(-1)(b-Jw). Clipping after overrelaxation
    // (1.6) projects each component into its original physical interval.
    for(size_t p=0;p<J.size();++p) for(int d=0;d<3;++d) w[p][d]=z[p][d]-u[p][d];
    formResidual(w);
    for(int i=0;i<n;++i){
      double v=residual[i];
      for(int j=std::max(0,i-band);j<i;++j) v-=entry(i,j)*dual[j];
      dual[i]=v/entry(i,i);
    }
    for(int i=n-1;i>=0;--i){
      double v=dual[i];
      for(int j=i+1;j<=std::min(n-1,i+band);++j) v-=entry(j,i)*dual[j];
      dual[i]=v/entry(i,i);
    }
    for(size_t p=0;p<J.size();++p){
      const auto shift=gather(J[p],dual);
      for(int d=0;d<3;++d){
        const double relaxed=1.6*(w[p][d]+shift[d])-.6*z[p][d];
        z[p][d]=std::clamp(relaxed+u[p][d],bounds[p][0][d],bounds[p][1][d]);
        u[p][d]+=relaxed-z[p][d];
      }
    }
    if(observeIterate) observeIterate(it,z);
    if(it!=1 && it%8!=0 && it!=maxIterations) continue;
    ++out.evaluations;
    formResidual(z);
    const double size=std::sqrt(Inner(residual,residual));
    if(!std::isfinite(size)) return out;
    if(size+upperError<out.upper){out.upper=size+upperError;out.displacement=z;}
    if(out.upper<.70*targetLo || (it==maxIterations && out.upper<targetLo)){
      out.status=Status::Feasible;break;
    }
    // A normalized residual supplies a separating hyperplane v for the
    // unregularized linear feasibility test. Every d in D satisfies
    // ||b-Jd|| >= v.b - max_D (J^Tv).d. Compare both the unrestricted
    // h/64 box and the smaller inner box used for safe CIC support.
    // A certificate for the smaller box applies only to this direction
    // policy. Its dimension is charge density on the scored rows.
    if(size==0) continue;  // arithmetic uncertainty can still exceed the allowance
    for(int i=0;i<n;++i) dual[i]=residual[i]/size;
    long double sums[3]={};
    for(size_t p=0;p<J.size();++p){
      const auto g=gather(J[p],dual);
      for(int d=0;d<3;++d){
        sums[0]+=cap[d]*std::abs(g[d]);
        sums[1]+=std::max(bounds[p][0][d]*g[d],bounds[p][1][d]*g[d]);
        for(int j=0;j<8;++j) if(J[p].keys[j]>=0)
          sums[2]+=cap[d]*std::abs(J[p].gradient[j][d]*dual[J[p].keys[j]]);
      }
    }
    MPI_Allreduce(MPI_IN_PLACE,sums,3,MPI_LONG_DOUBLE,MPI_SUM,comm);++out.reductions;
    const double demand=Inner(rhs,dual);
    const double enclosure=error+mu/(1-mu)*(norm+sums[2]+targetHi);
    out.fullLower=std::max(out.fullLower,double(demand-sums[0]-enclosure));
    out.restrictedLower=std::max(out.restrictedLower,double(demand-sums[1]-enclosure));
    if(out.fullLower>targetHi || out.restrictedLower>targetHi){
      out.status=out.fullLower>targetHi ? Status::FullBoxExcluded : Status::RestrictedBoxExcluded;
      break;
    }
  }
  if(out.status==Status::Invalid) out.status=Status::Exhausted;
  if(out.status==Status::Feasible){
    for(size_t p=0;p<J.size();++p){
      const auto& d=out.displacement[p];
      out.weightedShift+=std::abs(local[p].signedCharge)/volume*(d[0]*d[0]+d[1]*d[1]+d[2]*d[2]);
      out.moved+=d[0]!=0 || d[1]!=0 || d[2]!=0;
    }
    MPI_Allreduce(MPI_IN_PLACE,&out.weightedShift,1,MPI_DOUBLE,MPI_SUM,comm);
    MPI_Allreduce(MPI_IN_PLACE,&out.moved,1,MPI_LONG_LONG_INT,MPI_SUM,comm);
    out.weightedShift=std::sqrt(out.weightedShift);out.reductions+=2;
  }
  return out;
}
} // namespace PIC::FieldSolver::Electromagnetic::ECSIM::GaussBox
