#pragma once

#include <mpi.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>

// Experimental uniform-volume, periodic, full-orbit charge correction.
// Caller supplies owner particles of the selected movable species and the same
// physical-centre RHS on every rank. No production timestep selects this
// option. A direction returned by Solve still needs a geometry check, a cap
// and a fresh physical charge deposition; it is only the tangent solution.
namespace PIC::FieldSolver::Electromagnetic::ECSIM::PeriodicGauss {
using Vec = std::array<double,3>;
using Index = std::array<int,3>;
using Field = std::vector<double>;
struct Row {
  std::array<int,8> centre;
  std::array<Vec,8> gradient;
  double signedCharge, rootDensity;
};

// X, origin and h are in the same length units; Q is the signed represented
// charge (including statistical weight). Use the eight CENTRE hats of the
// actual density deposit. On a CIC knot the tangent depends on the direction,
// which is unknown until solved. Refuse that launch instead of picking a side.
// Endpoints crossing a knot remain well-defined by exact re-deposition.
enum class RowStatus { Ready, InitialKnot, InvalidInput };
inline RowStatus BuildRow(const Vec& x,const Vec& origin,const Vec& h,const Index& n,double q,Row& row,bool bounded=false) {
  Index base;
  Vec fraction;
  int count=1;
  double volume=1;
  if (!std::isfinite(q) || q==0) return RowStatus::InvalidInput;
  for (int d=0;d<3;++d) {
    if (n[d]<2 || n[d]>std::numeric_limits<int>::max()/count || !std::isfinite(h[d]) || h[d]<=0) return RowStatus::InvalidInput;
    count*=n[d];
    const double u=(x[d]-origin[d])/h[d];
    if (!(u>=0 && u<n[d])) return RowStatus::InvalidInput;
    base[d]=static_cast<int>(std::floor(u-.5));
    fraction[d]=u-.5-base[d];
    if (fraction[d]==0) return RowStatus::InitialKnot;
    volume*=h[d];
  }
  if (!(std::isfinite(volume) && volume>0)) return RowStatus::InvalidInput;
  row.signedCharge=q;
  row.rootDensity=std::sqrt(std::abs(q)/volume);
  if (!(row.rootDensity>0 && std::isfinite(row.rootDensity))) return RowStatus::InvalidInput;
  for (int j=0;j<8;++j) {
    Index c;
    Vec w, dw;
    for (int d=0;d<3;++d) {
      const bool high=(j>>d)&1;
      c[d]=base[d]+int(high);
      if (bounded && (base[d]<0 || base[d]+1==n[d])) {
        // Dropping exterior hats and normalizing the survivors leaves a
        // single unit factor in this axis. Its normal derivative vanishes;
        // tangential derivatives still multiply the surviving unit weight.
        c[d]=std::clamp(c[d],0,n[d]-1);
        const bool survives=base[d]<0 ? high : !high;
        w[d]=survives ? 1. : 0.;
        dw[d]=0;
        continue;
      }
      if (c[d]<0) c[d]+=n[d];
      if (c[d]==n[d]) c[d]=0;
      w[d]=high ? fraction[d] : 1-fraction[d];
      dw[d]=(high ? 1. : -1.)/h[d];
    }
    row.centre[j]=c[0]+n[0]*(c[1]+n[1]*c[2]);
    for (int d=0;d<3;++d) row.gradient[j][d]=dw[d]*w[(d+1)%3]*w[(d+2)%3];
  }
  return RowStatus::Ready;
}

struct Solution {
  bool converged=false, compatible=false;
  int iterations=0;
  double relativeUnresolved=0, normalResidual=0;
  Field linearChange;             // A*y, density units, before any geometry cap
  std::vector<Vec> displacement;  // same order and length units as owner markers
};

inline double SquaredNorm(const Field& v) {
  double sum=0;
  for (double x:v) sum+=x*x;
  return sum;
}

// A_ipd = sqrt(|Q_p|/V) * partial_d S_i(X_p). The design's Gram operator
// G=A A^T acts on a length-squared scalar potential. Solve A y ~= b, where
// b=eta R_gamma/(4*pi*gamma), with CGLS from y=0, then
// dx_p=sign(Q_p)*y_p/sqrt(|Q_p|/V). All iterates are in range(A^T):
// the result minimizes sum |Q_p| |dx_p|^2/V among least-squares solutions.
// This is the displacement of the Moore-Penrose potential; all potential
// gauges (including disconnected components) give the same displacement.
// Centre arrays are replicated ONLY for this small-grid reference algorithm;
// the adjoint reads the physical owner row, the forward multiply sums it once
// across MPI. A centre norm must not be summed over ranks a second time.
inline Solution Solve(const std::vector<Row>& rows,const Field& b,MPI_Comm comm,
                      double normalTolerance,double compatibilityTolerance,int maxIterations) {
  Solution out;
  // RHS, tolerance, grid numbering and iteration budget are collective
  // arguments. BuildRow must have succeeded for every local selected marker.
  if (b.empty() || b.size()>static_cast<size_t>(std::numeric_limits<int>::max())) return out;
  const int n=static_cast<int>(b.size());
  out.linearChange.resize(n);
  out.displacement.resize(rows.size());
  auto scatter=[&](const std::vector<Vec>& v,Field& f) {
    std::fill(f.begin(),f.end(),0.);
    for (size_t p=0;p<rows.size();++p) {
      const auto& row=rows[p];
      for (int j=0;j<8;++j) for (int d=0;d<3;++d)
        f[row.centre[j]]+=row.rootDensity*row.gradient[j][d]*v[p][d];
    }
    MPI_Allreduce(MPI_IN_PLACE,f.data(),n,MPI_DOUBLE,MPI_SUM,comm);
  };
  auto gather=[&](const Field& f,std::vector<Vec>& v) {
    double norm=0;
    for (size_t p=0;p<rows.size();++p) {
      const auto& row=rows[p];
      v[p]={};
      for (int j=0;j<8;++j) for (int d=0;d<3;++d)
        v[p][d]+=row.rootDensity*row.gradient[j][d]*f[row.centre[j]];
      for (double component:v[p]) norm+=component*component;
    }
    MPI_Allreduce(MPI_IN_PLACE,&norm,1,MPI_DOUBLE,MPI_SUM,comm);
    return norm;
  };
  // ||A||_F ||b|| is a dimensional stopping scale even for a purely blind
  // RHS where A^T b is zero. A separate unprojected residual decides whether
  // a converged least-squares result can be used as a physical correction.
  double frobenius2=0;
  for (const auto& row:rows) for (const Vec& grad:row.gradient) for (double g:grad)
    frobenius2+=std::pow(row.rootDensity*g,2);
  MPI_Allreduce(MPI_IN_PLACE,&frobenius2,1,MPI_DOUBLE,MPI_SUM,comm);
  const double bNorm=std::sqrt(SquaredNorm(b)), scale=std::sqrt(frobenius2)*bNorm;
  if (!std::isfinite(scale) || !std::isfinite(bNorm) || !(normalTolerance>0) ||
      !(compatibilityTolerance>0) || !std::isfinite(normalTolerance) ||
      !std::isfinite(compatibilityTolerance) || maxIterations<0) return out;
  Field residual=b, image(n);
  std::vector<Vec> y(rows.size()),s(rows.size()),p(rows.size());
  double s2=gather(residual,s);
  p=s;
  while (std::isfinite(s2) && std::sqrt(s2)>normalTolerance*scale && out.iterations<maxIterations) {
    scatter(p,image);
    const double denominator=SquaredNorm(image);
    if (!(denominator>0 && std::isfinite(denominator))) break;
    const double alpha=s2/denominator;
    for (size_t a=0;a<y.size();++a) for (int d=0;d<3;++d) y[a][d]+=alpha*p[a][d];
    // Re-form the residual from the current solution. On a rank-deficient
    // problem a small recursive residual alone cannot certify the projection.
    scatter(y,out.linearChange);
    for (int i=0;i<n;++i) residual[i]=b[i]-out.linearChange[i];
    const double next=gather(residual,s), beta=next/s2;
    for (size_t a=0;a<p.size();++a) for (int d=0;d<3;++d) p[a][d]=s[a][d]+beta*p[a][d];
    s2=next;
    ++out.iterations;
  }
  out.normalResidual=std::sqrt(s2);
  out.relativeUnresolved=bNorm>0 ? std::sqrt(SquaredNorm(residual))/bNorm : 0;
  out.converged=std::isfinite(s2) && out.normalResidual<=normalTolerance*scale;
  out.compatible=out.converged && out.relativeUnresolved<=compatibilityTolerance;
  for (size_t a=0;a<y.size();++a) for (int d=0;d<3;++d)
    out.displacement[a][d]=std::copysign(1.,rows[a].signedCharge)*y[a][d]/rows[a].rootDensity;
  return out;
}
enum class Disposition { Applied, Incompatible, BinCrossing, Invalid };
struct Trial {
  Disposition status=Disposition::Invalid;
  double scale=1;
  long long binChanges=0,knotChanges=0;
  std::vector<Vec> endpoints;
};

// Plan the simultaneous position change without writing particle lists. A
// single multiplier preserves the solved gradient direction, even when the
// three cell widths differ. The old preconditioned potential has no meaning
// after an accepted step: a second step needs new rows at the new positions.
// This implementation has no particle transfer. An actual change of owning
// bin refuses the whole step, including otherwise valid moves on other ranks.
// CIC pieces within an owning bin may change; their nonlinear response must
// be measured by depositing again. On any refusal endpoints equal the inputs.
inline Trial PlanStep(const Solution& solution,const std::vector<Vec>& position,
                      const Vec& origin,const Vec& h,double maxCellFraction,MPI_Comm comm) {
  Trial out;
  out.endpoints=position;
  int bad=!solution.converged || position.size()!=solution.displacement.size() ||
          !(maxCellFraction>0 && std::isfinite(maxCellFraction));
  for (int d=0;d<3;++d) bad|=!(h[d]>0 && std::isfinite(h[d]) && std::isfinite(origin[d]));
  double ratio=0;
  if (!bad) for (size_t p=0;p<position.size();++p) for (int d=0;d<3;++d) {
    const double step=std::abs(solution.displacement[p][d])/h[d];
    bad|=!std::isfinite(step) || !std::isfinite(position[p][d]);
    ratio=std::max(ratio,step);
  }
  MPI_Allreduce(MPI_IN_PLACE,&bad,1,MPI_INT,MPI_MAX,comm);
  if (bad) return out;
  MPI_Allreduce(MPI_IN_PLACE,&ratio,1,MPI_DOUBLE,MPI_MAX,comm);
  if (ratio>maxCellFraction) out.scale=maxCellFraction/ratio;
  if (!solution.compatible) {
    out.status=Disposition::Incompatible;
    return out;
  }
  long long crossings[2]{};
  for (size_t p=0;p<position.size();++p) {
    bool bin=false,knot=false;
    for (int d=0;d<3;++d) {
      const double end=position[p][d]+out.scale*solution.displacement[p][d];
      const double x0=(position[p][d]-origin[d])/h[d],x1=(end-origin[d])/h[d];
      bad|=!std::isfinite(x0) || !std::isfinite(x1);
      bin|=std::floor(x0)!=std::floor(x1);
      knot|=std::floor(x0-.5)!=std::floor(x1-.5);
      out.endpoints[p][d]=end;
    }
    crossings[0]+=bin;
    crossings[1]+=knot;
  }
  MPI_Allreduce(MPI_IN_PLACE,&bad,1,MPI_INT,MPI_MAX,comm);
  MPI_Allreduce(MPI_IN_PLACE,crossings,2,MPI_LONG_LONG_INT,MPI_SUM,comm);
  out.binChanges=crossings[0]; out.knotChanges=crossings[1];
  out.status=bad ? Disposition::Invalid : out.binChanges ? Disposition::BinCrossing : Disposition::Applied;
  if (out.status!=Disposition::Applied) out.endpoints=position;
  return out;
}
} // namespace PIC::FieldSolver::Electromagnetic::ECSIM::PeriodicGauss
