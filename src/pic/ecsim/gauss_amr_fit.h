#pragma once

#include "composite_nodal.h"
#include "gmres/gmres.h"
#include <eigen3/Eigen/SparseCholesky>

// Compact fixed-AMR fit in the compatible scalar charge space. The
// caller supplies a frozen chart and marker locations. There are no writes
// to PIC state here. A feasible tangent is an input to the nonlinear trial
// and owner transaction, so no physical run should commit it directly.
namespace PIC::FieldSolver::Electromagnetic::ECSIM::GaussAMRFit {
using Sparse=Eigen::SparseMatrix<double>;
using Vector=Eigen::VectorXd;
using Entry=Eigen::Triplet<double>;
using Position=CompositeNodal::Vector;
using GMVector=AMPS::GMRES::Vector;

struct Marker {
  std::size_t leaf;
  Position relative;   // coordinates in the owning leaf, in [0,1]^3
  double signedCharge;
};

struct Tangent {
  Sparse jacobian;
  Vector inverseSqrtVolume, sqrtCharge;
};

inline Tangent Build(const CompositeNodal::Operator& mesh,
                     const std::vector<CompositeNodal::Leaf>& leaves,
                     double tick, const std::vector<int>& freeRow,
                     const std::vector<Marker>& markers) {
  if (!(tick>0. && std::isfinite(tick)) || freeRow.size()!=mesh.nodes.size())
    throw std::invalid_argument("AMR tangent chart mismatch");
  // The physical charge coordinate is integrated charge Q_p S_i.
  // Volume comes from the unconstrained physical chart before deleting
  // wall rows. The operator stores that same lumped volume per component.
  int rows=0;
  for (int row:freeRow) {
    if (row>=0 && row!=rows++) throw std::invalid_argument("AMR tangent row ordering");
  }
  Tangent result;
  result.inverseSqrtVolume.resize(rows);
  for (std::size_t i=0; i<freeRow.size(); ++i)
    if (freeRow[i]>=0) result.inverseSqrtVolume[freeRow[i]]=1./std::sqrt(mesh.volume[3*i]);
  result.sqrtCharge.resize(3*markers.size());
  std::vector<Entry> entries;
  for (std::size_t p=0; p<markers.size(); ++p) {
    const auto& particle=markers[p];
    if (!(std::isfinite(particle.signedCharge) && particle.signedCharge!=0.))
      throw std::invalid_argument("AMR tangent requires finite nonzero marker charge");
    const double h=tick*leaves.at(particle.leaf).width;
    const auto x=particle.relative;
    for (int d=0; d<3; ++d) {
      if (!(x[d]>=0. && x[d]<=1.)) throw std::invalid_argument("AMR tangent marker left its leaf");
      result.sqrtCharge[3*p+d]=std::sqrt(std::abs(particle.signedCharge));
    }
    // Differentiate the leaf polynomial and apply the production hanging
    // constraint to the derivative. At a knot the owning leaf defines
    // the one-sided derivative, just as it defines the particle gather.
    const auto& traces=mesh.CornerTrace(particle.leaf);
    for (unsigned c=0; c<8; ++c) {
      Position f{};
      for (int d=0; d<3; ++d) f[d]=(c>>d&1) ? x[d] : 1.-x[d];
      for (const auto& [master,weight]:traces[c]) {
        const int row=freeRow[master];
        if (row<0) continue;
        for (int d=0; d<3; ++d) {
          const double grad=((c>>d&1) ? 1. : -1.)*f[(d+1)%3]*f[(d+2)%3]/h;
          if (grad!=0.) entries.emplace_back(row,3*p+d,particle.signedCharge*weight*grad);
        }
      }
    }
  }
  result.jacobian.resize(rows,3*markers.size());
  result.jacobian.setFromTriplets(entries.begin(),entries.end());
  return result;
}

enum class Inner { Direct, Identity, Jacobi, LevelSweep };
enum class Outcome { Feasible, BoxExcluded, IterationLimit, InnerUnresolved };
struct Options {
  Inner inner=Inner::Direct;
  int outerCap=1024, innerCap=512, cycleLength=48;
};
struct Iteration {
  double innerTarget, innerResidual, relaxedMoveError;
  int columns;
};
struct Result {
  Outcome outcome=Outcome::IterationLimit;
  Vector displacement;
  double residualUpper=INFINITY, residualLower=0., shift=0.;
  int iterations=0, applications=0, preconditionerCalls=0, factorizations=0;
  std::vector<Iteration> checks;
};

inline Vector ApplySweep(const Sparse& matrix,const Sparse& coarse,const Sparse& fine,
                         const Eigen::SimplicialLDLT<Sparse>& coarseFactor,
                         const Eigen::SimplicialLDLT<Sparse>& fineFactor,const Vector& r) {
  // R=P^T in both corrections. Refreshing the residual between them
  // makes this one fine-to-coarse multiplicative preconditioner. GMRES
  // applies its actual nonsymmetric action without changing the fit.
  const Vector finePart=fine*fineFactor.solve(fine.transpose()*r);
  return finePart+coarse*coarseFactor.solve(coarse.transpose()*(r-matrix*finePart));
}

inline Result Solve(const Tangent& tangent,const Vector& request,
                    const Vector& lower,const Vector& upper,double absoluteAllowance,
                    double requestEnclosure,const Options& options={},
                    const Sparse& coarse={},const Sparse& fine={}) {
  const auto n=tangent.jacobian.rows(), m=tangent.jacobian.cols();
  if (n<=0 || tangent.inverseSqrtVolume.size()!=n || tangent.sqrtCharge.size()!=m ||
      request.size()!=n || lower.size()!=m || upper.size()!=m ||
      !request.allFinite() || !lower.allFinite() || !upper.allFinite() ||
      !tangent.inverseSqrtVolume.allFinite() || !tangent.sqrtCharge.allFinite() ||
      (tangent.inverseSqrtVolume.array()<=0.).any() || (tangent.sqrtCharge.array()<=0.).any() ||
      (lower.array()>0.).any() || (upper.array()<0.).any() ||
      !(absoluteAllowance>0. && std::isfinite(absoluteAllowance)) ||
      !(requestEnclosure>=0. && std::isfinite(requestEnclosure)) ||
      options.outerCap<=0 || options.innerCap<=0 || options.cycleLength<=0)
    throw std::invalid_argument("invalid AMR bounded fit inputs");
  Result result;
  result.displacement=Vector::Zero(m);
  const Sparse a=tangent.inverseSqrtVolume.asDiagonal()*tangent.jacobian*
      tangent.sqrtCharge.cwiseInverse().asDiagonal();
  const Vector b=tangent.inverseSqrtVolume.cwiseProduct(request);
  const Vector lo=tangent.sqrtCharge.cwiseProduct(lower), hi=tangent.sqrtCharge.cwiseProduct(upper);
  const Vector cap=lo.cwiseAbs().cwiseMax(hi);
  const double boxNorm=cap.norm(), norm=b.norm();
  const double lowTarget=std::min(absoluteAllowance,.05*std::max(0.,norm-requestEnclosure));
  const double highTarget=std::min(absoluteAllowance,.05*(norm+requestEnclosure));
  if (norm==0. && requestEnclosure==0.) {
    result.outcome=Outcome::Feasible;
    result.residualUpper=0.;
    return result;
  }
  Sparse system=a*a.transpose();
  result.shift=.001*system.diagonal().maxCoeff();
  long double absoluteScatter=0.;
  for (int k=0; k<a.outerSize(); ++k)
    for (Sparse::InnerIterator term(a,k); term; ++term)
      absoluteScatter+=std::abs(static_cast<long double>(term.value()))*cap[term.col()];
  // Use a 1-norm envelope for every possible feasible scatter, including
  // rows where severe cancellation would make a relative check unreliable.
  // The request enclosure is already in scaled charge units. This bound
  // covers arithmetic in the supplied snapshot, including sparse products.
  const double bins=(64.L*a.nonZeros()+16.L*(n+m)+256)*std::numeric_limits<double>::epsilon();
  if (!(bins<.125) || !std::isfinite(norm)) throw std::invalid_argument("AMR fit enclosure unresolved");
  const double enclosure=requestEnclosure+bins/(1.-bins)*(norm+absoluteScatter);
  if (!(result.shift>0.) || boxNorm==0.) {
    result.residualUpper=norm+enclosure;
    result.residualLower=std::max(0.,norm-enclosure);
    if (result.residualLower>highTarget) result.outcome=Outcome::BoxExcluded;
    return result;
  }
  for (Eigen::Index i=0; i<n; ++i) system.coeffRef(i,i)+=result.shift;
  system.makeCompressed();
  Eigen::SimplicialLDLT<Sparse> direct,coarseFactor,fineFactor;
  if (options.inner==Inner::Direct) {
    direct.compute(system); ++result.factorizations;
    if (direct.info()!=Eigen::Success) throw std::runtime_error("AMR shifted factor failed");
  }
  if (options.inner==Inner::LevelSweep) {
    if (coarse.rows()!=n || fine.rows()!=n || coarse.cols()==0 || fine.cols()==0)
      throw std::invalid_argument("AMR sweep basis shape mismatch");
    coarseFactor.compute(Sparse(coarse.transpose()*system*coarse));
    fineFactor.compute(Sparse(fine.transpose()*system*fine));
    result.factorizations+=2;
    if (coarseFactor.info()!=Eigen::Success || fineFactor.info()!=Eigen::Success ||
        (coarseFactor.vectorD().array()<=0.).any() || (fineFactor.vectorD().array()<=0.).any())
      throw std::runtime_error("AMR sweep basis has a singular Galerkin block");
  }
  const Vector diagonalInverse=system.diagonal().cwiseInverse();
  const int cycle=std::min(options.cycleLength,options.innerCap);
  AMPS::GMRES::Workspace workspace;
  if (options.inner!=Inner::Direct)
    workspace.Prepare(n,cycle,options.inner==Inner::Identity);
  const auto matvec=[&](const GMVector& x,GMVector& y) {
    Eigen::Map<Vector>(y.data(),n)=system*Eigen::Map<const Vector>(x.data(),n);
    ++result.applications;
  };
  const auto precondition=[&](const GMVector& x,GMVector& y) {
    const Eigen::Map<const Vector> r(x.data(),n);
    auto z=Eigen::Map<Vector>(y.data(),n);
    ++result.preconditionerCalls;
    if (options.inner==Inner::Jacobi) z=diagonalInverse.cwiseProduct(r);
    else {
      z=ApplySweep(system,coarse,fine,coarseFactor,fineFactor,r);
      ++result.applications; // refresh between fine and coarse
    }
  };
  const auto local=[](double*,int){};
  Vector z=Vector::Zero(m), u=z;
  double progress=boxNorm;
  constexpr double relaxation=1.6;
  for (int k=1; k<=options.outerCap; ++k) {
    result.iterations=k;
    const Vector w=z-u, rhs=b-a*w;
    // For AA^T+mu I the maximum gain from an inner residual e to
    // A^T(AA^T+mu I)^-1 e is 1/(2 sqrt(mu)). Limit the relaxed
    // update error with a summable schedule and the actual split progress.
    const double tolerance=std::min(.001*boxNorm/(double(k)*k),.01*progress);
    const double gain=relaxation/(2.*std::sqrt(result.shift)), innerTarget=tolerance/gain;
    Vector dual=Vector::Zero(n), residual=rhs;
    int columns=0;
    if (options.inner==Inner::Direct) {
      dual=direct.solve(rhs);
      residual=rhs-system*dual;
      ++result.applications;
    } else {
      GMVector answer(n), r(n);
      while (residual.norm()>innerTarget && columns<options.innerCap) {
        std::copy_n(residual.data(),n,r.begin());
        const auto pass=AMPS::GMRES::SolveCycle(r,answer,std::min(cycle,options.innerCap-columns),
            .8*innerTarget,{},options.inner==Inner::Identity,workspace,matvec,precondition,local);
        columns+=pass.columns;
        dual=Eigen::Map<const Vector>(answer.data(),n);
        residual=rhs-system*dual;
        ++result.applications;
        if (pass.stop==AMPS::GMRES::Stop::NonFinite || pass.columns==0) break;
      }
    }
    const double measured=residual.norm(), uncertainty=bins/(1.-bins)*
        (rhs.norm()+(system.cwiseAbs()*dual.cwiseAbs()).norm());
    ++result.applications;
    result.checks.push_back({innerTarget,measured+uncertainty,gain*(measured+uncertainty),columns});
    if (!(measured+uncertainty<=innerTarget)) {
      result.outcome=Outcome::InnerUnresolved;
      return result;
    }
    const Vector relaxed=relaxation*(w+a.transpose()*dual)+(1.-relaxation)*z;
    const Vector next=(relaxed+u).cwiseMax(lo).cwiseMin(hi);
    const Vector split=relaxed-next;
    progress=std::max(split.norm(),(next-z).norm());
    u+=split;
    z=next;
    if (k!=1 && k%8!=0 && k!=options.outerCap) continue;
    const Vector physical=b-a*z;
    const double size=physical.norm();
    if (size+enclosure<result.residualUpper) {
      result.residualUpper=size+enclosure;
      result.displacement=z.cwiseQuotient(tangent.sqrtCharge);
    }
    if (result.residualUpper<.70*lowTarget ||
        (k==options.outerCap && result.residualUpper<lowTarget)) {
      result.outcome=Outcome::Feasible;
      return result;
    }
    if (size>0.) {
      const Vector v=physical/size, g=a.transpose()*v;
      // v separates the request from every feasible tangent image.
      // Each box component independently maximizes its contribution.
      const double bound=v.dot(b)-(lo.cwiseProduct(g)).cwiseMax(hi.cwiseProduct(g)).sum()-enclosure;
      result.residualLower=std::max(result.residualLower,bound);
      if (result.residualLower>highTarget) {
        result.outcome=Outcome::BoxExcluded;
        return result;
      }
    }
  }
  return result;
}
} // namespace PIC::FieldSolver::Electromagnetic::ECSIM::GaussAMRFit
