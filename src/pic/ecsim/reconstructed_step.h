#pragma once

#include "whole_edge_slab_space.h"
#include "compatible_field_krylov.h"
#include "compatible_field_gather.h"
#include "particle_units.h"
#include <unordered_map>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::WholeEdge {
namespace C=LinkedCochainAMR;
namespace V=C::LinkedVacuum;
namespace P=LinkedCochainParticleWork;
namespace Particle=PIC::ParticleBuffer;
using C::Values;
using C::Require;
using P::Vector;

// Full-orbit ECSIM in Gaussian normalized units (c=1), on a fixed periodic
// Cartesian mesh. At X^(n+1/2), keep H_p (electric shape) and B_p^n fixed
// during GMRES. This makes the midpoint current affine in E_mid even when
// the underlying PIC trajectory is nonlinear. Each physical particle enters
// one owner's scatter; the MPI sum publishes the resulting global dual row.
// The state is three-dimensional even when a planar field initializes it.
class ReconstructedStep {
  using Space=SlabSpace;
  static constexpr double fourPi=12.56637061435917295385;
  Space space;
  // x knots carry physical coordinates. Transverse tensor lines start at
  // zero internally; translate physical y,z before forming periodic keys.
  Vector origin;
  Space::Stencil stencil(int i,Vector x) const {
    x[1]-=origin[1];
    x[2]-=origin[2];
    return space.stencil(i,x);
  }
  struct Deposit {
    Space::Stencil shape;
    Vector oldB,t,v;
    double charge,halfChargeMass;
  };
  std::vector<Deposit> particles;
  std::unordered_map<long,std::size_t> ids;
  Values e,b,guide,mid,virtualE,virtualMid,virtualB,diagonal;
  double energy(const Values& field,const Values& magnetic) const {
    const auto db=C::Diff(magnetic,guide);
    return (C::Dot(field,space.metric(1,field))+C::Dot(db,space.metric(2,db)))/(2*fourPi);
  }
  Values current(const Values* trial) const {
    const auto v=trial?space.transfer(1,*trial):Values{};
    Values dual(space.virtualSize());
    for(const auto& p:particles) {
      Vector source=p.v;
      if(trial) {
        space.sample<false>(1,p.shape,v.data(),nullptr,source.data());
        for(double& a:source) a*=p.halfChargeMass;
      }
      auto response=P::Rotate(source,p.t);
      for(double& a:response) a*=p.charge;
      space.sample<true>(1,p.shape,nullptr,dual.data(),response.data());
    }
    auto j=space.transfer(1,dual,true);
    V::OwnerMass::Sum(j);
    return j;
  }
public:
  double relative=0.,absolute=0.,rhsNorm=0.,localKinetic=0.,residualWork=0.,work=0.,before=0.,after=0.,guessResidual=0.;
  int iterations=0,restarts=0;
  std::size_t localCount() const {return particles.size();}
  ReconstructedStep(const Values& knots,int coarseY,int coarseZ,double h,bool mixed,const Values& E0,const Values& B0,const Values& guide0,Vector meshOrigin={}):
      space(knots,coarseY,coarseZ,h,mixed),origin(meshOrigin),e(space.lift(1,E0)),b(space.lift(2,B0)),guide(space.lift(2,guide0)) {
    diagonal=space.electricDiagonal();
    virtualE=space.transfer(1,e);
    virtualB=space.transfer(2,b);
    after=energy(e,b);
  }
  // Check the eliminated DC guide with the *full* 3-D metric. A bad
  // transverse trace must not be hidden by the plane predictor's check.
  double guideAdjointNorm() const {return LinkedCochainCrossing::Norm(space.ampere(guide));}
  double guideNorm() const {return LinkedCochainCrossing::Norm(guide);}
  int size(int degree) const {return space.size(degree);}
  std::array<long double,4> flux() const {return space.flux(b);}
  Vector field(int degree,int cell,const Vector& x,bool midpoint=false) const {
    auto shape=stencil(cell,x);
    Vector result{};
    space.sample<false>(degree,shape,(degree==2?virtualB:midpoint?virtualMid:virtualE).data(),nullptr,result.data());
    return result;
  }
  template<class Cells>
  void solve(const std::vector<int>& cellLine,const Cells& owned,const Values& guess,double dt,double tolerance,int budget) {
    particles.clear(); ids.clear(); localKinetic=0.;
    const double half=.5*dt;
    for(const auto& cell:owned) for(long p=cell.leaf->block->FirstCellParticleTable[cell.bin];p!=-1;p=Particle::GetNext(p)) {
      const int spec=Particle::GetI(p);
      const auto units=Units::ParticleChargeMass(spec);
      const double weight=PIC::ParticleWeightTimeStep::GlobalParticleWeight[spec]*
          Particle::GetIndividualStatWeightCorrection(Particle::GetParticleDataPointer(p));
      Vector x{}; Particle::GetX(x.data(),p);
      Require(ids.emplace(p,particles.size()).second,"reconstructed 3D: duplicate particle");
      auto& s=particles.emplace_back();
      s.shape=stencil(cellLine[cell.id],x);
      Particle::GetV(s.v.data(),p);
      localKinetic+=.5*weight*units.mCode*P::Inner(s.v,s.v);
      s.halfChargeMass=half*units.qCode/units.mCode;
      s.charge=weight*units.qCode;
      space.sample<false>(2,s.shape,virtualB.data(),nullptr,s.oldB.data());
      for(int d=0;d<3;++d) s.t[d]=s.halfChargeMass*s.oldB[d];
    }
    const auto j0=current(nullptr);
    // Schur complement at the *stored* particle position. Carry old
    // magnetic flux into the rotation; the Lorentz magnetic term has
    // zero work. The dual current has physical units of H^T q w v.
    const auto rhs=V::Axpy(V::Axpy(space.metric(1,e),half,space.ampere(C::Diff(b,guide))),-fourPi*half,j0);
    auto apply=[&](const Values& x) {
      return V::Axpy(V::Axpy(space.metric(1,x),half*half,space.ampere(space.curl(x))),fourPi*half,current(&x));
    };
    const auto initial=guess.empty()?e:space.lift(1,guess);
    rhsNorm=LinkedCochainCrossing::Norm(rhs);
    auto residual=[&](const Values& x){return C::Diff(rhs,apply(x));};
    const auto first=residual(initial);
    const double err=LinkedCochainCrossing::Norm(first);
    guessResidual=rhsNorm ? err/rhsNorm : err;
    // If transverse modes matter, GMRES is allowed to vary every
    // independent 3-D circulation. Only the true full residual stops it.
    auto solved=guessResidual<=tolerance ?
      LinkedCochainCrossing::KrylovResult{initial,guessResidual,0,0} :
      LinkedCochainCrossing::Solve(apply,rhs,initial,60,budget,
        tolerance,residual,[&](Values r){
          for(std::size_t i=0;i<r.size();++i) r[i]/=diagonal[i];
          return r;
        });
    iterations=solved.iterations; restarts=solved.restarts; relative=solved.residual;
    mid=std::move(solved.midpoint);
    const auto r=iterations?residual(mid):first;
    absolute=LinkedCochainCrossing::Norm(r);
    residualWork=-2*C::Dot(mid,r)/fourPi;
    work=dt*C::Dot(mid,V::Axpy(j0,1.,current(&mid)));
    before=after;
    e=V::Axpy(C::Diff(mid,e),1.,mid);
    b=V::Axpy(b,-dt,space.curl(mid));
    after=energy(e,b);
    virtualMid=space.transfer(1,mid);
    virtualE=space.transfer(1,e);
    virtualB=space.transfer(2,b);
  }
  // Uniform-torus diagnostics read the independent physical integrals, in
  // positive Cartesian orientation, indexed by component then x,y,z.
  const Values& electricIntegrals() const {return e;}
  const Values& magneticFluxes() const {return b;}
  const Values& guideFluxes() const {return guide;}
  double magneticWaveEnergy() const {return energy(Values(e.size(),0.),b);}
  double energyWithScaledPerturbation(double factor) const {
    auto perturbation=C::Diff(b,guide);
    for(double& u:perturbation) u*=factor;
    return (C::Dot(e,space.metric(1,e))+C::Dot(perturbation,space.metric(2,perturbation)))/(2*fourPi);
  }
  void push(long p,double* electric,double* magnetic) const {
    const auto it=ids.find(p);
    Require(it!=ids.end(),"reconstructed 3D: pushed marker missing from deposition");
    const auto& s=particles[it->second];
    space.sample<false>(1,s.shape,virtualMid.data(),nullptr,electric);
    std::copy(s.oldB.begin(),s.oldB.end(),magnetic);
  }
};
} // namespace PIC::FieldSolver::Electromagnetic::ECSIM::WholeEdge
