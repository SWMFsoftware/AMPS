#pragma once

#include "compatible_field_gather.h"
#include "compatible_field_krylov.h"
#include <stdexcept>

// Electrostatic and impressed-current building blocks for the compatible
// edge/face control on an AMPS hierarchy. Edge values are oriented integrals
// of E; face values are oriented fluxes of B. Scalar values are potentials
// at the independent Q2 nodes. Charge and current below are dual vectors:
// no cell-volume or inverse electric mass belongs in their scatter.
namespace LinkedCochainAMR::CompatibleElectrostatics {
namespace Vacuum=LinkedVacuum;
namespace Krylov=LinkedCochainCrossing;
namespace Particle=LinkedCochainParticleWork;
using Particle::Vector;
inline constexpr double fourPi=12.566370614359172953850573533118;
inline constexpr double solveTarget=4.5e-14;

struct Box {
  Index lo,hi;

  bool Prescribed(const Entity& key) const {
    // A wall fixes the scalar potential and the tangential electric line
    // integrals. A normal edge starting on a wall remains free. Test every
    // incident wall so the edge and corner constraints are included once.
    for (int d=0;d<3;++d)
      if (!(key.axes&(1u<<d)) && (key.lower[d]==lo[d] || key.lower[d]==hi[d]))
        return true;
    return false;
  }
};

inline void ScatterCharge(const Complex& mesh,std::size_t leaf,const Vector& x,
                          double charge,Values& dual) {
  // The coefficient of a scalar master `a` is Q w_a(x). Evaluate
  // Q2 on this physical leaf, then scatter through the transpose of
  // its hanging-node trace. A contact and the terminal mobile
  // endpoint use the same physical point and scalar tests.
  const auto& cell=mesh.leaves.at(leaf);
  const double h=cell.width*mesh.physicalTick;
  std::array<std::array<double,3>,3> nodal;
  for (int d=0;d<3;++d) {
    const double t=(x[d]-cell.lower[d]*mesh.physicalTick)/h;
    if (!(t>=0. && t<=1.))
      throw std::invalid_argument("scalar charge is outside its integration leaf");
    nodal[d]=Nodal(t);
  }
  for (std::size_t i=0;i<cell.keys[0].size();++i) {
    const auto a=LocalBasisIndex(cell,cell.keys[0][i]);
    const double value=charge*nodal[0][a[0]]*nodal[1][a[1]]*nodal[2][a[2]];
    for (const auto& [master,p]:mesh.local[0][leaf][i]) dual.at(master)+=p*value;
  }
}

inline void ScatterPathImpulse(const Complex& mesh,std::size_t leaf,
                               const Vector& a,const Vector& b,
                               double charge,Values& impulse) {
  // The caller splits the physical trajectory at each leaf crossing
  // and stops it at the actual contact. Integrate Q H(x)^T dx in edge
  // dual coordinates. Along a straight leg the edge shape has one
  // linear and two quadratic factors, so three-point Gauss integrates
  // its degree-five polynomial exactly in exact arithmetic. This
  // establishes G^T I = q(b)-q(a), because the gather of G phi is the
  // gradient of the interpolated scalar potential. An imposed path
  // supplies known current, not the unknown-dependent mover response.
  const auto& cell=mesh.leaves.at(leaf);
  Vector dx{};
  for (int d=0;d<3;++d) {
    const double lo=cell.lower[d]*mesh.physicalTick;
    const double hi=(cell.lower[d]+cell.width)*mesh.physicalTick;
    if (!(a[d]>=lo && a[d]<=hi && b[d]>=lo && b[d]<=hi))
      throw std::invalid_argument("path impulse must stay in one integration leaf");
    dx[d]=b[d]-a[d];
  }
  const double offset=std::sqrt(3./5.)/2;
  const std::array<double,3> nodes{.5-offset,.5,.5+offset};
  constexpr std::array<double,3> weights{5./18.,4./9.,5./18.};
  for (unsigned i=0;i<3;++i) {
    Vector x{};
    for (int d=0;d<3;++d) x[d]=a[d]+nodes[i]*dx[d];
    const auto basis=Particle::VectorBasis(mesh,leaf,1,x,false);
    Particle::Scatter(basis,mesh.local[1][leaf],dx,charge*weights[i],impulse);
  }
}

inline Values Select(const Values& full,const std::vector<int>& indices) {
  Values result;
  result.reserve(indices.size());
  for (int i:indices) result.push_back(full[i]);
  return result;
}

inline Values Insert(Values full,const Values& free,const std::vector<int>& indices) {
  for (std::size_t i=0;i<indices.size();++i) full[indices[i]]=free[i];
  return full;
}

struct InitialField {
  Values electric,potential;
  double residual;
};

class Cavity {
public:
  const Vacuum::Operator field;
  const Complex& mesh;
  std::vector<int> freeScalar,freeElectric;
  std::vector<bool> wallScalar,wallElectric;

  Cavity(const Complex& geometry,const Box& box)
      :field(geometry),mesh(geometry),
       wallScalar(mesh.degrees[0].keys.size()),wallElectric(mesh.degrees[1].keys.size()) {
    for (std::size_t i=0;i<wallScalar.size();++i) {
      wallScalar[i]=box.Prescribed(mesh.degrees[0].keys[i]);
      if (!wallScalar[i]) freeScalar.push_back(i);
    }
    for (std::size_t i=0;i<wallElectric.size();++i) {
      wallElectric[i]=box.Prescribed(mesh.degrees[1].keys[i]);
      if (!wallElectric[i]) freeElectric.push_back(i);
    }
    // For the grounded/Dirichlet box, variations in free potential
    // must contribute zero to prescribed electric rows (G_Df = 0).
    // Check both scalar column sets by using the full incidence product
    // C G, not a product restricted to the homogeneous free subspace.
    // The dyadic traces in this control make these exact zero tests.
    if (mesh.Square(0)!=0. || mesh.Diagram(0)!=0. || mesh.Diagram(1)!=0.)
      throw std::invalid_argument("cavity gradient/curl does not commute with all trace columns");
    for (std::size_t i=0;i<wallElectric.size();++i) if (wallElectric[i])
      for (const auto& [j,v]:mesh.global[0][i])
        if (v!=0. && !wallScalar[j])
          throw std::invalid_argument("free scalar column changes a prescribed electric edge");
  }

  InitialField Initialize(const Values& charge,const Values& wallPotential) const {
    // The prescribed scalar trace extends by zero to the free DOFs.
    // Solve the free part of G^T D G phi = 4 pi q, where D is the
    // actual owner-assembled edge mass, then form E = -G phi.
    // The wall contribution G_f^T D G_D phi_D is moved to the RHS
    // exactly once. Dirichlet trace fixes the constant-potential gauge.
    if (charge.size()!=wallScalar.size() || wallPotential.size()!=wallScalar.size())
      throw std::invalid_argument("wrong scalar charge or wall vector length");
    Values potential(wallScalar.size()),rhs(charge);
    for (std::size_t i=0;i<potential.size();++i) {
      if (!std::isfinite(charge[i]) || !std::isfinite(wallPotential[i]))
        throw std::invalid_argument("nonfinite scalar charge or wall trace");
      if (wallScalar[i]) potential[i]=wallPotential[i];
      rhs[i]*=fourPi;
    }
    const auto scalarAction=[&](const Values& full) {
      return mesh.Transpose(0,field.electric.Apply(mesh.Apply(0,full)));
    };
    const auto apply=[&](const Values& free) {
      return Select(scalarAction(Insert(Values(potential.size()),free,freeScalar)),freeScalar);
    };
    rhs=Select(Diff(std::move(rhs),scalarAction(potential)),freeScalar);
    // A diagonal formed from diag(D) preconditions the *scalar* solve;
    // it is not a replacement for the full mass in the physical rows.
    Values diagonal(potential.size());
    for (std::size_t i=0;i<mesh.global[0].size();++i)
      for (const auto& [j,v]:mesh.global[0][i])
        diagonal[j]+=field.electric.diagonal[i]*v*v;
    auto result=Krylov::Solve(apply,rhs,Values(rhs.size()),Select(diagonal,freeScalar),60,1200,solveTarget);
    potential=Insert(std::move(potential),result.midpoint,freeScalar);
    auto electric=mesh.Apply(0,potential);
    for (double& e:electric) e=-e;
    return {std::move(electric),std::move(potential),result.residual};
  }

  Values WeakCharge(const Values& electric) const {
    // Free scalar tests have zero wall trace. Gauss in Gaussian units
    // is -G_f^T D E = 4 pi q_f, including any electric wall lift in E.
    auto result=mesh.Transpose(0,field.electric.Apply(electric));
    for (double& q:result) q/=-fourPi;
    return result;
  }

  double Advance(Values& electric,Values& magnetic,const Values& impulse,double dt) const {
    // c=1 NORM Maxwell midpoint reference with an imposed integrated
    // edge current I. Eliminate B_mid=B_old-dt C E_mid/2 in Ampere:
    //   (D + (dt/2)^2 C^T V C) E_mid
    //         = D E_old + dt C^T V B_old/2 - 2 pi I.
    // Solve only free rows. E on a Dirichlet edge is fixed throughout
    // the step; its equation is a wall reaction, not a free residual.
    if (!(dt>0 && std::isfinite(dt)) || impulse.size()!=wallElectric.size() ||
        electric.size()!=wallElectric.size() || magnetic.size()!=mesh.global[1].size())
      throw std::invalid_argument("invalid compatible midpoint state");
    const double half=dt/2;
    Values wall(electric.size());
    for (std::size_t i=0;i<wall.size();++i) if (wallElectric[i]) wall[i]=electric[i];
    const auto rhs=Vacuum::Axpy(Vacuum::Axpy(field.electric.Apply(electric),half,
        mesh.Transpose(1,field.magnetic.Apply(magnetic))),-fourPi/2,impulse);
    const auto apply=[&](const Values& free) {
      return Select(field.Schur(Insert(Values(electric.size()),free,freeElectric),half),freeElectric);
    };
    auto result=Krylov::Solve(apply,Select(Diff(rhs,field.Schur(wall,half)),freeElectric),
        Select(electric,freeElectric),Select(field.electric.diagonal,freeElectric),60,1200,solveTarget);
    const Values midpoint=Insert(std::move(wall),result.midpoint,freeElectric);
    for (std::size_t i=0;i<electric.size();++i)
      electric[i]=wallElectric[i] ? midpoint[i] : 2*midpoint[i]-electric[i];
    magnetic=Vacuum::Axpy(std::move(magnetic),-dt,mesh.Apply(1,midpoint));
    return result.residual;
  }
};
} // namespace LinkedCochainAMR::CompatibleElectrostatics
