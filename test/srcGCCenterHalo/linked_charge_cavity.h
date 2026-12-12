// Included by the bounded centre-halo driver. This control deliberately
// uses the existing compatible edge/face complex, whose scalar potential,
// edge work and face flux are directly related by incidence. It exercises
// the initializer and an imposed contact history on real MPI-owned AMPS
// leaves. It is separate from the composite-nodal charged-sphere decision
// and it has no self-consistent particle response.
#include "ecsim/compatible_electrostatics.h"

namespace LinkedChargeCavity {
namespace C=LinkedCochainAMR;
namespace Q=C::CompatibleElectrostatics;
using C::Complex;
using C::Values;
using Q::Vector;

double Potential(const Vector& x) {
  // This continuum polynomial has constant Laplacian 12/512.
  // Its gradient and the Dirichlet scalar trace are representable by
  // the quadratic scalar / linear-integrated-edge complex on both levels.
  return 1. + x[0]/4 + x[1]/8 - x[2]/16 +
      (x[0]*x[0]+2*x[1]*x[1]+3*x[2]*x[2])/512;
}

Vector Position(const C::Index& index,double tick) {
  return {index[0]*tick,index[1]*tick,index[2]*tick};
}

std::size_t InteriorLeaf(const Complex& mesh,const Vector& point) {
  for (std::size_t i=0;i<mesh.leaves.size();++i) {
    const auto& leaf=mesh.leaves[i];
    bool contains=true;
    for (int d=0;d<3;++d) {
      const double lo=leaf.lower[d]*mesh.physicalTick;
      const double hi=(leaf.lower[d]+leaf.width)*mesh.physicalTick;
      contains=contains && point[d]>=lo && point[d]<hi;
    }
    if (contains) return i;
  }
  C::Require(false,"charge cavity sample is outside the physical leaf cover");
  return 0;
}

Values ManufacturedLoad(const Complex& mesh) {
  // -Laplacian(phi) = 4 pi rho. Integrate the constant rho against each
  // scalar tensor basis. The three Lagrange weights integrate to
  // h*(1,4,1)/6 on each axis. Restrictions do not change the physical
  // integration volume; transpose scatter shares every owned contribution.
  constexpr double rho=-12./(512*Q::fourPi);
  constexpr double weight[]{1./6,4./6,1./6};
  Values load(mesh.degrees[0].keys.size());
  for (std::size_t l=0;l<mesh.leaves.size();++l) {
    const auto& leaf=mesh.leaves[l];
    if (leaf.owner!=PIC::ThisThread) continue;
    const double h=leaf.width*mesh.physicalTick;
    for (std::size_t i=0;i<leaf.keys[0].size();++i) {
      const auto a=C::LocalBasisIndex(leaf,leaf.keys[0][i]);
      const double value=rho*h*h*h*weight[a[0]]*weight[a[1]]*weight[a[2]];
      for (const auto& [master,p]:mesh.local[0][l][i]) load[master]+=p*value;
    }
  }
  C::LinkedVacuum::OwnerMass::Sum(load);
  return load;
}

Values ExactElectric(const Complex& mesh) {
  // Evaluate the continuum line integral directly at geometric endpoints.
  // In particular this reference does not call the candidate's G or solve.
  Values field;
  for (const auto& edge:mesh.degrees[1].keys) {
    auto upper=edge.lower;
    for (int d=0;d<3;++d) if (edge.axes&(1u<<d)) upper[d]+=edge.step;
    field.push_back(Potential(Position(edge.lower,mesh.physicalTick))-
                    Potential(Position(upper,mesh.physicalTick)));
  }
  return field;
}

double EnergyNormSquared(const Q::Cavity& cavity,const Values& e,const Values& b) {
  return C::Dot(e,cavity.field.electric.Apply(e)) + C::Dot(b,cavity.field.magnetic.Apply(b));
}

void Static(const Q::Cavity& cavity) {
  const auto& mesh=cavity.mesh;
  const Values exact=ExactElectric(mesh);
  const auto load=ManufacturedLoad(mesh);
  Values wall(load.size());
  for (std::size_t i=0;i<wall.size();++i)
    if (cavity.wallScalar[i]) wall[i]=Potential(Position(mesh.degrees[0].keys[i].lower,mesh.physicalTick));
  const auto initial=cavity.Initialize(load,wall);
  const double scale=C::Max(exact);
  const double fieldError=C::Max(C::Diff(initial.electric,exact))/scale;
  // These compact manufactured checks use the existing cochain history
  // tolerance and deterministic charge-ledger budget. Neither is a
  // physical acceptance allowance for a surface field.
  C::Require(fieldError<=C::LinkedVacuum::historyTolerance,"charge cavity: initialized electric field misses analytic edge integrals");
  double traceError=0.;
  const auto omitted=cavity.Initialize(Values(load.size()),wall);
  for (std::size_t i=0;i<exact.size();++i) if (cavity.wallElectric[i]) {
    traceError=std::max(traceError,std::abs(initial.electric[i]-exact[i]));
    C::Require(initial.electric[i]==omitted.electric[i],"charge cavity: changing source changed the Dirichlet trace");
  }
  const double fault=C::Max(C::Diff(omitted.electric,exact))/scale;
  C::Require(fault>10*C::LinkedVacuum::historyTolerance,"charge cavity: unresolved omitted-source fault");
  Values e=initial.electric,b(mesh.global[1].size());
  const Values zeroImpulse(e.size());
  double history=0.;
  for (int i=0;i<8;++i) {
    cavity.Advance(e,b,zeroImpulse,1./8);
    history=std::max({history,C::Max(C::Diff(e,initial.electric))/scale,C::Max(b)/scale});
  }
  C::Require(history<=C::LinkedVacuum::historyTolerance,"charge cavity: static initializer is not a midpoint fixed point");
  if (PIC::ThisThread==0)
    std::printf("CS_EDGE_STATIC error=%.17g trace=%.17g hold=%.17g omitted=%.17g residual=%.17g\n",
                fieldError,traceError,history,fault,initial.residual);
}

void Impact(const Q::Cavity& cavity,double sign) {
  const auto& mesh=cavity.mesh;
  const Vector start{3.75,1.375,1.5},interface{4.,1.40625,1.53125},hit{4.25,1.4375,1.5625};
  // The prescribed straight segment terminates on the left pole of a
  // sphere of radius one centred at hit + (1,0,0). It spends one leg on
  // each side of x=4. Relative to the motion, the subsequent charge is
  // stationary. This test supplies that event directly, so it does not
  // infer nonlinear contact time from the midpoint field.
  const auto first=InteriorLeaf(mesh,start);
  const auto second=InteriorLeaf(mesh,hit);
  const double q=sign/32.;
  Values before(mesh.degrees[0].keys.size()),after(before.size());
  Q::ScatterCharge(mesh,first,start,q,before);
  Q::ScatterCharge(mesh,second,hit,q,after);
  Values impulse(mesh.degrees[1].keys.size());
  Q::ScatterPathImpulse(mesh,first,start,interface,q,impulse);
  Q::ScatterPathImpulse(mesh,second,interface,hit,q,impulse);
  constexpr double chargeBudget=2e-12;
  const double continuity=C::Max(C::Diff(mesh.Transpose(0,impulse),C::Diff(after,before)))/std::abs(q);
  C::Require(continuity<=chargeBudget,"charge cavity: path impulse and endpoint charge disagree");

  const Values grounded(before.size()),nothing(impulse.size());
  const auto initial=cavity.Initialize(before,grounded);
  const auto equilibrium=cavity.Initialize(after,grounded);
  auto e=initial.electric;
  Values b(mesh.global[1].size());
  const double energyBefore=EnergyNormSquared(cavity,e,b)/(2*Q::fourPi);
  cavity.Advance(e,b,impulse,1./8);
  const auto midpoint=C::LinkedVacuum::Axpy(e,.5,C::Diff(initial.electric,e));
  const double energyAfter=EnergyNormSquared(cavity,e,b)/(2*Q::fourPi);
  const double workError=std::abs(energyAfter-energyBefore+C::Dot(midpoint,impulse))/energyBefore;
  C::Require(workError<=1e-10,"charge cavity: imposed current field-work gate failed");

  double held=0.,energyDrift=0.;
  const double wave=EnergyNormSquared(cavity,C::Diff(e,equilibrium.electric),b);
  C::Require(wave>0. && std::isfinite(wave),"charge cavity: unresolved transient");
  for (int i=0;i<=8;++i) {
    // At the first quiet step, and subsequently, G_f^T D annihilates
    // the oscillating electric part. Its projection can therefore be
    // computed by a Dirichlet solve with the stored weak charge as RHS.
    const auto measured=cavity.WeakCharge(e);
    held=std::max(held,C::Max(Q::Select(C::Diff(measured,after),cavity.freeScalar))/std::abs(q));
    const auto projection=cavity.Initialize(measured,grounded);
    const double staticError=C::Max(C::Diff(projection.electric,equilibrium.electric))/
        C::Max(equilibrium.electric);
    C::Require(staticError<=C::LinkedVacuum::historyTolerance,"charge cavity: held field misses equilibrium");
    energyDrift=std::max(energyDrift,std::abs(EnergyNormSquared(cavity,C::Diff(e,equilibrium.electric),b)/wave-1));
    if (i<8) cavity.Advance(e,b,nothing,1./8);
  }
  C::Require(held<=chargeBudget && energyDrift<=1e-10,"charge cavity: retained-charge or quiescent-work gate failed");
  // Fault the field source only; the independently specified terminal
  // charge stays fixed. A wrong or missing deposited current cannot
  // pass just because its own field solve is accurate.
  auto omitted=initial.electric;
  Values omittedB(b.size());
  cavity.Advance(omitted,omittedB,nothing,1./8);
  const double fault=C::Max(Q::Select(C::Diff(cavity.WeakCharge(omitted),after),cavity.freeScalar))/std::abs(q);
  C::Require(fault>10*chargeBudget,"charge cavity: discarded impulse escaped held-charge check");
  if (PIC::ThisThread==0)
    std::printf("CS_EDGE_IMPACT sign=%+.0f h0=%d h1=%d continuity=%.17g held=%.17g work=%.17g transient=%.17g drift=%.17g omitted=%.17g\n",
                sign,mesh.leaves[first].width,mesh.leaves[second].width,continuity,held,workError,wave,energyDrift,fault);
}

void Shell(const Q::Cavity& cavity,bool dipole) {
  const auto& mesh=cavity.mesh;
  constexpr Vector centre{2.,2.,2.};
  constexpr double radius=1.; // inside the fine patch of the mixed fixture
  constexpr Vector axis{0.,0.,1.};
  constexpr double pi=Q::fourPi/4;
  // With c = epsilon_r = 1 and radius one, set total monopole charge
  // to one, or use sigma = cos(theta)/(4 pi R^2) for a unit-normalized
  // dipole sheet. The latter has zero net charge and p_z = R/3.
  // Parameterize each hemisphere by mu = ±(1-s^2), 0 <= s <= 1.
  // Then dS = 2 R^2 s ds d(phi) and the transverse radius is
  // s sqrt(2-s^2). This resolves the polar caps without sampling a
  // square-root endpoint in the coordinate used for quadrature.
  // Use three-point Gauss in each s panel and uniform azimuth midpoints.
  // The finer quadrature keeps the same physical surface distribution.
  const auto integrate=[&](int n) {
    Values load(mesh.degrees[0].keys.size());
    Values moments(4);
    const double g=std::sqrt(3./5.)/2;
    const std::array<double,3> nodes{.5-g,.5,.5+g};
    constexpr std::array<double,3> weights{5./9,8./9,5./9};
    for (double sign:{-1.,1.}) for (int i=0;i<n;++i) for (int k=0;k<3;++k) {
      const double s=(i+nodes[k])/n,mu=sign*(1-s*s);
      const double rxy=s*std::sqrt(2-s*s);
      const double dq=s*weights[k]/(4.*n*n);
      for (int j=0;j<2*n;++j) {
        const double phi=(j+.5)*pi/n;
        const Vector radial{rxy*std::cos(phi),rxy*std::sin(phi),mu};
        Vector x{};
        for (int d=0;d<3;++d) x[d]=centre[d]+radius*radial[d];
        const auto leaf=InteriorLeaf(mesh,x);
        if (mesh.leaves[leaf].owner!=PIC::ThisThread) continue;
        const double q=(dipole ? mu : 1.)*dq;
        Q::ScatterCharge(mesh,leaf,x,q,load);
        moments[0]+=q;
        for (int d=0;d<3;++d) moments[1+d]+=q*radius*radial[d];
      }
    }
    C::LinkedVacuum::OwnerMass::Sum(load);
    C::LinkedVacuum::OwnerMass::Sum(moments);
    // The polar monopole weight is linear in s. The dipole z moment
    // has degree five in s, exactly within the rule. The equally spaced
    // azimuths cancel the transverse first moments in real arithmetic.
    const Values expected{dipole ? 0. : 1.,0.,0.,dipole ? radius/3 : 0.};
    double total=0.;
    for (double value:load) total+=value;
    C::Require(C::Max(C::Diff(moments,expected))<=2e-12 && std::abs(total-expected[0])<=2e-12,
               "charge shell: angular quadrature or folded charge disagrees with analytic moments");
    return load;
  };
  Values wall(mesh.degrees[0].keys.size());
  for (std::size_t i=0;i<wall.size();++i) if (cavity.wallScalar[i]) {
    auto x=Position(mesh.degrees[0].keys[i].lower,mesh.physicalTick);
    for (int d=0;d<3;++d) x[d]-=centre[d];
    const double r=std::sqrt(Q::Particle::Inner(x,x));
    wall[i]=dipole ? radius*x[2]/(3*r*r*r) : 1./r;
  }
  const auto low=integrate(96),high=integrate(192);
  const auto a=cavity.Initialize(low,wall),b=cavity.Initialize(high,wall);
  const double gauss=C::Max(Q::Select(C::Diff(cavity.WeakCharge(b.electric),high),cavity.freeScalar));
  C::Require(gauss<=2e-12 && C::Max(mesh.Apply(1,b.electric))<=2e-12,
             "charge shell: stationary discrete field failed Gauss or curl");

  // Compare the candidate field at fixed physical probes with the analytic
  // sphere field, evaluated independently of the scalar/edge basis.
  // These are reported numerical errors. The proposal still requires
  // frozen regional force budgets, more spacings and spatial quadrature
  // before a physical acceptance verdict can be assigned.
  double inside=0.,outside=0.,surfaceQuad=0.;
  for (double factor:{.5,1.5}) for (int d=0;d<3;++d) for (double sign:{-1.,1.}) {
    Vector normal{},x=centre,exact{};
    normal[d]=sign;
    const double r=factor*radius;
    x[d]+=sign*r;
    if (dipole) {
      const double nAxis=Q::Particle::Inner(normal,axis);
      for (int k=0;k<3;++k)
        exact[k]=factor<1. ? -axis[k]/(3*radius*radius) :
            radius*(3*normal[k]*nAxis-axis[k])/(3*r*r*r);
    } else if (factor>1.) exact[d]=sign/(r*r);
    const auto leaf=InteriorLeaf(mesh,x);
    const auto basis=Q::Particle::VectorBasis(mesh,leaf,1,x,false);
    const auto e=Q::Particle::Gather(basis,mesh.local[1][leaf],b.electric);
    const auto older=Q::Particle::Gather(basis,mesh.local[1][leaf],a.electric);
    const double scale=(dipole ? 1./3 : 1.)/(radius*radius);
    double& error=factor<1. ? inside : outside;
    for (int k=0;k<3;++k) {
      error=std::max(error,std::abs(e[k]-exact[k])/scale);
      surfaceQuad=std::max(surfaceQuad,std::abs(e[k]-older[k])/scale);
    }
  }
  if (PIC::ThisThread==0)
    std::printf("CS_EDGE_SHELL diagnostic=%s inside=%.17g outside=%.17g angular=%.17g gauss=%.17g\n",
                dipole ? "dipole" : "monopole",inside,outside,surfaceQuad,gauss);
}

void Run(bool mixed,bool shells) {
  const auto leaves=C::GetLeaves();
  C::Require(C::CoveredExactly(leaves,mixed),"charge cavity: physical cover differs from its reference");
  const Complex mesh(leaves);
  const Q::Cavity cavity(mesh,{{0,0,0},{4*side,4*side,4*side}});
  if (shells) {
    Shell(cavity,false);
    Shell(cavity,true);
    return;
  }
  Static(cavity);
  Impact(cavity,1.);
  Impact(cavity,-1.);
  if (PIC::ThisThread==0)
    std::printf("CS_EDGE_CAVITY PASS leaves=%zu free_scalar=%zu free_edges=%zu\n",
                leaves.size(),cavity.freeScalar.size(),cavity.freeElectric.size());
}
} // namespace LinkedChargeCavity
