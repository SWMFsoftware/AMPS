#include "sep_sheath_inventory.h"
#include "sep_corona_swcme/piston_solver.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>

namespace {
namespace R=SEP::ReducedShock;
namespace C=SEP::CoronaSwcme;

void Require(bool good,const char* what) {
  if(!good)throw std::runtime_error(what);
}

template<class T>
T Checked(SEP::Core::Result<T>&& candidate) {
  if(!candidate.ok())throw std::runtime_error(candidate.status.message);
  return std::move(candidate.value);
}

// Manufacture the local state exported by an already admitted shock. This
// checks the audit's area and frame factors and leaves the MHD solve outside
// this synthetic test. Deliberately use an oblique field and moving upstream.
R::FrontSample SweepSample(const R::SheathTubeIdentity& tube,double time,
    double shockSpeed,double upstreamSpeed,double density,R::Position field) {
  R::FrontSample f;
  f.eventIdentity=f.upstream.eventIdentity=tube.event;
  f.epochS=f.upstream.epochS=time;
  f.acceptedShock=f.upstreamValid=f.downstreamValid=true;
  f.outwardNormal={1,0,0};
  f.normalSpeedMPerS=shockSpeed;
  f.upstream.velocityMPerS={upstreamSpeed,0,0};
  f.upstream.massDensityKgM3=density;
  f.upstream.magneticFieldT=field;
  return f;
}

void TestObliqueAndRefusals() {
  // Reference mass in kg/Wb is 10 initially, plus (8*2/4)*4 swept,
  // minus 2 through the moving cut. Direct volume integration on the
  // two positive arclength intervals is 4*(15/5)+8*(3/2)=24.
  constexpr double tolerance=1e-12;
  const R::SheathTubeIdentity tube{"manufactured-oblique","flux-label-42",5};
  const auto f=SweepSample(tube,5,3,1,8,{4,-3,0});
  const R::SheathMassAnchor anchor{tube,"independent-initial-control",3,10};
  const R::SheathSweep sweep{tube,"midpoint-in-supported-slab",3,7,{{f,4,1}}};
  const R::SheathMassBoundary loss{tube,"independent-moving-cut",3,7,2};
  const R::SheathMassProfile cells{tube,"independent-inventory-control",7,4,16,
      {{4,8,15,5},{8,16,3,2}}};
  const auto audit=[&](const auto& initial,const auto& inflow,
                      const auto& boundary,const auto& profile) {
    return R::AuditSheathMass(initial,inflow,boundary,profile,0.75,tolerance);
  };
  const auto fitted=Checked(audit(anchor,sweep,loss,cells));
  Require(fitted.withinTolerance&&std::abs(fitted.volumeKgPerWb-24)<tolerance&&
          std::abs(fitted.sweptKgPerWb-16)<tolerance&&
          std::abs(fitted.minimumMeasuredNormalCosine-0.8)<tolerance,
          "oblique source or volume integral disagrees with its analytic value");

  auto altered=cells;
  altered.cells.back().massDensityKgM3*=1.5;
  const auto wrongMass=Checked(audit(anchor,sweep,loss,altered));
  Require(!wrongMass.withinTolerance&&std::abs(wrongMass.residualKgPerWb-6)<tolerance,
          "wrong density was hidden by the mass comparison");
  auto reversed=loss;
  reversed.outwardKgPerWb=-2;
  Require(!Checked(audit(anchor,sweep,reversed,cells)).withinTolerance,
          "reversing transport at the moving cut passed");

  // Face continuity, complete timing support and the identity of every
  // operand are part of the ledger. A missing operand cannot become a
  // numerical zero or a partially measured mass.
  auto gap=cells;
  gap.cells.back().leftArcM+=0.1;
  auto overlap=cells;
  overlap.cells.back().leftArcM-=0.1;
  auto foreign=cells;
  foreign.tube.label="another-flux-label";
  auto noInitial=anchor;
  noInitial.massKgPerWb.reset();
  auto noLoss=loss;
  noLoss.outwardKgPerWb.reset();
  auto partial=sweep;
  partial.points.front().weightS=3;
  auto stale=sweep;
  stale.points.front().shock.upstream.generation=1;
  auto folds=sweep;
  folds.points.front().connectedFastCuts=2;
  auto tangent=sweep;
  tangent.points.front().shock.upstream.magneticFieldT={0,5,0};
  Require(!audit(anchor,sweep,loss,gap).ok()&&!audit(anchor,sweep,loss,overlap).ok()&&
          !audit(anchor,sweep,loss,foreign).ok()&&!audit(noInitial,sweep,loss,cells).ok()&&
          !audit(anchor,sweep,noLoss,cells).ok()&&!audit(anchor,partial,loss,cells).ok()&&
          !audit(anchor,stale,loss,cells).ok()&&!audit(anchor,folds,loss,cells).ok()&&
          !audit(anchor,tangent,loss,cells).ok(),
          "missing coverage, grazing geometry or incompatible tube was admitted");
  std::cout<<"[BDAY-SHEATH01] PASS mass_kg_per_Wb="<<fitted.volumeKgPerWb
           <<" swept_kg_per_Wb="<<fitted.sweptKgPerWb
           <<" normalized_residual="<<fitted.relativeResidual
           <<" planted_density_residual_kg_per_Wb="<<wrongMass.residualKgPerWb<<'\n';
}

std::array<double,3> RunPiston(int cells) {
  constexpr double gamma=5.0/3.0,pistonSpeed=0.5,end=0.9,field=1e-4;
  // The weak field is parallel to the planar shock normal. Ideal planar
  // induction keeps it uniform and its magnetic pressure cancels across
  // the shock. The gas-piston analytic relation is then independent of the
  // numerical magnetic code. The solver sees only the piston boundary.
  C::PlanarPistonInput in;
  in.startS=0;in.endS=end;in.leftPositionM=0;in.columnLengthM=3;in.areaM2=1.5;
  in.initialDensityKgM3=1;in.initialPressurePa=1/gamma;in.initialRadialMagneticFieldT=field;
  in.gammaAdiabatic=gamma;in.cells=cells;in.cfl=0.25;
  in.quadraticViscosity=2;in.linearViscosity=0;
  in.linearViscosityActivation=1e-3;in.shockThreshold=0.02;
  auto model=Checked(C::PlanarPistonSolver::Create(in,[](double t) {
    return SEP::Core::Result<SEP::CoronalCME::KinematicValue>::Success({pistonSpeed*t,pistonSpeed,0});
  }));
  const auto step=model->AdvanceTo(end);
  if(!step.ok())throw std::runtime_error(step.message);
  const auto computed=Checked(model->DetectShock());
  const auto state=Checked(model->Cells());
  const auto x=model->NodePositionsM();
  Require(computed.present&&computed.statesAvailable&&x.size()==state.size()+1&&
          std::abs(x.front()-pistonSpeed*end)<1e-13&&
          std::abs(model->NodeVelocitiesMPerS().front()-pistonSpeed)<1e-13,
          "piston shock, contact or material mesh was not resolved");

  const double midpoint=(gamma+1)*pistonSpeed/4;
  const double exactShockSpeed=midpoint+std::sqrt(1+midpoint*midpoint);
  const R::SheathTubeIdentity tube{"planar-piston-verification","aligned-tube",in.areaM2*field};
  const auto f=SweepSample(tube,end/2,exactShockSpeed,0,in.initialDensityKgM3,{field,0,0});
  const R::SheathMassAnchor anchor{tube,"initially-coincident-contact-and-shock",0,0};
  const R::SheathSweep sweep{tube,"analytic-planar-piston",0,end,{{f,end,1}}};
  const R::SheathMassBoundary loss{tube,"impermeable-piston",0,end,0};
  R::SheathMassProfile profile{tube,"evolved-Lagrangian-piston-cells",end,
      x.front(),computed.radiusM,{}};
  long double totalMass=0;
  for(std::size_t cell=0;cell<state.size();++cell) {
    const auto& q=state[cell];
    totalMass+=q.massKg;
    if(x[cell]<computed.radiusM) {
      // Integrate the solver's cell-average density, clipping only the
      // terminal cell at the *detected* shock. Analytic shock speed is
      // reserved for the independent swept inventory.
      profile.cells.push_back({x[cell],std::min(x[cell+1],computed.radiusM),
          q.densityKgM3,std::hypot(q.radialMagneticFieldT,q.transverseMagneticFieldT,
                                 q.transverseMagneticField2T)});
    }
  }
  const double columnMass=in.areaM2*in.columnLengthM*in.initialDensityKgM3;
  Require(std::abs(totalMass-columnMass)<=1e-12*columnMass,
          "full piston column lost material");
  const auto receipt=Checked(R::AuditSheathMass(anchor,sweep,loss,profile,0.99,0.01));
  const double positionError=std::abs(computed.radiusM/(end*exactShockSpeed)-1);
  return {receipt.relativeResidual,positionError,computed.radiusM-x.front()};
}

void TestPiston() {
  const auto coarse=RunPiston(300),medium=RunPiston(600),fine=RunPiston(1200);
  // The finest 1% check resolves the independent manufactured inventory.
  // Radius convergence guards a false match caused by the contact or an
  // arbitrary integration limit. Retain all levels' measured mass errors.
  std::cout<<"[BDAY-SHEATH02-METRICS] normalized_mass_residuals="
           <<coarse[0]<<','<<medium[0]<<','<<fine[0]
           <<" shock_position_errors="<<coarse[1]<<','<<medium[1]<<','<<fine[1]
           <<" finest_standoff_m="<<fine[2]<<'\n';
  Require(fine[0]<0.01&&fine[1]<0.01&&fine[1]<medium[1]&&medium[1]<coarse[1],
          "piston inventory or converged shock misses the one-percent control");
  std::cout<<"[BDAY-SHEATH02] PASS planar_piston_finest_mass_relative_residual="<<fine[0]<<'\n';
}
}  // namespace

int main() {
  try {
    std::cout<<std::setprecision(17);
    TestObliqueAndRefusals();
    TestPiston();
    return 0;
  } catch(const std::exception& error) {
    std::cerr<<"Sheath inventory verification FAIL "<<error.what()<<'\n';
    return 1;
  }
}
