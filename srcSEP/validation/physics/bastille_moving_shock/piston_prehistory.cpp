#include "sep_corona_swcme/piston_solver.h"
#include "sep_coronal_cme/constants.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <vector>

namespace {
namespace C=SEP::CoronaSwcme;
namespace G=SEP::CoronalCME;
namespace K=SEP::CoronalCME::Constants;
// Dimensionless ratio of artificial pressure to total physical pressure.
// Use the same threshold for the production diagnostic and the export.
constexpr double kZoneThreshold=0.02;

void Require(bool valid,const char* message) {
  if(!valid)throw std::runtime_error(message);
}
template<class T>
T Checked(SEP::Core::Result<T> result) {
  if(!result.ok())throw std::runtime_error(result.status.message);
  return std::move(result.value);
}

struct Input {
  int cells=0;
  double cadence=0,outerAtJoin=0,solidAngle=0,cfl=0;
  double radiusRef=0,rhoRef=0,pRef=0,fieldRef=0,wind=0,gamma=0;
  std::vector<G::HermiteKnot> contact;
  double Join() const { return contact[2].timeS; }
  double Scale(double r) const { const double x=radiusRef/r;return x*x; }
};

// Freeze the moving contact, ambient-maintaining sources and far material
// face for both histories. Changing the plasma initialization at the join
// must leave the forcing after that epoch identical.
std::unique_ptr<C::PlanarPistonSolver> Begin(const Input& x,double start) {
  C::PlanarPistonInput p;
  auto contact=[&x](double t) { return G::EvaluateCubicHermiteHistory(x.contact,t); };
  auto outer=[&x](double t) {
    return SEP::Core::Result<G::KinematicValue>::Success(
        {x.outerAtJoin+x.wind*(t-x.Join()),x.wind,0});
  };
  const auto pistonAtStart=Checked(contact(start));
  p.geometry=C::PistonTubeGeometry::RadialSpherical;
  p.startS=start;
  p.endS=x.contact.back().timeS;
  p.leftPositionM=pistonAtStart.value;
  p.columnLengthM=Checked(outer(start)).value-p.leftPositionM;
  p.solidAngleSr=x.solidAngle;
  p.initialDensityKgM3=x.rhoRef*x.Scale(p.leftPositionM);
  p.initialPressurePa=x.pRef*x.Scale(p.leftPositionM);
  p.initialRadialMagneticFieldT=x.fieldRef*x.Scale(p.leftPositionM);
  p.initialVelocityMPerS=x.wind;
  p.gammaAdiabatic=x.gamma;
  p.cells=x.cells;
  p.cfl=x.cfl;
  p.quadraticViscosity=2;
  p.linearViscosityActivation=1e-3;
  p.shockThreshold=kZoneThreshold;

  C::PistonInitialState initial;
  initial.nodeVelocityMPerS.assign(x.cells+1,x.wind);
  initial.nodeVelocityMPerS.front()=pistonAtStart.firstDerivative;
  initial.cellTransverseMagneticFieldT.assign(x.cells,0);
  for(int i=0;i<x.cells;++i) {
    // For dV=solidAngle*r^2 dr and rho proportional to r^-2 the
    // spherical cell mean is exact. Magnetic flux is initialized as
    // B_r*r^2 at the volume centroid used by the radial solver.
    const double left=p.leftPositionM+p.columnLengthM*i/x.cells;
    const double right=p.leftPositionM+p.columnLengthM*(i+1)/x.cells;
    const double sum=left*left+left*right+right*right;
    const double meanScale=3*x.radiusRef*x.radiusRef/sum;
    const double centroid=0.75*(left+right)*(left*left+right*right)/sum;
    initial.cellDensityKgM3.push_back(x.rhoRef*meanScale);
    initial.cellPressurePa.push_back(x.pRef*meanScale);
    initial.cellRadialMagneticFieldT.push_back(x.fieldRef*x.Scale(centroid));
  }

  auto source=[&x](double r,double) {
    // Balance pressure force and adiabatic cooling for the same isothermal
    // ambient used in the prior radial study. Apply these prescribed
    // Eulerian sources to both arms, including the disturbed material.
    // Their power remains explicit in the solver's cumulative ledger.
    return SEP::Core::Result<C::PistonVolumeSource>::Success(
        {-2*x.pRef/(x.rhoRef*r),2*x.pRef*x.Scale(r)*x.wind/r,{0,0}});
  };
  return Checked(C::PlanarPistonSolver::CreateInitialized(
      p,contact,std::move(initial),source,outer));
}

struct Inventory {
  long double mass=0,radialMomentum=0,thermal=0,kinetic=0,magnetic=0;
};

Inventory Sum(const std::vector<C::PlanarCellState>& cells,
              const std::vector<double>& faces,double outer,double omega) {
  Inventory result;
  for(std::size_t i=0;i<cells.size()&&faces[i]<outer;++i) {
    // The cut may bisect a cell. Use the exact spherical volume fraction of
    // the constant cell reconstruction, and the solver's two staggered
    // velocities averaged at the cell center for diagnostic momentum and
    // kinetic energy. These section energies differ from the staggered
    // energy quadrature used by EnergyLedger over the whole column.
    const long double a=faces[i],b=faces[i+1],c=std::min(outer,faces[i+1]);
    const long double leftVolume=(c-a)*(c*c+c*a+a*a)/3;
    const long double wholeVolume=(b-a)*(b*b+b*a+a*a)/3;
    const auto& cell=cells[i];
    const long double mass=cell.massKg*leftVolume/wholeVolume;
    const long double field=cell.radialMagneticFieldT;
    result.mass+=mass;
    result.radialMomentum+=mass*cell.velocityMPerS;
    result.thermal+=mass*cell.specificInternalEnergyJPerKg;
    result.kinetic+=0.5*mass*cell.velocityMPerS*cell.velocityMPerS;
    result.magnetic+=omega*leftVolume*field*field/(2*K::kVacuumPermeabilityHPerM);
  }
  return result;
}

struct Section {
  std::vector<C::PlanarCellState> cells;
  std::vector<double> faces;
  C::PlanarShockState shock;
  C::PlanarEnergyLedger ledger;
};

Section Measure(const C::PlanarPistonSolver& model) {
  return {Checked(model.Cells()),model.NodePositionsM(),
          Checked(model.DetectShock()),Checked(model.EnergyLedger())};
}

void InspectUnchanged(const C::PlanarPistonSolver& model,const Section& before) {
  // A rejected advance cannot drop a carried cell or cumulative work.
  const auto after=Measure(model);
  Require(after.faces==before.faces&&after.cells.size()==before.cells.size()&&
          after.ledger.currentEnergyJ==before.ledger.currentEnergyJ&&
          after.ledger.pistonWorkJ==before.ledger.pistonWorkJ&&
          after.ledger.residualJ==before.ledger.residualJ,
          "out-of-support target changed the material step");
}

void WriteDiagnostics(const char* arm,double epoch,const Section& s,
                      std::ostream& profile,std::ostream& zones) {
  // Preserve every Lagrangian cell on the radial HCI ray at this epoch.
  // Face positions and centres are in metres, and cell primitives are SI.
  // The region enumeration mirrors DetectShock's strict threshold while
  // keeping each contiguous group and its inclusive zero-based bounds.
  std::size_t count=0,first=0;
  double weightedRadius=0,weight=0,maximumRatio=0,lastRadius=0;
  const auto publish=[&](std::size_t end) {
    lastRadius=weightedRadius/weight;
    zones<<arm<<','<<epoch<<','<<count++<<','<<first<<','<<end-1<<','
         <<lastRadius<<','<<maximumRatio<<'\n';
    weightedRadius=weight=maximumRatio=0;
  };
  for(std::size_t i=0;i<s.cells.size();++i) {
    const auto& q=s.cells[i];
    profile<<arm<<','<<epoch<<','<<i<<','<<s.faces[i]<<','<<s.faces[i+1]
           <<','<<q.centerM<<','<<q.densityKgM3<<','<<q.velocityMPerS<<','
           <<q.pressurePa<<','<<q.radialMagneticFieldT<<','<<q.artificialPressurePa
           <<','<<q.totalPressurePa<<'\n';
    const double ratio=q.artificialPressurePa/q.totalPressurePa;
    if(ratio>kZoneThreshold) {
      // Store a pressure-weighted diagnostic centroid in the same radial
      // coordinate as the outermost production compression position.
      if(!weight)first=i;
      weightedRadius+=q.artificialPressurePa*q.centerM;
      weight+=q.artificialPressurePa;
      maximumRatio=std::max(maximumRatio,ratio);
    } else if(weight)publish(i);
  }
  if(weight)publish(s.cells.size());
  Require(count==static_cast<std::size_t>(s.shock.shockZoneCount)&&
          (!count||lastRadius==s.shock.radiusM),
          "compression export disagrees with production detector");
}

void WriteHistory(const Input& x,const char* arm,double epoch,double cut,const Section& s,
                  std::ostream& timeline,std::ostream& profiles,bool saveProfile) {
  const long double flux=x.solidAngle*x.fieldRef*x.radiusRef*x.radiusRef;
  const auto total=Sum(s.cells,s.faces,s.faces.back(),x.solidAngle);
  const auto common=Sum(s.cells,s.faces,cut,x.solidAngle);
  const auto& e=s.ledger;

  // Check closed material mass separately from any inferred shock. The
  // analytic initial r^-2 column mass is constant in this impermeable
  // radial tube. Velocity and pressure may change under explicit work.
  const double start=std::string(arm)=="carried"?x.contact.front().timeS:x.Join();
  const double initialOuter=x.outerAtJoin+x.wind*(start-x.Join());
  const double initialPiston=Checked(G::EvaluateCubicHermiteHistory(x.contact,start)).value;
  const long double initialMass=x.solidAngle*x.rhoRef*x.radiusRef*x.radiusRef*
                                 (initialOuter-initialPiston);
  Require(std::abs(total.mass-initialMass)<=1e-12*initialMass,"column mass changed");

  // Sweep is evaluated over the selected radial compression centroid
  // only for a single detected zone inside the modeled column. Steady
  // upstream rho/B is constant, so integrating swept mass since an empty
  // initial sheath gives (rho_ref/B_ref)*[rs(t)-rc(start)-U*(t-start)].
  // The resulting comparison is conditional on the detector and ambient
  // assumptions. It can neither infer earlier mass nor certify fast shocks.
  timeline<<arm<<','<<epoch<<','<<s.faces.front()<<','<<s.faces.back()<<','
          <<s.shock.shockZoneCount<<',';
  if(s.shock.present)timeline<<s.shock.radiusM;
  timeline<<',';
  if(s.shock.statesAvailable)timeline<<s.shock.compressionRatio;
  timeline<<',';
  if(s.shock.present&&s.shock.radiusM>s.faces.front()&&s.shock.shockZoneCount==1&&
      s.shock.lastShockCell+16<x.cells) {
    const auto own=Sum(s.cells,s.faces,s.shock.radiusM,x.solidAngle);
    timeline<<own.mass/flux<<','
            <<x.rhoRef/x.fieldRef*(s.shock.radiusM-initialPiston-x.wind*(epoch-start));
  } else timeline<<',';
  timeline<<','<<cut<<','<<common.mass/flux<<','<<common.radialMomentum/flux
          <<','<<common.thermal/flux<<','<<common.kinetic/flux<<','<<common.magnetic/flux
          <<','<<total.mass<<','<<e.initialEnergyJ<<','<<e.currentEnergyJ<<','<<e.pistonWorkJ
          <<','<<e.outerBoundaryWorkJ<<','<<e.bodyForceWorkJ<<','<<e.volumeHeatingJ<<','
          <<e.radialMagneticBoundaryWorkJ<<','<<e.residualJ<<'\n';
  if(saveProfile) {
    for(std::size_t i=0;i<s.cells.size();++i) {
      const auto& q=s.cells[i];
      profiles<<arm<<','<<epoch<<','<<s.faces[i]<<','<<s.faces[i+1]<<','<<q.massKg
              <<','<<q.densityKgM3<<','<<q.velocityMPerS<<','<<q.pressurePa
              <<','<<q.radialMagneticFieldT<<','<<q.specificInternalEnergyJPerKg<<'\n';
    }
  }
}

void Run(const char* settingsPath,const char* timelinePath,const char* profilesPath,
         const char* cellsPath,const char* zonesPath) {
  std::ifstream settings(settingsPath);
  Input x;
  settings>>x.cells>>x.cadence>>x.outerAtJoin>>x.solidAngle>>x.cfl;
  settings>>x.radiusRef>>x.rhoRef>>x.pRef>>x.fieldRef>>x.wind>>x.gamma;
  x.contact.resize(5);
  for(auto& knot:x.contact)settings>>knot.timeS>>knot.value>>knot.ratePerS;
  Require(bool(settings)&&x.cells>=64&&std::isfinite(x.cadence)&&x.cadence>0&&
          x.wind>0&&x.fieldRef>0&&x.contact.front().ratePerS==x.wind&&
          x.outerAtJoin>x.contact.back().value,"invalid prehistory settings");

  auto carried=Begin(x,x.contact.front().timeS);
  std::unique_ptr<C::PlanarPistonSolver> reset;
  std::ofstream timeline(timelinePath),profiles(profilesPath);
  Require(timeline.good()&&profiles.good(),"cannot create prehistory outputs");
  timeline<<std::setprecision(17)
          <<"arm,epoch_s,contact_m,outer_m,zone_count,detected_shock_m,compression,"
          <<"own_shock_mass_kg_per_wb,ambient_sweep_kg_per_wb,"
          <<"common_cut_m,mass_kg_per_wb,radial_momentum_kg_m_s_per_wb,thermal_j_per_wb,"
          <<"kinetic_j_per_wb,magnetic_j_per_wb,column_mass_kg,initial_energy_j,"
          <<"current_energy_j,piston_work_j,outer_work_j,body_work_j,volume_heating_j,"
          <<"radial_magnetic_boundary_work_j,energy_residual_j\n";
  profiles<<std::setprecision(17)
          <<"arm,epoch_s,left_m,right_m,mass_kg,rho_kg_m3,u_m_s,pressure_pa,"
          <<"radial_b_t,specific_internal_energy_j_kg\n";
  std::ofstream cells,zones;
  if(cellsPath) {
    cells.open(cellsPath);
    zones.open(zonesPath);
    Require(bool(cells)&&bool(zones),"cannot create compression diagnostics");
    cells<<std::setprecision(17)
         <<"arm,epoch_s,cell,left_m,right_m,center_m,rho_kg_m3,u_m_s,pressure_pa,"
         <<"radial_b_t,artificial_pressure_pa,total_pressure_pa\n";
    zones<<std::setprecision(17)
         <<"arm,epoch_s,zone,first_cell,last_cell,radius_m,q_over_p_max\n";
  }
  std::vector<double> epochs;
  for(const auto& row:x.contact)epochs.push_back(row.timeS);
  for(double t=x.contact.front().timeS+x.cadence;t<x.contact.back().timeS;t+=x.cadence)
    epochs.push_back(t);
  std::sort(epochs.begin(),epochs.end());
  epochs.erase(std::unique(epochs.begin(),epochs.end()),epochs.end());

  for(const double t:epochs) {
    const auto s=carried->AdvanceTo(t);
    if(!s.ok())throw std::runtime_error(s.message);
    const auto state=Measure(*carried);
    // The same cut is used for both histories so differences after the
    // join compare inventories on identical physical support. Its selected
    // shock centroid stays a diagnostic if no single zone is present.
    const auto cut=state.shock.present?state.shock.radiusM:state.faces.front();
    const bool knot=std::any_of(x.contact.begin(),x.contact.end(),
                               [t](const auto& k) {return k.timeS==t;});
    WriteHistory(x,"carried",t,cut,state,timeline,profiles,knot);
    if(cellsPath)WriteDiagnostics("carried",t,state,cells,zones);

    // The reset is one deliberate counterfactual. The production solver
    // object for the main arm carries all node and energy state through the
    // join, and the reset starts with ambient cell primitives at that same
    // wall radius, wall speed and outward material boundary.
    if(t==x.Join())reset=Begin(x,t);
    if(reset) {
      const auto step=reset->AdvanceTo(t);
      if(!step.ok())throw std::runtime_error(step.message);
      const auto restarted=Measure(*reset);
      Require(std::abs(restarted.faces.front()-state.faces.front())<=1e-12*state.faces.front()&&
              std::abs(restarted.faces.back()-state.faces.back())<=1e-12*state.faces.back()&&
              reset->NodeVelocitiesMPerS().front()==carried->NodeVelocitiesMPerS().front(),
              "boundary forcing differs between arms");
      WriteHistory(x,"reset",t,cut,restarted,timeline,profiles,knot);
      if(cellsPath)WriteDiagnostics("reset",t,restarted,cells,zones);
    }
  }
  for(auto* model:{carried.get(),reset.get()}) {
    const auto before=Measure(*model);
    const auto past=model->AdvanceTo(x.contact.back().timeS+1);
    Require(!past.ok()&&model->TimeS()==x.contact.back().timeS,"piston extrapolated");
    InspectUnchanged(*model,before);
  }
  timeline.flush();
  profiles.flush();
  Require(bool(timeline)&&bool(profiles),"prehistory output write failed");
  if(cellsPath) {
    cells.flush();
    zones.flush();
    Require(bool(cells)&&bool(zones),"compression diagnostic output write failed");
  }
}
}

int main(int argc,char** argv) {
  try {
    Require(argc==4||argc==6,
            "usage: piston-prehistory SETTINGS TIMELINE PROFILES [CELLS ZONES]");
    Run(argv[1],argv[2],argv[3],argc==6?argv[4]:nullptr,argc==6?argv[5]:nullptr);
    return 0;
  } catch(const std::exception& error) {
    std::cerr<<"piston prehistory failed: "<<error.what()<<'\n';
    return 1;
  }
}
