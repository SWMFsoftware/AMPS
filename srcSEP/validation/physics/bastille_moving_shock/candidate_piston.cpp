#include "sep_corona_swcme/piston_solver.h"
#include "sep_coronal_cme/constants.h"
#include "sep_sheath_inventory.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
namespace C=SEP::CoronaSwcme;
namespace K=SEP::CoronalCME::Constants;
namespace R=SEP::ReducedShock;
using Point=SEP::CoronalCME::KinematicValue;


void Require(bool valid,const std::string& description) {
  if(!valid)throw std::runtime_error(description);
}
template<class T>T Read(SEP::Core::Result<T>&& data) {
  if(!data.ok())throw std::runtime_error(data.status.message);
  return std::move(data.value);
}

struct Ambient {
  double radius=0,electronDensity=0,radialField=0,speed=0;
  double electronTemperature=0,protonTemperature=0,alphaTemperature=0,alpha=0,gamma=0;
  double massPerElectron() const {
    return (K::kProtonMassKg+alpha*K::kAlphaMassKg)/(1+2*alpha);
  }
  double electronDensityAt(double r) const { const double scale=radius/r;return electronDensity*scale*scale; }
  double rho(double r) const { return electronDensityAt(r)*massPerElectron(); }
  double p(double r) const {
    // The ion and electron pressures use the archived thermal assumptions
    // with a fixed alpha number fraction. The reduced upstream is isothermal.
    const double temperature=electronTemperature+
        (protonTemperature+alpha*alphaTemperature)/(1+2*alpha);
    return electronDensityAt(r)*K::kBoltzmannJPerK*temperature;
  }
  double br(double r) const { const double scale=radius/r;return radialField*scale*scale; }
  double flux(double omega) const { return omega*radius*radius*radialField; }
  C::PistonVolumeSource maintainingSource(double r) const {
    // Steady radial wind with constant u implies rho and p proportional to
    // r^-2. The imposed acceleration balances the ambient pressure gradient.
    // The imposed heating balances the upstream expansion 2u/r. Both are
    // frozen in Eulerian radius and also act on disturbed cells, explicitly
    // a controlled background assumption. The solver accounts for their work.
    return {-2*p(r)/(rho(r)*r),2*p(r)*speed/r,{0,0}};
  }
};

struct Contact {
  std::array<double,3> time{},position{},velocity{};
  Point Evaluate(double t) const {
    const std::size_t i=t<time[1]?0:1;
    const double h=time[i+1]-time[i], z=(t-time[i])/h;
    // Interpolate in displacement from the first knot. This keeps the
    // derivative independent of the large common heliocentric radius.
    const double delta=position[i+1]-position[i];
    const double b=h*velocity[i];
    const double c=3*delta-h*(2*velocity[i]+velocity[i+1]);
    const double d=-2*delta+h*(velocity[i]+velocity[i+1]);
    return {position[i]+z*(b+z*(c+z*d)),(b+z*(2*c+3*d*z))/h,(2*c+6*d*z)/(h*h)};
  }
  void SetVelocities(double upstreamSpeed) {
    const double a=(position[1]-position[0])/(time[1]-time[0]);
    const double b=(position[2]-position[1])/(time[2]-time[1]);
    Require(a>0&&b>0,"nonmonotone contact knots");
    // Common ambient-only start, harmonic mean interior derivative and
    // last secant at the endpoint. These are conditional interpolants.
    velocity={upstreamSpeed,2*a*b/(a+b),b};
    for(std::size_t i=0;i<2;++i) {
      const double h=time[i+1]-time[i], delta=position[i+1]-position[i];
      const double c=3*delta-h*(2*velocity[i]+velocity[i+1]);
      const double d=-2*delta+h*(velocity[i]+velocity[i+1]);
      const double z=d==0?-1:-c/(3*d);
      Require(velocity[i]>0&&velocity[i+1]>0&&
              (!(z>0&&z<1)||(h*velocity[i]+z*(2*c+3*d*z))/h>0),
              "contact cubic reverses between supported knots");
    }
  }
};

R::SheathMassProfile Profile(const R::SheathTubeIdentity& tube,double epoch,
    const std::vector<double>& face,const std::vector<C::PlanarCellState>& cells,double shock) {
  R::SheathMassProfile out{tube,"piston-cell-density-and-field",epoch,face.front(),shock,{}};
  for(std::size_t i=0;i<cells.size()&&face[i]<shock;++i) {
    // The evolved cell average is the declared reconstruction. Clip only
    // where the shock's own centroid cuts the cell. No external shock is
    // allowed to set the integration boundary.
    const auto& cell=cells[i];
    out.cells.push_back({face[i],std::min(shock,face[i+1]),cell.densityKgM3,
                         std::abs(cell.radialMagneticFieldT)});
  }
  return out;
}

double InitialMass(const R::SheathMassProfile& profile) {
  // Independent anchor over measured model cell volumes, valid only from
  // the first pair of sampled usable shocks. It is not the event prehistory.
  long double mass=0;
  for(const auto& cell:profile.cells)
    mass+=(cell.rightArcM-cell.leftArcM)*
        static_cast<long double>(cell.massDensityKgM3)/cell.fieldMagnitudeT;
  return static_cast<double>(mass);
}

R::SheathSweepPoint SweptBetween(const R::SheathTubeIdentity& tube,const Ambient& ambient,
    double t0,double t1,double r0,double r1) {
  R::FrontSample shock;
  shock.epochS=shock.upstream.epochS=t0+(t1-t0)/2;
  shock.eventIdentity=shock.upstream.eventIdentity=tube.event;
  shock.acceptedShock=shock.upstreamValid=shock.downstreamValid=true;
  shock.outwardNormal={1,0,0};  // Local radial coordinates for the audit.
  shock.normalSpeedMPerS=(r1-r0)/(t1-t0);
  shock.upstream.velocityMPerS={ambient.speed,0,0};
  const double radius=r0+(r1-r0)/2;
  shock.upstream.massDensityKgM3=ambient.rho(radius);
  shock.upstream.magneticFieldT={ambient.br(radius),0,0};
  return {shock,t1-t0,1};
}

int Run(const char* input,const char* timelinePath,const char* profilePath) {
  std::ifstream settings(input);
  int count=0;
  double cadence=0,outer=0,solidAngle=0,cfl=0;
  Ambient a;
  Contact contact;
  settings>>count>>cadence>>outer>>solidAngle>>cfl
      >>a.radius>>a.electronDensity>>a.radialField>>a.speed
      >>a.electronTemperature>>a.protonTemperature>>a.alphaTemperature>>a.alpha>>a.gamma;
  for(std::size_t i=0;i<3;++i)settings>>contact.time[i]>>contact.position[i];
  Require(bool(settings)&&count>=64&&cadence>0&&solidAngle>0&&a.speed>0&&
          a.radius>0&&a.electronDensity>0&&a.radialField>0&&a.gamma>1&&
          a.alpha>=0&&a.p(a.radius)>0&&cfl>0&&outer>contact.position.back(),
          "invalid candidate piston run parameters");
  contact.SetVelocities(a.speed);

  // All branches share an ambient-only column at the first staged epoch.
  // This intentional intervention does not synthesize a sheath prehistory.
  C::PlanarPistonInput in;
  in.geometry=C::PistonTubeGeometry::RadialSpherical;
  in.startS=contact.time.front();in.endS=contact.time.back();
  in.leftPositionM=contact.position.front();in.columnLengthM=outer-in.leftPositionM;
  in.solidAngleSr=solidAngle;in.initialDensityKgM3=a.rho(in.leftPositionM);
  in.initialPressurePa=a.p(in.leftPositionM);in.initialVelocityMPerS=a.speed;
  in.initialRadialMagneticFieldT=a.br(in.leftPositionM);in.gammaAdiabatic=a.gamma;
  in.cells=count;in.cfl=cfl;in.quadraticViscosity=2;in.linearViscosity=0;
  in.linearViscosityActivation=1e-3;in.shockThreshold=0.02;
  C::PistonInitialState initial;
  initial.nodeVelocityMPerS.assign(count+1,a.speed);
  initial.cellTransverseMagneticFieldT.assign(count,0);
  initial.cellTransverseMagneticField2T.assign(count,0);
  for(int i=0;i<count;++i) {
    const double left=in.leftPositionM+in.columnLengthM*i/count;
    const double right=in.leftPositionM+in.columnLengthM*(i+1)/count;
    // Use the exact shell mean of A/r^2. The solver publishes Br at the
    // volume centroid. Use that same centroid so flux is constant by ray.
    const double moments=right*right+right*left+left*left;
    const double radius=.75*(right+left)*(right*right+left*left)/moments;
    const double scale=3*a.radius*a.radius/moments;
    initial.cellDensityKgM3.push_back(a.rho(a.radius)*scale);
    initial.cellPressurePa.push_back(a.p(a.radius)*scale);
    initial.cellRadialMagneticFieldT.push_back(a.br(radius));
  }
  auto model=Read(C::PlanarPistonSolver::CreateInitialized(in,[&](double t) {
    return SEP::Core::Result<Point>::Success(contact.Evaluate(t));
  },std::move(initial),[&](double r,double) {
    return SEP::Core::Result<C::PistonVolumeSource>::Success(a.maintainingSource(r));
  },[&](double t) {
    // The fixed material outer face follows the maintained upstream wind.
    // Cases that reach the numerical buffer are refused below.
    return SEP::Core::Result<Point>::Success({outer+a.speed*(t-in.startS),a.speed,0});
  }));

  std::ofstream timeline(timelinePath),profiles(profilePath);
  Require(timeline.good()&&profiles.good(),"cannot create piston output");
  timeline<<std::setprecision(17)
      <<"epoch_s,contact_m,contact_speed_m_s,detected_shock_m,shock_speed_m_s,zone_count,"
      <<"upstream_ne_cm3,compressed_ne_cm3,compression,ideal_gas_compression,normal_fast_mach,"
      <<"downstream_normal_alfven_mach,energy_relative_residual,column_relative_mass_residual,"
      <<"audit_anchor_s,audit_relative_mass_residual,audit_status,status\n";
  profiles<<std::setprecision(17)<<"epoch_s,left_face_m,right_face_m,center_m,rho_kg_m3,"
      <<"electron_cm3,pressure_pa,br_t,velocity_m_s,Q_over_total_pressure,region\n";
  const R::SheathTubeIdentity tube{"conditional-radial-apex","fixed-radial-flux",a.flux(solidAngle)};
  R::SheathMassAnchor anchor{tube,"first-sampled-eligible-piston-volume",0,std::nullopt};
  R::SheathSweep sweep{tube,"centroid-secant-through-prescribed-upstream",0,0,{}};
  double priorRadius=0,priorTime=0;
  long double initialMass=0;
  for(const auto& cell:Read(model->Cells()))initialMass+=cell.massKg;
  std::vector<double> epochs(contact.time.begin(),contact.time.end());
  for(double t=contact.time.front()+cadence;t<contact.time.back();t+=cadence)epochs.push_back(t);
  std::sort(epochs.begin(),epochs.end());
  epochs.erase(std::unique(epochs.begin(),epochs.end()),epochs.end());
  for(const double epoch:epochs) {
    const auto step=model->AdvanceTo(epoch);
    if(!step.ok())throw std::runtime_error(step.message);
    const auto s=Read(model->DetectShock());
    const auto cells=Read(model->Cells());
    const auto face=model->NodePositionsM();
    const auto kinetic=contact.Evaluate(epoch);
    Require(std::abs(face.front()-kinetic.value)<=1e-12*face.front(),
            "evolved inner face lost its prescribed contact");
    const auto energy=Read(model->EnergyLedger());
    const double energyScale=std::abs(energy.currentEnergyJ)+std::abs(energy.initialEnergyJ)+
        std::abs(energy.pistonWorkJ)+std::abs(energy.outerBoundaryWorkJ)+
        std::abs(energy.bodyForceWorkJ)+std::abs(energy.volumeHeatingJ)+
        std::abs(energy.radialMagneticBoundaryWorkJ);
    long double mass=0;
    for(const auto& cell:cells)mass+=cell.massKg;
    const double massError=static_cast<double>(std::abs(mass-initialMass)/initialMass);
    Require(massError<=1e-12,"Lagrangian column mass changed");
    double mFast=0,mDownstream=0,idealCompression=0;
    bool usableMassCut=false;
    std::string status="unsupported-no-detected-compression";
    if(s.present) {
      status="unsupported-unresolved-plateaus";
      if(s.statesAvailable) {
        const double va1=std::abs(s.upstreamRadialMagneticFieldT)/
            std::sqrt(K::kVacuumPermeabilityHPerM*s.upstreamDensityKgM3);
        const double va2=std::abs(s.downstreamRadialMagneticFieldT)/
            std::sqrt(K::kVacuumPermeabilityHPerM*s.downstreamDensityKgM3);
        const double sound1=std::sqrt(a.gamma*s.upstreamPressurePa/s.upstreamDensityKgM3);
        const double sound2=std::sqrt(a.gamma*s.downstreamPressurePa/s.downstreamDensityKgM3);
        const double w2=s.speedMPerS-s.downstreamVelocityMPerS;
        const double w1=s.speedMPerS-s.upstreamVelocityMPerS;
        const double sonicMach2=(w1/sound1)*(w1/sound1);
        mFast=w1/std::max(sound1,va1);
        mDownstream=w2/va2;
        idealCompression=(a.gamma+1)*sonicMach2/((a.gamma-1)*sonicMach2+2);
        // Parallel-field radial equations can produce a gas shock on
        // the wrong MHD branch. Apply a conservative characteristic
        // screen before sharing these densities as a fast-shock candidate.
        if(s.shockZoneCount!=1)status="unsupported-multiple-compressions";
        else if(s.lastShockCell+16>=count)status="unsupported-outer-buffer";
        else if(!(mFast>1&&mDownstream>1&&w2<std::max(sound2,va2)))
          status="unsupported-fast-characteristics";
        else {
          usableMassCut=true;
          // The approximate detector averages cell states separated by a
          // finite interval. An averaged ratio above the adiabatic gas limit
          // is not a local Rankine–Hugoniot compression. Keep the raw ratio
          // and the reference, and withhold it from the radio prediction.
          status=s.compressionRatio>(a.gamma+1)/(a.gamma-1)?
              "unresolved-cell-compression-above-ideal-limit":"conditional-single-fast";
        }
      }
    }

    double residual=0;
    std::string auditStatus="unavailable";
    if(usableMassCut) {
      const auto volume=Profile(tube,epoch,face,cells,s.radiusM);
      if(anchor.massKgPerWb&&s.radiusM-priorRadius>a.speed*(epoch-priorTime)) {
        sweep.points.push_back(SweptBetween(tube,a,priorTime,epoch,priorRadius,s.radiusM));
        sweep.endS=epoch;
        const R::SheathMassBoundary loss{tube,"prescribed-impermeable-contact",sweep.beginS,epoch,0};
        const auto result=R::AuditSheathMass(anchor,sweep,loss,volume,0.99,0.01);
        if(result.ok()) {
          residual=result.value.relativeResidual;
          auditStatus=result.value.withinTolerance?"within-one-percent":"outside-one-percent";
        } else auditStatus="audit-input-refused";
      } else {
        anchor.epochS=epoch;
        anchor.massKgPerWb=InitialMass(volume);
        sweep.beginS=sweep.endS=epoch;
        sweep.points.clear();
        auditStatus="initial-marker";
      }
      priorTime=epoch;
      priorRadius=s.radiusM;
    } else anchor.massKgPerWb.reset();

    timeline<<epoch<<','<<kinetic.value<<','<<kinetic.firstDerivative<<',';
    if(s.present)timeline<<s.radiusM;
    timeline<<',';
    if(s.statesAvailable)timeline<<s.speedMPerS;
    timeline<<','<<s.shockZoneCount<<',';
    // Save numerical two-sided densities even for failing characteristics
    // in this diagnostic timeline. Only screened rows enter the radio CSV.
    if(s.statesAvailable)
      timeline<<s.upstreamDensityKgM3/(1e6*a.massPerElectron())<<','
              <<s.downstreamDensityKgM3/(1e6*a.massPerElectron())<<','
              <<s.compressionRatio<<','<<idealCompression<<','<<mFast<<','<<mDownstream;
    else timeline<<",,,,,";
    timeline<<','<<std::abs(energy.residualJ)/energyScale<<','<<massError<<',';
    if(anchor.massKgPerWb)timeline<<anchor.epochS;
    timeline<<',';
    if(auditStatus=="within-one-percent"||auditStatus=="outside-one-percent")timeline<<residual;
    timeline<<','<<auditStatus<<','<<status<<'\n';

    if(epoch==contact.time[1]||epoch==contact.time[2])
      for(std::size_t i=0;i<cells.size();++i) {
        const auto& q=cells[i];
        const char* region=!s.present?"no-detected-compression":
            int(i)<s.firstShockCell?"interior":int(i)<=s.lastShockCell?"compression":"ahead";
        profiles<<epoch<<','<<face[i]<<','<<face[i+1]<<','<<q.centerM<<','<<q.densityKgM3<<','
            <<q.densityKgM3/(1e6*a.massPerElectron())<<','<<q.pressurePa<<','
            <<q.radialMagneticFieldT<<','<<q.velocityMPerS<<','
            <<q.artificialPressurePa/q.totalPressurePa<<','<<region<<'\n';
      }
  }
  Require(bool(timeline)&&bool(profiles),"piston output write failed");
  const auto refused=model->AdvanceTo(in.endS+1);
  Require(!refused.ok()&&model->TimeS()==in.endS,"piston extrapolation mutated committed state");
  return 0;
}
} // namespace

int main(int argc,char** argv) {
  try {
    Require(argc==4,"usage: candidate-piston SETTINGS TIMELINE_CSV PROFILE_CSV");
    return Run(argv[1],argv[2],argv[3]);
  } catch(const std::exception& error) {
    std::cerr<<"candidate piston failed: "<<error.what()<<'\n';
    return 1;
  }
}
