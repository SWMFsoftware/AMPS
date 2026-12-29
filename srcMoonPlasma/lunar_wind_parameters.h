#pragma once

#include "../src/general/input/amps_input.h"
#include "../src/general/constants.h"
#include <array>
#include <charconv>
#include <cmath>
#include <cstdio>
#include <limits>
#include <locale>
#include <string>

namespace MoonPlasma {

using Vector=std::array<double,3>;
constexpr double BoltzmannJPerK=1.380649e-23;  // SI defining constant

struct UnitScales {
  double lengthM, speedMps, magneticTesla, electricVPerM, densityM3;

  double timeS() const { return lengthM/speedMps; }
  double representedWeight() const { return densityM3*lengthM*lengthM*lengthM; }
};

struct Parameters {
  // Defaults reproduce the scales of the reduced numerical benchmark.
  // The density here is the effective SI density inferred from its
  // normalized plasma frequency. It is a model input for development.
  double boxWidthKm=13584., refinedWidthKm=6792., radiusKm=1737.4;
  double stepS=.1, densityCm3=.00020027698558307638, lightSpeedKmS=3000.;
  double electronTemperatureK=60000., ionTemperatureK=60000.;
  double massRatio=16.;
  Vector windKmS{-300.,0.,0.}, imfNt{0.,1.5,0.};
  int baseCells=16, steps=20, markersPerFineCell=8;
  unsigned long long seed=8054;
  bool body=true;
  unsigned reservoirFaces=1u<<1;
  bool openFields=false;
  // Faces that use the characteristic closure when field_boundary =
  // characteristic (bit 2*axis+high as reservoirFaces; default all six).
  // The electric field is fixed to the background on the other faces.
  unsigned openFaces=63u;
  // Wall-treatment library (experimental, added 2026-12-28; production_20261223/MOON_WALL_FIX_TESTS.md).
  // Every default reproduces the behaviour without these keys.
  //  refillFaces/refillLayers: every step delete all markers in the refillLayers base-cell layers next to
  //    each listed face (bit layout of reservoirFaces) and re-create markers_per_fine_cell markers per
  //    species from the upstream drifting Maxwellian, as in the initial load.
  //  relaxFaces/relaxLayers/relaxElectric/relaxMagnetic: sponge layer of relaxLayers base cells. The
  //    electric perturbation is multiplied by 1-relaxElectric*w(d) and the magnetic perturbation is damped
  //    by one explicit magnetic-diffusion step of diffusion number relaxMagnetic*w(d) (curl form, so the
  //    discrete divergence of B is unchanged); w(d)=((N-d)/N)^2, d = node distance in base cells.
  //  periodicAxes: bit d set = axis d periodic (y = 2, z = 4; x is refused) for fields and particles.
  unsigned refillFaces=0u, relaxFaces=0u, periodicAxes=0u;
  int refillLayers=0, relaxLayers=0;
  double relaxElectric=0., relaxMagnetic=0.;
  bool WallTreatment() const {
    return refillFaces || relaxFaces || periodicAxes || refillLayers || relaxLayers ||
           relaxElectric!=0. || relaxMagnetic!=0.;
  }
  int sampleEvery=10;
  // Independent development tape in physical push time. The initial state
  // is the completed state at populationObserverStart. The default starts
  // at launch, and a last push of zero disables the observer entirely.
  int populationObserverStart=0,populationObserverSteps=0;
  bool samplePlanes=true;
  std::string probeFile;
  double histogramMaxKmS=0.;

  // The shared Gaussian ECSIM advance writes c=1, q_i=1 and m_i=1.
  // Let t0=L0/c_sim, where L0 is one quarter of the box width. Keep
  // the dimensional ion cyclotron and plasma frequencies by requiring
  // B_code=(e B_SI/m_i)t0 and 4π n_code=(ω_pi t0)^2. In particular,
  // a macro-particle weight represents n_scale L0^3 physical particles.
  // E_scale=c_sim B_scale closes E_code=-u_code×B_code for the SI
  // motional electric field. Physical ε₀ is retained in ω_pi. Reducing
  // c changes electromagnetic propagation and the modeled skin depth.
  UnitScales scales() const {
    const double length=250.*boxWidthKm, speed=1000.*lightSpeedKmS;
    const double clock=length/speed;
    const double magnetic=ProtonMass/(ElectronCharge*clock);
    const double density=(VacuumPermittivity*ProtonMass)/
        (ElectronCharge*ElectronCharge*clock*clock)*(4.*Pi);
    return {length,speed,magnetic,speed*magnetic,density};
  }

  double protonDensityM3() const { return densityCm3*1.e6; }
  double electronMassKg() const { return ProtonMass/massRatio; }
  double massKg(int s) const { return s==0 ? electronMassKg() : ProtonMass; }
  double thermalSpeedMps(int s) const {
    return std::sqrt(BoltzmannJPerK*(s==0 ? electronTemperatureK : ionTemperatureK)/massKg(s));
  }
  double fineCellM() const { return 1000.*boxWidthKm/(refinedWidthKm>0 ? 2.*baseCells : baseCells); }
  int patchBlocks() const {
    return static_cast<int>(std::round(refinedWidthKm*baseCells/(4.*boxWidthKm)));
  }
};

template<typename Integer>
inline bool ReadInteger(const std::string& value,Integer& result) {
  const auto end=value.data()+value.size();
  const auto parsed=std::from_chars(value.data(),end,result);
  return parsed.ec==std::errc{} && parsed.ptr==end;
}

inline bool ReadDouble(const std::string& value,double& result) {
  std::istringstream input(value);
  input.imbue(std::locale::classic());
  return bool(input>>result) && std::isfinite(result) && (input>>std::ws).eof();
}

inline bool ReadVector(const std::string& value,Vector& result) {
  std::istringstream input(value);
  input.imbue(std::locale::classic());
  return bool(input>>result[0]>>result[1]>>result[2]) && (input>>std::ws).eof() &&
      std::all_of(result.begin(),result.end(),[](double x){return std::isfinite(x);});
}

inline bool ReadSwitch(const std::string& value,bool& result) {
  if(value=="on") {result=true; return true;}
  if(value=="off") {result=false; return true;}
  return false;
}

inline bool ReadReservoirFaces(const std::string& value,unsigned& faces) {
  if(value=="all") {faces=63; return true;}
  if(value=="none") {faces=0; return true;}
  constexpr std::array<const char*,6> names{"x-min","x-max","y-min","y-max","z-min","z-max"};
  faces=0;
  std::istringstream words(value);
  std::string name;
  while(words>>name) {
    const auto found=std::find(names.begin(),names.end(),name);
    if(found==names.end()) return false;
    const unsigned bit=1u<<std::distance(names.begin(),found);
    if(faces&bit) return false;
    faces|=bit;
  }
  return faces!=0;
}

// periodic_axes: none, or one or two of y and z (x carries the wind and is refused).
inline bool ReadPeriodicAxes(const std::string& value,unsigned& axes) {
  axes=0;
  if(value=="none") return true;
  std::istringstream words(value);
  std::string name;
  while(words>>name) {
    const unsigned bit=name=="y" ? 2u : name=="z" ? 4u : 0u;
    if(!bit || (axes&bit)) return false;
    axes|=bit;
  }
  return axes!=0;
}

// Faces of the periodic axes in the face bit layout (2*axis+high).
inline unsigned PeriodicFaceBits(unsigned axes) {
  unsigned faces=0;
  for(int d=0;d<3;++d) if(axes&(1u<<d)) faces|=3u<<(2*d);
  return faces;
}

inline AMPS::Input::Status ParseParameters(const AMPS::Input::Block& block,Parameters& output) {
  namespace In=AMPS::Input;
  if(block.Label()!="lunar_wind: setup" || !block.blocks.empty())
    return In::ErrorAt(block.begin,"expected a flat #begin lunar_wind: setup block");
  Parameters p;
  const std::map<std::string,double*> real{
      {"box_width_km",&p.boxWidthKm}, {"refined_width_km",&p.refinedWidthKm},
      {"radius_km",&p.radiusKm}, {"step_s",&p.stepS}, {"density_cm3",&p.densityCm3},
      {"light_speed_km_s",&p.lightSpeedKmS}, {"electron_temperature_k",&p.electronTemperatureK},
      {"ion_temperature_k",&p.ionTemperatureK}, {"ion_electron_mass_ratio",&p.massRatio},
      {"histogram_max_km_s",&p.histogramMaxKmS},
      {"relax_electric",&p.relaxElectric}, {"relax_magnetic",&p.relaxMagnetic}};
  const std::map<std::string,int*> integer{
      {"population_observer_start_state",&p.populationObserverStart},
      {"population_observer_steps",&p.populationObserverSteps},
      {"base_cells",&p.baseCells}, {"steps",&p.steps},
      {"markers_per_fine_cell",&p.markersPerFineCell}, {"sample_every",&p.sampleEvery},
      {"refill_layers",&p.refillLayers}, {"relax_layers",&p.relaxLayers}};
  const std::map<std::string,bool*> switches{{"body",&p.body},{"sample_planes",&p.samplePlanes}};
  for(const auto& a:block.assignments) {
    bool valid=true;
    if(const auto f=real.find(a.key);f!=real.end()) valid=ReadDouble(a.value,*f->second);
    else if(const auto f=integer.find(a.key);f!=integer.end()) valid=ReadInteger(a.value,*f->second);
    else if(const auto f=switches.find(a.key);f!=switches.end()) valid=ReadSwitch(a.value,*f->second);
    else if(a.key=="wind_km_s") valid=ReadVector(a.value,p.windKmS);
    else if(a.key=="imf_nt") valid=ReadVector(a.value,p.imfNt);
    else if(a.key=="seed") valid=ReadInteger(a.value,p.seed);
    else if(a.key=="reservoir_faces") valid=ReadReservoirFaces(a.value,p.reservoirFaces);
    else if(a.key=="probe_file") p.probeFile=a.value;
    else if(a.key=="field_boundary") {
      valid=a.value=="pinned" || a.value=="characteristic";
      p.openFields=a.value=="characteristic";
    } else if(a.key=="characteristic_faces") {
      // all, or a list of faces. An empty set is field_boundary = pinned.
      valid=ReadReservoirFaces(a.value,p.openFaces) && p.openFaces!=0;
    } else if(a.key=="refill_faces") valid=ReadReservoirFaces(a.value,p.refillFaces);
    else if(a.key=="relax_faces") valid=ReadReservoirFaces(a.value,p.relaxFaces);
    else if(a.key=="periodic_axes") valid=ReadPeriodicAxes(a.value,p.periodicAxes);
    else return In::ErrorAt(a.where,"unknown lunar wind parameter",a.text);
    if(!valid) return In::ErrorAt(a.where,"invalid lunar wind parameter value",a.text);
  }
  if(!p.openFields && p.openFaces!=63u)
    return In::ErrorAt(block.begin,"characteristic_faces requires field_boundary = characteristic");
  // Wall-treatment library: each option needs its faces and its thickness together; a periodic face
  // cannot carry any face condition. The base-cell bound keeps two layers of opposite faces apart.
  if((p.refillFaces!=0)!=(p.refillLayers!=0) || p.refillLayers<0 || p.refillLayers>16 ||
     2*p.refillLayers>=p.baseCells)
    return In::ErrorAt(block.begin,"refill_faces and refill_layers (1 through 16, under half of "
        "base_cells) must be given together");
  if((p.relaxFaces!=0)!=(p.relaxLayers!=0) || p.relaxLayers<0 || p.relaxLayers>16 ||
     2*p.relaxLayers>=p.baseCells || !(p.relaxElectric>=0. && p.relaxElectric<=1.) ||
     !(p.relaxMagnetic>=0. && p.relaxMagnetic<=.1) ||
     (p.relaxFaces && p.relaxElectric==0. && p.relaxMagnetic==0.) ||
     (!p.relaxFaces && (p.relaxElectric!=0. || p.relaxMagnetic!=0.)))
    return In::ErrorAt(block.begin,"relax_faces and relax_layers (1 through 16, under half of base_cells) "
        "must be given together with relax_electric (0 to 1) and/or relax_magnetic (0 to 0.1)");
  if(p.periodicAxes) {
    const unsigned periodicFaces=PeriodicFaceBits(p.periodicAxes);
    if((p.reservoirFaces&periodicFaces) || (p.refillFaces&periodicFaces) || (p.relaxFaces&periodicFaces) ||
       (p.openFields && (p.openFaces&periodicFaces)))
      return In::ErrorAt(block.begin,"a face of a periodic axis cannot appear in reservoir_faces, "
          "characteristic_faces, refill_faces or relax_faces");
  }
  // The shared implementation uses signed int indices for vectors
  // with three components per cell. A 512^3 base leaves room for
  // a central patch under that bound and the next power does not.
  if(p.baseCells<16 || p.baseCells>512 || (p.baseCells&(p.baseCells-1)) || p.steps<=0 ||
     p.steps==std::numeric_limits<int>::max() || p.markersPerFineCell<=0 || p.sampleEvery<=0)
    return In::ErrorAt(block.begin,"base_cells must be a power of two from 16 through 512. "
        "steps, markers_per_fine_cell and sample_every must be positive");
  if(p.populationObserverSteps<0 || p.populationObserverSteps>p.steps)
    return In::ErrorAt(block.begin,"population_observer_steps must be between 0 and steps");
  // The driver separately requires an unedited MPI history with actual
  // trajectory contacts when a sphere is present. A late first state
  // retains the accumulated body charge at its physical clock.
  if(p.populationObserverStart<0 || (p.populationObserverStart>0 &&
     p.populationObserverStart>=p.populationObserverSteps))
    return In::ErrorAt(block.begin,"late population observer needs a later final observation push");
  if(p.boxWidthKm<=0 || p.radiusKm<=0 || p.stepS<=0 || p.densityCm3<=0 ||
     p.lightSpeedKmS<=0 || p.lightSpeedKmS>SpeedOfLight/1000. ||
     p.electronTemperatureK<0 || p.ionTemperatureK<0 || p.massRatio<1 ||
     p.histogramMaxKmS<0 || p.refinedWidthKm<0 || p.refinedWidthKm>=p.boxWidthKm)
    return In::ErrorAt(block.begin,"lunar wind model parameters outside their physical ranges");
  if(p.body && p.radiusKm>=p.boxWidthKm/2.)
    return In::ErrorAt(block.begin,"sphere must be strictly inside the box");
  if(p.refinedWidthKm>0) {
    const double blocks=(p.refinedWidthKm/p.boxWidthKm)*(p.baseCells/4);
    const double whole=std::round(blocks);
    if(std::abs(whole-blocks)>64.*std::numeric_limits<double>::epsilon()*std::max(1.,blocks) ||
       whole<2. || static_cast<int>(whole)%2 || whole>=p.baseCells/4)
      return In::ErrorAt(block.begin,"refined_width_km must span an even number of coarse blocks "
          "strictly inside the box");
    if(p.body && p.refinedWidthKm/2.-p.radiusKm<=p.fineCellM()/1000.)
      return In::ErrorAt(block.begin,"sphere and its retained-charge support must fit inside the refined cube");
    const long long patchCells=4*static_cast<long long>(whole);
    const long long base=p.baseCells;
    if(3*(base*base*base+7*patchCells*patchCells*patchCells)>std::numeric_limits<int>::max())
      return In::ErrorAt(block.begin,"physical leaf components exceed the shared signed-index range");
  }
  const auto scales=p.scales();
  if(!std::isfinite(scales.representedWeight()) || scales.representedWeight()<=0 ||
     !std::isfinite(scales.timeS()) || scales.timeS()<=0 ||
     !std::isfinite(scales.electricVPerM) || scales.electricVPerM<=0 ||
     !std::isfinite(p.protonDensityM3()/scales.densityM3) ||
     p.protonDensityM3()/scales.densityM3<=0 || !std::isfinite(p.steps*p.stepS))
    return In::ErrorAt(block.begin,"lunar wind normalization is outside the representable range");
  const auto imf=std::hypot(p.imfNt[0],p.imfNt[1],p.imfNt[2]);
  if(!std::isfinite(imf*1.e-9/scales.magneticTesla) ||
     !std::isfinite(p.stepS/scales.timeS()) || p.stepS/scales.timeS()<=0)
    return In::ErrorAt(block.begin,"lunar wind clock or magnetic field is outside the representable range");
  const double speed=std::hypot(p.windKmS[0],p.windKmS[1],p.windKmS[2])*1000.;
  if(!(speed+6.*std::max(p.thermalSpeedMps(0),p.thermalSpeedMps(1))<scales.speedMps))
    return In::ErrorAt(block.begin,"nonrelativistic wind and thermal spread require "
        "|U| + 6 max(sigma_e, sigma_i) below the configured light speed");
  output=std::move(p);
  return In::Status::OK();
}

// Record physical and reduced scales separately. The true-c inertial
// lengths are an input-resolution reference and do not describe the
// dispersion of a run in which c_sim has been reduced.
inline void PrintParameters(const Parameters& p) {
  const auto u=p.scales();
  const double n=p.protonDensityM3();
  const double b=1.e-9*std::hypot(p.imfNt[0],p.imfNt[1],p.imfNt[2]);
  const double dt=p.stepS, h=p.fineCellM();
  std::printf("LUNAR_PILOT_SETUP frame=moon-centred length_unit_m=%.17g "
              "time_unit_s=%.17g c_sim_m_s=%.17g n_unit_m3=%.17g "
              "b_unit_t=%.17g e_unit_v_m=%.17g marker_weight_unit=%.17g\n",
              u.lengthM,u.timeS(),u.speedMps,u.densityM3,u.magneticTesla,
              u.electricVPerM,u.representedWeight());
  std::printf("LUNAR_PILOT_INPUT density_m3=%.17g wind_km_s=%.17g,%.17g,%.17g "
              "imf_nt=%.17g,%.17g,%.17g mass_ratio=%.17g "
              "body=%s radius_m=%.17g box_width_m=%.17g patch_width_m=%.17g "
              "base_cells=%d fine_width_m=%.17g markers_per_fine_cell_species=%d "
              "steps=%d step_s=%.17g seed=%llu\n",
              n,p.windKmS[0],p.windKmS[1],p.windKmS[2],p.imfNt[0],p.imfNt[1],p.imfNt[2],
              p.massRatio,p.body ? "on" : "off",1000.*p.radiusKm,1000.*p.boxWidthKm,
              1000.*p.refinedWidthKm,p.baseCells,h,p.markersPerFineCell,p.steps,dt,p.seed);
  for(int s=0;s<2;++s) {
    const double m=p.massKg(s), thermal=p.thermalSpeedMps(s);
    const double wp=ElectronCharge*std::sqrt(n/(VacuumPermittivity*m));
    const double wc=ElectronCharge*b/m;
    const double diPhys=SpeedOfLight/wp, diSim=u.speedMps/wp, debye=thermal/wp;
    std::printf("LUNAR_PILOT_SCALE species=%s temperature_k=%.17g mass_kg=%.17g "
                "omega_p_rad_s=%.17g omega_c_rad_s=%.17g omega_p_dt=%.17g omega_c_dt=%.17g "
                "skin_depth_true_c_m=%.17g skin_depth_sim_m=%.17g h_over_skin_sim=%.17g "
                "debye_m=%.17g debye_over_h=%.17g thermal_travel_over_h=%.17g ",
                s==0 ? "electron" : "proton",
                s==0 ? p.electronTemperatureK : p.ionTemperatureK,m,wp,wc,wp*dt,wc*dt,
                diPhys,diSim,h/diSim,debye,debye/h,thermal*dt/h);
    if(wc>0.) std::printf("thermal_gyroradius_m=%.17g thermal_gyroradius_over_h=%.17g\n",
                          thermal/wc,thermal/(wc*h));
    else std::puts("thermal_gyroradius_m=unbounded");
  }
  // Printed only when a wall-treatment key differs from its default, so the
  // output of a deck without these keys is unchanged.
  if(p.WallTreatment())
    std::printf("LUNAR_WALL_TREATMENT_V1 refill_faces=%u refill_layers=%d relax_faces=%u relax_layers=%d "
                "relax_electric=%.17g relax_magnetic=%.17g periodic_axes=%u reservoir_faces=%u\n",
                p.refillFaces,p.refillLayers,p.relaxFaces,p.relaxLayers,p.relaxElectric,p.relaxMagnetic,
                p.periodicAxes,p.reservoirFaces);
}
}
