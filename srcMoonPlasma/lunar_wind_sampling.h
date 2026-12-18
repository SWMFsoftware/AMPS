#pragma once

#include "../src/general/constants.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <iomanip>
#include <limits>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace MoonPlasma::Sampling {

using Vector = std::array<double,3>;
constexpr double elementaryCharge=ElectronCharge;
constexpr double boltzmann=1.380649e-23;
constexpr double pi=3.14159265358979323846;
constexpr double epsilon0=VacuumPermittivity;

struct Scales {
  double lengthM, speedMS, magneticT, electricVM, densityM3;
  std::array<double,2> massKG;

  // A marker's solver weight divided by its solver-cell volume gives a
  // number-density coefficient. Convert the volume as well as the density
  // to obtain the represented number of physical particles.
  long double PhysicalNumber(long double weight) const {
    return weight * densityM3 * lengthM * lengthM * lengthM;
  }
};

struct Moments {
  unsigned long long count=0;
  long double weight=0.;
  std::array<long double,3> mean{};
  long double trace=0., alongMean=0., alongVariance=0.;

  void Add(double w,const double* velocity,const Vector& direction) {
    // Weighted Welford update for M2 = sum w_p (v_p-u)^2. Subtracting
    // raw second and squared first moments would lose the temperature
    // of a cold beam with a large bulk drift. Project each velocity
    // onto the local B direction before accumulating its parallel M2.
    const long double next=weight+w;
    const long double gain=w/next;
    long double projection=0.;
    for(int d=0;d<3;++d) {
      const long double delta=velocity[d]-mean[d];
      mean[d]+=gain*delta;
      trace+=w*delta*(velocity[d]-mean[d]);
      projection+=static_cast<long double>(velocity[d])*direction[d];
    }
    const long double delta=projection-alongMean;
    alongMean+=gain*delta;
    alongVariance+=w*delta*(projection-alongMean);
    weight=next;
    ++count;
  }

  long double KineticEnergy(const Scales& scales,int species) const {
    long double norm2=0.;
    for(auto value:mean) norm2+=value*value;
    return 0.5L*scales.massKG[species]*scales.speedMS*scales.speedMS*
           scales.PhysicalNumber(trace+weight*norm2);
  }

  void Write(std::ostream& out,const Scales& scales,int species,double volume,bool hasDirection) const {
    const double undefined=std::numeric_limits<double>::quiet_NaN();
    const long double factor=scales.massKG[species]*scales.speedMS*scales.speedMS/boltzmann;
    out << ',' << count << ',' << weight*scales.densityM3/volume;
    for(auto value:mean) out << ',' << (count ? value*scales.speedMS : undefined);
    const long double parallel=std::max(0.L,alongVariance);
    out << ',' << (count ? factor*std::max(0.L,trace)/(3.*weight) : undefined)
        << ',' << (count && hasDirection ? factor*parallel/weight : undefined)
        << ',' << (count && hasDirection ? factor*std::max(0.L,trace-parallel)/(2.*weight) : undefined);
  }
};

inline Vector Direction(const Vector& magnetic) {
  const auto norm=std::hypot(magnetic[0],magnetic[1],magnetic[2]);
  if(norm==0.) return {};
  return {magnetic[0]/norm,magnetic[1]/norm,magnetic[2]/norm};
}

inline void Header(std::ostream& out) {
  out << "x_m,y_m,z_m,width_m,bx_T,by_T,bz_T,ex_V_m,ey_V_m,ez_V_m,"
         "rho_mobile_C_m3,rho_retained_C_m3,jx_A_m2,jy_A_m2,jz_A_m2,gauss_cell_C_m3";
  for(const std::string label:{"e","i"}) {
    for(const std::string key:{"markers","density_m3","ux_m_s","uy_m_s","uz_m_s",
                              "temperature_K","t_parallel_K","t_perpendicular_K"})
      out << ',' << label << '_' << key;
  }
  out << '\n';
}

struct Cell {
  Vector centre{},magnetic{},electric{};
  std::array<Moments,2> moments{};
  double width{},divElectric{},retained{};
  bool storedCharge=false;

  void Write(std::ostream& out,const Scales& scales) const {
    for(int d=0;d<3;++d) out << (d ? "," : "") << centre[d]*scales.lengthM;
    out << ',' << width*scales.lengthM;
    for(double value:magnetic) out << ',' << value*scales.magneticT;
    for(double value:electric) out << ',' << value*scales.electricVM;
    const double volume=width*width*width;
    const long double chargeScale=elementaryCharge*scales.densityM3;
    const long double charge=chargeScale*(moments[1].weight-moments[0].weight)/volume;
    const long double bodyCharge=storedCharge ? chargeScale*retained : 0.L;
    out << ',' << charge << ',' << (storedCharge ? bodyCharge : std::numeric_limits<double>::quiet_NaN());
    // Raw laboratory particle current. The comoving source, linear mass
    // response and midpoint response are distinct from this snapshot.
    for(int d=0;d<3;++d) {
      out << ',' << chargeScale*scales.speedMS/volume*
          (moments[1].weight*moments[1].mean[d]-moments[0].weight*moments[0].mean[d]);
    }
    // Trilinear corner E gives an exact face integral within a cell. The
    // finite-volume divergence minus binned charge is a diagnostic, with
    // a different charge shape from the field and retained-charge kernels.
    out << ',' << epsilon0*scales.electricVM/scales.lengthM*divElectric-charge-bodyCharge;
    const bool hasDirection=magnetic[0]!=0. || magnetic[1]!=0. || magnetic[2]!=0.;
    for(int s=0;s<2;++s) moments[s].Write(out,scales,s,volume,hasDirection);
    out << '\n';
  }
};

// Equal area on a sphere comes from uniform longitude and uniform z/r.
// Bin relative to the geometric centre. The recorded quantity is
// integrated collected fluence (physical particles per square metre).
// Its difference between two samples divided by their time interval is
// flux. The coordinates describe a contact map only in trajectory mode.
struct Surface {
  static constexpr int longitudeBins=24, verticalBins=12;
  static constexpr int bins=longitudeBins*verticalBins;
  std::array<long double,2*bins> weights{};
  void Add(int species,double weight,const double* point,const Vector& centre) {
    const double x=point[0]-centre[0], y=point[1]-centre[1], z=point[2]-centre[2];
    const double radius=std::hypot(x,y,z);
    if(radius==0.) return;
    const int lon=std::clamp(int((std::atan2(y,x)+pi)/(2.*pi)*longitudeBins),0,longitudeBins-1);
    const int vert=std::clamp(int((1.+z/radius)*verticalBins/2.),0,verticalBins-1);
    weights[(species*verticalBins+vert)*longitudeBins+lon]+=weight;
  }
};

struct Spectrum {
  static constexpr int bins=64;
  // Include both tails as explicit bins. Weigh by physical population
  // at each sample, rather than counting macroparticles as equal draws.
  std::array<long double,2*(bins+2)> weights{};
  void Add(int species,double weight,double velocity,double maxSpeed) {
    const int bin=velocity < -maxSpeed ? 0 : velocity >= maxSpeed ? bins+1 :
        1+std::clamp(int((velocity/maxSpeed+1.)*bins/2.),0,bins-1);
    weights[species*(bins+2)+bin]+=weight;
  }
};

struct TrackPoint {
  double seconds;
  Vector metres;
};

inline std::vector<TrackPoint> ReadTrack(const std::string& path) {
  if(path.empty()) return {};
  std::ifstream file(path);
  if(!file) throw std::runtime_error("cannot open virtual trajectory " + path);
  std::vector<TrackPoint> track;
  std::string line;
  while(std::getline(file,line)) {
    const auto first=line.find_first_not_of(" \t\r");
    if(first==std::string::npos || line[first]=='#') continue;
    std::istringstream input(line);
    TrackPoint row{};
    std::string extra;
    if(!(input>>row.seconds>>row.metres[0]>>row.metres[1]>>row.metres[2]) || input>>extra ||
       !std::isfinite(row.seconds) || row.seconds<0. ||
       !std::all_of(row.metres.begin(),row.metres.end(),[](double x){return std::isfinite(x);}) ||
       (!track.empty() && row.seconds<=track.back().seconds))
      throw std::runtime_error("virtual trajectory needs strictly increasing t_s x_m y_m z_m");
    track.push_back(row);
  }
  if(file.bad() || track.empty()) throw std::runtime_error("empty or unreadable virtual trajectory " + path);
  return track;
}

// A user-specified virtual trajectory may be piecewise linear. Sampling
// takes place at actual recorded model steps. Preserve the track's time
// interval and do not extrapolate outside it.
inline bool Position(const std::vector<TrackPoint>& track,double seconds,Vector& metres) {
  const auto right=std::lower_bound(track.begin(),track.end(),seconds,
      [](const auto& point,double t){return point.seconds<t;});
  if(right==track.end()) return false;
  if(right->seconds==seconds) {
    metres=right->metres;
    return true;
  }
  if(right==track.begin()) return false;
  const auto& left=*(right-1);
  const double fraction=(seconds-left.seconds)/(right->seconds-left.seconds);
  for(int d=0;d<3;++d) metres[d]=left.metres[d]+fraction*(right->metres[d]-left.metres[d]);
  return true;
}

}
