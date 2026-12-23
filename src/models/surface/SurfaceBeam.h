#ifndef AMPS_SURFACE_BEAM_H
#define AMPS_SURFACE_BEAM_H

// Experimental, monoenergetic wall laws. This header is independent of PIC
// so that the lab-frame transformations and failure paths can also be tested
// with prescribed draws. The production callback supplies the actual normal,
// incident velocity, mass and temperature on every impact.
#include "SurfaceRaw3D.h"
#include <limits>

namespace Surface::Beam {
using Raw3D::Vector;
using Raw3D::Detail::Dot;
using Raw3D::Detail::IsFinite;
constexpr double JoulesPerEV=1.602176634e-19;  // exact SI, as in the beam audit

struct Incident {
  Vector velocity;  // m/s in mesh coordinates, stationary wall
  Vector normal;    // unit vector pointing into gas
};

// Store original input quantities as well as the derived slope distribution.
// The physical model has no collision-count thermalization rule. The integer
// budget limits computation only and must never become a source of particles.
struct Rough {
  double meanSlope,anisotropy,alphaNormal,wellKJMol;
  Vector principal;  // fixed material direction in mesh coordinates
  double limit;      // parsed as a double, checked BEFORE integer conversion
  Raw3D::Parameters slopes;
};

struct DCLL {
  double alphaNormal,alphaTangential;  // both are energy coefficients
  Vector diffuse,impulsive;            // normal, in-plane, transverse
  double energyEV,angleDeg;             // declared support of this one beam fit
};

inline const char *Check(const Rough& p) {
  if (!(std::isfinite(p.limit) && p.limit>=1 && p.limit<=2147483647 &&
        std::floor(p.limit)==p.limit)) return "max_collisions must be an integer in [1,2147483647]";
  if (!IsFinite(p.principal) || std::abs(Dot(p.principal,p.principal)-1)>1e-12)
    return "3D-RAW principal axis must be a unit vector in mesh coordinates";
  Raw3D::Parameters check;
  if (!Raw3D::MakeParameters(p.meanSlope,p.anisotropy,p.alphaNormal,p.wellKJMol,check))
    return "3D-RAW requires finite A >= 0, B > 0, normal accommodation in [0,1] and well depth >= 0";
  return nullptr;
}

inline const char *Check(const DCLL& p) {
  if (!(p.alphaNormal>0 && p.alphaNormal<1 && p.alphaTangential>0 && p.alphaTangential<1))
    return "diffuse-CLL beam energy coefficients must be strictly between 0 and 1";
  for (const auto& scale : {p.diffuse,p.impulsive})
    if (!IsFinite(scale) || !(scale[0]>0 && scale[1]>0 && scale[2]>0))
      return "diffuse-CLL requires six finite positive velocity scales";
  if (!(std::isfinite(p.energyEV) && p.energyEV>0 && p.angleDeg>0 && p.angleDeg<90))
    return "diffuse-CLL requires positive beam energy and an incidence strictly between 0 and 90 degrees";
  return nullptr;
}

inline Vector Cross(const Vector& a,const Vector& b) {
  return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}

// The same frame builder is used at input validation and at a real hit.
// Roughness is fixed to the specimen. DCLL scales instead refer to the
// incident plane. Never rotate a rough specimen to follow each arrival.
struct Frame {
  Vector x,y,z;
  Vector Local(const Vector& v) const {return {Dot(v,x),Dot(v,y),Dot(v,z)};}
  Vector Mesh(const Vector& v) const {
    Vector result;
    for (int j=0;j<3;++j) result[j]=v[0]*x[j]+v[1]*y[j]+v[2]*z[j];
    return result;
  }
};

inline const char *Resolve(const Incident& hit,double mass,const Rough *rough,
                           const DCLL *beam,Frame& frame) {
  const auto &v=hit.velocity,&n=hit.normal;
  const double vn=Dot(v,n),speed=std::hypot(v[0],v[1],v[2]);
  if ((rough==nullptr)==(beam==nullptr) || !IsFinite(n) || std::abs(Dot(n,n)-1)>1e-12 ||
      !std::isfinite(speed) || !(vn<0 && mass>0 && std::isfinite(mass)))
    return "invalid beam, mass or outward unit normal";
  if (rough && std::abs(Dot(rough->principal,n))>1e-12)
    return "3D-RAW principal axis must be tangent to the specimen";

  // A cross product followed by a second cross product removes roundoff
  // normal to the tangent plane without subtracting nearly equal velocities.
  Vector y=Cross(n,rough ? rough->principal : v);
  const double length=std::hypot(y[0],y[1],y[2]);
  if (!(length>0 && std::isfinite(length))) return "degenerate beam tangent";
  if (beam) {
    // These tolerances allow only serialization and rotation roundoff.
    // No angular spread or extension to thermal inflow is inferred here.
    const double energy=0.5*mass*speed*speed/JoulesPerEV;
    const double angle=std::atan2(length,-vn)*180/Raw3D::PiValue;
    if (!(std::abs(energy/beam->energyEV-1)<=1e-10 && std::abs(angle-beam->angleDeg)<=1e-9))
      return "diffuse-CLL incident energy or angle differs from the declared beam";
  }
  for (double& c:y) c/=length;
  frame={Cross(y,n),y,n};
  return nullptr;
}

// Appar & Poovathingal, DOI 10.1016/j.ast.2025.111550, Table 2 and
// Appendix A. This is the explicitly named folded/independent interpretation
// of Figure 8. Fold the diffuse normal projection *before* adding the Rice
// radius. All three pairs use independent phases. Do not truncate the
// energy tail or resample based on energy. Adding velocity contributions
// is different from selecting one of two kernels by a Bernoulli draw.
// Input/output components follow Frame (in-plane, transverse, normal).
template<class UniformOpen>
Vector FoldedIndependent(const Vector& v,const DCLL& p,double cmp,UniformOpen& uniform) {
  Vector out{};
  for (int j=0;j<3;++j) {
    const double a=j==0 ? p.alphaNormal : p.alphaTangential;
    const double rd=std::sqrt(-std::log(uniform()));
    const double ri=std::sqrt(-a*std::log(uniform()));
    const double td=2*Raw3D::PiValue*uniform();
    const double ti=2*Raw3D::PiValue*uniform();
    double diffuse=rd*std::cos(td),impulsive=ri*std::cos(ti);
    if (j==0) {
      diffuse=std::abs(diffuse);
      impulsive=std::hypot(impulsive+std::sqrt(1-a)*v[2]/cmp,ri*std::sin(ti));
    }
    else if (j==1) impulsive+=std::sqrt(1-a)*v[0]/cmp;
    out[(j+2)%3]=cmp*(a*p.diffuse[j]*diffuse+(1-a)*p.impulsive[j]*impulsive);
  }
  return out;
}

// Only commit the new velocity after a complete physical exit. An unfinished
// history cannot be scored as adsorption, a thermal hit or a zero impulse.
template<class UniformOpen>
const char *Scatter(const Incident& hit,double mass,double temperature,
                    const Rough *rough,const DCLL *beam,UniformOpen& uniform,Vector& outgoing) {
  Frame frame;
  if (const char *error=Resolve(hit,mass,rough,beam,frame)) return error;
  if (!(temperature>0 && std::isfinite(temperature))) return "invalid beam wall temperature";
  const auto local=frame.Local(hit.velocity);
  Vector reflected;
  if (rough) {
    const auto result=Raw3D::ScatterInMaterialFrame(local,rough->slopes,mass,temperature,
        static_cast<std::size_t>(rough->limit),uniform);
    if (result.status==Raw3D::Status::CollisionLimit)
      return "3D-RAW max_collisions exhausted with unresolved history";
    if (result.status!=Raw3D::Status::Escaped) return "3D-RAW microscopic collision failed";
    reflected=result.velocity;
  }
  else {
    const double cmp=std::sqrt(2*Raw3D::Boltzmann*temperature/mass);
    reflected=FoldedIndependent(local,*beam,cmp,uniform);
  }
  const auto result=frame.Mesh(reflected);
  if (!IsFinite(result) || !(Dot(result,hit.normal)>0)) return "invalid scattered beam velocity";
  outgoing=result;
  return nullptr;
}
}
#endif
