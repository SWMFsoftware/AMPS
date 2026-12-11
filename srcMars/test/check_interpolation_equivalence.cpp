// V1 (initialization acceleration, 2026-12-11): bitwise equivalence of the
// production atmosphere lookups with the pre-change interpolation.
//
// Production code under test (srcMars/MTGCM.h, srcMars/AtmospherePoint.h):
//   cDataSetMTGCM::Interpolate(double*), ::Interpolate(SphericalPoint),
//   ::Locate + ::Interpolate(Location), and cAtmospherePoint::Value.
// Oracle: the body of cDataSetMTGCM::Interpolate as it was at commit 919e846,
// copied verbatim below (members qualified by g.). It is the definition of
// the frozen behaviour that the change must preserve bit for bit; it is not a
// physical reference.
//
// Data: the M-GITM files given on the command line, loaded with the
// production reader and the field set and extrapolation modes of ReadMTGCM.
//   check_interpolation_equivalence RESULT.json hotc:FILE... permax2:FILE...
// Every file is checked with both planet radii used by the Mars builds
// (3388250 m for Hot C, 3396000 m for Hot O), so the PDCO2 map case
// (PERMAX2 with the Hot C radius) is covered as well.
//
// Points (m, planet-centred native frame):
//   * every grid node, the centre of every grid cell, and each node moved by
//     one ulp in each Cartesian coordinate, at all altitudes;
//   * the poles, the longitude seam on both sides, the bottom and top layers
//     and points below the grid;
//   * 10^7 random points: uniform direction, altitude from 20 km below the
//     grid to 1500 km above its top (fixed seed).
// For each point every field is compared through Interpolate(double*); the
// point object is compared field by field in forward and reverse order, and
// across two files with different axes (other radius) to exercise its
// fallback. PASS requires zero differing bits.
#include "AtmospherePoint.h"

#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <memory>
#include <random>
#include <string>
#include <vector>

class cMTGCMInterpolationOracle {
public:
  static double Interpolate(cDataSetMTGCM& g,const cDataSetMTGCM::SphericalPoint& point);
  // Whether the production lookup of g returns the lower-node sample directly.
  static bool FastPath(const cDataSetMTGCM& g) { return g.flatData && g.lowerNodeExact; }
};

// ---- verbatim body of cDataSetMTGCM::Interpolate(const SphericalPoint&) at 919e846,
// with member names qualified by g. (generated; do not edit by hand) ----
double cMTGCMInterpolationOracle::Interpolate(cDataSetMTGCM& g,const cDataSetMTGCM::SphericalPoint& point) {
    const double r=point.radius,Lon=point.longitude,Lat=point.latitude;
    double res;
    int iAlt,iLon,iLat;
    bool AboveDomainLimit=false;
    double cAlt,cLon,cLat;

    iAlt=(int)((r-g.PlanetRadius-g.minAltitude)/g.dAltitude);
    iLon=(int)((Lon-g.lonMin)/g.dLon);
    iLat=(int)((Lat-g.latMin)/g.dLat);

    cAlt=(r-g.PlanetRadius-g.minAltitude)/g.dAltitude-iAlt;
    cLon=(Lon-g.lonMin)/g.dLon-iLon;
    cLat=(Lat-g.latMin)/g.dLat-iLat;

    if (iLat<0) iLat=0,cLat=0.0;
    if (iLat>=g.nLatitudePoints-1) iLat=g.nLatitudePoints-2,cLat=1.0;

    if (iLon<0) iLon=0,cLon=0.0;
    if (iLon>=g.nLongitudePoints-1) iLon=g.nLongitudePoints-2,cLon=1.0;

    if (iAlt<0) {
      if (g.ExeptionHandlerMode==_MTGCM_INTERPOLATION_EXEPTION_HANDLING_MODE__RETURN_ZERO_) return 0.0;
      exit(__LINE__,__FILE__,"Error: the point is below the lower boundary");
    }

    if (iAlt>=g.nAltitudePoints-1) AboveDomainLimit=true,iAlt=g.nAltitudePoints-1;
    else {
      for (int i=0;i<2;i++) for (int j=0;j<2;j++) if (g.DataBuffer[iAlt+1][iLat+i][iLon+j]>_TGCM_VALID_VALUE_LIMIT_) AboveDomainLimit=true;
    }


    if (AboveDomainLimit==false) {
      //!!!!! Linear interpolation with the altitude, Latitude and Longitude


cAlt=0.0,cLon=0.0,cLat=0.0;


      res=(1.0-cAlt)*((1.0-cLon)*(1.0-cLat)*g.DataBuffer[iAlt][iLat][iLon]+cLon*(1.0-cLat)*g.DataBuffer[iAlt][iLat][iLon+1]+(1.0-cLon)*cLat*g.DataBuffer[iAlt][iLat+1][iLon]+cLon*cLat*g.DataBuffer[iAlt][iLat+1][iLon+1]) +
          cAlt*((1.0-cLon)*(1.0-cLat)*g.DataBuffer[iAlt+1][iLat][iLon]+cLon*(1.0-cLat)*g.DataBuffer[iAlt+1][iLat][iLon+1]+(1.0-cLon)*cLat*g.DataBuffer[iAlt+1][iLat+1][iLon]+cLon*cLat*g.DataBuffer[iAlt+1][iLat+1][iLon+1]);

    }
    else { //the point is above the domain - use case dependent vertical interpolation
      int i,j,iAltInit=iAlt;
      double c=0.0,c1=0.0;
      const bool useUpperCache=iAltInit==g.nAltitudePoints-1 && !g.upperScaleHeights.empty() &&
                               g.OutsideDomainInterpolationMode==g.cachedInterpolationMode;

      for (res=0.0,i=0;i<2;i++) for (j=0;j<2;j++) {
        c=(i==0) ? (1.0-cLon) : cLon;
        c*=((j==0) ? (1.0-cLat) : cLat);

        iAlt=iAltInit;

        switch (g.OutsideDomainInterpolationMode) {
        case _MTGCM_INTERPOLATION_MODE_VERTICAL_SCALE_HIGHT_:
        case _MTGCM_INTERPOLATION_MODE_VERTICAL_SCALE_HIGHT__FORCE_POSITIVE_: {
          const auto scale=useUpperCache ? g.upperScaleHeights[(iLat+j)*g.nLongitudePoints+iLon+i]
                                        : g.FindVerticalScale(iAltInit,iLat+j,iLon+i);
          if (scale.rejectedNegativeSlope && !g.NegativeScaleHightFound) {
            g.NegativeScaleHightFound=true;
            printf("WARNING:  Negative value of the scale height is found by MTGCM interpolation procedure (filename is %s)\n",g.DataFileName);
          }
          iAlt=scale.altitudeIndex;
          if (iAlt<0) {
            if (g.ExeptionHandlerMode==_MTGCM_INTERPOLATION_EXEPTION_HANDLING_MODE__RETURN_ZERO_) return 0.0;
            exit(__LINE__,__FILE__,"Error: iAlt is out of the range");
          }
          // Preserve the original altitude arithmetic and corner summation.
          c1=g.DataBuffer[iAlt][iLat+j][iLon+i]*exp(-scale.slope*(r-g.PlanetRadius-g.minAltitude-iAlt*g.dAltitude));
          break;
        }
        case _MTGCM_INTERPOLATION_MODE_VERTICAL_CONSTANT_:
          for (;iAlt>=0;iAlt--) if ((c1=g.DataBuffer[iAlt][iLat+j][iLon+i])<_TGCM_VALID_VALUE_LIMIT_) break;

          if (iAlt<0) {
            if (g.ExeptionHandlerMode==_MTGCM_INTERPOLATION_EXEPTION_HANDLING_MODE__RETURN_ZERO_) return 0.0;
            exit(__LINE__,__FILE__,"Error: iAlt is out of the range");
          }
          break;
        default:
          exit(__LINE__,__FILE__,"Error: option is not recognized");
        }

        res+=c*c1;
      }

    }
//	double testrand=rnd();
//	printf("%i",testrand);
  //        exit(__LINE__,__FILE__,"test");
    return res;
  }
// ---- end of the verbatim body ----

namespace {
struct Atmosphere {
  std::string label;
  std::vector<std::unique_ptr<cDataSetMGITM>> fields;
};

// The field set and modes of newMars::ReadMTGCM (Mars.h).
std::unique_ptr<Atmosphere> Load(const std::string& file,bool hotCarbon,double radius,const std::string& label) {
  auto atmosphere=std::make_unique<Atmosphere>();
  atmosphere->label=label;
  std::vector<int> variables={_Te_MGITM_,_Tn_MGITM_,_Ti_MGITM_,_nO2P_MGITM_,_Ne_MGITM_,_nO_MGITM_,
                              _nCO2_MGITM_,_nCO_MGITM_,_nN2_MGITM_,_UN_MGITM_,_VN_MGITM_,_WN_MGITM_};
  if (hotCarbon) variables.push_back(_nCOP_MGITM_);
  std::vector<cDataSetMGITM::Field> request;
  for (int variable : variables) {
    atmosphere->fields.push_back(std::make_unique<cDataSetMGITM>());
    auto& grid=*atmosphere->fields.back();
    const bool density=(variable>=_nCO2_MGITM_ && variable<=_Ne_MGITM_) || variable==_nCOP_MGITM_;
    grid.PlanetRadius=radius;
    grid.OutsideDomainInterpolationMode=density ? _MTGCM_INTERPOLATION_MODE_VERTICAL_SCALE_HIGHT__FORCE_POSITIVE_
                                                : _MTGCM_INTERPOLATION_MODE_VERTICAL_CONSTANT_;
    request.push_back({variable,&grid});
  }
  cDataSetMGITM::ReadFields(file.c_str(),hotCarbon,request);
  return atmosphere;
}

struct Tally {
  uint64_t comparisons=0,differences=0,below=0,inside=0,above=0;
  void Report(const std::string& label,double* x,double expected,double got) {
    ++differences;
    if (differences<=10) {
      std::cerr.precision(17);
      std::cerr<<label<<" differs at x=("<<x[0]<<","<<x[1]<<","<<x[2]<<"): oracle "<<expected<<", new "<<got<<"\n";
    }
  }
};

bool SameBits(double a,double b) { return std::memcmp(&a,&b,sizeof a)==0; }

void CheckPoint(Atmosphere& atmosphere,Atmosphere& other,double* x,Tally& tally) {
  auto& first=*atmosphere.fields.front();
  const double radius=cDataSetMTGCM::RadiusAt(x);
  const double height=radius-first.PlanetRadius-first.minAltitude;
  if (height<0) ++tally.below; else if (height>=first.maxAltitude-first.minAltitude) ++tally.above; else ++tally.inside;

  std::vector<double> expected;
  for (auto& field : atmosphere.fields) {
    const double oracle=cMTGCMInterpolationOracle::Interpolate(*field,field->CoordinatesAt(x,radius));
    expected.push_back(oracle);
    const double direct=field->Interpolate(x);
    ++tally.comparisons;
    if (!SameBits(oracle,direct)) tally.Report(atmosphere.label+" Interpolate(x)",x,oracle,direct);
  }
  // Point object, forward and reverse order (memo and shared location).
  cAtmospherePoint forward(x),reverse(x);
  for (size_t i=0;i<atmosphere.fields.size();++i) {
    const double got=forward.Value(*atmosphere.fields[i]);
    ++tally.comparisons;
    if (!SameBits(expected[i],got)) tally.Report(atmosphere.label+" point forward",x,expected[i],got);
  }
  for (size_t i=atmosphere.fields.size();i-->0;) {
    const double got=reverse.Value(*atmosphere.fields[i]);
    ++tally.comparisons;
    if (!SameBits(expected[i],got)) tally.Report(atmosphere.label+" point reverse",x,expected[i],got);
  }
  // Mixed axes: locate on the other atmosphere first, then this one.
  cAtmospherePoint mixed(x);
  auto& foreign=*other.fields.front();
  const double foreignExpected=cMTGCMInterpolationOracle::Interpolate(foreign,foreign.CoordinatesAt(x,radius));
  const double foreignGot=mixed.Value(foreign);
  ++tally.comparisons;
  if (!SameBits(foreignExpected,foreignGot)) tally.Report(other.label+" point mixed",x,foreignExpected,foreignGot);
  for (size_t i=0;i<atmosphere.fields.size();++i) {
    const double got=mixed.Value(*atmosphere.fields[i]);
    ++tally.comparisons;
    if (!SameBits(expected[i],got)) tally.Report(atmosphere.label+" point mixed",x,expected[i],got);
  }
}

void Spherical(double r,double lat,double lon,double* x) {
  x[0]=r*cos(lat)*cos(lon); x[1]=r*cos(lat)*sin(lon); x[2]=r*sin(lat);
}

void CheckAtmosphere(Atmosphere& atmosphere,Atmosphere& other,Tally& tally) {
  auto& g=*atmosphere.fields.front();
  const double base=g.PlanetRadius+g.minAltitude;
  double x[3];
  // Nodes, one-ulp neighbours and cell centres.
  for (long a=0;a<g.nAltitudePoints;++a) for (long b=0;b<g.nLatitudePoints;++b) for (long c=0;c<g.nLongitudePoints;++c) {
    Spherical(base+a*g.dAltitude,g.latMin+b*g.dLat,g.lonMin+c*g.dLon,x);
    CheckPoint(atmosphere,other,x,tally);
    for (int axis=0;axis<3;++axis) for (double direction : {-1.0,1.0}) {
      double y[3]={x[0],x[1],x[2]};
      y[axis]=std::nextafter(y[axis],direction*1e300);
      CheckPoint(atmosphere,other,y,tally);
    }
    Spherical(base+(a+0.5)*g.dAltitude,g.latMin+(b+0.5)*g.dLat,g.lonMin+(c+0.5)*g.dLon,x);
    CheckPoint(atmosphere,other,x,tally);
  }
  // Poles, seam, layers at the edges, below the grid.
  for (double r : {base-1.0,base,base+0.5*g.dAltitude,g.PlanetRadius+g.maxAltitude,
                   g.PlanetRadius+g.maxAltitude+1.0,g.PlanetRadius+g.maxAltitude+5e5}) {
    for (double z : {1.0,-1.0}) { x[0]=0; x[1]=0; x[2]=z*r; CheckPoint(atmosphere,other,x,tally); }
    for (double y : {0.0,-0.0,1e-9,-1e-9,1e-300,-1e-300}) for (double sign : {1.0,-1.0}) {
      x[0]=sign*r; x[1]=y; x[2]=0.25*r; CheckPoint(atmosphere,other,x,tally);
    }
  }
  // Random points (fixed seed).
  std::mt19937_64 random(20261211);
  std::uniform_real_distribution<double> unit(0.0,1.0);
  const double low=base-2e4,high=g.PlanetRadius+g.maxAltitude+1.5e6;
  for (int n=0;n<10000000;++n) {
    const double z=2*unit(random)-1,phi=2*Pi*unit(random),r=low+(high-low)*unit(random);
    const double s=std::sqrt(1-z*z);
    x[0]=r*s*cos(phi); x[1]=r*s*sin(phi); x[2]=r*z;
    CheckPoint(atmosphere,other,x,tally);
  }
}
}

int main(int argc,char** argv) {
  if (argc<3) { std::cerr<<"usage: "<<argv[0]<<" RESULT.json hotc:FILE|permax2:FILE ...\n"; return 2; }
  std::vector<std::unique_ptr<Atmosphere>> atmospheres;
  for (int i=2;i<argc;++i) {
    const std::string arg=argv[i];
    const bool hotCarbon=arg.rfind("hotc:",0)==0;
    if (!hotCarbon && arg.rfind("permax2:",0)!=0) { std::cerr<<"bad argument "<<arg<<"\n"; return 2; }
    const std::string file=arg.substr(arg.find(':')+1);
    for (double radius : {3388250.0,3396000.0})
      atmospheres.push_back(Load(file,hotCarbon,radius,file+" R="+std::to_string(radius)));
  }
  std::ofstream result(argv[1]);
  result<<"{\n  \"test\": \"V1 interpolation equivalence\",\n  \"cases\": [\n";
  uint64_t differences=0;
  for (size_t i=0;i<atmospheres.size();++i) {
    // Each radius variant is paired with the other radius of the same file.
    auto& other=*atmospheres[i^1];
    Tally tally;
    CheckAtmosphere(*atmospheres[i],other,tally);
    differences+=tally.differences;
    auto& g=*atmospheres[i]->fields.front();
    int fast=0;
    for (auto& field : atmospheres[i]->fields) fast+=cMTGCMInterpolationOracle::FastPath(*field);
    result<<"    {\"atmosphere\": \""<<atmospheres[i]->label<<"\", \"fields\": "<<atmospheres[i]->fields.size()<<", \"fast_path_fields\": "<<fast
          <<", \"grid\": ["<<g.nAltitudePoints<<","<<g.nLatitudePoints<<","<<g.nLongitudePoints<<"]"
          <<", \"comparisons\": "<<tally.comparisons<<", \"differences\": "<<tally.differences
          <<", \"points_below\": "<<tally.below<<", \"points_inside\": "<<tally.inside<<", \"points_above\": "<<tally.above<<"}"
          <<(i+1<atmospheres.size() ? ",\n" : "\n");
    std::cout<<atmospheres[i]->label<<": "<<tally.comparisons<<" comparisons, "<<tally.differences<<" differences\n";
  }
  result<<"  ],\n  \"status\": \""<<(differences==0 ? "PASS" : "FAIL")<<"\"\n}\n";
  std::cout<<(differences==0 ? "PASS" : "FAIL")<<"\n";
  return differences==0 ? 0 : 1;
}
