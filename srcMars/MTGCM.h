//==========================================================================
//$Id: MTGCM.h,v 1.2 2016/09/11 20:39:17 yunilee Exp $
//==========================================================================
//the class provides reading and interpolation of data produced by MTGCM model

#ifndef _MTGCM_
#define _MTGCM_

#include <stdio.h>
#include <stdlib.h>
#include <vector>
#include <string>
#include <cstring>
#include <list>
#include <math.h>
#include <cmath>
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>
#include <time.h>
#include <iostream>
#include <iostream>
#include <fstream>
#include <time.h>

#include "specfunc.h"
#include "ifileopr.h"


#define _MTGCM_READER_STRING_LENGTH_ 2000

//the exeption handling modes
#define _MTGCM_INTERPOLATION_EXEPTION_HANDLING_MODE__RETURN_ZERO_  0
#define _MTGCM_INTERPOLATION_EXEPTION_HANDLING_MODE__ERROR_EXIT_   1

//interpolation modes at locations where holes in the data file are detected
#define _MTGCM_INTERPOLATION_MODE_UNDEFINED_                             -1
#define _MTGCM_INTERPOLATION_MODE_VERTICAL_SCALE_HIGHT_                   0
#define _MTGCM_INTERPOLATION_MODE_VERTICAL_CONSTANT_                      1
#define _MTGCM_INTERPOLATION_MODE_VERTICAL_SCALE_HIGHT__FORCE_POSITIVE_   2

#define _TGCM_VALID_VALUE_LIMIT_ 1.0E35

#define Pi 3.14159265358979323846264338327950288419716939937510582

class cDataSetMTGCM {
  struct VerticalScale {
    double slope;
    int altitudeIndex;
    bool rejectedNegativeSlope;
  };

  std::vector<VerticalScale> upperScaleHeights;
  int cachedInterpolationMode = _MTGCM_INTERPOLATION_MODE_UNDEFINED_;

  // Direct view of the samples, set by PrepareFastLookup() only when every
  // DataBuffer[iAlt][iLat] row starts at base+(iAlt*nLat+iLat)*nLon, i.e. the
  // pointer tables describe one contiguous [alt][lat][lon] block. Fixtures that
  // assign DataBuffer by hand keep flatData==nullptr and the legacy lookups.
  const double* flatData = nullptr;
  // True when every sample is finite and none is -0.0. Inside the grid the
  // legacy formula then returns the lower-node sample bit for bit (see
  // InGridValue), so that sample can be returned directly.
  bool lowerNodeExact = false;

  // The verbatim pre-2026-12-11 Interpolate() used as the equivalence oracle
  // by srcMars/test/check_interpolation_equivalence.cpp. Not used in runs.
  friend class cMTGCMInterpolationOracle;

  void PrepareFastLookup() {
    flatData=nullptr;
    lowerNodeExact=false;
    if (DataBuffer==NULL || nAltitudePoints<=0 || nLatitudePoints<=0 || nLongitudePoints<=0) return;
    const double* base=DataBuffer[0][0];
    for (long int a=0;a<nAltitudePoints;++a) for (long int b=0;b<nLatitudePoints;++b)
      if (DataBuffer[a][b]!=base+(a*nLatitudePoints+b)*nLongitudePoints) return;
    flatData=base;
    lowerNodeExact=true;
    const long int count=nAltitudePoints*nLatitudePoints*nLongitudePoints;
    for (long int i=0;i<count;++i)
      if (!std::isfinite(base[i]) || (base[i]==0.0 && std::signbit(base[i]))) {
        lowerNodeExact=false;
        break;
      }
  }

  // Sample at an in-grid node with the legacy arithmetic. Interpolate()
  // zeroes all three weights inside the grid (historical AMPS behaviour,
  // shared with srcVenus and srcExo), so this is 1*D000 plus seven 0*D
  // products. For finite samples and D000 != -0.0 that sum is D000 exactly.
  double InGridValue(int iAlt,int iLat,int iLon) const {
    if (flatData && lowerNodeExact)
      return flatData[(iAlt*nLatitudePoints+iLat)*nLongitudePoints+iLon];
    const double cAlt=0.0,cLon=0.0,cLat=0.0;
    return (1.0-cAlt)*((1.0-cLon)*(1.0-cLat)*DataBuffer[iAlt][iLat][iLon]+cLon*(1.0-cLat)*DataBuffer[iAlt][iLat][iLon+1]+(1.0-cLon)*cLat*DataBuffer[iAlt][iLat+1][iLon]+cLon*cLat*DataBuffer[iAlt][iLat+1][iLon+1]) +
           cAlt*((1.0-cLon)*(1.0-cLat)*DataBuffer[iAlt+1][iLat][iLon]+cLon*(1.0-cLat)*DataBuffer[iAlt+1][iLat][iLon+1]+(1.0-cLon)*cLat*DataBuffer[iAlt+1][iLat+1][iLon]+cLon*cLat*DataBuffer[iAlt+1][iLat+1][iLon+1]);
  }

  // True when a corner of the upper layer holds a fill value (legacy test).
  bool UpperCornerUndefined(int iAlt,int iLat,int iLon) const {
    if (flatData) {
      const double* corner=flatData+((iAlt+1)*nLatitudePoints+iLat)*nLongitudePoints+iLon;
      for (int i=0;i<2;i++) for (int j=0;j<2;j++)
        if (corner[i*nLongitudePoints+j]>_TGCM_VALID_VALUE_LIMIT_) return true;
      return false;
    }
    bool undefined=false;
    for (int i=0;i<2;i++) for (int j=0;j<2;j++) if (DataBuffer[iAlt+1][iLat+i][iLon+j]>_TGCM_VALID_VALUE_LIMIT_) undefined=true;
    return undefined;
  }

  VerticalScale FindVerticalScale(int iAlt, int iLat, int iLon) const {
    double slope;
    bool rejectedNegativeSlope = false;
    do {
      // Keep the legacy downward search for a defined sample and two positive
      // densities. Holes can start this search at a lower layer than the top.
      for (;iAlt>0;iAlt--) if (DataBuffer[iAlt][iLat][iLon]<_TGCM_VALID_VALUE_LIMIT_) break;
      for (;iAlt>0;iAlt--) if (DataBuffer[iAlt][iLat][iLon]>0.0 &&
                             DataBuffer[iAlt-1][iLat][iLon]>0.0) break;

      slope=(iAlt!=0) ? -1.0/dAltitude*log(DataBuffer[iAlt][iLat][iLon]/DataBuffer[iAlt-1][iLat][iLon]) : 0.0;
      if (OutsideDomainInterpolationMode==_MTGCM_INTERPOLATION_MODE_VERTICAL_SCALE_HIGHT__FORCE_POSITIVE_ &&
          slope<0.0) {
        rejectedNegativeSlope=true;
        if (--iAlt<=0) return {0.0,-1,true};
      } else {
        break;
      }
    } while (true);
    return {slope,iAlt,rejectedNegativeSlope};
  }

protected:
  void PrepareUpperScaleHeights() {
    // Both readers call this once the samples are loaded. Bind the direct
    // lookup first: it applies to every interpolation mode.
    PrepareFastLookup();
    upperScaleHeights.clear();
    cachedInterpolationMode=OutsideDomainInterpolationMode;
    if (nAltitudePoints<=0 ||
        (cachedInterpolationMode!=_MTGCM_INTERPOLATION_MODE_VERTICAL_SCALE_HIGHT_ &&
         cachedInterpolationMode!=_MTGCM_INTERPOLATION_MODE_VERTICAL_SCALE_HIGHT__FORCE_POSITIVE_)) return;

    // All queries above this dataset start in the same top layer. Resolve
    // its reference index and logarithmic slope once per horizontal column.
    // Interpolation still reports invalid columns or negative slopes when a
    // query actually reaches them. The prepared table is read-only in use.
    upperScaleHeights.reserve(nLatitudePoints*nLongitudePoints);
    for (int iLat=0;iLat<nLatitudePoints;++iLat)
      for (int iLon=0;iLon<nLongitudePoints;++iLon)
        upperScaleHeights.push_back(FindVerticalScale(nAltitudePoints-1,iLat,iLon));
  }

public:
  struct SphericalPoint {
    double radius;
    double latitude;
    double longitude;
  };

  char Label[_MTGCM_READER_STRING_LENGTH_],DataFileName[_MTGCM_READER_STRING_LENGTH_];
  long int nAltitudePoints,nLongitudePoints,nLatitudePoints;
  double minAltitude,maxAltitude,dAltitude;
  double *LongitudeCoordinates,*LatitudeCoordinates;
  double dLon,dLat,lonMin,lonMax,latMin,latMax;
  double ***DataBuffer;
  int nLonFileLines,nLatFileLines;

  double PlanetRadius;  //the radius of the planer
  int OutsideDomainInterpolationMode;

  //the exeption handler mode
  int ExeptionHandlerMode;

  //Warning flags
  bool NegativeScaleHightFound;
  bool PrintWarningMessage__DataSetNotLoaded;


  cDataSetMTGCM() {
    sprintf(Label,"\n");
    nAltitudePoints=0,nLongitudePoints=0,nLatitudePoints=0;
    minAltitude=0,maxAltitude=0,dAltitude=0;
    LongitudeCoordinates=NULL,LatitudeCoordinates=NULL;
    dLon=0.0,dLat=0.0,lonMin=0.0,lonMax=0.0,latMin=0.0,latMax=0.0;
    DataBuffer=NULL;
    nLonFileLines=0,nLatFileLines=0;
    PlanetRadius=-1.0;
    OutsideDomainInterpolationMode=_MTGCM_INTERPOLATION_MODE_UNDEFINED_;
    ExeptionHandlerMode=_MTGCM_INTERPOLATION_EXEPTION_HANDLING_MODE__RETURN_ZERO_;

    NegativeScaleHightFound=false;
    PrintWarningMessage__DataSetNotLoaded=false;
  }

  void ReadDataFile(const char *fname) {
    CiFileOperations ifile;
    char *endptr,str[_MTGCM_READER_STRING_LENGTH_],str1[_MTGCM_READER_STRING_LENGTH_];
    double h,hLast=0.0,c,lonLast=0.0,latLast=0.0;
    int nx,ny,i,j,offset;

    if (fname==NULL) exit(__LINE__,__FILE__,"Error: the MTGCM data file name is null");

    const size_t DataFileNameLength=std::strlen(fname);
    if (DataFileNameLength>=sizeof(DataFileName)) {
      exit(__LINE__,__FILE__,"Error: the MTGCM data file name is too long");
    }

    std::memcpy(DataFileName,fname,DataFileNameLength+1);

    //check initialization of the basic parameters:
    if (PlanetRadius<0.0) exit(__LINE__,__FILE__,"Error: the planet radiaus is not initialized");
    if (OutsideDomainInterpolationMode==_MTGCM_INTERPOLATION_MODE_UNDEFINED_) exit(__LINE__,__FILE__,"Error: the outside domain interpolation mode is not defined");

    ifile.openfile(fname);
    ifile.GetInputStr(Label,_MTGCM_READER_STRING_LENGTH_);

    minAltitude=-1,maxAltitude=-1,dAltitude=-1;

    //first pass through the file: load LongitudeCoordinates,LatitudeCoordinates; deternime nAltitudePoints
    while (ifile.eof()==false) {
      if (ifile.GetInputStr(str,_MTGCM_READER_STRING_LENGTH_)==false) break;
      ifile.CutInputStr(str1,str);

      if (strcmp("NX",str1)==0) {
        ifile.CutInputStr(str1,str);
        nx=strtol(str1,&endptr,10);

        if (nLongitudePoints==0) {
          nLongitudePoints=nx;
          ifile.GetInputStr(str,_MTGCM_READER_STRING_LENGTH_);
          nLonFileLines=1;

          LongitudeCoordinates=new double[nx];

          for (i=0;i<nLongitudePoints;i++) {
            if (strcmp("",str)==0) {
              ifile.GetInputStr(str,_MTGCM_READER_STRING_LENGTH_);
              nLonFileLines++;
            }

            ifile.CutInputStr(str1,str);
            c=strtod(str1,&endptr)/180.0*Pi;
            LongitudeCoordinates[i]=c;

            if (i==0) {
              lonMin=c;
            }
            else {
              if (i==1) dLon=c-lonLast;

              if (fabs(dLon-c+lonLast)>1.0E-5*dLon) exit(__LINE__,__FILE__,"Error: non uniform distribution of longitude points");
              if (i==nLongitudePoints-1) lonMax=c;
            }

            lonLast=c;
          }
        }
        else if (nLongitudePoints!=nx) exit(__LINE__,__FILE__,"Error: nx is not consistent");
      }
      else if (strcmp("NY",str1)==0) {
        ifile.CutInputStr(str1,str);
        ny=strtol(str1,&endptr,10);

        if (nLatitudePoints==0) {
          nLatitudePoints=ny;
          ifile.GetInputStr(str,_MTGCM_READER_STRING_LENGTH_);
          nLatFileLines=1;

          LatitudeCoordinates=new double[ny];

          for (i=0;i<nLatitudePoints;i++) {
            if (strcmp("",str)==0) {
              ifile.GetInputStr(str,_MTGCM_READER_STRING_LENGTH_);
              nLatFileLines++;
            }

            ifile.CutInputStr(str1,str);
            c=strtod(str1,&endptr)/180.0*Pi;
            LatitudeCoordinates[i]=c;

            if (i==0) {
              latMin=c;
            }
            else {
              if (i==1) dLat=c-latLast;

              if (fabs(dLat-c+latLast)>1.0E-5*dLat) exit(__LINE__,__FILE__,"Error: non uniform distribution of longitude points");
              if (i==nLatitudePoints-1) latMax=c;
            }

            latLast=c;
          }

        }
        else if (nLatitudePoints!=ny) exit(__LINE__,__FILE__,"Error: ny is not consistent");
      }
      else if (strcmp("UT",str1)==0) {
        ifile.CutInputStr(str1,str);
        ifile.CutInputStr(str1,str);
        ifile.CutInputStr(str1,str);

        h=strtod(str1,&endptr)*1.0E3;

        if ((h<minAltitude)||(minAltitude<0.0)) minAltitude=h;
        if ((h>maxAltitude)||(maxAltitude<0.0)) maxAltitude=h;

        if (nAltitudePoints==0) dAltitude=h,hLast=h;
        else if (nAltitudePoints==1) dAltitude=h-dAltitude,hLast=h;
        else {
          if (fabs(h-hLast-dAltitude)>1.0E-5*dAltitude) exit(__LINE__,__FILE__,"Error: dAlt is ont uniform");
          hLast=h;
        }

        nAltitudePoints++;
      }
    }


    //allocate the data buffer: DataBuffer[nAltitude][nLatitude][nLongitude];
    DataBuffer=new double** [nAltitudePoints];

    DataBuffer[0]=new double* [nAltitudePoints*nLatitudePoints];
    for (i=1;i<nAltitudePoints;i++) DataBuffer[i]=i*nLatitudePoints+DataBuffer[0];

    DataBuffer[0][0]=new double [nAltitudePoints*nLatitudePoints*nLongitudePoints];

    for (offset=0,i=0;i<nAltitudePoints;i++) for (j=0;j<nLatitudePoints;j++) {
      DataBuffer[i][j]=offset+DataBuffer[0][0];
      offset+=nLongitudePoints;
    }

    //rewind the file and read the data set
    int iAlt=0,iLat=0,iLon=0;

    ifile.rewindfile();

    while (ifile.eof()==false) {
      if (ifile.GetInputStr(str,_MTGCM_READER_STRING_LENGTH_)==false) break;
      ifile.CutInputStr(str1,str);

      if (strcmp("NY",str1)==0) {
        for (i=0;i<nLatFileLines;i++) ifile.GetInputStr(str,_MTGCM_READER_STRING_LENGTH_);

        ifile.GetInputStr(str,_MTGCM_READER_STRING_LENGTH_);

        for (iLat=0;iLat<nLatitudePoints;iLat++) for (iLon=0;iLon<nLongitudePoints;iLon++) {
          if (strcmp("",str)==0) ifile.GetInputStr(str,_MTGCM_READER_STRING_LENGTH_);

          ifile.CutInputStr(str1,str);
          DataBuffer[iAlt][iLat][iLon]=strtod(str1,&endptr);
        }

        ++iAlt;
      }
    }

    ifile.closefile();
    PrepareUpperScaleHeights();
  }


  //==========================================================================
  //determine wether the value of the point can be determined
  bool DataValueDefined(double radius) {
    if ((nAltitudePoints==0)||(nLatitudePoints==0)||(nLongitudePoints==0)) {
      if (PrintWarningMessage__DataSetNotLoaded==false) {
        printf("WARNINIG: MTGCM interpolation module is accesssed before reading the dataset[file=%s, line=%i]\n",__FILE__,__LINE__);
        PrintWarningMessage__DataSetNotLoaded=true;
      }

      return false;
    }

    return radius-PlanetRadius-minAltitude>0.0;
  }

  bool DataValueDefined(double* x) { return DataValueDefined(RadiusAt(x)); }

  static double RadiusAt(const double* x) {
    return sqrt(x[0]*x[0]+x[1]*x[1]+x[2]*x[2]);
  }

  // Separate coordinate mapping from the field lookup so fields from the
  // same native grid can share one spherical conversion per sample point.
  SphericalPoint CoordinatesAt(const double* x, double radius) const {
    const double Lat=asin(x[2]/radius);
    double Lon;
    if (x[0]*x[0]+x[1]*x[1]<1.0E-20*x[2]*x[2]) Lon=0.0;
    else if (std::abs(lonMin)<1.0E-20) {
      // A grid with a 0-degree origin still covers both hemispheres. acos
      // alone folds negative y onto positive longitude. Keep input angles
      // within the native [0,2*pi) convention.
      Lon=atan2(x[1],x[0]);
      if (Lon<0.0) Lon+=2.0*Pi;
    }
    else {
      Lon=acos(x[0]/sqrt(x[0]*x[0]+x[1]*x[1]));
      // Preserve the native 2.5-degree-centred replay arithmetic, including
      // its historical tie convention at the seam.
      if (x[1]<1.0E-20 && lonMin>=1.0E-20) Lon=2.0*Pi-Lon;
    }
    return {radius,Lat,Lon};
  }

  // Retain the Cartesian entry point for callers interpolating one field.
  double Interpolate(double* x) { return Interpolate(CoordinatesAt(x,RadiusAt(x))); }

  double Interpolate(const SphericalPoint& point) { return Interpolate(Locate(point)); }

  // Grid cell of a point. The indices and the horizontal fractions use the
  // legacy arithmetic of Interpolate(), so one Location serves every field
  // whose axes are equal (SameAxes): fields read from one file share it.
  // radius in m; iAlt is not yet limited to the top layer; iLat and iLon are
  // clamped to the grid as before. The vertical fraction is not kept: the
  // in-grid lookup zeroes it and the above-grid branch does not use it.
  struct Location {
    double radius;
    int iAlt,iLat,iLon;
    double cLon,cLat;
  };

  Location Locate(const SphericalPoint& point) const {
    const double r=point.radius,Lon=point.longitude,Lat=point.latitude;
    Location l;
    l.radius=r;
    l.iAlt=(int)((r-PlanetRadius-minAltitude)/dAltitude);
    l.iLon=(int)((Lon-lonMin)/dLon);
    l.iLat=(int)((Lat-latMin)/dLat);

    l.cLon=(Lon-lonMin)/dLon-l.iLon;
    l.cLat=(Lat-latMin)/dLat-l.iLat;

    if (l.iLat<0) l.iLat=0,l.cLat=0.0;
    if (l.iLat>=nLatitudePoints-1) l.iLat=nLatitudePoints-2,l.cLat=1.0;

    if (l.iLon<0) l.iLon=0,l.cLon=0.0;
    if (l.iLon>=nLongitudePoints-1) l.iLon=nLongitudePoints-2,l.cLon=1.0;
    return l;
  }

  // Bitwise-equal axes, so that Locate() gives the same result for both.
  bool SameAxes(const cDataSetMTGCM& other) const {
    return PlanetRadius==other.PlanetRadius && minAltitude==other.minAltitude &&
           dAltitude==other.dAltitude && lonMin==other.lonMin && dLon==other.dLon &&
           latMin==other.latMin && dLat==other.dLat && nAltitudePoints==other.nAltitudePoints &&
           nLatitudePoints==other.nLatitudePoints && nLongitudePoints==other.nLongitudePoints;
  }

  double Interpolate(const Location& location) {
    const double r=location.radius,cLon=location.cLon,cLat=location.cLat;
    const int iLat=location.iLat,iLon=location.iLon;
    int iAlt=location.iAlt;
    double res;
    bool AboveDomainLimit=false;

    if (iAlt<0) {
      if (ExeptionHandlerMode==_MTGCM_INTERPOLATION_EXEPTION_HANDLING_MODE__RETURN_ZERO_) return 0.0;
      exit(__LINE__,__FILE__,"Error: the point is below the lower boundary");
    }

    if (iAlt>=nAltitudePoints-1) AboveDomainLimit=true,iAlt=nAltitudePoints-1;
    else AboveDomainLimit=UpperCornerUndefined(iAlt,iLat,iLon);

    if (AboveDomainLimit==false) {
      // Historical lookup: all three weights are zero inside the grid.
      res=InGridValue(iAlt,iLat,iLon);
    }
    else { //the point is above the domain - use case dependent vertical interpolation
      int i,j,iAltInit=iAlt;
      double c=0.0,c1=0.0;
      const bool useUpperCache=iAltInit==nAltitudePoints-1 && !upperScaleHeights.empty() &&
                               OutsideDomainInterpolationMode==cachedInterpolationMode;

      for (res=0.0,i=0;i<2;i++) for (j=0;j<2;j++) {
        c=(i==0) ? (1.0-cLon) : cLon;
        c*=((j==0) ? (1.0-cLat) : cLat);

        iAlt=iAltInit;

        switch (OutsideDomainInterpolationMode) {
        case _MTGCM_INTERPOLATION_MODE_VERTICAL_SCALE_HIGHT_:
        case _MTGCM_INTERPOLATION_MODE_VERTICAL_SCALE_HIGHT__FORCE_POSITIVE_: {
          const auto scale=useUpperCache ? upperScaleHeights[(iLat+j)*nLongitudePoints+iLon+i]
                                        : FindVerticalScale(iAltInit,iLat+j,iLon+i);
          if (scale.rejectedNegativeSlope && !NegativeScaleHightFound) {
            NegativeScaleHightFound=true;
            printf("WARNING:  Negative value of the scale height is found by MTGCM interpolation procedure (filename is %s)\n",DataFileName);
          }
          iAlt=scale.altitudeIndex;
          if (iAlt<0) {
            if (ExeptionHandlerMode==_MTGCM_INTERPOLATION_EXEPTION_HANDLING_MODE__RETURN_ZERO_) return 0.0;
            exit(__LINE__,__FILE__,"Error: iAlt is out of the range");
          }
          // Preserve the original altitude arithmetic and corner summation.
          c1=DataBuffer[iAlt][iLat+j][iLon+i]*exp(-scale.slope*(r-PlanetRadius-minAltitude-iAlt*dAltitude));
          break;
        }
        case _MTGCM_INTERPOLATION_MODE_VERTICAL_CONSTANT_:
          for (;iAlt>=0;iAlt--) if ((c1=DataBuffer[iAlt][iLat+j][iLon+i])<_TGCM_VALID_VALUE_LIMIT_) break;

          if (iAlt<0) {
            if (ExeptionHandlerMode==_MTGCM_INTERPOLATION_EXEPTION_HANDLING_MODE__RETURN_ZERO_) return 0.0;
            exit(__LINE__,__FILE__,"Error: iAlt is out of the range");
          }
          break;
        default:
          exit(__LINE__,__FILE__,"Error: option is not recognized");
        }

        res+=c*c1;
      }

    }
    return res;
  }

};


#endif
