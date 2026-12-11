//==========================================================================
// One sample position in the native atmosphere grids.
//==========================================================================
// The source initialization evaluates several atmosphere fields at the same
// position: the rate needs two to six of them and the neutral-bound scan four
// more. cDataSetMTGCM::Interpolate(double* x) converts x to spherical
// coordinates (asin plus atan2 or acos) and locates its grid cell for every
// field. This object does both once per position and remembers each field's
// value there.
//
// Contract: Value(field) is bitwise equal to field.Interpolate(x).
//  * Radius and coordinates use RadiusAt and CoordinatesAt, as
//    Interpolate(double*) does.
//  * A grid location is reused only for a field whose axes are bitwise equal
//    to those of the field that produced it (SameAxes). Any other field is
//    evaluated with its own Interpolate(x).
//  * A remembered value is the earlier result of the same call on the same x
//    and field. Interpolate has no state that changes its result: its only
//    side effects are one-time warning flags.
// The object holds a pointer to x; x must stay unchanged while it is used.
// Units: x and radius in m in the planet-centred native frame; field values
// in the field's native units.
#ifndef _MARS_ATMOSPHERE_POINT_H_
#define _MARS_ATMOSPHERE_POINT_H_

#include "m-gitm.h"

class cAtmospherePoint {
public:
  explicit cAtmospherePoint(double* position) : x(position) {}

  double* const x;

  double Radius() {
    if (!haveRadius) radius=cDataSetMTGCM::RadiusAt(x),haveRadius=true;
    return radius;
  }

  double Value(cDataSetMTGCM& field) {
    for (int i=0;i<nRemembered;++i) if (remembered[i].field==&field) return remembered[i].value;

    double value;
    if (locatedBy==nullptr) {
      locatedBy=&field;
      location=field.Locate(field.CoordinatesAt(x,Radius()));
      value=field.Interpolate(location);
    }
    else if (locatedBy==&field || locatedBy->SameAxes(field)) value=field.Interpolate(location);
    else value=field.Interpolate(x);

    if (nRemembered<capacity) remembered[nRemembered++]={&field,value};
    return value;
  }

private:
  // The Mars runs read at most 13 fields; positions use at most 8 of them.
  static constexpr int capacity=16;
  struct Remembered { const cDataSetMTGCM* field; double value; };

  bool haveRadius=false;
  double radius=0.0;
  const cDataSetMTGCM* locatedBy=nullptr;
  cDataSetMTGCM::Location location{};
  Remembered remembered[capacity];
  int nRemembered=0;
};

#endif
