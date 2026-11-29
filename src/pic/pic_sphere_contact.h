//$Id$
//
// pic_sphere_contact.h -- first contact of a particle step with an internal (absorbing/interacting) sphere
//
// Finding F26 (Phase 1c, external review of 2026-11-29; src/pic/gyro/GC_ELECTRON_IMPLICIT_PIC_PROPOSAL.md section 18).
//
// Why this exists
// ---------------
// The particle movers (PIC::Mover::Boris, Markidis2010, Lapenta2017, the relativistic Boris, the guiding-centre
// movers, PIC::GYROKINETIC::Mover_ECSIM_Implicit) used to decide a sphere interaction from the END POINT of the
// step only: "|x_final - c| < R".  That test
//   (a) misses a step that enters and leaves the sphere with both end points outside (a chord; most likely for a
//       grazing trajectory or a long step), and
//   (b) when the end point is inside, hands the interaction callback the radial projection of the end point,
//       c + R (x_final - c)/|x_final - c|, which is in general not where the step crossed the surface.
// The movers advance a particle along the straight segment x(s) = x_init + s (x_final - x_init), s in [0,1]
// (Boris/Lapenta: x^{n+1} = x^n + dt v^{n+1/2}; the GC mover: X^{n+3/2} = X^{n+1/2} + dt V_t), so the
// correct contact is the first point of that segment on the sphere.
//
// What it computes
// ----------------
// With p = x_init - c, d = x_final - x_init, the squared distance to the centre along the segment is
//   f(s) = |p + s d|^2 - R^2 = a s^2 + 2 b s + c0,   a = d.d,  b = p.d,  c0 = p.p - R^2 .
// Classification (all lengths in the caller's unit; only the ratio matters):
//   * start outside or on the surface (c0 >= 0):
//       the step ENTERS the sphere if it moves inward (b < 0), the discriminant b^2 - a c0 >= 0 and the smaller
//       root s1 <= 1.  s1 is evaluated in the cancellation-free form  s1 = c0 / (-b + sqrt(b^2 - a c0))  (>= 0).
//       Contact point: x(s1), moved radially onto the sphere (an O(eps) correction) so that the callback always
//       receives a point with |x - c| = R, as before.                                      -> Kind::Entry
//       If no root s1 <= 1 is found but f(1) < 0 (possible only by round-off), the end point is inside:
//       contact = radial projection of x_final, s = 1.                                     -> Kind::EndInside
//   * start inside (c0 < 0): a step that starts inside the sphere is classified as before (only an inside end
//       point is a contact: radial projection of x_final, s = 1).  This keeps the established behaviour for
//       markers created on the surface whose position rounds to |x - c| slightly < R and that move outward
//       (they are NOT absorbed), and for markers that are inside the sphere for other reasons.  -> EndInside/None
//   * no motion (a == 0): only an inside point is a contact (EndInside), as before.
// The radial projection of a point exactly at the centre (undefined direction) uses the direction of x_init - c,
// or +x if that is zero too (the previous helper placed such a point at the centre itself).
//
// Failure behaviour: a non-finite input or R <= 0 returns Kind::Invalid; the callers stop the run with the
// location (a programming/geometry-contract error, never a physical state).
//
// Header-only, no AMPS dependencies: it is qualified stand-alone by CORE-PIC-SPHERE-CONTACT-001
// (src/test/tests/pic/sphere_contact) against closed-form chord geometry.

#ifndef _PIC_SPHERE_CONTACT_H_
#define _PIC_SPHERE_CONTACT_H_

#include <cmath>

namespace PIC {
namespace SphereContact {

  enum class Kind {
    None=0,       // the step does not touch the sphere
    Entry=1,      // the step enters the sphere at s in [0,1] (start outside or on the surface)
    EndInside=2,  // the step ends inside the sphere without an entry point being resolved (start inside, or round-off)
    Invalid=3     // non-finite input or R <= 0
  };

  // Radial projection of x onto the sphere (centre c, radius R); `fallback` gives the direction if x == c.
  inline void ProjectOntoSphere(const double x[3],const double c[3],double R,const double fallback[3],double xOut[3]) {
    double t[3]={x[0]-c[0],x[1]-c[1],x[2]-c[2]};
    double r=sqrt(t[0]*t[0]+t[1]*t[1]+t[2]*t[2]);

    if (!(r>0.0)) {
      t[0]=fallback[0]-c[0],t[1]=fallback[1]-c[1],t[2]=fallback[2]-c[2];
      r=sqrt(t[0]*t[0]+t[1]*t[1]+t[2]*t[2]);
      if (!(r>0.0)) {t[0]=1.0,t[1]=0.0,t[2]=0.0,r=1.0;}
    }

    for (int i=0;i<3;i++) xOut[i]=c[i]+(R/r)*t[i];
  }

  // First contact of the segment xInit -> xFinal with the sphere |x - c| = R (see the header comment).
  // On Entry/EndInside: xContact is the contact point (on the sphere) and s its segment parameter in [0,1].
  // On None/Invalid: xContact and s are not written.
  inline Kind FirstContact(const double xInit[3],const double xFinal[3],const double c[3],double R,double xContact[3],double &s) {
    for (int i=0;i<3;i++) {
      if ((std::isfinite(xInit[i])==false)||(std::isfinite(xFinal[i])==false)||(std::isfinite(c[i])==false)) return Kind::Invalid;
    }

    if ((std::isfinite(R)==false)||(!(R>0.0))) return Kind::Invalid;

    const double p[3]={xInit[0]-c[0],xInit[1]-c[1],xInit[2]-c[2]};
    const double d[3]={xFinal[0]-xInit[0],xFinal[1]-xInit[1],xFinal[2]-xInit[2]};
    const double q[3]={xFinal[0]-c[0],xFinal[1]-c[1],xFinal[2]-c[2]};

    const double a=d[0]*d[0]+d[1]*d[1]+d[2]*d[2];
    const double b=p[0]*d[0]+p[1]*d[1]+p[2]*d[2];
    const double c0=(p[0]*p[0]+p[1]*p[1]+p[2]*p[2])-R*R;
    const double c1=(q[0]*q[0]+q[1]*q[1]+q[2]*q[2])-R*R;

    if ((c0>=0.0)&&(a>0.0)&&(b<0.0)) {
      const double disc=b*b-a*c0;

      if (disc>=0.0) {
        const double s1=c0/(-b+sqrt(disc));   // smaller root of a s^2 + 2 b s + c0 = 0; -b > 0, so no cancellation

        if (s1<=1.0) {
          double x[3];

          for (int i=0;i<3;i++) x[i]=xInit[i]+s1*d[i];
          ProjectOntoSphere(x,c,R,xInit,xContact);
          s=s1;
          return Kind::Entry;
        }
      }
    }

    if (c1<0.0) {
      // start inside, no motion, or (start outside) an entry root > 1 by round-off: the end point is inside
      ProjectOntoSphere(xFinal,c,R,xInit,xContact);
      s=1.0;
      return Kind::EndInside;
    }

    return Kind::None;
  }

}
}

#endif
