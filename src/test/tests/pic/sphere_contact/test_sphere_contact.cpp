// CORE-PIC-SPHERE-CONTACT-001 -- stand-alone qualification of the production segment/sphere contact kernel
// src/pic/pic_sphere_contact.h (PIC::SphereContact::FirstContact), finding F26 of
// src/pic/gyro/GC_ELECTRON_IMPLICIT_PIC_PROPOSAL.md (Phase 1c).
//
// Oracle: closed-form chord geometry.  Every segment below is parallel to a coordinate axis (up to the stated
// rotation), so the entry point of the line x(s) = x0 + s d into the sphere |x - c| = R is known in closed form:
// for d = L e_x and a transverse offset h (|h| < R) from the centre line, the entry abscissa is
// x_c - sqrt(R^2 - h^2) and s = (x_entry - x0_x)/L.  The reference values are evaluated in long double, independently
// of the kernel's quadratic.  Tolerances are stated per case from the conditioning of the root (see README.md).
//
// Units: dimensionless lengths, except SCALE-001 (metres, lunar radius).

#include "test_harness.h"
#include "pic_sphere_contact.h"

#include <cmath>
#include <limits>

namespace {
  using PIC::SphereContact::Kind;
  using PIC::SphereContact::FirstContact;

  const double eps=std::numeric_limits<double>::epsilon();

  double dist(const double a[3],const double b[3]) {
    return sqrt((a[0]-b[0])*(a[0]-b[0])+(a[1]-b[1])*(a[1]-b[1])+(a[2]-b[2])*(a[2]-b[2]));
  }

  // entry point of the x-directed segment x0 -> x0 + L e_x into the sphere (c,R), long double, |h| < R
  void EntryAlongX(const double c[3],double R,const double x0[3],double L,double xe[3],double &se) {
    const long double hy=(long double)x0[1]-(long double)c[1],hz=(long double)x0[2]-(long double)c[2];
    const long double half=sqrtl((long double)R*(long double)R-hy*hy-hz*hz);
    const long double xentry=(long double)c[0]-half;

    xe[0]=(double)xentry,xe[1]=x0[1],xe[2]=x0[2];
    se=(double)((xentry-(long double)x0[0])/(long double)L);
  }
}

AMPS_TEST_CASE("PIC-SPHERE-CONTACT-CHORD-001",
               "a chord with both end points outside the sphere is detected at its closed-form entry point") {
  const double c[3]={1.0,2.0,3.0},R=2.0;
  const double x0[3]={c[0]-5.0,c[1]+0.5,c[2]},x1[3]={c[0]+5.0,c[1]+0.5,c[2]};
  double xe[3],se,xc[3],s=-1.0;

  // the end-point-only test used before Phase 1c sees two outside points
  AMPS_EXPECT_TRUE(dist(x0,c)>R && dist(x1,c)>R);

  EntryAlongX(c,R,x0,10.0,xe,se);
  AMPS_EXPECT_TRUE(FirstContact(x0,x1,c,R,xc,s)==Kind::Entry);
  // well-conditioned root (h/R = 0.25): a few ulps of the length scale |x| + R ~ 10
  AMPS_EXPECT_NEAR(s,se,64.0*eps);
  for (int i=0;i<3;i++) AMPS_EXPECT_NEAR(xc[i],xe[i],64.0*eps*10.0);
  AMPS_EXPECT_NEAR(dist(xc,c),R,8.0*eps*R);
}

AMPS_TEST_CASE("PIC-SPHERE-CONTACT-GRAZING-001",
               "a grazing chord just inside the sphere is detected; one just outside is not") {
  const double c[3]={0.0,0.0,0.0},R=1.0;
  const double hIn=R*(1.0-1.0e-6),hOut=R*(1.0+1.0e-6);
  double xe[3],se,xc[3],s=-1.0;

  {
    const double x0[3]={-3.0,hIn,0.0},x1[3]={3.0,hIn,0.0};
    AMPS_EXPECT_TRUE(dist(x0,c)>R && dist(x1,c)>R);
    EntryAlongX(c,R,x0,6.0,xe,se);
    AMPS_EXPECT_TRUE(FirstContact(x0,x1,c,R,xc,s)==Kind::Entry);
    // conditioning: ds/d(input) ~ |b|/sqrt(b^2 - a c0) ~ 1/sqrt(2e-6) ~ 7.1e2 -> tolerance 1e3 * 64 eps
    AMPS_EXPECT_NEAR(s,se,6.4e4*eps);
    AMPS_EXPECT_NEAR(dist(xc,c),R,8.0*eps*R);
  }
  {
    const double x0[3]={-3.0,hOut,0.0},x1[3]={3.0,hOut,0.0};
    AMPS_EXPECT_TRUE(FirstContact(x0,x1,c,R,xc,s)==Kind::None);
  }
}

AMPS_TEST_CASE("PIC-SPHERE-CONTACT-ENTRY-NOT-PROJECTION-001",
               "a step that ends inside reports its entry point, not the radial projection of the end point") {
  const double c[3]={1.0,2.0,3.0},R=2.0;
  const double x0[3]={c[0]-5.0,c[1]+1.0,c[2]},x1[3]={c[0],c[1]+1.0,c[2]};
  double xe[3],se,xc[3],s=-1.0;

  EntryAlongX(c,R,x0,5.0,xe,se);
  AMPS_EXPECT_TRUE(FirstContact(x0,x1,c,R,xc,s)==Kind::Entry);
  AMPS_EXPECT_NEAR(s,se,64.0*eps);
  for (int i=0;i<3;i++) AMPS_EXPECT_NEAR(xc[i],xe[i],64.0*eps*10.0);

  // the previous behaviour: c + R (x1 - c)/|x1 - c| = (c0, c1 + R, c2), a different point (distance > 1)
  const double xProj[3]={c[0],c[1]+R,c[2]};
  AMPS_EXPECT_TRUE(dist(xc,xProj)>1.0);
}

AMPS_TEST_CASE("PIC-SPHERE-CONTACT-OUTWARD-001",
               "a marker on the surface, or rounded just inside it, moving outward is not a contact") {
  const double c[3]={0.3,-0.2,0.7},R=1.5;
  const double u[3]={0.48,0.6,0.64};  // unit vector (0.48^2+0.6^2+0.64^2 = 1)
  double xc[3],s=-1.0;

  {
    const double x0[3]={c[0]+R*u[0],c[1]+R*u[1],c[2]+R*u[2]};
    const double x1[3]={x0[0]+0.1*u[0],x0[1]+0.1*u[1],x0[2]+0.1*u[2]};
    AMPS_EXPECT_TRUE(FirstContact(x0,x1,c,R,xc,s)==Kind::None);
  }
  {
    const double r=R*(1.0-4.0*eps);   // inside by round-off
    const double x0[3]={c[0]+r*u[0],c[1]+r*u[1],c[2]+r*u[2]};
    const double x1[3]={x0[0]+0.1*u[0],x0[1]+0.1*u[1],x0[2]+0.1*u[2]};
    AMPS_EXPECT_TRUE(FirstContact(x0,x1,c,R,xc,s)==Kind::None);
  }
  {
    // on the surface moving inward: a contact at the start of the step
    const double x0[3]={c[0]+R*u[0],c[1]+R*u[1],c[2]+R*u[2]};
    const double x1[3]={x0[0]-0.1*u[0],x0[1]-0.1*u[1],x0[2]-0.1*u[2]};
    const Kind k=FirstContact(x0,x1,c,R,xc,s);
    AMPS_EXPECT_TRUE(k==Kind::Entry || k==Kind::EndInside);
    AMPS_EXPECT_NEAR(dist(xc,c),R,8.0*eps*R);
    if (k==Kind::Entry) AMPS_EXPECT_NEAR(s,0.0,64.0*eps);
  }
}

AMPS_TEST_CASE("PIC-SPHERE-CONTACT-START-INSIDE-001",
               "a step that starts inside keeps the end-point rule: inside end -> radial projection, outside end -> none") {
  const double c[3]={0.0,0.0,0.0},R=2.0;
  double xc[3],s=-1.0;

  {
    const double x0[3]={0.5,0.0,0.0},x1[3]={0.0,1.0,0.0};
    AMPS_EXPECT_TRUE(FirstContact(x0,x1,c,R,xc,s)==Kind::EndInside);
    AMPS_EXPECT_NEAR(s,1.0,0.0);
    AMPS_EXPECT_NEAR(xc[0],0.0,0.0);
    AMPS_EXPECT_NEAR(xc[1],2.0,0.0);
    AMPS_EXPECT_NEAR(xc[2],0.0,0.0);
  }
  {
    const double x0[3]={0.5,0.0,0.0},x1[3]={3.0,0.0,0.0};
    AMPS_EXPECT_TRUE(FirstContact(x0,x1,c,R,xc,s)==Kind::None);
  }
}

AMPS_TEST_CASE("PIC-SPHERE-CONTACT-NO-MOTION-001",
               "a zero-length step is a contact only inside; a point at the centre is projected along +x") {
  const double c[3]={1.0,1.0,1.0},R=0.5;
  double xc[3],s=-1.0;

  {
    const double x[3]={1.2,1.0,1.0};
    AMPS_EXPECT_TRUE(FirstContact(x,x,c,R,xc,s)==Kind::EndInside);
    AMPS_EXPECT_NEAR(xc[0],1.5,4.0*eps);
    AMPS_EXPECT_NEAR(xc[1],1.0,0.0);
  }
  {
    const double x[3]={2.0,1.0,1.0};
    AMPS_EXPECT_TRUE(FirstContact(x,x,c,R,xc,s)==Kind::None);
  }
  {
    AMPS_EXPECT_TRUE(FirstContact(c,c,c,R,xc,s)==Kind::EndInside);
    AMPS_EXPECT_NEAR(xc[0],1.5,0.0);
    AMPS_EXPECT_NEAR(xc[1],1.0,0.0);
    AMPS_EXPECT_NEAR(xc[2],1.0,0.0);
  }
}

AMPS_TEST_CASE("PIC-SPHERE-CONTACT-MISS-001",
               "segments that stop short of the sphere, point away from it, or pass outside are not contacts") {
  const double c[3]={0.0,0.0,0.0},R=1.0;
  double xc[3],s=-1.0;
  const double a0[3]={-5.0,0.0,0.0},a1[3]={-1.5,0.0,0.0};   // stops short (entry at s = 4/3.5 > 1)
  const double b0[3]={-5.0,0.0,0.0},b1[3]={-9.0,0.0,0.0};   // moves away
  const double e0[3]={-5.0,2.0,0.0},e1[3]={5.0,2.0,0.0};    // passes outside
  AMPS_EXPECT_TRUE(FirstContact(a0,a1,c,R,xc,s)==Kind::None);
  AMPS_EXPECT_TRUE(FirstContact(b0,b1,c,R,xc,s)==Kind::None);
  AMPS_EXPECT_TRUE(FirstContact(e0,e1,c,R,xc,s)==Kind::None);
}

AMPS_TEST_CASE("PIC-SPHERE-CONTACT-SCALE-001",
               "lunar-radius scale: a 1 km step crossing the surface obliquely is located to round-off") {
  // R = 1737.4 km in metres; the step starts 300 m above the surface along the local vertical of a point at
  // latitude 0, longitude 0, offset transversally by h, and moves 1 km in -x.  Reference: closed form (long double).
  const double c[3]={0.0,0.0,0.0},R=1.7374e6;
  const double h=2.0e5;
  const double xs=sqrt(R*R-h*h);
  const double x0[3]={xs+300.0,h,0.0},x1[3]={xs-700.0,h,0.0};
  double xe[3]={0.0,h,0.0},se,xc[3],s=-1.0;

  {
    // the step moves in -x from outside, so it enters at the near-side abscissa +sqrt(R^2 - h^2) (long double)
    const long double hy=(long double)h;
    const long double xentry=sqrtl((long double)R*(long double)R-hy*hy);
    xe[0]=(double)xentry;
    se=(double)(((long double)x0[0]-xentry)/1000.0L);
  }
  AMPS_EXPECT_TRUE(FirstContact(x0,x1,c,R,xc,s)==Kind::Entry);
  // condition ~ R/(L * cos(angle)) ~ 1.7e3: position to 1e3 * 64 eps * R ~ 2.5e-5 m, s to that / 1000 m
  AMPS_EXPECT_NEAR(xc[0],xe[0],6.4e4*eps*R);
  AMPS_EXPECT_NEAR(s,se,6.4e4*eps*R/1000.0);
  AMPS_EXPECT_NEAR(dist(xc,c),R,8.0*eps*R);
}

AMPS_TEST_CASE("PIC-SPHERE-CONTACT-INVALID-001",
               "non-finite positions and a non-positive or non-finite radius are rejected as Invalid") {
  const double c[3]={0.0,0.0,0.0},x0[3]={-2.0,0.0,0.0},x1[3]={2.0,0.0,0.0};
  const double nan=std::numeric_limits<double>::quiet_NaN(),inf=std::numeric_limits<double>::infinity();
  const double xn[3]={nan,0.0,0.0},xi[3]={0.0,inf,0.0},cn[3]={0.0,0.0,nan};
  double xc[3],s=-1.0;
  AMPS_EXPECT_TRUE(FirstContact(xn,x1,c,1.0,xc,s)==Kind::Invalid);
  AMPS_EXPECT_TRUE(FirstContact(x0,xi,c,1.0,xc,s)==Kind::Invalid);
  AMPS_EXPECT_TRUE(FirstContact(x0,x1,cn,1.0,xc,s)==Kind::Invalid);
  AMPS_EXPECT_TRUE(FirstContact(x0,x1,c,0.0,xc,s)==Kind::Invalid);
  AMPS_EXPECT_TRUE(FirstContact(x0,x1,c,-1.0,xc,s)==Kind::Invalid);
  AMPS_EXPECT_TRUE(FirstContact(x0,x1,c,inf,xc,s)==Kind::Invalid);
}
