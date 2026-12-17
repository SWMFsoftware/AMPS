#include "spacecraft_observer.h"
#include <cmath>
#include <iostream>

namespace {
using Bastille::SpacecraftStep;
using Vec=std::vector<double>;

void Check(bool ok,const char* reason) {
  if (!ok) throw std::runtime_error(reason);
}

double Integrate(const SpacecraftStep& step,const Vec& a,const Vec& b,
                 double begin=0.,double end=1.) {
  Vec sum(1);
  step.Integrate(begin,end,a,b,sum);
  return sum[0];
}

void MovingAffine() {
  const Vec a{-4,-2,0,2,4}, b{-4,-2,1.5,3,4};
  Vec g0,g1;
  // In a uniform-area slab, the mean of 12+2*x+3*t is its midpoint
  // value. The fixed detector at x=1 switches cells when t reaches 2/3.
  // The exact fluence from t=.2 to .9 is the integral of 14+3*t.
  for (std::size_t i=1; i<a.size(); ++i) {
    g0.push_back(12+a[i-1]+a[i]);
    g1.push_back(15+b[i-1]+b[i]);
  }
  const SpacecraftStep moving(a,b,100,100,0,1,1);
  const double exact=.7*(14+3*.55);
  const double value=Integrate(moving,g0,g1,.2,.9);
  Check(std::abs(value-exact)<1e-12,"moving affine fluence loses linear order");
  // Resolve the same affine solution on a fixed mesh with the detector
  // strictly inside a small cell. This reference has no moving-face cut.
  const Vec fixed{-4,-2,0,.75,1.25,2,4};
  Vec fixedBegin,fixedEnd;
  for (std::size_t i=1; i<fixed.size(); ++i) {
    fixedBegin.push_back(12+fixed[i-1]+fixed[i]);
    fixedEnd.push_back(15+fixed[i-1]+fixed[i]);
  }
  const SpacecraftStep fixedDetector(fixed,fixed,100,100,0,1,1);
  Check(std::abs(Integrate(fixedDetector,fixedBegin,fixedEnd,.2,.9)-value)<1e-12,
        "moving reconstruction disagrees with the fixed fine detector cell");
  const Vec constant(a.size()-1,4.);
  // A strongly nonuniform radial volume measure must still preserve a
  // spatially uniform intensity despite face motion and subinterval cuts.
  const SpacecraftStep radial(a,b,5,6,-1,1,1);
  const double constantError=std::abs(Integrate(radial,constant,constant)-4.);
  Check(constantError<1e-12,"moving radial grid changed a constant");
  std::cout<<"[BDAY-O01] PASS affine_error="<<std::abs(value-exact)
           <<" constant_error="<<constantError<<" tolerance=1e-12\n";
}

void VolumeAndTrace() {
  const Vec x{0,1,2,4,7};
  const Vec levels{1e-5,3,0.02,40};
  double maxError=0.;
  // Integrate the reconstructed density times r^2 using an independent
  // five-point Gauss rule. A degree-two density times r^2 is degree four.
  const Vec nodes{-.906179845938664,-.538469310105683,0.,.538469310105683,.906179845938664};
  const Vec weights{.236926885056189,.478628670499366,.568888888888889,
                    .478628670499366,.236926885056189};
  for (std::size_t i=0; i<levels.size(); ++i) {
    double number=0.,volume=0.;
    for (std::size_t k=0; k<nodes.size(); ++k) {
      const double p=x[i]+.5*(1+nodes[k])*(x[i+1]-x[i]);
      const SpacecraftStep observer(x,x,8,8,-1,p,p);
      const double value=Integrate(observer,levels,levels);
      Check(value>=0,"steep data created a negative intensity");
      const double measure=weights[k]*(8-p)*(8-p);
      number+=measure*value;
      volume+=measure;
    }
    maxError=std::max(maxError,std::abs(number/volume-levels[i]));
  }
  Check(maxError<1e-12,"reconstruction changed a radial number inventory");
  for (double face : {1.,2.,4.}) {
    const SpacecraftStep left(x,x,8,8,-1,face-1e-10,face-1e-10);
    const SpacecraftStep right(x,x,8,8,-1,face+1e-10,face+1e-10);
    Check(std::abs(Integrate(left,levels,levels)-Integrate(right,levels,levels))<1e-7,
          "smooth interior face has a discontinuous reconstructed trace");
  }
  std::cout<<"[BDAY-O02] PASS maximum_mean_error="<<maxError<<" tolerance=1e-12\n";
}

void AbruptCrossing() {
  const Vec a{-4,-3,-1,1,4}, b{-4,-1,2,3,4}, levels{2,2,8,8};
  // The physical barrier moves through the stationary detector at t=1/3.
  // Half of the time in this fractional exposure is spent on each side.
  const SpacecraftStep barrier(a,b,100,100,0,0,0,2);
  const double actual=Integrate(barrier,levels,levels,1./6,1./2);
  const double error=std::abs(actual-5./3);
  Check(error<1e-12,"shock crossing smeared the one-sided intensities");
  bool outside=false,interval=false,dwell=false;
  try { SpacecraftStep invalid(a,b,100,100,0,0,5); }
  catch(const std::invalid_argument&) { outside=true; }
  try { Integrate(barrier,levels,levels,-.01,.2); }
  catch(const std::invalid_argument&) { interval=true; }
  try { SpacecraftStep invalid(a,b,100,100,0,-1,2,2); }
  catch(const std::invalid_argument&) { dwell=true; }
  Check(outside && interval && dwell,"observer extrapolated an unsupported exposure");
  std::cout<<"[BDAY-O03] PASS jump_error="<<error<<" tolerance=1e-12\n";
}

void DiffusiveCrossing() {
  const Vec faces{-6.,-2.,3.,7.};
  // The slab has g=12+x upstream and g=12+3*x downstream.
  // The cell averages are 8, 14.3, 27. A detector at x=-1+3*t has
  // the independent analytic integral 23/6 + 10 = 83/6 across t=1/3.
  const Vec means{8.,14.3,27.};
  const SpacecraftStep crossing(faces,faces,100,100,0,-1,2,0,1);
  const double error=std::abs(Integrate(crossing,means,means)-83./6.);
  Check(error<1e-12,"diffusive crossing used the same slope on both sides");

  // Strong gradients force the positivity limiter. Independently integrate
  // the two reconstructed branches times r² using two Gauss points on
  // each side. Linear branch times quadratic area is a cubic.
  const Vec limited{100.,.02,700.};
  double number=0., volume=0.;
  const Vec half{-2.,0.,3.};
  for (std::size_t i=1; i<half.size(); ++i) {
    const double mid=(half[i]+half[i-1])/2, width=(half[i]-half[i-1])/2;
    for (double q : {-1/std::sqrt(3.),1/std::sqrt(3.)}) {
      const double x=mid+width*q, r=8.-x, measure=width*r*r;
      const SpacecraftStep point(faces,faces,8,8,-1,x,x,0,1);
      const double value=Integrate(point,limited,limited);
      Check(value>=0,"diffusive shock extrapolation created negative density");
      number+=measure*value;
      volume+=measure;
    }
  }
  const double residual=std::abs(number/volume-limited[1]);
  Check(residual<1e-12,"diffusive shock limiter changed the radial particle inventory");
  // The faces of the two-sided cell are ordinary mesh faces. Under a
  // steep profile, both neighboring polynomials must still approach the
  // same limited edge values. Recover the exact endpoint of each degree
  // ≤ 2 polynomial from three interior values, avoiding a finite
  // displacement error when the actual slope is steep.
  double edgeError=0.;
  for (double face : {-2.,3.}) {
    const auto at=[&](double x) {
      const SpacecraftStep point(faces,faces,8,8,-1,x,x,0,1);
      return Integrate(point,limited,limited);
    };
    const auto edge=[&](double h) {return 3*(at(face+h)-at(face+2*h))+at(face+3*h);};
    edgeError=std::max(edgeError,std::abs(edge(-.25)-edge(.25)));
  }
  Check(edgeError<1e-10,"shock reconstruction introduced a jump at an ordinary face");
  std::cout<<"[BDAY-O06] PASS split_profile_error="<<error
           <<" limited_volume_mean_error="<<residual<<" tolerance=1e-12"
           <<" ordinary_face_error="<<edgeError<<" face_tolerance=1e-10\n";
}
}

int main() {
  try {
    MovingAffine();
    VolumeAndTrace();
    AbruptCrossing();
    DiffusiveCrossing();
    return 0;
  } catch (const std::exception& error) {
    std::cerr<<error.what()<<'\n';
    return 1;
  }
}
