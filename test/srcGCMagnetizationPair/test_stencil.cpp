#include "gc_bm_stencil.h"

#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <map>

namespace BM=PIC::GYROKINETIC::MagneticStencil;

static void Check(bool pass,const char* message) {
  if (pass) return;
  std::fprintf(stderr,"%s\n",message);
  std::exit(1);
}

static bool Equal(double value,double target) {
  return std::abs(value-target)<=32.0*std::numeric_limits<double>::epsilon()*
      std::max(1.0,std::abs(target));
}

// Independent reference using physical distances from every centre,
// including the exterior centres when a face is folded. This is the
// piecewise B2 basis rather than the three nearest-cell polynomials.
static double Basis(double distance) {
  const double r=std::abs(distance);
  if (r<=0.5) return 0.75-r*r;
  if (r>=1.5) return 0.0;
  return (1.5-r)*(1.5-r)/2.0;
}

static double CenterValue(int i,int j,int k) {
  return 0.7+0.22*i-0.09*j*j+0.43*k+0.17*i*j*k;
}

static double Reference(const std::array<double,3>& x,const int (&n)[3],const double (&h)[3],
    const bool (&fold)[3]) {
  double sum=0.0;
  for (int k=-1;k<=n[2];++k) for (int j=-1;j<=n[1];++j) for (int i=-1;i<=n[0];++i) {
    const int q[3]={i,j,k};
    int c[3];
    double weight=1.0;
    for (int d=0;d<3;++d) {
      weight*=Basis(x[d]/h[d]-(q[d]+0.5));
      c[d]=fold[d] ? std::clamp(q[d],0,n[d]-1) : q[d];
    }
    sum+=weight*CenterValue(c[0],c[1],c[2]);
  }
  return sum;
}

static void CheckTensorPair() {
  const int n[3]={4,5,3};
  const double h[3]={0.5,1.5,2.0};
  const bool fold[3]={true,false,true};
  const std::array<double,3> samples[]={{0.0,1.17,6.0},{0.125,3.13,5.5},
    {0.498,4.50,0.25},{1.25,4.15,2.9},{2.0,2.75,0.0}};
  std::map<std::array<int,3>,double> scatter;
  double markerDot=0.0;
  for (const auto& x:samples) {
    BM::Axis axis[3];
    for (int d=0;d<3;++d)
      Check(BM::BuildAxis(x[d],0,n[d]*h[d],n[d],fold[d],fold[d],axis[d]),"invalid axis");
    BM::Entry stencil[27];
    const int count=BM::Build(axis,stencil);
    double gather=0.0,sum=0.0;
    double derivative[3]={},gradient[3]={};
    const double marker=2.7+x[0]-x[1]+x[2]/3;
    for (int c=0;c<count;++c) {
      const auto& shape=stencil[c];
      const int i=shape.center[0],j=shape.center[1],k=shape.center[2];
      const double value=CenterValue(i,j,k);
      sum+=shape.weight;
      gather+=shape.weight*value;
      for (int d=0;d<3;++d) {
        derivative[d]+=shape.derivative[d];
        gradient[d]+=shape.derivative[d]*value;
      }
      scatter[{i,j,k}]+=marker*shape.weight;
    }
    Check(Equal(sum,1.0),"partition of unity");
    Check(Equal(gather,Reference(x,n,h,fold)),"gather against independent basis");
    for (int d=0;d<3;++d) {
      Check(Equal(derivative[d],0.0),"derivative of partition of unity");
      if (fold[d] && (x[d]==0 || x[d]==n[d]*h[d])) {
        Check(gradient[d]==0.0,"exact zero normal derivative at folded wall");
      } else {
        auto left=x,right=x;
        const double step=h[d]*std::ldexp(1.0,-14);
        left[d]-=step;
        right[d]+=step;
        const double fd=(Reference(right,n,h,fold)-Reference(left,n,h,fold))/(2*step);
        // Choose non-knot points or a boundary tangential polynomial.
        // A central difference is exact for a local quadratic. Allow the
        // round-off of subtracting the two independent basis sums.
        const double bound=2.0e-9;
        Check(std::abs(fd-gradient[d])<=bound,"analytic gradient of independent gather");
      }
    }
    markerDot+=marker*gather;
  }
  double centerDot=0.0;
  for (const auto& [key,sum]:scatter) centerDot+=sum*CenterValue(key[0],key[1],key[2]);
  Check(Equal(markerDot,centerDot),"tensor gather/deposit transpose");
}

static void CheckCellCurlTranspose() {
  const double c=2.0,h[3]={0.5,2.0,4.0};
  const double cOverFourH[3]={c/(4*h[0]),c/(4*h[1]),c/(4*h[2])};
  const double m[3]={0.25,-0.75,0.125};
  // E_j(x)=L_jd x_d at the corners. The exact cell curl is
  // (L_zy-L_yz,L_xz-L_zx,L_yx-L_xy), irrespective of the aspect ratio.
  const double linear[3][3]={{0.0,0.25,-0.5},{1.0,0.0,0.125},{-0.75,-0.25,0.0}};
  const double curl[3]={-0.375,0.25,0.75};
  double net[3]={},work=0.0;
  for (int iz=0;iz<2;++iz) for (int iy=0;iy<2;++iy) for (int ix=0;ix<2;++ix) {
    double current[3]={};
    BM::AddCellCurrent(current,m,cOverFourH,ix,iy,iz);
    const double x[3]={ix*h[0],iy*h[1],iz*h[2]};
    for (int j=0;j<3;++j) {
      net[j]+=current[j];
      for (int d=0;d<3;++d) work+=current[j]*linear[j][d]*x[d];
    }
  }
  Check(net[0]==0.0 && net[1]==0.0 && net[2]==0.0,"a cell dipole adds zero net current");
  Check(work==c*(m[0]*curl[0]+m[1]*curl[1]+m[2]*curl[2]),"cell curl and magnetic current are adjoint");
}

int main() {
  BM::Axis axis;
  Check(BM::BuildAxis(0.25,0,8,8,true,true,axis),"lower quarter cell");
  Check(axis.center[1]==0 && axis.weight[1]==31.0/32 && axis.derivative[1]==-0.25,
        "lower fold must add the exterior centre and its derivative");
  Check(BM::BuildAxis(7.75,0,8,8,true,true,axis),"upper quarter cell");
  Check(axis.center[1]==7 && axis.weight[1]==31.0/32 && axis.derivative[1]==0.25,
        "upper fold must reflect the coordinate and preserve the derivative sign");
  constexpr double upper=21.0/11.0;
  Check(BM::BuildAxis(upper,0,upper,7,true,true,axis),"non-dyadic upper face");
  Check(axis.center[1]==6 && axis.weight[1]==1.0 && axis.derivative[1]==0.0,
        "exact upper face must fold even when the scaled coordinate rounds down");
  Check(BM::BuildAxis(0,0,1,1,true,true,axis),"single-cell fold");
  Check(axis.weight[1]==1.0 && axis.derivative[1]==0.0,"single-cell partition");
  Check(!BM::BuildAxis(-0.01,0,8,8,true,true,axis),"outside rejected");
  Check(!BM::BuildAxis(1,0,0,8,true,true,axis),"zero extent rejected");
  Check(!BM::BuildAxis(0,0,8,0,true,true,axis),"zero cells rejected");
  Check(!BM::BuildAxis(std::numeric_limits<double>::quiet_NaN(),0,8,8,false,false,axis),"NaN rejected");
  CheckTensorPair();
  CheckCellCurlTranspose();
  std::puts("PASS: S2 stencil, folded face, tensor transpose and cell curl transpose");
}
