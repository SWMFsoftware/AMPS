#ifndef AMPS_GC_BM_STENCIL_H
#define AMPS_GC_BM_STENCIL_H

#include <algorithm>
#include <cmath>

namespace PIC::GYROKINETIC::MagneticStencil {

struct Axis {
  int center[3];
  double weight[3];
  double derivative[3];
};

// On a uniform block, choose the nearest cell centre k and form the
// quadratic B-spline weights on k-1, k and k+1. With t=(x-x_k)/h,
// these are (1/2)(1/2-t)^2, 3/4-t^2, (1/2)(1/2+t)^2. Differentiate
// that same polynomial with respect to the physical coordinate x.
// An exact upper face uses the last cell. Interior block faces then
// agree from either side, including the first derivative.
//
// D25 mirrors the exterior centre into the boundary cell. Folding
// weights AND derivatives preserves the gather/deposit transpose and
// gives zero normal derivative at the physical face. Interior and
// periodic faces retain their ghost-centre indices.
inline bool BuildAxis(double x,double lower,double upper,int cells,
    bool foldLower,bool foldUpper,Axis& axis) {
  if (cells<=0 || !std::isfinite(x) || !std::isfinite(lower) ||
      !std::isfinite(upper) || !(lower<=x && x<=upper && lower<upper)) return false;

  const double spacing=(upper-lower)/cells;
  const double inverse=1.0/spacing;
  if (!std::isfinite(spacing) || !std::isfinite(inverse)) return false;

  // Physical bounds were checked above. Set the exact upper endpoint before
  // rescaling, since (upper-lower)/spacing can round to either side of cells.
  const double u=x==upper ? cells : std::min((x-lower)/spacing,static_cast<double>(cells));
  const int cell=u==cells ? cells-1 : static_cast<int>(u);
  const double t=u-(cell+0.5);
  const double minus=0.5-t;
  const double plus=0.5+t;
  axis={{cell-1,cell,cell+1},
        {0.5*minus*minus,0.75-t*t,0.5*plus*plus},
        {-minus*inverse,-2.0*t*inverse,plus*inverse}};

  const auto fold=[&](int outside) {
    axis.center[outside]=cell;
    axis.weight[1]+=axis.weight[outside];
    axis.derivative[1]+=axis.derivative[outside];
    axis.weight[outside]=0.0;
    axis.derivative[outside]=0.0;
  };
  if (foldLower && cell==0) fold(0);
  if (foldUpper && cell==cells-1) fold(2);
  return true;
}

struct Entry {
  int center[3];
  double weight;
  double derivative[3];
};

// w_c(X)=product_i B2_i, d_i w_c=(d B2_i/dX_i) product_{j!=i} B2_j.
// The gather uses both coefficients. The centre deposit uses w_c with
// precisely the same centre index, so sum_p a_p dot B_h(X_p) equals
// sum_c B_c dot (sum_p w_c(X_p) a_p) for arbitrary marker vectors a_p.
inline int Build(const Axis (&axis)[3],Entry (&stencil)[27]) {
  int count=0;
  for (int k=0;k<3;++k) for (int j=0;j<3;++j) for (int i=0;i<3;++i) {
    const double wx=axis[0].weight[i],dx=axis[0].derivative[i];
    const double wy=axis[1].weight[j],dy=axis[1].derivative[j];
    const double wz=axis[2].weight[k],dz=axis[2].derivative[k];
    if ((wx==0.0 && dx==0.0) || (wy==0.0 && dy==0.0) || (wz==0.0 && dz==0.0)) continue;
    stencil[count++]={{axis[0].center[i],axis[1].center[j],axis[2].center[k]},
                      wx*wy*wz,{dx*wy*wz,wx*dy*wz,wx*wy*dz}};
  }
  return count;
}

// One centre's contribution to the Gaussian magnetization current at one
// of its eight incident corners. For the cell-centred curl C1 E, the
// coefficient of this corner's E is g x E, where g_d=s_d/(4 h_d).
// Thus M dot (g x E)=E dot (M x g) and c C1^T M adds M x (c g) here.
// The caller visits only real centres, including at a physical face.
inline void AddCellCurrent(double* current,const double* moment,
    const double (&cOverFourH)[3],int ix,int iy,int iz) {
  const double g[3]={ix ? cOverFourH[0] : -cOverFourH[0],
                     iy ? cOverFourH[1] : -cOverFourH[1],
                     iz ? cOverFourH[2] : -cOverFourH[2]};
  current[0]+=moment[1]*g[2]-moment[2]*g[1];
  current[1]+=moment[2]*g[0]-moment[0]*g[2];
  current[2]+=moment[0]*g[1]-moment[1]*g[0];
}

}

#endif
