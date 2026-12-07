#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

// Diagnostic field-only intervention for small, uniform full-orbit fixtures.
// The field step and particle equations remain the native ECSIM equations.
// This class operates on *one* set of unique lattice values (including the
// inside of a field-through-body sphere). Communication belongs to the
// caller. Units have been factored out: D below is h times physical div.
namespace FullOrbitFieldProjection {
class Lattice {
  using Nodes=std::array<int,8>;
  int n_, width_;
  bool periodic_;
  std::vector<Nodes> corners_;
  std::vector<bool> free_;
  static double norm2(const std::vector<double>& values) {
    long double sum=0.;
    for(double x:values) sum+=static_cast<long double>(x)*x;
    return static_cast<double>(sum);
  }
public:
  int node(int i,int j,int k) const {
    if(periodic_) {
      i=(i%width_+width_)%width_; j=(j%width_+width_)%width_;
      k=(k%width_+width_)%width_;
    }
    return i+width_*(j+width_*k);
  }
  Lattice(int n,bool periodic): n_(n),width_(n+(periodic?0:1)),periodic_(periodic) {
    if(n<2 || n>64) throw std::invalid_argument("field projection: supported fixture size is 2..64");
    free_.resize(width_*width_*width_);
    for(int k=0;k<width_;++k) for(int j=0;j<width_;++j) for(int i=0;i<width_;++i)
      free_[node(i,j,k)]=periodic || (i>0 && j>0 && k>0 && i<n && j<n && k<n);
    for(int k=0;k<n;++k) for(int j=0;j<n;++j) for(int i=0;i<n;++i) {
      Nodes v;
      for(int a=0;a<8;++a) v[a]=node(i+(a&1),j+((a>>1)&1),k+(a>>2));
      corners_.push_back(v);
    }
  }
  int fieldSize() const { return 3*free_.size(); }
  int cellCount() const { return corners_.size(); }
  // D averages each normal field over the face's four corners. A physical
  // face enters the two adjacent cells with opposing signs. The full-field
  // action includes pinned values. When computing D^T on *increments* all
  // pinned degrees of freedom must be eliminated. With equal cell volume
  // and equal free-corner volume these are ordinary Euclidean transposes.
  std::vector<double> divergence(const std::vector<double>& field) const {
    if(int(field.size())!=fieldSize()) throw std::invalid_argument("field projection: field size");
    std::vector<double> out(cellCount());
    for(int i=0;i<cellCount();++i) for(int a=0;a<8;++a) {
      const double* e=field.data()+3*corners_[i][a];
      out[i]+=0.25*(((a&1)?e[0]:-e[0])+((a&2)?e[1]:-e[1])+((a&4)?e[2]:-e[2]));
    }
    return out;
  }
  std::vector<double> transpose(const std::vector<double>& cell) const {
    if(int(cell.size())!=cellCount()) throw std::invalid_argument("field projection: charge size");
    std::vector<double> out(fieldSize());
    for(int i=0;i<cellCount();++i) for(int a=0;a<8;++a) {
      const int g=corners_[i][a];
      if(!free_[g]) continue;
      const double s=cell[i]*.25;
      out[3*g]+=(a&1)?s:-s; out[3*g+1]+=(a&2)?s:-s; out[3*g+2]+=(a&4)?s:-s;
    }
    return out;
  }
  struct Result {std::vector<double> increment,remaining; int iterations=0; double normalNorm=0.;};
  Result solve(const std::vector<double>& gauss) const {
    // Find deltaE=-D_free^+ G, G=h div(E)-4*pi*h*rho_half. Starting CGLS
    // at zero keeps every iterate in range(D_free^T) and selects the
    // minimum field-energy norm, even with checkerboards or net charge in
    // the left null space. Stopping uses the *normal* residual: the charge
    // residual itself includes physically uncorrectable components.
    if(int(gauss.size())!=cellCount()) throw std::invalid_argument("field projection: charge size");
    double amplitude=0.;
    for(double value:gauss) {
      if(!std::isfinite(value)) throw std::domain_error("field projection: nonfinite input");
      amplitude=std::max(amplitude,std::abs(value));
    }
    Result out; out.increment.resize(fieldSize()); out.remaining=gauss;
    if(amplitude==0.) return out;
    // The map is linear. Removing the dimensional amplitude before forming
    // squared norms prevents large and small charge units changing the rank
    // decision or silently turning a resolvable request into a zero step.
    for(double& value:out.remaining) value/=amplitude;
    const auto target=out.remaining;
    auto direction=transpose(target);
    double square=norm2(direction);
    const double tol=128.*std::numeric_limits<double>::epsilon()*std::sqrt(norm2(target));
    while(std::sqrt(square)>tol) {
      if(++out.iterations>2*cellCount()) throw std::runtime_error("field projection: CGLS iteration limit");
      auto change=divergence(direction);
      const double denom=norm2(change);
      if(!(denom>0.) || !std::isfinite(denom)) throw std::runtime_error("field projection: CGLS breakdown");
      const double alpha=square/denom;
      for(int j=0;j<fieldSize();++j) out.increment[j]-=alpha*direction[j];
      for(int j=0;j<cellCount();++j) out.remaining[j]-=alpha*change[j];
      auto gradient=transpose(out.remaining);
      const double newSquare=norm2(gradient), beta=newSquare/square;
      for(int j=0;j<fieldSize();++j) direction[j]=gradient[j]+beta*direction[j];
      square=newSquare;
    }
    // Re-evaluate the certificate from the actual solution instead of
    // reporting the recursively updated Krylov residual after cancellation.
    out.remaining=divergence(out.increment);
    for(int j=0;j<cellCount();++j) out.remaining[j]+=target[j];
    out.normalNorm=std::sqrt(norm2(transpose(out.remaining)));
    const double allowance=std::max(tol,128.*std::numeric_limits<double>::epsilon()*std::sqrt(norm2(out.increment)));
    if(!std::isfinite(out.normalNorm) || out.normalNorm>8*allowance)
      throw std::runtime_error("field projection: failed minimum-norm residual certificate");
    for(auto* array:{&out.increment,&out.remaining}) for(double& value:*array) {
      value*=amplitude;
      if(!std::isfinite(value)) throw std::overflow_error("field projection: field cannot be represented");
    }
    out.normalNorm*=amplitude;
    return out;
  }
};
}
