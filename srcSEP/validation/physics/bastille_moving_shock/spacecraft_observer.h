#ifndef AMPS_BASTILLE_SPACECRAFT_OBSERVER_H
#define AMPS_BASTILLE_SPACECRAFT_OBSERVER_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace Bastille {

// Fluence along a virtual detector trajectory within one accepted solver
// step. Positions and radii are in metres. The faces and detector coordinate
// move linearly between the two step endpoints. Means in corresponding cells
// vary linearly in time. Neither approximation advances the particle state.
// The radial Parker pilot measures volume as A dx proportional to r^2 dx,
// with r = radialOrigin + radialSlope*x. A constant radius gives a slab.
// barrier is an optional face index carrying a physical jump. shockCell
// selects the distinct diffusive pilot case, where one cell straddles x=0.
// The latter preserves a common trace and reconstructs two one-sided profiles.
class SpacecraftStep {
 public:
  SpacecraftStep(const std::vector<double>& beginFaces,
                 const std::vector<double>& endFaces,
                 double beginOrigin, double endOrigin, double radialSlope,
                 double beginObserver, double endObserver, std::size_t barrier = 0,
                 std::size_t shockCell = 0)
      : start_(beginFaces), stop_(endFaces), r0_(beginOrigin), r1_(endOrigin),
        slope_(radialSlope), x0_(beginObserver), x1_(endObserver),
        barrier_(barrier), shockCell_(shockCell) {
    if (start_.size() < 2 || stop_.size() != start_.size() ||
        barrier_ >= start_.size()-1)
      throw std::invalid_argument("observer mesh topology changed");
    for (std::size_t i=0; i<start_.size(); ++i) {
      if (!(std::isfinite(start_[i]) && std::isfinite(stop_[i]) &&
            r0_+slope_*start_[i]>0 && r1_+slope_*stop_[i]>0 &&
            (!i || (start_[i]>start_[i-1] && stop_[i]>stop_[i-1]))))
        throw std::invalid_argument("observer mesh has an invalid face");
    }
    if (!(start_.front()<=x0_ && x0_<=start_.back() &&
          stop_.front()<=x1_ && x1_<=stop_.back()))
      throw std::invalid_argument("detector exits the supported tube");
    if (barrier_ && start_[barrier_]==x0_ && stop_[barrier_]==x1_)
      throw std::invalid_argument("detector dwells on a discontinuity with no one-sided assignment");
    for (std::size_t i=1; i+1<start_.size(); ++i) {
      const double a=x0_-start_[i], b=x1_-stop_[i];
      if ((a<0 && b>0) || (a>0 && b<0)) cuts_.push_back(a/(a-b));
    }
    if (shockCell_) {
      if (barrier_ || shockCell_>=start_.size()-2 ||
          !(start_[shockCell_]<0 && stop_[shockCell_]<0 &&
            start_[shockCell_+1]>0 && stop_[shockCell_+1]>0))
        throw std::invalid_argument("diffusive shock cell must bracket x=0 and have two neighbors");
      // A common trace is continuous at x=0, but its derivative is not.
      // Split the time integral at the shock even inside the central cell.
      if ((x0_<0 && x1_>0) || (x0_>0 && x1_<0))
        cuts_.push_back(x0_/(x0_-x1_));
    }
    std::sort(cuts_.begin(),cuts_.end());
  }

  // Integrate cell-average fields over a subinterval in normalized step
  // time. The caller applies duration in seconds and instrument factors.
  // The bin-major begin/end arrays have the same topology as the faces.
  void Integrate(double from, double to, const std::vector<double>& beginMeans,
                 const std::vector<double>& endMeans, std::vector<double>& result) const {
    const auto cells=start_.size()-1;
    if (!(0<=from && from<to && to<=1 && beginMeans.size()==cells*result.size() &&
          endMeans.size()==beginMeans.size()))
      throw std::invalid_argument("invalid observer interval or spectral state");
    // Gaussian nodes stay inside each smooth interval. This handles a
    // crossing of a moving face, including a shock face, without combining
    // detector intensities from opposite sides of a jump.
    double left=from;
    for (double cut : cuts_) {
      if (left<cut && cut<to) {
        IntegrateSegment(left,cut,beginMeans,endMeans,result);
        left=cut;
      }
    }
    IntegrateSegment(left,to,beginMeans,endMeans,result);
  }

  // Sample at one admitted time node, for callers resolving their own
  // detector trajectory. Use the same spatial reconstruction as in the
  // radial time integral. The supplied result accumulates node values
  // in the same intensity units as the bin means.
  void Sample(double time,const std::vector<double>& beginMeans,
              const std::vector<double>& endMeans,std::vector<double>& result) const {
    const auto cells=start_.size()-1;
    if (!(0<=time && time<=1 && beginMeans.size()==cells*result.size() &&
          endMeans.size()==beginMeans.size()))
      throw std::invalid_argument("invalid observer node or spectral state");
    AccumulateNode(time,1.,beginMeans,endMeans,result);
  }

 private:
  struct Moments {
    double center, left, middle, right, volume;
  };
  static constexpr double xi=0.77459666924148337704; // sqrt(3/5)
  static double Blend(double a,double b,double t) { return a+(b-a)*t; }
  double Face(std::size_t i,double t) const { return Blend(start_[i],stop_[i],t); }

  Moments Cell(std::size_t i,double t,double origin) const {
    return Measure(Face(i,t),Face(i+1,t),origin);
  }

  Moments Measure(double left,double right,double origin) const {
    const double rLeft=origin+slope_*left;
    const double rel=slope_*(right-left)/rLeft;
    double wl=0., wm=0., wr=0.;
    constexpr double nodes[]={.5-.5*xi,.5,.5+.5*xi};
    constexpr double weights[]={5./18,4./9,5./18};
    // A degree-two positive Bernstein polynomial represents density.
    // Its volume mean is wl*edgeLeft + wm*control + wr*edgeRight.
    // Three-point Gauss integrates basis times the quadratic area exactly.
    for (int q=0; q<3; ++q) {
      const double z=nodes[q], a=1.+rel*z, measure=weights[q]*a*a;
      wl+=measure*(1.-z)*(1.-z);
      wm+=measure*2.*z*(1.-z);
      wr+=measure*z*z;
    }
    const double total=wl+wm+wr;
    // The r² integral is in m³ up to the same constant tube factor for
    // every cell. Only the shock reconstruction needs relative volumes.
    return {Blend(left,right,(.5*wm+wr)/total),wl/total,wm/total,wr/total,
            (right-left)*rLeft*rLeft*total};
  }

  struct ShockProfile {
    double left, trace, right;
  };

  ShockProfile ReconstructShock(double time,double origin,std::size_t offset,
                                const std::vector<double>& begin,const std::vector<double>& end) const {
    const auto i=shockCell_;
    const double xl=Face(i,time), xr=Face(i+1,time);
    const auto left=Measure(xl,0,origin), right=Measure(0,xr,origin);
    const auto outerLeft=Cell(i-1,time,origin), outerRight=Cell(i+1,time,origin);
    const double v=left.volume+right.volume;
    const double ql=left.volume/v*(left.center/outerLeft.center);
    const double qr=right.volume/v*(right.center/outerRight.center);
    const double mean=Blend(begin[offset],end[offset],time);
    const double upstream=Blend(begin[offset-1],end[offset-1],time);
    const double downstream=Blend(begin[offset+1],end[offset+1],time);
    // DSA represents one diffusive trace at x=0. The two linear
    // branches continue that trace toward each exterior cell average
    // at its r²-weighted centroid. Solve the constraint
    // mean = (1-ql-qr)*trace + ql*upstream + qr*downstream
    // so the two halves carry exactly the accepted central inventory.
    const double trace=(mean-ql*upstream-qr*downstream)/(1.-ql-qr);
    double edgeL=Blend(trace,upstream,xl/outerLeft.center);
    double edgeR=Blend(trace,downstream,xr/outerRight.center);
    if (!(mean>=0 && upstream>=0 && downstream>=0 && std::isfinite(mean) &&
          std::isfinite(edgeL) && std::isfinite(edgeR)))
      throw std::invalid_argument("invalid diffusive shock intensity");
    // The outer faces are shared with ordinary Bernstein cells, so cap
    // them using each neighbor's own volume budget. Their remaining
    // central volume weights wL and wR come from the two half centroids.
    // Recompute the common trace after limiting to conserve the exact
    // central inventory. Scaling both outer contributions if necessary
    // leaves a nonnegative trace without inventing a physical jump.
    edgeL=std::clamp(edgeL,0.,upstream/(outerLeft.left+outerLeft.right));
    edgeR=std::clamp(edgeR,0.,downstream/(outerRight.left+outerRight.right));
    const double wL=left.volume/v*(left.center/xl), wR=right.volume/v*(right.center/xr);
    const double boundary=wL*edgeL+wR*edgeR;
    const double theta=boundary>mean?mean/boundary:1.;
    return {theta*edgeL,std::max(0.,(mean-theta*boundary)/(1.-wL-wR)),theta*edgeR};
  }

  void IntegrateSegment(double a,double b,const std::vector<double>& begin,
                        const std::vector<double>& end,std::vector<double>& result) const {
    constexpr double nodes[]={.5-.5*xi,.5,.5+.5*xi};
    constexpr double weights[]={5./18,4./9,5./18};
    for (int k=0; k<3; ++k)
      AccumulateNode(Blend(a,b,nodes[k]),(b-a)*weights[k],begin,end,result);
  }

  void AccumulateNode(double t,double scale,const std::vector<double>& begin,
                      const std::vector<double>& end,std::vector<double>& result) const {
    const auto cells=start_.size()-1;
    const double origin=Blend(r0_,r1_,t), x=Blend(x0_,x1_,t);
    std::size_t i=0, j=cells;
    while (j-i>1) {
      const auto mid=i+(j-i)/2;
      if (x<Face(mid,t)) j=mid;
      else i=mid;
    }
    if (shockCell_ && i==shockCell_) {
      const double xl=Face(i,t), xr=Face(i+1,t);
      for (std::size_t bin=0; bin<result.size(); ++bin) {
        const auto s=ReconstructShock(t,origin,bin*cells+i,begin,end);
        const double value=x<=0?Blend(s.trace,s.left,x/xl):Blend(s.trace,s.right,x/xr);
        result[bin]+=scale*value;
      }
      return;
    }
    const double xl=Face(i,t), xr=Face(i+1,t), z=(x-xl)/(xr-xl);
    const auto cell=Cell(i,t,origin);
    // A shared face value gives continuity in smooth regions. The same
    // cap is computed on either side. At a cap or physical barrier the
    // boundary trace uses the cell's own mean, without smoothing across it.
    const bool hasLeft=i>0 && i!=barrier_ && (!shockCell_ || i-1!=shockCell_);
    const bool hasRight=i+1<cells && i+1!=barrier_ && (!shockCell_ || i+1!=shockCell_);
    const bool leftShock=shockCell_ && i==shockCell_+1;
    const bool rightShock=shockCell_ && i+1==shockCell_;
    const auto left=hasLeft?Cell(i-1,t,origin):cell;
    const auto right=hasRight?Cell(i+1,t,origin):cell;
    for (std::size_t bin=0; bin<result.size(); ++bin) {
      const auto base=bin*cells;
      const double mean=Blend(begin[base+i],end[base+i],t);
      const double cap=mean/(cell.left+cell.right);
      double lo=mean, hi=mean;
      if (leftShock) {
        lo=ReconstructShock(t,origin,base+shockCell_,begin,end).right;
      } else if (hasLeft) {
        const double neighbor=Blend(begin[base+i-1],end[base+i-1],t);
        lo=std::min({Blend(neighbor,mean,(xl-left.center)/(cell.center-left.center)),
                     neighbor/(left.left+left.right),cap});
      }
      if (rightShock) {
        hi=ReconstructShock(t,origin,base+shockCell_,begin,end).left;
      } else if (hasRight) {
        const double neighbor=Blend(begin[base+i+1],end[base+i+1],t);
        hi=std::min({Blend(mean,neighbor,(xr-cell.center)/(right.center-cell.center)),
                     neighbor/(right.left+right.right),cap});
      }
      // Both edges share an inventory cap. The cap is at least the
      // mean and thus preserves even a constant near a steep area
      // gradient. Solve exactly for the middle control. The zero floor
      // covers only subtraction roundoff at a saturated cap.
      const double middle=std::max(0.,(mean-cell.left*lo-cell.right*hi)/cell.middle);
      const double value=(1-z)*(1-z)*lo+2*z*(1-z)*middle+z*z*hi;
      result[bin]+=scale*value;
    }
  }

  const std::vector<double>& start_;
  const std::vector<double>& stop_;
  double r0_,r1_,slope_,x0_,x1_;
  std::size_t barrier_,shockCell_;
  std::vector<double> cuts_;
};

} // namespace Bastille
#endif
