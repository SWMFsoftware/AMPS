#ifndef AMPS_BASTILLE_CURVED_SPACECRAFT_OBSERVER_H
#define AMPS_BASTILLE_CURVED_SPACECRAFT_OBSERVER_H

#include "spacecraft_observer.h"

#include <array>
#include <limits>
#include <utility>

namespace Bastille {

// Read-only observation operator for one piecewise affine HCI interval.
// The caller supplies faces on a traced, labeled tube and an instrument
// trajectory in the same frame, all in metres. Use separate intervals at
// ownership, rezone, ephemeris and response changes. The supported geometry
// is an outward-monotone polyline with corresponding endpoint faces. A
// designated discontinuity is a face, kept separate from ordinary faces.
// A diffusive accelerator instead places its continuous trace at the
// midpoint of a shock-centred cell. Its slope and side label can change
// there even while the observer stays inside the same cell.
class CurvedSpacecraftStep {
 public:
  using Position=std::array<double,3>;
  struct Exposure {
    double expectedSeconds=0,coveredSeconds=0,lowerSeconds=0,upperSeconds=0;
    // Fluence is the input spectral intensity times seconds, per bin.
    // "lower" and "upper" denote heliocentric radius, irrespective of
    // the shock's direction. With neither a jump nor a shock-centred cell
    // all fluence is in "lower".
    std::vector<double> lowerFluence,upperFluence;
    bool allPanelsCovered=true;
    bool Complete() const { return allPanelsCovered; }
  };

  CurvedSpacecraftStep(const std::vector<Position>& begin,const std::vector<Position>& end,
                       Position observerBegin,Position observerEnd,double maximumSeparationM,
                       std::size_t barrier=0,std::size_t shockCell=0)
      : faces_(begin), velocities_(end), observer_(observerBegin),
        observerVelocity_(Difference(observerEnd,observerBegin)),
        maxSeparation_(maximumSeparationM), barrier_(barrier), shockCell_(shockCell) {
    if (begin.size()<2 || end.size()!=begin.size() || barrier>=begin.size()-1 ||
        (shockCell && (barrier || begin.size()<4 || shockCell>=begin.size()-2)) ||
        !Positive(maxSeparation_) || !Finite(observer_) || !Finite(observerEnd))
      throw std::invalid_argument("invalid curved observer geometry or support policy");

    // A chord's radius rises iff its starting position has a positive
    // dot product with its direction. Bound that dot product at both
    // epochs and at the quadratic's interior extremum. Since the dot
    // product increases along a chord, this establishes monotonicity
    // throughout physical space and time, independent of node spacing.
    for (std::size_t i=0; i<begin.size(); ++i) {
      if (!Finite(begin[i]) || !Finite(end[i]))
        throw std::invalid_argument("invalid curved observer face");
      velocities_[i]=Difference(end[i],begin[i]);
      if (i) {
        const auto d=Difference(begin[i],begin[i-1]);
        const auto dv=Difference(velocities_[i],velocities_[i-1]);
        const double c=Dot(begin[i-1],d);
        const double b=Dot(begin[i-1],dv)+Dot(velocities_[i-1],d);
        const double a=Dot(velocities_[i-1],dv);
        double minimum=std::min(c,Dot(end[i-1],Difference(end[i],end[i-1])));
        if (a>0) {
          const double vertex=-b/(2*a);
          if (0<vertex && vertex<1) minimum=std::min(minimum,(a*vertex+b)*vertex+c);
        }
        if (!Positive(minimum))
          throw std::invalid_argument("a curved observer chord loses radial monotonicity");
        radialDotMinimum_.push_back(minimum);
      }
      AddPointCuts(begin[i],velocities_[i],barrier_ && i==barrier_);
    }
    if (shockCell_)
      AddPointCuts(Midpoint(faces_[shockCell_],faces_[shockCell_+1]),
                   Midpoint(velocities_[shockCell_],velocities_[shockCell_+1]),true);
    std::sort(cuts_.begin(),cuts_.end());
  }

  // Approximate detector exposure with a conservative cell-mean
  // reconstruction in chord arclength. Each cell has internally constant
  // area V/length, whose magnitude cancels from its reconstruction. This
  // preserves every accepted cell mean and provides a spatial approximation
  // that must be checked against curve, metric and timestep refinements.
  // End states use bin-major layout. Time integration uses composite
  // Gaussian quadrature on cuts resolved independently of spectrum values.
  Exposure Integrate(double from,double to,double durationS,const std::vector<double>& begin,
                     const std::vector<double>& end,std::size_t bins) const {
    const auto cells=faces_.size()-1;
    if (!(0<=from && from<to && to<=1 && Positive(durationS)) || !bins ||
        bins>std::numeric_limits<std::size_t>::max()/cells ||
        begin.size()!=bins*cells || end.size()!=begin.size() ||
        !std::all_of(begin.begin(),begin.end(),Nonnegative) ||
        !std::all_of(end.begin(),end.end(),Nonnegative))
      throw std::invalid_argument("invalid curved exposure interval or spectrum");
    Exposure out{durationS*(to-from),0.,0.,0.,std::vector<double>(bins),
                 std::vector<double>(bins)};
    double left=from;
    for (const auto cut : cuts_) if (left<cut && cut<to) {
      IntegratePanel(left,cut,durationS,begin,end,out);
      left=cut;
    }
    IntegratePanel(left,to,durationS,begin,end,out);
    out.coveredSeconds=out.lowerSeconds+out.upperSeconds;
    return out;
  }

 private:
  static bool Nonnegative(double x) { return 0<=x && std::isfinite(x); }
  static bool Positive(double x) { return x>0 && std::isfinite(x); }
  static bool Finite(const Position& x) {
    return std::all_of(x.begin(),x.end(),[](double v) { return std::isfinite(v); });
  }
  static double Dot(const Position& a,const Position& b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
  }
  static double Norm(const Position& x) { return std::hypot(x[0],x[1],x[2]); }
  static Position Difference(const Position& a,const Position& b) {
    return {a[0]-b[0],a[1]-b[1],a[2]-b[2]};
  }
  static Position Sum(const Position& a,const Position& b) {
    return {a[0]+b[0],a[1]+b[1],a[2]+b[2]};
  }
  static Position Along(const Position& a,const Position& direction,double parameter) {
    return {a[0]+parameter*direction[0],a[1]+parameter*direction[1],a[2]+parameter*direction[2]};
  }
  static Position Midpoint(const Position& a,const Position& b) {
    return Along(a,Difference(b,a),.5);
  }
  // At a face or the physical shock midpoint the affine spacecraft and
  // tube paths give a quadratic equality of squared radii. Compute it
  // using (O-X)·(O+X) to retain precision when the separation is small.
  void AddPointCuts(const Position& x,const Position& velocity,bool dividesSides) {
    const auto p=Difference(observer_,x),q=Sum(observer_,x);
    const auto u=Difference(observerVelocity_,velocity),v=Sum(observerVelocity_,velocity);
    const double qa=Dot(u,v),qb=Dot(u,q)+Dot(p,v),qc=Dot(p,q);
    if (dividesSides && qa==0 && qb==0 && qc==0)
      throw std::invalid_argument("the curved observer dwells at the dividing radius");
    AddRoots(qa,qb,qc);
  }
  // Retain both crossing roots, including approach and recession when
  // endpoints have the same ordering. Use the cancellation-safe form
  // and explicitly exclude events of zero measure at interval endpoints.
  void AddRoots(double qa,double qb,double qc) {
    if (!(std::isfinite(qa) && std::isfinite(qb) && std::isfinite(qc)))
      throw std::invalid_argument("curved observer face-cut coefficient overflow");
    auto add=[&](double t) { if (0<t && t<1) cuts_.push_back(t); };
    if (qa==0) {
      if (qb!=0) add(-qc/qb);
      return;
    }
    const auto scale=std::max({std::abs(qa),std::abs(qb),std::abs(qc)});
    const auto a=qa/scale,b=qb/scale,c=qc/scale;
    const auto discriminant=std::fma(b,b,-4*a*c);
    if (discriminant<0) return;
    if (discriminant==0) {
      // The two open intervals have the same side. Split at the contact
      // anyway so an isolated equality cannot choose the panel midpoint
      // and assign its finite duration to the wrong side or cell.
      add(-b/(2*a));
      return;
    }
    const auto q=-.5*(b+std::copysign(std::sqrt(discriminant),b));
    add(q/a);
    add(c/q);
  }

  Position Face(std::size_t i,double t) const { return Along(faces_[i],velocities_[i],t); }
  Position Detector(double t) const { return Along(observer_,observerVelocity_,t); }
  double RadialDifference(std::size_t i,double t) const {
    const auto x=Face(i,t),o=Detector(t);
    return Dot(Difference(o,x),Sum(o,x));
  }

  double ChordFraction(std::size_t i,double t) const {
    const auto x=Face(i,t), d=Difference(Face(i+1,t),x);
    const auto offset=RadialDifference(i,t);
    const auto projection=Dot(x,d);
    // Solve |x+zd|²=|O|² with the positive, outward root. The denominator
    // avoids destructive cancellation when the observer hugs a cell face.
    const double z=offset/(projection+std::sqrt(projection*projection+Dot(d,d)*offset));
    const double roundoff=64*std::numeric_limits<double>::epsilon();
    if (!(std::isfinite(z) && z>=-roundoff && z<=1+roundoff))
      throw std::runtime_error("curved observer radius is outside the selected chord");
    return std::clamp(z,0.,1.); // Only a representational error at a face.
  }

  bool CertifiesSeparation(std::size_t i,double left,double right) const {
    const auto a=Face(i,left), b=Face(i,right);
    const auto da=Difference(Face(i+1,left),a),db=Difference(Face(i+1,right),b);
    const auto oa=Detector(left),ob=Detector(right);
    const double za=ChordFraction(i,left),zb=ChordFraction(i,right);
    const auto qa=Along(a,da,za),qb=Along(b,db,zb);
    const double maxRadius=std::max({Norm(a),Norm(b),Norm(Face(i+1,left)),Norm(Face(i+1,right))});
    const double maxChord=std::max(Norm(da),Norm(db));
    // Linear interpolation of the endpoint fractions gives a point Q*
    // on the instantaneous chord. Its distance from the affine path
    // connecting qa and qb is bounded by the magnitude of the mixed
    // interpolation term, |(zb-za)(db-da)|/4.
    const double mixed=std::abs(zb-za)*Norm(Difference(db,da))/4;
    // Squared radius difference between the two affine paths is
    // quadratic, with equal radii at the endpoints up to roundoff.
    // Bound its interior using the quadratic coefficient. Add the radial
    // effect of the mixed term, then use d|Q|²/dz >= 2*x·d to bound the
    // arclength correction from Q* to the actual radial match.
    const auto u=Difference(ob,oa),v=Difference(qb,qa);
    const double endpointDiscrepancy=std::max(
        std::abs(Dot(Difference(oa,qa),Sum(oa,qa))),
        std::abs(Dot(Difference(ob,qb),Sum(ob,qb))));
    const double radiusSquared=endpointDiscrepancy+std::abs(Dot(Difference(u,v),Sum(u,v)))/4+
        2*maxRadius*mixed;
    const double bound=std::max(Norm(Difference(oa,qa)),Norm(Difference(ob,qb)))+
        mixed+radiusSquared*maxChord/(2*radialDotMinimum_[i]);
    return bound<=maxSeparation_;
  }

  void IntegratePanel(double left,double right,double durationS,const std::vector<double>& begin,
                      const std::vector<double>& end,Exposure& out,unsigned depth=0) const {
    const double middle=left+(right-left)/2;
    if (!(left<middle && middle<right) ||
        RadialDifference(0,middle)<0 || RadialDifference(faces_.size()-1,middle)>0) {
      out.allPanelsCovered=false;
      return;
    }
    std::size_t lo=0,hi=faces_.size()-1;
    while (hi-lo>1) {
      const auto mid=lo+(hi-lo)/2;
      if (RadialDifference(mid,middle)<0) hi=mid;
      else lo=mid;
    }
    if (!CertifiesSeparation(lo,left,right)) {
      // A finite subdivision budget keeps unresolved connectivity a
      // missing interval. Do not extrapolate a possible brief transit.
      constexpr unsigned maxDepth=8;
      if (depth==maxDepth) {
        out.allPanelsCovered=false;
        return;
      }
      IntegratePanel(left,middle,durationS,begin,end,out,depth+1);
      IntegratePanel(middle,right,durationS,begin,end,out,depth+1);
      return;
    }
    const auto shock=shockCell_ ? Midpoint(Face(shockCell_,middle),Face(shockCell_+1,middle))
                                : Position{};
    const auto o=Detector(middle);
    const bool lifted=(barrier_ && lo>=barrier_) ||
        (shockCell_ && Dot(Difference(o,shock),Sum(o,shock))>=0);
    auto& fluence=lifted ? out.upperFluence : out.lowerFluence;
    (lifted ? out.upperSeconds : out.lowerSeconds)+=(right-left)*durationS;
    // Positive four-point Gauss rule per covered panel. The full output
    // records coverage, so partially supported bins cannot be published
    // as complete measurements. All content is local until this returns.
    constexpr double offsets[]={-.8611363115940526,-.3399810435848563,
                                  .3399810435848563,.8611363115940526};
    constexpr double weights[]={.3478548451374539,.6521451548625461,
                                 .6521451548625461,.3478548451374539};
    for (std::size_t node=0; node<4; ++node) {
      const double t=middle+(right-left)/2*offsets[node];
      std::vector<double> arc{0.};
      for (std::size_t f=1; f<faces_.size(); ++f)
        arc.push_back(arc.back()+Norm(Difference(Face(f,t),Face(f-1,t))));
      double s=arc[lo]+(arc[lo+1]-arc[lo])*ChordFraction(lo,t);
      if (shockCell_) {
        // Translate to signed arclength about the accelerator trace.
        // The underlying one-sided reconstruction preserves the mean
        // of the whole shock cell with a single central trace.
        const double origin=arc[shockCell_]+(arc[shockCell_+1]-arc[shockCell_])/2;
        s-=origin;
        for (double& face : arc) face-=origin;
      }
      const SpacecraftStep local(arc,arc,1.,1.,0.,s,s,barrier_,shockCell_);
      std::vector<double> sample(fluence.size());
      local.Sample(t,begin,end,sample);
      for (std::size_t k=0; k<sample.size(); ++k)
        fluence[k]+=(right-left)/2*durationS*weights[node]*sample[k];
    }
  }

  std::vector<Position> faces_,velocities_;
  Position observer_,observerVelocity_;
  double maxSeparation_;
  std::size_t barrier_,shockCell_;
  std::vector<double> radialDotMinimum_,cuts_;
};

} // namespace Bastille
#endif
