// Deterministic full-domain Bastille pilot. Reuse the AMPS jump, ambient
// providers and conservative tube operator. The upstream equatorial field
// is axisymmetric on the supplied analytic deck, so label its nodes by
// radius. Positive transport coordinates and velocities point downstream.
// Each process owns a whole history. There is no grid/particle handoff here.
#include "shock_front/provider.h"
#include "sep_coronal_cme/constants.h"
#include "sep_coronal_cme/matched_shock_transport.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {
namespace SF = SEP::CoronaSwcme::ShockFront;
namespace CME = SEP::CoronalCME;
namespace K = CME::Constants;
constexpr double au = 149597870700.;
constexpr double eMeV = 1e6 * K::kElementaryChargeC;
constexpr double light = K::kSpeedOfLightMPerS;
constexpr double rest = K::kProtonMassKg * light * light;
constexpr std::array<double, 7> thresholds{10, 30, 50, 60, 100, 300, 3000};

template<class T> T Checked(SEP::Core::Result<T> result) {
  if (!result.ok()) throw std::runtime_error(result.status.message);
  return std::move(result.value);
}

void Check(bool condition, const char* reason) {
  if (!condition) throw std::runtime_error(reason);
}

std::string Read(const std::string& path) {
  std::ifstream file(path, std::ios::binary);
  if (!file) throw std::runtime_error("cannot read " + path);
  std::ostringstream bytes;
  bytes << file.rdbuf();
  return bytes.str();
}

double Momentum(double tMeV) {
  const double t = tMeV*eMeV;
  return std::sqrt(t*(t+2*rest))/light;
}
double Energy(double p) {
  const double pc = p*light;
  return pc*pc/(std::hypot(pc,rest)+rest);
}
double Speed(double p) { return p*light*light/std::hypot(p*light,rest); }

struct Options {
  double depthFraction, dt, stop, seedFraction, seedMeV;
  double depthAtAu, radialError, confinement, transition, ratio;
  double xi1, xi2, mfpAu, pivotMeV, passiveSeconds;
  int binsPerDecade, refinement;
  bool absorbing, cooling, firstCrossings;
};

struct Front {
  double radius, speed, u1, u2, b1, b2, bn, c1, c2, np, mach;
  bool active;
};

struct Shape {
  // Upstream use positive normal distance (radial, on the equator) as
  // the mesh coordinate. Downstream use true tangent arclength. Metric
  // factors convert both storage and convection to the same physical tube.
  std::vector<double> faces;
  std::vector<double> volume;
};

class Pilot {
 public:
  Pilot(std::shared_ptr<SF::Provider> provider, Options opts)
      : provider_(std::move(provider)), o_(opts) {
    Check(o_.dt>0 && o_.dt<=60 && o_.stop>0 && o_.stop<=provider_->Event().ambient.support.endS
          && o_.passiveSeconds>=0 && std::isfinite(o_.stop+o_.passiveSeconds)
          && (o_.depthFraction==.25 || o_.depthFraction==.5 || o_.depthFraction==1)
          && o_.seedFraction>=0 && o_.seedFraction<=1 && o_.seedMeV>0
          && o_.depthAtAu>0 && o_.radialError>0 && o_.radialError<1
          && o_.confinement>0 && o_.transition>0 && o_.ratio>=0 && o_.xi1>0
          && o_.xi2>0 && o_.mfpAu>0 && o_.pivotMeV>0
          && o_.binsPerDecade>=16 && o_.binsPerDecade<=256
          && o_.refinement>=1 && o_.refinement<=4, "invalid pilot settings");
    // Exact threshold faces for integral observer bands. Include a guard
    // above the displayed spectrum to measure unresolved outgoing flux.
    const double lo=Momentum(.01), hi=Momentum(12000);
    const int bins=static_cast<int>(std::ceil(o_.binsPerDecade*std::log10(hi/lo)));
    for (int i=0; i<=bins; ++i) momentum_.push_back(lo*std::pow(hi/lo,double(i)/bins));
    for (double t : thresholds) momentum_.push_back(Momentum(t));
    std::sort(momentum_.begin(),momentum_.end());
    for (std::size_t j=1; j<momentum_.size(); ++j) {
      const double p=std::sqrt(momentum_[j-1]*momentum_[j]);
      pc_.push_back(p);
      energy_.push_back(Energy(p));
      speed_.push_back(Speed(p));
    }
    const double birthEnergy=o_.seedMeV*eMeV;
    const auto upper=std::upper_bound(energy_.begin(),energy_.end(),birthEnergy);
    Check(upper!=energy_.begin() && upper!=energy_.end(),"seed energy outside mesh centres");
    seedBin_=static_cast<std::size_t>(upper-energy_.begin()-1);
    seedSplit_=(birthEnergy-energy_[seedBin_])/(energy_[seedBin_+1]-energy_[seedBin_]);
  }

  void Run(std::ostream& history, std::ostream& spectra, std::ostream* hourly) const {
    history << std::setprecision(17)
            << "start_s,stop_s,active,R_m,Vn_m_s,u1_m_s,u2_m_s,n1_m3,compression,X_m,"
               "seed_per_s_per_Wb,seeds,upstream_loss,downstream_loss,momentum_loss,seed_J,shock_J,"
               "smooth_J,upstream_loss_J,downstream_loss_J,momentum_loss_J,number_residual,energy_residual,"
               "inventory,inventory_J,downstream_inventory,seed_plus_work_fraction";
    for (auto t : thresholds) history << ",j_gt_" << t;
    for (auto t : thresholds) history << ",gross_upward_" << t;
    if (o_.firstCrossings)
      for (int t : {10,30,100}) history << ",first_shock_upward_" << t;
    history << '\n';
    spectra << std::setprecision(17)
            << "stop_s,T_low_MeV,T_center_MeV,T_high_MeV,j_per_cm2_s_sr_MeV\n";
    if (hourly)
      *hourly << std::setprecision(17)
              << "start_s,stop_s,T_low_MeV,T_high_MeV,j_per_cm2_s_sr_MeV\n";
    std::vector<double> hourlyFluence(pc_.size());
    std::vector<double> state;
    std::array<std::vector<double>,3> unmarked;
    // Locate first physically active slice without a seed or an artificial
    // compressive step on the subfast side. A bisection using the Mach readback
    // excludes any unresolved numerical jump instead of interpolating r.
    double nextSpectrum=852; // 14 July 11:00 UTC, relative to 10:45:48.
    for (double cut=0; cut<o_.stop; ) {
      // Momentary spectra on UTC hour edges. For hourly intensities the
      // postprocessor integrates the per-step values over native exposures.
      const double end=std::min({cut+o_.dt,o_.stop,nextSpectrum});
      const bool endOfHour=end==nextSpectrum;
      if (endOfHour) nextSpectrum+=3600.;
      double begin=cut;
      cut=end;
      bool occupied=!state.empty();
      if (!occupied) {
        if (!At(end).active) continue;
        if (!At(begin).active) {
          double left=begin,right=end;
          for (int i=0;i<24;++i) {
            const double mid=(left+right)/2;
            if (At(mid).active) right=mid;
            else left=mid;
          }
          begin=right;
        }
      }
      if (!(begin<end)) continue;
      const Front f0=At(begin), f1=At(end), f=At((begin+end)/2);
      Check(f0.active && f1.active && f.active,"occupied domain needs supported shock continuation");
      const Shape s0=Grid(f0), s1=Grid(f1), sm=Grid(f);
      const auto nx=sm.volume.size();
      if (!occupied) state.assign(nx*pc_.size(),0.);
      CME::PlanarShockGrid grid{sm.faces,momentum_};
      CME::PlanarShockStep step;
      step.durationS=end-begin;
      step.u1MPerS=f.u1;
      step.u2MPerS=f.u2;
      step.precursorM=o_.confinement;
      step.transitionM=o_.transition;
      step.seedProtonsPerS=o_.seedFraction*f.np*f.u1/f.bn;
      step.seedBin=seedBin_;
      step.upperSeedFraction=seedSplit_;
      auto metric=Metric(f0,f,f1,s0,sm,s1,begin,end);
      const auto accepted=Checked(CME::AdvanceTubeShock(grid,step,metric,state));
      state=std::move(accepted.numberPerM3);
      std::array<double,3> first{};
      if (o_.firstCrossings) {
        // Copies each represent particles that have never crossed the
        // selected momentum face under shock compression. They can cool
        // or gain energy in smooth cells without changing their tag. The
        // main solve sees neither diagnostic losses nor copies.
        constexpr std::array<int,3> marks{10,30,100};
        for (std::size_t i=0;i<marks.size();++i) {
          if (!occupied) unmarked[i].assign(state.size(),0.);
          const auto edge=std::lower_bound(momentum_.begin(),momentum_.end(),Momentum(marks[i]));
          step.markedShockMomentumFace=static_cast<std::size_t>(edge-momentum_.begin());
          auto tagged=Checked(CME::AdvanceTubeShock(grid,step,metric,unmarked[i]));
          first[i]=tagged.balance.markedShockExit;
          unmarked[i]=std::move(tagged.numberPerM3);
        }
      }
      Write(history,spectra,end,begin,f,f1,s1,accepted,state,first,hourlyFluence);
      if (endOfHour) WriteHour(hourly,end,hourlyFluence);
    }
    if (o_.passiveSeconds>0)
      RunPassive(history,spectra,hourly,nextSpectrum,hourlyFluence,state);
  }

 private:
  void WriteHour(std::ostream* hourly,double end,std::vector<double>& fluence) const {
    // The clock starts inside an incomplete hour. Later hour means integrate
    // bin intensities with the exact accepted step durations, including a
    // possible source-off transition inside an hour.
    if (hourly && end>=4452.) {
      for (std::size_t j=0;j<pc_.size();++j) {
        const double left=Energy(momentum_[j])/eMeV, right=Energy(momentum_[j+1])/eMeV;
        *hourly<<end-3600.<<','<<end<<','<<left<<','<<right<<','
               <<fluence[j]/(3600.*(right-left))<<'\n';
      }
    }
    std::fill(fluence.begin(),fluence.end(),0.);
  }

  void RunPassive(std::ostream& history,std::ostream& spectra,std::ostream* hourly,
                  double nextHour,std::vector<double>& fluence,
                  std::vector<double>& state) const {
    const Front front=At(o_.stop);
    Check(front.active && !state.empty(),"passive control requires an accepted shock inventory");
    const Shape old=Grid(front);
    Shape fixed;
    // Shut the accelerator off at the original stop. On a fixed equatorial
    // Parker tube use x=r-R_stop increasing outward. The old upstream x is
    // negative radial distance, while positive downstream x is arclength.
    // Project only that already simulated tangent segment to radius. Retain
    // its particles without fabricating an inventory in the inner extension.
    const double oldInner=-front.c2*old.faces.back();
    const double inner=-0.5*front.radius;
    Check(inner<oldInner,"passive inner boundary must contain the old tube");
    const std::size_t extra=56*o_.refinement;
    for (std::size_t i=0;i<extra;++i)
      fixed.faces.push_back(inner+(oldInner-inner)*double(i)/extra);
    for (auto it=old.faces.rbegin();it!=old.faces.rend();++it)
      fixed.faces.push_back(*it>0 ? -front.c2*(*it) : -*it);

    // Freeze the stationary equatorial analytic wind at the last supported
    // provider epoch. There is no extrapolated CME or fabricated sheath.
    // With A_perp=1/|B| per weber, A_perp ds=dr/|B_r|. The deck's radial flux
    // |B_r|r^2 is constant along this equatorial tube, so Simpson is exact.
    const double radialFlux=front.bn*front.radius*front.radius;
    const auto volumeMeasure=[&](double x) {
      const double r=front.radius+x;
      return r*r/radialFlux;
    };
    const auto nx=fixed.faces.size()-1;
    const auto oldNx=old.volume.size();
    std::vector<double> centers(nx);
    for (std::size_t i=0;i<nx;++i) {
      const double left=fixed.faces[i],right=fixed.faces[i+1],mid=(left+right)/2;
      fixed.volume.push_back((right-left)*(volumeMeasure(left)+4*volumeMeasure(mid)
                                                          +volumeMeasure(right))/6);
      centers[i]=left<0 && right>0 ? 0. : mid;
    }
    std::vector<double> mapped(nx*pc_.size());
    for (std::size_t j=0;j<pc_.size();++j) {
      for (std::size_t i=0;i<oldNx;++i) {
        const auto target=extra+oldNx-1-i;
        // Transfer the number in each spatial and momentum cell. The local
        // density adjusts to the new area; no work is applied at the switch.
        mapped[j*nx+target]=state[j*oldNx+i]*old.volume[i]/fixed.volume[target];
      }
    }
    state=std::move(mapped);

    const auto ambient=[&](double x) {
      auto a=Checked(provider_->Ambient().Evaluate({front.radius+x,0,0},o_.stop));
      Check(a.region==SEP::CoronaSwcme::AmbientRegion::ParkerExterior &&
            a.velocityMPerS.x>0 && std::abs(a.magneticFieldT.x)>0,
            "passive grid leaves supported outward Parker wind");
      return a;
    };
    CME::ShockTubeMetric metric;
    metric.beginVolumeM3=metric.endVolumeM3=fixed.volume;
    metric.shockNormalAreaM2=1/front.bn;
    for (double x : fixed.faces) {
      const auto a=ambient(x);
      const double field=CME::Norm(a.magneticFieldT);
      metric.faceAreaM2.push_back(1/field);
      metric.faceRelativeVelocityMPerS.push_back(a.velocityMPerS.x*field/std::abs(a.magneticFieldT.x));
    }
    for (double x : centers) {
      const auto a=Checked(provider_->QueryAmbient({front.radius+x,0,0},o_.stop,1));
      Check(a.derivativesValid,"passive Parker divergence unavailable");
      metric.smoothDivergencePerS.push_back(a.gradientU[0]+a.gradientU[4]+a.gradientU[8]);
    }
    // Face diffusion resistance is integral ds/kappa. Factor out the
    // momentum-dependent v*(p/p_ref)^(1/3), leaving a two-point quadrature
    // of 3/(lambda_AU*(r/AU)*|b_r|) between radial cell centers.
    std::vector<double> spatialResistance(nx);
    for (std::size_t i=0;i<nx;++i) {
      const double lo=i==0 ? fixed.faces.front() : centers[i-1];
      const double hi=centers[i];
      for (double q : {-0.5773502691896258,0.5773502691896258}) {
        const double x=(lo+hi)/2+q*(hi-lo)/2;
        const auto a=ambient(x);
        spatialResistance[i]+=(hi-lo)/2*3*au*CME::Norm(a.magneticFieldT)
                              /(o_.mfpAu*(front.radius+x)*std::abs(a.magneticFieldT.x)*au);
      }
    }
    const double pRef=Momentum(o_.pivotMeV);
    for (std::size_t j=0;j<pc_.size();++j) {
      const double factor=speed_[j]*std::cbrt(pc_[j]/pRef);
      for (double resistance : spatialResistance)
        metric.diffusionResistanceSPerM.push_back(resistance/factor);
    }

    // Equal normal speeds in the shared conservative operator remove the
    // jump exactly. All advection and smooth momentum work use the metric.
    // The inner cap has zero exterior SEP density and the outer cap allows
    // advective outflow with zero diffusive gradient.
    CME::PlanarShockStep step;
    step.u1MPerS=step.u2MPerS=ambient(0).velocityMPerS.x;
    step.precursorM=o_.confinement;
    step.transitionM=o_.transition;
    CME::PlanarShockGrid grid{fixed.faces,momentum_};
    Front passive{};
    passive.radius=front.radius;
    const double stop=o_.stop+o_.passiveSeconds;
    for (double begin=o_.stop;begin<stop;) {
      const double end=std::min({begin+o_.dt,stop,nextHour});
      step.durationS=end-begin;
      auto update=Checked(CME::AdvanceTubeShock(grid,step,metric,state));
      Write(history,spectra,end,begin,passive,passive,fixed,update,update.numberPerM3,{},fluence);
      state=std::move(update.numberPerM3);
      if (end==nextHour) {
        WriteHour(hourly,end,fluence);
        nextHour+=3600.;
      }
      begin=end;
    }
  }

  Front At(double t) const {
    const auto ray=Checked(provider_->EvaluateRay({1,0,0},t));
    const auto jump=Checked(provider_->EvaluateFrontPoint(ray.positionM,t));
    const auto B=jump.upstream.magneticFieldT;
    const double bn=std::abs(B.x);
    const double b1=CME::Norm(B), r=CME::Norm(ray.positionM);
    if (jump.status==SF::FrontStatus::SubfastFront) {
      return {r,ray.normalSpeedMPerS,jump.inflowMPerS,0,b1,0,bn,bn/b1,0,0,jump.fastMach,false};
    }
    // The provider has a small declared weak-shock tolerance near onset.
    // If there is no compressive state, only a pre-seed start may skip it.
    if (jump.status==SF::FrontStatus::NumericallyUnresolvedWeakShock &&
        jump.fastMach<=1+provider_->Event().weakMachTolerance) {
      return {r,ray.normalSpeedMPerS,jump.inflowMPerS,0,b1,0,bn,bn/b1,0,0,jump.fastMach,false};
    }
    if (jump.status!=SF::FrontStatus::SolvedFastShock || !jump.downstreamValid)
      throw std::runtime_error("unresolved front at "+std::to_string(t)+" s: "+jump.reason);
    const auto& d=jump.jump.downstream;
    const double b2=CME::Norm(d.magneticFieldT);
    const double u2=ray.normalSpeedMPerS-d.velocityMPerS.x;
    Check(bn>0 && b1>=bn && b2>=bn && u2>0 &&
          u2*std::sqrt(K::kVacuumPermeabilityHPerM*d.massDensityKgM3)>bn,
          "unsupported downstream branch or tangent");
    return {r,ray.normalSpeedMPerS,jump.inflowMPerS,u2,b1,b2,bn,bn/b1,bn/b2,
            jump.upstream.plasma.protonNumberDensityM3,jump.fastMach,true};
  }

  double Cap(const Front& f) const {
    const double xg=2*o_.radialError*f.c2*f.radius/
        (1-std::pow((1-o_.radialError)*f.c2,2));
    const double xs=o_.depthAtAu*(f.radius/au)/f.c2;
    return o_.depthFraction*std::min(xg,xs);
  }
  double DownArea(const Front& f,double x) const {
    const double z=1-f.c2*x/f.radius;
    Check(z>0,"downstream tangent reaches an unsupported radius");
    return z*z/f.b2;
  }
  double UpArea(const Front& f,double x) const {
    // A_perp ds = (1/|B_r|) dr per Wb. Flux conservation on
    // the fixed equatorial Parker tube gives B_r*r^2 = constant.
    return std::pow(1-x/f.radius,2)/f.bn;
  }

  Shape Grid(const Front& f) const {
    constexpr double inner=5.; // m, shock trace lies inside this two-sided cell
    const double outer=2*au-f.radius;
    const double far=Cap(f);
    Check(outer>o_.confinement+o_.transition && far>inner &&
          f.radius-f.c2*far>provider_->Event().physicalInnerRadiusM,
          "tube ends outside conditional support");
    const int n=56*o_.refinement;
    const double cut=o_.confinement+o_.transition;
    Shape s;
    // Resolve the short near-shock diffusion lengths before connecting to
    // a log-spaced exterior. The outer upstream border is stationary in HCI.
    for (int i=n;i>0;--i)
      s.faces.push_back(-(i==n?outer:cut*std::pow(outer/cut,double(i)/n)));
    for (int i=n;i>=0;--i)
      s.faces.push_back(-inner*std::pow(cut/inner,double(i)/n));
    for (int i=0;i<=n;++i)
      s.faces.push_back(inner*std::pow(far/inner,double(i)/n));
    // Simpson integrates each quadratic area exactly on either side.
    // Split the shock cell at the exact jump before taking its volume.
    auto integral=[&](double a,double b) {
      auto area=[&](double x){return b<=0?UpArea(f,x):DownArea(f,x);};
      return (b-a)*(area(a)+4*area((a+b)/2)+area(b))/6;
    };
    for (std::size_t i=1;i<s.faces.size();++i) {
      const double a=s.faces[i-1], b=s.faces[i];
      s.volume.push_back(a<0 && b>0 ? integral(a,0)+integral(0,b):integral(a,b));
    }
    return s;
  }

  CME::ShockTubeMetric Metric(const Front& f0,const Front& f,const Front& f1,
                             const Shape& a,const Shape& mid,const Shape& b,
                             double begin,double end) const {
    const auto nx=mid.volume.size();
    const auto& x=mid.faces;
    const auto t=(begin+end)/2, dt=end-begin;
    CME::ShockTubeMetric m;
    m.beginVolumeM3=a.volume;
    m.endVolumeM3=b.volume;
    m.shockNormalAreaM2=1/f.bn;
    m.faceAreaM2.resize(nx+1);
    m.faceRelativeVelocityMPerS.resize(nx+1);
    m.smoothDivergencePerS.resize(nx);
    const auto ambient=[&](double xx) {
      const auto at=Checked(provider_->Ambient().Evaluate({f.radius-xx,0,0},t));
      Check(at.region==SEP::CoronaSwcme::AmbientRegion::ParkerExterior,
            "upstream mesh leaves the equatorial Parker field");
      return at;
    };
    for (std::size_t i=0;i<=nx;++i) {
      if (x[i]<0) {
        const auto at=ambient(x[i]);
        const double field=CME::Norm(at.magneticFieldT);
        const double c1=std::abs(at.magneticFieldT.x)/field;
        m.faceAreaM2[i]=1/field;
        // Face motion must be relative to the actual radial wind. A/c
        // converts this normal flow into the physical flux along the tube.
        m.faceRelativeVelocityMPerS[i]=
            ((f1.radius-f0.radius-b.faces[i]+a.faces[i])/dt-at.velocityMPerS.x)/c1;
      } else {
        m.faceAreaM2[i]=DownArea(f,x[i]);
        m.faceRelativeVelocityMPerS[i]=f.u2/f.c2-(b.faces[i]-a.faces[i])/dt;
      }
    }
    std::vector<double> centers(nx);
    for (std::size_t i=0;i<nx;++i) {
      const auto lo=x[i], hi=x[i+1], xm=(lo+hi)/2;
      centers[i]=lo<0 && hi>0?0.:xm;
      if (!o_.cooling) continue;
      if (hi<=0) {
        // The provider's stationary radial wind gives div(U)=(r^2 U)'/r^2.
        const double dr=1.e-4*(f.radius-xm);
        const double rm=f.radius-xm-dr, rp=f.radius-xm+dr;
        const double um=ambient(xm+dr).velocityMPerS.x, up=ambient(xm-dr).velocityMPerS.x;
        m.smoothDivergencePerS[i]=(rp*rp*up-rm*rm*um)/(2*dr*std::pow(f.radius-xm,2));
      } else {
        const double z=std::max(0.,xm);
        // At fixed shock-attached arclength, theta=(A_t+a A_x)/A.
        // The jump work is evaluated independently in the shared operator.
        m.smoothDivergencePerS[i]=(DownArea(f1,z)-DownArea(f0,z))/(dt*DownArea(f,z))
                                  -2*f.u2/(f.radius-f.c2*z);
        if (lo<0) {
          const auto source=Checked(provider_->QueryAmbient({f.radius,0,0},t,1));
          Check(source.derivativesValid,"upstream derivative unavailable");
          const double upstream=source.gradientU[0]+source.gradientU[4]+source.gradientU[8];
          const double weightUp=-lo*UpArea(f,lo/2)/mid.volume[i];
          m.smoothDivergencePerS[i]=weightUp*upstream+(1-weightUp)*m.smoothDivergencePerS[i];
        }
      }
    }

    // Tabulate quadrature nodes and the local p-independent factors once.
    // Upstream resistance is ds/kappa = dr/(c*kappa). For either side the
    // Bohm base is pv/(3eB). The local effective accelerator coefficient
    // preserves the projected normal diffusion variance.
    struct Node {double weight, bohm, exterior, blend;};
    std::vector<std::array<Node,2>> nodes(nx+1);
    for (std::size_t i=0;i<=nx;++i) {
      const double left=i==0?x[0]:centers[i-1];
      const double right=i==nx?x.back():centers[i];
      int qi=0;
      for (double q : {-0.5773502691896258,0.5773502691896258}) {
        const double xx=(left+right)/2+(right-left)*q/2;
        auto& node=nodes[i][qi++];
        node.weight=(right-left)/2;
        if (xx<0) {
          const auto at=ambient(xx);
          const auto B=CME::Norm(at.magneticFieldT);
          const double cc=std::pow(at.magneticFieldT.x/B,2);
          Check(cc>0,"grazing upstream magnetic field");
          node.weight/=std::sqrt(cc);
          node.bohm=o_.xi1*(cc+o_.ratio*(1-cc))/(cc*3*K::kElementaryChargeC*B);
          const double w=std::clamp((-xx-o_.confinement)/o_.transition,0.,1.);
          node.blend=w*w*(3-2*w);
          node.exterior=o_.mfpAu*(f.radius-xx)/3;
        } else {
          const double B=1/DownArea(f,xx), cc=f.c2*f.c2;
          node.bohm=o_.xi2*(cc+o_.ratio*(1-cc))/(cc*3*K::kElementaryChargeC*B);
          node.blend=0;
          node.exterior=0;
        }
      }
    }
    m.diffusionResistanceSPerM.reserve(nx*pc_.size());
    const auto pivot=Momentum(o_.pivotMeV);
    for (std::size_t j=0;j<pc_.size();++j) {
      const double pv=pc_[j]*speed_[j], ext=speed_[j]*std::cbrt(pc_[j]/pivot);
      for (std::size_t i=0;i<=nx;++i) {
        double sum=0;
        for (const auto& n : nodes[i]) {
          const double kb=n.bohm*pv, ke=n.exterior*ext;
          // End values are exact. Logarithmic interpolation uses only
          // positive coefficients within the finite precursor transition.
          double k=kb;
          if (n.blend==1) k=ke;
          else if (n.blend>0) k=kb*std::pow(ke/kb,n.blend);
          sum+=n.weight/k;
        }
        if (i<nx) m.diffusionResistanceSPerM.push_back(sum);
        else if (o_.absorbing) m.absorbingEndResistanceSPerM.push_back(sum);
      }
    }
    return m;
  }

  void Write(std::ostream& out,std::ostream& spectra,double t,double begin,const Front& m,
             const Front& f,const Shape& s,const CME::TubeShockUpdate& u,
             const std::vector<double>& state,const std::array<double,3>& first,
             std::vector<double>& hourlyFluence) const {
    const auto nx=s.volume.size();
    const auto& l=u.balance;
    // Sample the 1 AU equatorial upstream radial root on the same moving
    // mesh. At shock contact the trace is continuous in the diffusive law.
    // g is bin-integrated density [m^-3]. v*g/(4pi) is an integral intensity,
    // converted to cm^-2 s^-1 sr^-1. Use exact lower threshold faces.
    const double observer=f.active ? f.radius-au : au-f.radius;
    const auto it=std::upper_bound(s.faces.begin(),s.faces.end(),observer);
    Check(it!=s.faces.begin() && it!=s.faces.end(),"observer outside grid support");
    const auto index=static_cast<std::size_t>(it-s.faces.begin()-1);
    std::array<double,thresholds.size()> integral{}, upward{};
    double n=0,k=0,downstream=0;
    for (std::size_t j=0;j<pc_.size();++j) {
      for (std::size_t i=0;i<nx;++i) {
        const double weight=s.volume[i]*state[j*nx+i];
        n+=weight;
        k+=weight*energy_[j];
        if (f.active && s.faces[i]>=0) downstream+=weight;
      }
      const double jbin=1.e-4*speed_[j]*state[j*nx+index]/(4*K::kPi);
      hourlyFluence[j]+=(t-begin)*jbin;
      for (std::size_t i=0;i<thresholds.size();++i) {
        const auto p=Momentum(thresholds[i]);
        if (momentum_[j]>=p) integral[i]+=jbin;
        if (momentum_[j+1]==p) upward[i]=u.shockUpwardNumber[j];
      }
      if (std::fmod(t-852.,3600.)==0 || t==o_.stop || t==o_.stop+o_.passiveSeconds) {
        const double tl=Energy(momentum_[j])/eMeV, tr=Energy(momentum_[j+1])/eMeV;
        spectra<<t<<','<<tl<<','<<energy_[j]/eMeV<<','<<tr<<','<<jbin/(tr-tl)<<'\n';
      }
    }
    double workFraction=0.;
    out<<begin<<','<<t<<',';
    if (f.active) {
      const double power=0.5*K::kProtonMassKg*m.np*std::pow(m.u1,3)/m.bn;
      workFraction=(l.seedEnergyJ+l.shockWorkJ)/(power*(t-begin));
      out<<1<<','<<f.radius<<','<<f.speed<<','<<m.u1<<','<<m.u2<<','<<m.np<<','
         <<m.u1/m.u2<<','<<Cap(f)<<','<<o_.seedFraction*m.np*m.u1/m.bn;
    } else {
      // A passive row has no front or downstream inventory. The legacy
      // loss columns are the left (inner) and right (outer) cap ledgers here.
      out<<"0,0,0,0,0,0,0,0,0";
    }
    out<<','<<l.seeds<<','<<l.upstreamExit<<','<<l.downstreamExit<<','
       <<l.momentumExit+l.smoothLowerExit+l.smoothUpperExit
       <<','<<l.seedEnergyJ<<','<<l.shockWorkJ<<','<<l.smoothWorkJ<<','
       <<l.upstreamEnergyJ<<','<<l.downstreamEnergyJ<<','
       <<l.momentumExitEnergyJ+l.smoothExitEnergyJ<<','<<l.numberBalanceRelative<<','
       <<l.energyBalanceRelative<<','<<n<<','<<k<<','<<downstream<<','
       <<workFraction;
    for (auto value : integral) out<<','<<value;
    for (auto value : upward) out<<','<<value;
    if (o_.firstCrossings)
      for (auto value : first) out<<','<<value;
    out<<'\n';
  }

  std::shared_ptr<SF::Provider> provider_;
  Options o_;
  std::vector<double> momentum_,pc_,energy_,speed_;
  std::size_t seedBin_=0;
  double seedSplit_=0;
};
} // namespace

int main(int argc,char** argv) {
  try {
    Check(argc>=5 && argc<=7,
          "usage: tube-pilot event-directory parameters.txt history.csv spectra.csv [hourly.csv [passive-seconds]]");
    const std::string dir=std::string(argv[1])+"/";
    const auto config=Checked(SF::ResolveConfiguration(Read(dir+"conditional.event"),
        [&](const std::string& asset) {
          Check(asset=="analytic_quadrupole.csv","unexpected analytic field asset");
          return SEP::Core::Result<std::string>::Success(Read(dir+asset));
        },dir+"conditional.event"));
    Check(config->geometryModel==SF::GeometryModel::HeliocentricSphere &&
          config->referenceEpoch=="2000-07-14T10:45:48Z" &&
          config->ambient.composition.alphaToProtonNumberRatio==0.,
          "pilot requires its declared spherical hydrogen deck");
    std::istringstream settings(Read(argv[2]));
    Options o{};
    int end=-1, cooling=-1, first=-1;
    std::string trailing;
    Check(static_cast<bool>(settings>>o.depthFraction>>o.dt>>o.stop>>o.seedFraction>>o.seedMeV
          >>o.depthAtAu>>o.radialError>>o.confinement>>o.transition>>o.ratio
          >>o.xi1>>o.xi2>>o.mfpAu>>o.pivotMeV>>o.binsPerDecade>>o.refinement>>end>>cooling>>first)
          && !(settings>>trailing) && (end==0 || end==1) && (cooling==0 || cooling==1)
          && (first==0 || first==1),
          "invalid pilot parameter record");
    o.absorbing=end==1;
    o.cooling=cooling==1;
    o.firstCrossings=first==1;
    if (argc==7) {
      std::istringstream extension(argv[6]);
      Check(static_cast<bool>(extension>>o.passiveSeconds) && !(extension>>trailing) &&
            o.passiveSeconds>0 && std::isfinite(o.passiveSeconds),"invalid passive extension duration");
    }
    std::ofstream history(argv[3]), spectra(argv[4]);
    Check(static_cast<bool>(history) && static_cast<bool>(spectra),"cannot create pilot output");
    std::ofstream hourly;
    if (argc>=6) {
      hourly.open(argv[5]);
      Check(static_cast<bool>(hourly),"cannot create hourly spectrum");
    }
    Pilot(Checked(SF::Provider::Create(config)),o).Run(history,spectra,argc>=6?&hourly:nullptr);
    history.flush();
    spectra.flush();
    if (argc==6) hourly.flush();
    Check(static_cast<bool>(history) && static_cast<bool>(spectra) &&
          (argc<6 || static_cast<bool>(hourly)),"pilot output failed");
    return 0;
  } catch(const std::exception& e) {
    std::cerr<<"tube pilot stopped: "<<e.what()<<'\n';
    return 1;
  }
}
