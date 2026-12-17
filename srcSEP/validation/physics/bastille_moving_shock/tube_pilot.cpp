// Deterministic full-domain Bastille pilot. Reuse the AMPS jump, ambient
// providers and conservative tube operator. The upstream equatorial field
// is axisymmetric on the supplied analytic deck, so label its nodes by
// radius. Positive transport coordinates and velocities point downstream.
// Each process owns a whole history. There is no grid/particle handoff here.
#include "shock_front/provider.h"
#include "sep_coronal_cme/constants.h"
#include "sep_coronal_cme/matched_shock_transport.h"
#include "post_passage_scattering.h"
#include "spacecraft_observer.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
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

struct Continuation {
  double crossing=0, anchor=0, anchorRadius=0, gamma=0, wind=0;
  double outer=0, inner=0, postRatio=1;
  bool broad=false, parker=false, zeroWork=false, audit=false;
  bool resonant=false;
  double segmentStart=0, segmentEnd=0;
  explicit operator bool() const { return crossing>0; }
};

struct Options {
  double depthFraction, dt, stop, seedFraction, seedMeV;
  double depthAtAu, radialError, confinement, transition, ratio;
  double xi1, xi2, mfpAu, pivotMeV, passiveSeconds;
  int binsPerDecade, refinement;
  bool absorbing, cooling, firstCrossings;
  int observerCells=0;  // zero preserves the historical exterior mesh and outputs
  bool observerCrossing=false;
  Continuation continuation;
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

// Sidecar product on the five-minute UTC lattice of the historical deck
// (epoch 10:45:48 UTC). It has its own exposure cuts and never adjusts
// the particle time step. Bin fluence is in protons cm^-2 sr^-1 and is
// divided by covered time and bin width before publication.
class ObserverExposures {
 public:
  ObserverExposures(std::ostream& stream,const std::vector<double>& momentum,
                    const std::vector<double>& speed,bool crossing)
      : out_(stream), momentum_(momentum), speed_(speed),
        fluence_(speed.size()), contribution_(speed.size()),
        upstream_(crossing?speed.size():0), downstream_(crossing?speed.size():0),
        crossing_(crossing) {
    out_<<std::setprecision(17)
        <<"start_s,stop_s,covered_s,T_low_MeV,T_high_MeV,j_per_cm2_s_sr_MeV";
    if (crossing_) out_<<",upstream_covered_s,downstream_covered_s,"
                          "upstream_fluence_per_cm2_sr_MeV,downstream_fluence_per_cm2_sr_MeV";
    out_<<'\n';
  }

  void Empty(double begin,double end,double x0=-1.,double x1=-1.) {
    Record(begin,end,nullptr,nullptr,nullptr,x0,x1);
  }
  void Evolved(double begin,double end,const Front& f0,const Front& f1,
               const Shape& s0,const Shape& s1,const std::vector<double>& density0,
               const std::vector<double>& density1) {
    // Negative x is upstream. Only the extended deck uses radial x and
    // the same r² volume measure on both sides. Its observer reconstructs
    // independent profiles in the two halves of the 10 m shock cell
    // with the common trace required by the diffusive model. The original
    // tangent downstream deck retains the historical upstream sampler.
    const auto shockLeft=static_cast<std::size_t>(
        std::lower_bound(s0.faces.begin(),s0.faces.end(),0.)-s0.faces.begin()-1);
    if (!crossing_)
      Check(f0.radius-au<s0.faces[shockLeft] && f1.radius-au<s1.faces[shockLeft],
            "observer enters the unresolved two-sided shock cell");
    Bastille::SpacecraftStep step(s0.faces,s1.faces,f0.radius,f1.radius,-1.,
                                 f0.radius-au,f1.radius-au,crossing_?0:shockLeft,
                                 crossing_?shockLeft:0);
    Record(begin,end,&step,&density0,&density1,f0.radius-au,f1.radius-au);
  }

  void Finish() {
    if (covered_>0.) Flush();
  }

 private:
  void Record(double begin,double end,const Bastille::SpacecraftStep* step,
              const std::vector<double>* density0=nullptr,
              const std::vector<double>* density1=nullptr,
              double x0=-1.,double x1=-1.) {
    Check(begin==cursor_ && end>=begin,"noncontiguous observer state history");
    // Use the same linearly moving shock as the step sampler. Record the
    // time and spectral fluence on each side even in a cut exposure.
    // A detector stationary on the shock is not a one-sided sample.
    Check(!crossing_ || x0!=0. || x1!=0.,"observer dwells on the shock");
    const bool split=crossing_ && ((x0<0. && x1>0.) || (x0>0. && x1<0.));
    const double cut=split?begin+(end-begin)*(x0/(x0-x1)):end;
    for (double from=begin; from<end;) {
      const double to=std::min({end,next_,cut>from?cut:end});
      const double center=((from-begin)+(to-from)/2)/(end-begin);
      const bool downstream=crossing_ && x0+(x1-x0)*center>0.;
      if (step) {
        std::fill(contribution_.begin(),contribution_.end(),0.);
        step->Integrate((from-begin)/(end-begin),(to-begin)/(end-begin),
                        *density0,*density1,contribution_);
        for (std::size_t j=0; j<fluence_.size(); ++j) {
          // The density is integrated in momentum and sampled with
          // v/(4*pi), appropriate to this isotropic proton deck only.
          const double value=(end-begin)*1.e-4*speed_[j]*contribution_[j]/(4*K::kPi);
          fluence_[j]+=value;
          if (crossing_) (downstream?downstream_:upstream_)[j]+=value;
        }
      }
      covered_+=to-from;
      if (crossing_) (downstream?after_:before_)+=to-from;
      from=to;
      if (to==next_) {
        Flush();
        next_+=300.;
      }
    }
    cursor_=end;
  }

  void Flush() {
    for (std::size_t j=0; j<fluence_.size(); ++j) {
      const double lo=Energy(momentum_[j])/eMeV, hi=Energy(momentum_[j+1])/eMeV;
      out_<<next_-300.<<','<<next_<<','<<covered_<<','<<lo<<','<<hi<<','
          <<fluence_[j]/(covered_*(hi-lo));
      if (crossing_)
        out_<<','<<before_<<','<<after_<<','<<upstream_[j]/(hi-lo)<<','<<downstream_[j]/(hi-lo);
      out_<<'\n';
    }
    std::fill(fluence_.begin(),fluence_.end(),0.);
    std::fill(upstream_.begin(),upstream_.end(),0.);
    std::fill(downstream_.begin(),downstream_.end(),0.);
    covered_=before_=after_=0.;
  }

  std::ostream& out_;
  const std::vector<double> &momentum_,&speed_;
  std::vector<double> fluence_,contribution_;
  std::vector<double> upstream_,downstream_;
  bool crossing_;
  double next_=252.,covered_=0.,cursor_=0.,before_=0.,after_=0.;
};

class Pilot {
 public:
  Pilot(std::shared_ptr<SF::Provider> provider, Options opts)
      : provider_(std::move(provider)), o_(opts) {
    const auto& c=o_.continuation;
    if (c) {
      // Extend only the analytic ambient support. The original PCHIP and
      // its endpoint slope are the authoritative pre-passage trajectory.
      auto configuration=provider_->Event().ambient;
      Check(c.crossing==configuration.support.endS &&
            c.anchor>c.crossing && c.anchorRadius>au && c.gamma>=0 && c.wind>0 &&
            c.outer>c.anchorRadius && c.inner>0 && c.inner<au &&
            c.outer<configuration.support.coverageRadiusM && c.postRatio>=0 &&
            o_.stop>c.crossing && !o_.passiveSeconds && !o_.firstCrossings,
            "invalid connected continuation settings");
      const auto utcHour=[](double t){return std::fmod(t-852.,3600.)==0.;};
      Check((c.segmentStart==0 || (c.segmentStart>c.crossing && utcHour(c.segmentStart))) &&
            (c.segmentEnd==0 || (c.segmentEnd>std::max(c.crossing,c.segmentStart) &&
                                c.segmentEnd<o_.stop && utcHour(c.segmentEnd))) &&
            c.segmentStart<o_.stop,"continuation restart requires complete UTC-hour cuts");
      configuration.support.endS=o_.stop;
      ambient_=Checked(SEP::CoronaSwcme::AmbientModel::Create(configuration));
    }
    Check(o_.dt>0 && o_.dt<=60 && o_.stop>0 &&
          (c || o_.stop<=provider_->Event().ambient.support.endS)
          && o_.passiveSeconds>=0 && std::isfinite(o_.stop+o_.passiveSeconds)
          && (o_.depthFraction==.25 || o_.depthFraction==.5 || o_.depthFraction==1)
          && o_.seedFraction>=0 && o_.seedFraction<=1 && o_.seedMeV>0
          && o_.depthAtAu>0 && o_.radialError>0 && o_.radialError<1
          && o_.confinement>0 && o_.transition>0 && o_.ratio>=0 && o_.xi1>0
          && o_.xi2>0 && o_.mfpAu>0 && o_.pivotMeV>0
          && o_.binsPerDecade>=16 && o_.binsPerDecade<=256
          && o_.refinement>=1 && o_.refinement<=4, "invalid pilot settings");
    if (o_.observerCells) {
      if (o_.observerCrossing)
        Check(c && !c.segmentStart && !c.segmentEnd,
              "C7 crossing observer needs a complete radial continuation from the deck epoch");
      else
        Check(!c && !o_.passiveSeconds && At(o_.stop).radius<au,
              "C7 v1 observer needs the radial pre-passage pilot");
    }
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
    if (c.resonant) scattering_.Build(Momentum(1.), pc_);
    const double birthEnergy=o_.seedMeV*eMeV;
    const auto upper=std::upper_bound(energy_.begin(),energy_.end(),birthEnergy);
    Check(upper!=energy_.begin() && upper!=energy_.end(),"seed energy outside mesh centres");
    seedBin_=static_cast<std::size_t>(upper-energy_.begin()-1);
    seedSplit_=(birthEnergy-energy_[seedBin_])/(energy_[seedBin_+1]-energy_[seedBin_]);
  }

  void Run(std::ostream& history, std::ostream& spectra, std::ostream* hourly,
           std::ostream* cohorts, std::ostream* cohortSpectra,std::ostream* crossing,
           const std::string& directory,std::ostream* observerOutput=nullptr) const {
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
    std::vector<double> earlier, fresh;
    std::vector<double> earlierFluence(pc_.size()), freshFluence(pc_.size());
    std::vector<double> shockFluence(pc_.size());
    if (cohorts) {
      *cohorts<<std::setprecision(17)
          <<"start_s,stop_s,earlier_shock_J,fresh_shock_J,fresh_seeds,"
            "earlier_number_residual,fresh_number_residual,earlier_energy_residual,"
            "fresh_energy_residual,superposition_relative";
      for (int threshold : {10,30,100})
        *cohorts<<",earlier_gt_"<<threshold<<",fresh_gt_"<<threshold
                <<",fresh_shock_gt_"<<threshold<<",fresh_advective_out_gt_"<<threshold
                <<",fresh_diffusive_out_gt_"<<threshold;
      *cohorts<<'\n';
      *cohortSpectra<<std::setprecision(17)
          <<"start_s,stop_s,T_low_MeV,T_high_MeV,earlier_j,fresh_j,fresh_shock_j\n";
    }
    std::array<std::vector<double>,3> unmarked;
    std::unique_ptr<ObserverExposures> observer;
    if (observerOutput) observer=std::make_unique<ObserverExposures>(
        *observerOutput,momentum_,speed_,o_.observerCrossing);
    const auto emptyExposure=[&](double a,double b) {
      if (observer && o_.observerCrossing)
        observer->Empty(a,b,At(a).radius-au,At(b).radius-au);
      else if (observer)
        observer->Empty(a,b);
    };
    // Locate first physically active slice without a seed or an artificial
    // compressive step on the subfast side. A bisection using the Mach readback
    // excludes any unresolved numerical jump instead of interpolating r.
    const auto& c=o_.continuation;
    const double segmentEnd=c.segmentEnd>0?c.segmentEnd:o_.stop;
    double nextSpectrum=852; // 14 July 11:00 UTC, relative to 10:45:48.
    if (c.segmentStart>0) {
      Restore(directory+"restart-in.txt",c.segmentStart,earlier,fresh);
      state.resize(earlier.size());
      for (std::size_t i=0;i<state.size();++i) state[i]=earlier[i]+fresh[i];
      nextSpectrum=c.segmentStart+3600.;
    }
    for (double cut=c.segmentStart; cut<segmentEnd; ) {
      // Momentary spectra on UTC hour edges. For hourly intensities the
      // postprocessor integrates the per-step values over native exposures.
      const double join=o_.continuation && cut<o_.continuation.crossing
          ? o_.continuation.crossing : o_.stop;
      const double end=std::min({cut+o_.dt,segmentEnd,nextSpectrum,join});
      const bool endOfHour=end==nextSpectrum;
      if (endOfHour) nextSpectrum+=3600.;
      double begin=cut;
      cut=end;
      bool occupied=!state.empty();
      if (!occupied) {
        if (!At(end).active) {
          // This sealed deck begins with empty event inventory. Its
          // supported pre-injection intervals carry exactly zero excess.
          emptyExposure(begin,end);
          continue;
        }
        if (!At(begin).active) {
          double left=begin,right=end;
          for (int i=0;i<24;++i) {
            const double mid=(left+right)/2;
            if (At(mid).active) right=mid;
            else left=mid;
          }
          emptyExposure(begin,right);
          begin=right;
        }
      }
      if (!(begin<end)) continue;
      const Front f0=At(begin), f1=At(end), f=At((begin+end)/2);
      Check(o_.continuation || (f0.active && f1.active && f.active),
            "occupied domain needs supported shock continuation");
      const Shape s0=Grid(f0), s1=Grid(f1), sm=Grid(f);
      const auto nx=sm.volume.size();
      if (!occupied) state.assign(nx*pc_.size(),0.);
      const std::vector<double> observerBegin=observer?state:std::vector<double>{};
      CME::PlanarShockGrid grid{sm.faces,momentum_};
      CME::PlanarShockStep step;
      step.durationS=end-begin;
      step.u1MPerS=f.u1;
      step.u2MPerS=f.u2;
      step.precursorM=Confinement(f);
      step.transitionM=o_.transition;
      step.seedProtonsPerS=f.active?o_.seedFraction*f.np*f.u1/f.bn:0.;
      step.seedBin=seedBin_;
      step.upperSeedFraction=seedSplit_;
      auto metric=Metric(f0,f,f1,s0,sm,s1,begin,end);
      CME::TubeShockUpdate accepted;
      const bool after=o_.continuation && begin>=o_.continuation.crossing;
      if (after) {
        if (earlier.empty()) {
          earlier=state;
          fresh.assign(state.size(),0.);
          WriteCrossing(*crossing,begin,s0,earlier);
        }
        // The shared prescribed operator is linear. Starting both cohorts
        // from the exact accepted crossing state gives the no-new-seed arm
        // and the added population without subtracting large outputs.
        auto noSeeds=step;
        noSeeds.seedProtonsPerS=0.;
        if (o_.continuation.zeroWork) {
          step=noSeeds;
          step.u2MPerS=step.u1MPerS;
          noSeeds=step;
        }
        auto oldUpdate=Checked(CME::AdvanceTubeShock(grid,noSeeds,metric,earlier));
        auto newUpdate=Checked(CME::AdvanceTubeShock(grid,step,metric,fresh));
        double superposition=0.;
        if (o_.continuation.audit) {
          const auto direct=Checked(CME::AdvanceTubeShock(grid,step,metric,state));
          long double error=0, scale=0;
          for (std::size_t i=0;i<state.size();++i) {
            error+=std::abs(direct.numberPerM3[i]-oldUpdate.numberPerM3[i]-newUpdate.numberPerM3[i]);
            scale+=direct.numberPerM3[i];
          }
          superposition=static_cast<double>(error/scale);
          Check(superposition<=1.e-11,"cohort superposition disagrees with direct combined solve");
        }
        earlier=std::move(oldUpdate.numberPerM3);
        fresh=std::move(newUpdate.numberPerM3);
        for (std::size_t i=0;i<state.size();++i) state[i]=earlier[i]+fresh[i];
        accepted=Combine(oldUpdate,newUpdate);
        WriteCohorts(*cohorts,begin,end,f1,s1,metric,oldUpdate.balance,newUpdate.balance,
                     earlier,fresh,superposition,earlierFluence,freshFluence,shockFluence);
      } else {
        accepted=Checked(CME::AdvanceTubeShock(grid,step,metric,state));
        state=std::move(accepted.numberPerM3);
        if (cohorts) AccumulateEarlier(f1,s1,state,end-begin,earlierFluence);
      }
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
      if (observer) observer->Evolved(begin,end,f0,f1,s0,s1,observerBegin,state);
      if (endOfHour) {
        WriteHour(hourly,end,hourlyFluence);
        if (cohortSpectra) WriteCohortHour(*cohortSpectra,end,earlierFluence,freshFluence,shockFluence);
      }
    }
    if (c.segmentEnd>0) SaveRestart(directory+"restart-out.txt",segmentEnd,earlier,fresh);
    if (observer) observer->Finish();
    if (o_.passiveSeconds>0)
      RunPassive(history,spectra,hourly,nextSpectrum,hourlyFluence,state);
  }

 private:
  void SaveRestart(const std::string& file,double elapsed,const std::vector<double>& earlier,
                   const std::vector<double>& fresh) const {
    // Checkpoints occur only after the accepted step and UTC-hour output.
    // No partial-hour accumulator survives a segment boundary. Store the
    // two conserved cohort densities separately, with round-trip decimal
    // precision, along with the exact grid geometry and momentum faces.
    const auto grid=Grid(At(elapsed));
    std::ofstream out(file);
    out<<std::setprecision(17)<<"bastille-continuation-v1 "<<elapsed<<' '
       <<grid.faces.size()<<' '<<momentum_.size()<<' '<<earlier.size()<<'\n';
    for (const auto* array : {&grid.faces,&grid.volume,&momentum_,&earlier,&fresh}) {
      for (double x : *array) out<<x<<' ';
      out<<'\n';
    }
    out.flush();
    Check(static_cast<bool>(out),"cannot write continuation restart");
  }

  void Restore(const std::string& file,double elapsed,std::vector<double>& earlier,
               std::vector<double>& fresh) const {
    std::ifstream in(file);
    const auto grid=Grid(At(elapsed));
    std::string version,trailing;
    double storedEpoch=0.;
    std::size_t faces=0,momenta=0,count=0;
    Check(static_cast<bool>(in>>version>>storedEpoch>>faces>>momenta>>count) &&
          version=="bastille-continuation-v1" && storedEpoch==elapsed &&
          faces==grid.faces.size() && momenta==momentum_.size() &&
          count==grid.volume.size()*pc_.size(),"restart epoch or dimensions disagree with the model");
    for (const auto* array : {&grid.faces,&grid.volume,&momentum_}) {
      for (double x : *array) {
        double value=0.;
        Check(static_cast<bool>(in>>value) && value==x,"restart geometry or momentum faces changed");
      }
    }
    for (auto* array : {&earlier,&fresh}) {
      array->resize(count);
      for (auto& x : *array)
        Check(static_cast<bool>(in>>x) && std::isfinite(x) && x>=0.,"invalid restart cohort density");
    }
    Check(!(in>>trailing),"unexpected restart operands");
  }

  void WriteCrossing(std::ostream& output,double elapsed,const Shape& grid,
                     const std::vector<double>& earlier) const {
    // Save the accepted state before applying a post-passage seed or
    // compression step. Spatial indices refer to this exact ALE grid;
    // volume times density reconstructs the number per magnetic weber.
    // The immutable inputs and cumulative boundary receipts are stored
    // alongside this file in the run directory.
    output<<std::setprecision(17)
          <<"elapsed_s,cell,x_min_m,x_max_m,volume_m3_per_Wb,p_min_kg_m_s,p_max_kg_m_s,"
            "center_kinetic_J,earlier_per_m3,fresh_per_m3\n";
    const auto nx=grid.volume.size();
    for (std::size_t j=0;j<pc_.size();++j)
      for (std::size_t i=0;i<nx;++i)
        output<<elapsed<<','<<i<<','<<grid.faces[i]<<','<<grid.faces[i+1]<<','<<grid.volume[i]
              <<','<<momentum_[j]<<','<<momentum_[j+1]<<','<<energy_[j]<<','<<earlier[j*nx+i]<<",0\n";
    output.flush();
    Check(static_cast<bool>(output),"cannot retain the accepted crossing state");
  }

  static double Blend(double x) {
    x=std::clamp(x,0.,1.);
    return x*x*(3-2*x);
  }

  double Confinement(const Front& f) const {
    if (!o_.continuation.broad) return o_.confinement;
    return o_.confinement+(.1*f.radius-o_.confinement)*Blend((f.radius/au-1.)/.1);
  }

  std::pair<double,double> ContinuationFront(double t) const {
    const auto& c=o_.continuation;
    const auto origin=Checked(provider_->Trajectory(c.crossing));
    const double interval=c.anchor-c.crossing;
    const double secant=(c.anchorRadius-au)/interval;
    if (t>=c.anchor) {
      const auto drag=Checked(SF::EvaluateQuadraticDrag(t,c.anchor,c.anchorRadius,secant,c.wind,c.gamma));
      return {drag.apexRadiusM,drag.apexSpeedMPerS};
    }
    // The Hermite bridge preserves the original terminal speed. Its only
    // nonlinear term is the difference from the NEAR secant at the join.
    const double x=(t-c.crossing)/interval, delta=origin.apexSpeedMPerS-secant;
    return {au+secant*(t-c.crossing)+interval*delta*x*(1-x)*(1-x),
            secant+delta*(1-x)*(1-3*x)};
  }

  auto AmbientAt(double radius,double t) const {
    return Checked((ambient_?*ambient_:provider_->Ambient()).Evaluate({radius,0,0},t));
  }

  static CME::TubeShockUpdate Combine(const CME::TubeShockUpdate& oldUpdate,
                                      const CME::TubeShockUpdate& newUpdate) {
    CME::TubeShockUpdate result;
    auto& b=result.balance;
    const auto& old=oldUpdate.balance;
    const auto& fresh=newUpdate.balance;
    // Add physical operands. Residuals are diagnostic maxima, not work.
    for (auto field : {&CME::PlanarShockBalance::seeds,&CME::PlanarShockBalance::upstreamExit,
         &CME::PlanarShockBalance::downstreamExit,&CME::PlanarShockBalance::momentumExit,
         &CME::PlanarShockBalance::seedEnergyJ,&CME::PlanarShockBalance::shockWorkJ,
         &CME::PlanarShockBalance::upstreamEnergyJ,&CME::PlanarShockBalance::downstreamEnergyJ,
         &CME::PlanarShockBalance::momentumExitEnergyJ,&CME::PlanarShockBalance::smoothWorkJ,
         &CME::PlanarShockBalance::smoothLowerExit,&CME::PlanarShockBalance::smoothUpperExit,
         &CME::PlanarShockBalance::smoothExitEnergyJ})
      b.*field=old.*field+fresh.*field;
    b.numberBalanceRelative=std::max(old.numberBalanceRelative,fresh.numberBalanceRelative);
    b.energyBalanceRelative=std::max(old.energyBalanceRelative,fresh.energyBalanceRelative);
    result.shockUpwardNumber=oldUpdate.shockUpwardNumber;
    for (std::size_t i=0;i<result.shockUpwardNumber.size();++i)
      result.shockUpwardNumber[i]+=newUpdate.shockUpwardNumber[i];
    return result;
  }

  std::size_t Cell(const Shape& s,double x) const {
    const auto it=std::upper_bound(s.faces.begin(),s.faces.end(),x);
    Check(it!=s.faces.begin() && it!=s.faces.end(),"observer outside grid support");
    return static_cast<std::size_t>(it-s.faces.begin()-1);
  }

  double BinIntensity(std::size_t j,double density) const {
    return 1.e-4*speed_[j]*density/(4*K::kPi);
  }

  void AccumulateEarlier(const Front& f,const Shape& s,const std::vector<double>& state,
                         double dt,std::vector<double>& fluence) const {
    const auto index=Cell(s,f.radius-au), nx=s.volume.size();
    for (std::size_t j=0;j<pc_.size();++j) fluence[j]+=dt*BinIntensity(j,state[j*nx+index]);
  }

  void WriteCohortHour(std::ostream& output,double end,std::vector<double>& earlier,
                       std::vector<double>& fresh,std::vector<double>& shock) const {
    if (end>=4452.) for (std::size_t j=0;j<pc_.size();++j) {
      const double lo=Energy(momentum_[j])/eMeV, hi=Energy(momentum_[j+1])/eMeV;
      const double factor=3600.*(hi-lo);
      output<<end-3600.<<','<<end<<','<<lo<<','<<hi<<','
            <<earlier[j]/factor<<','<<fresh[j]/factor<<','<<shock[j]/factor<<'\n';
    }
    for (auto* group : {&earlier,&fresh,&shock}) std::fill(group->begin(),group->end(),0.);
  }

  void WriteCohorts(std::ostream& out,double begin,double end,const Front& f,const Shape& s,
                    const CME::ShockTubeMetric& metric,const CME::PlanarShockBalance& old,
                    const CME::PlanarShockBalance& added,const std::vector<double>& earlier,
                    const std::vector<double>& fresh,double superposition,
                    std::vector<double>& oldFluence,std::vector<double>& newFluence,
                    std::vector<double>& shockFluence) const {
    const auto index=Cell(s,f.radius-au), shock=Cell(s,0.), nx=s.volume.size();
    const auto face=index+1<nx?index+1:index;
    const auto flow=AmbientAt(au,(begin+end)/2);
    const double observerWind=Downstream(f,f.radius-au,flow).wind;
    std::array<std::array<double,5>,3> bands{};
    const double dt=end-begin;
    for (std::size_t j=0;j<pc_.size();++j) {
      const auto base=j*nx;
      const double a=BinIntensity(j,earlier[base+index]), b=BinIntensity(j,fresh[base+index]);
      const double q=BinIntensity(j,fresh[base+shock]);
      oldFluence[j]+=dt*a;
      newFluence[j]+=dt*b;
      shockFluence[j]+=dt*q;
      // Observer-frame radial current reconstructed from the nearest
      // solved face. A_r = 1/|B_r| converts its diffusive tube current
      // to a local normal flux (protons m^-2 s^-1, outward positive).
      const double adv=observerWind*fresh[base+index];
      const double diff=metric.faceAreaM2[face]*(fresh[base+face]-fresh[base+face-1])
          /metric.diffusionResistanceSPerM[base+face]*(f.bn*std::pow(f.radius/au,2));
      for (std::size_t k=0;k<bands.size();++k)
        if (momentum_[j]>=Momentum(std::array<int,3>{10,30,100}[k])) {
          bands[k][0]+=a; bands[k][1]+=b; bands[k][2]+=q; bands[k][3]+=adv; bands[k][4]+=diff;
        }
    }
    out<<begin<<','<<end<<','<<old.shockWorkJ<<','<<added.shockWorkJ<<','<<added.seeds<<','
       <<old.numberBalanceRelative<<','<<added.numberBalanceRelative<<','
       <<old.energyBalanceRelative<<','<<added.energyBalanceRelative<<','<<superposition;
    for (const auto& band : bands) for (double x : band) out<<','<<x;
    out<<'\n';
  }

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
    const bool beyond=o_.continuation && t>o_.continuation.crossing;
    SF::GeometrySample ray;
    SF::ShockRecord jump;
    if (beyond) {
      const auto [radius,speed]=ContinuationFront(t);
      ray=Checked(SF::EvaluateHeliocentricSphereRay(radius,speed,{1,0,0}));
      jump.upstream=AmbientAt(radius,t);
      const auto& a=jump.upstream;
      const auto& config=provider_->Event();
      const auto result=Checked(SF::EvaluateLocalJump(
          {a.plasma.massDensityKgM3,a.plasma.pressurePa,a.velocityMPerS,a.magneticFieldT},
          ray.outwardNormal,speed,config.ambient.composition.gammaAdiabatic,
          config.weakMachTolerance,config.rhResidualTolerance,config.ambient.ambient.minimumMagneticFieldT));
      jump.status=result.status;
      jump.inflowMPerS=result.inflowMPerS;
      jump.fastMach=result.fastMach;
      jump.downstreamValid=result.downstreamValid;
      jump.jump=result.jump;
      jump.reason=result.reason;
    } else {
      ray=Checked(provider_->EvaluateRay({1,0,0},t));
      jump=Checked(provider_->EvaluateFrontPoint(ray.positionM,t));
    }
    const auto B=jump.upstream.magneticFieldT;
    const double bn=std::abs(B.x);
    const double b1=CME::Norm(B), r=CME::Norm(ray.positionM);
    if (jump.status==SF::FrontStatus::SubfastFront) {
      // A subfast continuation still transports the existing population
      // with equal normal speeds. The shared operator supplies zero work.
      if (beyond)
        return {r,ray.normalSpeedMPerS,jump.inflowMPerS,jump.inflowMPerS,
                b1,b1,bn,bn/b1,bn/b1,jump.upstream.plasma.protonNumberDensityM3,jump.fastMach,false};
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

  double DownExtent(const Front& f) const {
    // Start on the extended mesh. The inner cap follows half the shock
    // radius until it reaches the fixed admitted engineering cap.
    return f.radius-std::min(.5*f.radius,o_.continuation.inner);
  }

  double DownMatch(const Front& f) const {
    // The original tangent support is an arclength. Use its normal
    // projection for a bounded downstream jump patch in radial x.
    return std::min(Cap(f)*f.c2,.8*DownExtent(f));
  }

  struct DownState { double cosine, field, wind, blend; };

  DownState Downstream(const Front& f,double x,
                       const SEP::CoronaSwcme::AmbientPrimitive& ambient) const {
    const double patch=DownMatch(f);
    const double blend=Blend(2*x/patch-1);
    const double ambientCosine=std::abs(ambient.magneticFieldT.x)/CME::Norm(ambient.magneticFieldT);
    const double cosine=f.c2+(ambientCosine-f.c2)*blend;
    // Conditional radial magnetic flux conservation fixes A_perp ds =
    // dr/|B_r| on both sides. The local jump direction relaxes to the
    // Parker direction and the radial flow to the analytic wind. This
    // engineering background carries no cloud or measured sheath claim.
    const double field=1/(cosine*UpArea(f,x));
    const double jumpWind=f.speed-f.u2;
    return {cosine,field,jumpWind+(ambient.velocityMPerS.x-jumpWind)*blend,blend};
  }

  Shape Grid(const Front& f) const {
    constexpr double inner=5.; // m, shock trace lies inside this two-sided cell
    const bool extended=static_cast<bool>(o_.continuation);
    const double outer=(extended?o_.continuation.outer:2*au)-f.radius;
    const double far=extended?DownExtent(f):Cap(f);
    const double cut=Confinement(f)+o_.transition;
    Check(outer>cut && far>inner &&
          f.radius-(extended?1.:f.c2)*far>provider_->Event().physicalInnerRadiusM,
          "tube ends outside conditional support");
    const int n=56*o_.refinement;
    const int exterior=o_.observerCells?o_.observerCells:n;
    Shape s;
    // Resolve the short near-shock diffusion lengths before connecting to
    // a log-spaced exterior. The outer upstream border is stationary in HCI.
    for (int i=exterior;i>0;--i)
      s.faces.push_back(-(i==exterior?outer:cut*std::pow(outer/cut,double(i)/exterior)));
    for (int i=n;i>=0;--i)
      s.faces.push_back(-inner*std::pow(cut/inner,double(i)/n));
    const double downstreamCut=extended?DownMatch(f):far;
    for (int i=0;i<=n;++i)
      s.faces.push_back(inner*std::pow(downstreamCut/inner,double(i)/n));
    if (extended)
      for (int i=1;i<=n;++i) s.faces.push_back(downstreamCut+(far-downstreamCut)*double(i)/n);
    // Simpson integrates each quadratic area exactly on either side.
    // Split the shock cell at the exact jump before taking its volume.
    auto integral=[&](double a,double b) {
      auto area=[&](double x){return extended || b<=0?UpArea(f,x):DownArea(f,x);};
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
    const bool extended=static_cast<bool>(o_.continuation);
    const double ratio=extended && begin>=o_.continuation.crossing?o_.continuation.postRatio:o_.ratio;
    CME::ShockTubeMetric m;
    m.beginVolumeM3=a.volume;
    m.endVolumeM3=b.volume;
    m.shockNormalAreaM2=1/f.bn;
    m.faceAreaM2.resize(nx+1);
    m.faceRelativeVelocityMPerS.resize(nx+1);
    m.smoothDivergencePerS.resize(nx);
    m.emptyDownstreamInflow=extended;
    const auto ambient=[&](double xx) {
      const auto at=AmbientAt(f.radius-xx,t);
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
      } else if (extended) {
        const auto down=Downstream(f,x[i],ambient(x[i]));
        m.faceAreaM2[i]=1/down.field;
        m.faceRelativeVelocityMPerS[i]=
            ((f1.radius-f0.radius-b.faces[i]+a.faces[i])/dt-down.wind)/down.cosine;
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
      if (extended) {
        // In a radial flux tube smooth adiabatic work uses r^-2 d(r²U)/dr.
        // A shock cell integrates each side independently to exclude the
        // compressive discontinuity already paid by the shared operator.
        const auto divergence=[&](double left,double right,bool downstream) {
          const auto at=[&](double xx) {
            const double r=f.radius-xx;
            const auto plasma=ambient(xx);
            const double speed=downstream?Downstream(f,xx,plasma).wind:plasma.velocityMPerS.x;
            return r*r*speed/(f.bn*f.radius*f.radius);
          };
          return at(left)-at(right);
        };
        const double integral=lo<0 && hi>0?divergence(lo,0,false)+divergence(0,hi,true)
            : divergence(lo,hi,lo>=0);
        m.smoothDivergencePerS[i]=integral/mid.volume[i];
      } else if (hi<=0) {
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
    struct Node {
      double weight, bohm, exterior, blend;
      double precursorIndex=-1.;
    };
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
          node.bohm=o_.xi1*(cc+ratio*(1-cc))/(cc*3*K::kElementaryChargeC*B);
          const double w=std::clamp((-xx-Confinement(f))/o_.transition,0.,1.);
          node.blend=w*w*(3-2*w);
          node.exterior=o_.mfpAu*(f.radius-xx)/3;
          if (o_.continuation.resonant && begin>=o_.continuation.crossing) {
            // The experiment shares the historical state up to passage.
            // Thereafter transfer the published local profile at fixed
            // field-line distance. Convert normal distance with the local
            // shock obliquity. Normalize to the ambient Parker MFP and
            // retain the same projection of the local diffusion tensor.
            node.precursorIndex=scattering_.Index(-xx/(f.c1*au));
            node.exterior*=(cc+ratio*(1-cc))/cc;
          }
        } else if (extended) {
          const auto down=Downstream(f,xx,ambient(xx));
          const double cc=down.cosine*down.cosine;
          node.weight/=down.cosine;
          const double effectiveRatio=ratio+(1-ratio)*down.blend;
          node.bohm=o_.xi2*(cc+effectiveRatio*(1-cc))/(cc*3*K::kElementaryChargeC*down.field);
          node.blend=o_.continuation.parker?down.blend:0.;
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
          if (n.precursorIndex>=0.) k=ke*scattering_.Interpolate(j,n.precursorIndex);
          else if (n.blend==1) k=ke;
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
    const double observer=(o_.continuation || f.active) ? f.radius-au : au-f.radius;
    const auto index=Cell(s,observer);
    std::array<double,thresholds.size()> integral{}, upward{};
    double n=0,k=0,downstream=0;
    for (std::size_t j=0;j<pc_.size();++j) {
      for (std::size_t i=0;i<nx;++i) {
        const double weight=s.volume[i]*state[j*nx+i];
        n+=weight;
        k+=weight*energy_[j];
        if ((o_.continuation || f.active) && s.faces[i]>=0) downstream+=weight;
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
    if (f.active || o_.continuation) {
      const double power=0.5*K::kProtonMassKg*m.np*std::pow(m.u1,3)/m.bn;
      workFraction=power>0?(l.seedEnergyJ+l.shockWorkJ)/(power*(t-begin)):0.;
      out<<int(f.active)<<','<<f.radius<<','<<f.speed<<','<<m.u1<<','<<m.u2<<','<<m.np<<','
         <<m.u1/m.u2<<','<<Cap(f)<<','
         <<(o_.continuation?l.seeds/(t-begin):o_.seedFraction*m.np*m.u1/m.bn);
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
  std::shared_ptr<const SEP::CoronaSwcme::AmbientModel> ambient_;
  Options o_;
  Bastille::PostPassageScattering scattering_;
  std::vector<double> momentum_,pc_,energy_,speed_;
  std::size_t seedBin_=0;
  double seedSplit_=0;
};
} // namespace

int main(int argc,char** argv) {
  try {
    Check(argc>=5 && argc<=7,
          "usage: tube-pilot event-directory parameters.txt history.csv spectra.csv [hourly.csv [passive-seconds|--beyond-1au]]");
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
    if (argc==7 && std::string(argv[6])=="--beyond-1au") {
      auto& c=o.continuation;
      std::istringstream extension(Read(dir+"continuation.txt"));
      int broad=-1, parker=-1, zero=-1, audit=-1;
      Check(static_cast<bool>(extension>>c.crossing>>c.anchor>>c.anchorRadius>>c.gamma>>c.wind
            >>c.outer>>c.inner>>c.postRatio>>broad>>parker>>zero>>audit)
            && (broad==0 || broad==1) && (parker==0 || parker==1)
            && (zero==0 || zero==1) && (audit==0 || audit==1) && c.crossing>0,
            "invalid beyond-1-AU parameter record");
      c.broad=broad==1;
      c.parker=parker==1;
      c.zeroWork=zero==1;
      c.audit=audit==1;
      extension>>std::ws;
      if (extension.peek()!=std::char_traits<char>::eof()) {
        Check(static_cast<bool>(extension>>c.segmentStart>>c.segmentEnd),
              "invalid continuation segment bounds");
        if (extension>>trailing) {
          c.resonant=trailing=="resonant-v1";
          Check(c.resonant && !c.segmentStart && !c.segmentEnd && !c.broad && c.postRatio==1.
                && !(extension>>trailing),"invalid or unsupported resonant continuation");
        }
      }
    } else if (argc==7) {
      std::istringstream extension(argv[6]);
      Check(static_cast<bool>(extension>>o.passiveSeconds) && !(extension>>trailing) &&
            o.passiveSeconds>0 && std::isfinite(o.passiveSeconds),"invalid passive extension duration");
    }
    // Observer diagnostics are opt-in via a separate sealed operand; old
    // parameter records and executable invocations keep their exact schema.
    namespace fs=std::filesystem;
    if (fs::exists(dir+"observer.txt")) {
      std::istringstream observer(Read(dir+"observer.txt"));
      std::string version;
      Check(static_cast<bool>(observer>>version>>o.observerCells) &&
            (version=="c7-v1" || version=="c7-v2") &&
            (o.observerCells==56 || o.observerCells==113 || o.observerCells==227) &&
            !(observer>>trailing),"invalid C7 observer record");
      o.observerCrossing=version=="c7-v2";
    }
    const auto observerPath=dir+"observer-exposures.csv";
    const auto observerTemporary=observerPath+".part";
    std::ofstream observerOutput;
    if (o.observerCells) {
      Check(!fs::exists(observerPath) && !fs::exists(observerTemporary),
            "observer output already exists");
      observerOutput.open(observerTemporary);
      Check(static_cast<bool>(observerOutput),"cannot create observer exposure file");
    }
    std::ofstream history(argv[3]), spectra(argv[4]);
    Check(static_cast<bool>(history) && static_cast<bool>(spectra),"cannot create pilot output");
    std::ofstream hourly;
    if (argc>=6) {
      hourly.open(argv[5]);
      Check(static_cast<bool>(hourly),"cannot create hourly spectrum");
    }
    std::ofstream cohorts,cohortSpectra,crossing;
    if (o.continuation) {
      cohorts.open(dir+"cohorts.csv");
      cohortSpectra.open(dir+"cohort-hourly.csv");
      crossing.open(dir+"crossing.csv");
      Check(cohorts && cohortSpectra && crossing,"cannot create continuation cohort outputs");
    }
    Pilot(Checked(SF::Provider::Create(config)),o).Run(history,spectra,argc>=6?&hourly:nullptr,
        o.continuation?&cohorts:nullptr,o.continuation?&cohortSpectra:nullptr,
        o.continuation?&crossing:nullptr,dir,o.observerCells?&observerOutput:nullptr);
    history.flush();
    spectra.flush();
    if (argc>=6) hourly.flush();
    if (o.continuation) {
      cohorts.flush();
      cohortSpectra.flush();
      Check(cohorts && cohortSpectra,"continuation cohort output failed");
    }
    Check(static_cast<bool>(history) && static_cast<bool>(spectra) &&
          (argc<6 || static_cast<bool>(hourly)),"pilot output failed");
    if (o.observerCells) {
      observerOutput.close();
      Check(static_cast<bool>(observerOutput),"observer exposure write failed");
      fs::rename(observerTemporary,observerPath);
    }
    return 0;
  } catch(const std::exception& e) {
    std::cerr<<"tube pilot stopped: "<<e.what()<<'\n';
    return 1;
  }
}
