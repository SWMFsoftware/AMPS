// Bastille Day conditional pilot. This deterministic driver links the Track A
// and resolved Track B scattering kernels on one straight, uniform tube.
// z points upstream in the shock frame; the plasma and outward-propagating
// waves move at -U and v_A-U respectively. The wave frame is uniform, so
// advection and a single-branch collision operator preserve the p' panel.
#include "sep_b9_legacy_exchange.h"
#include "sep_resonant_collision.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace {
namespace RC = SEP::Transport::ResonantCollision;
namespace B = SEP::Turbulence::LegacyExchange;
namespace R = SEP::Turbulence::LegacyRates;
using Values = std::vector<double>;
constexpr double pi = 3.14159265358979323846;
constexpr double mev = 1.602176634e-13;
constexpr int bins = R::SpectralBins;

void check(bool condition, const char* reason) {
  if (!condition) throw std::runtime_error(reason);
}

void require(const SEP::Transport::Status& status) {
  if (!status.ok()) throw std::runtime_error(status.message);
}

struct Face {
  int first = -1, second = -1;
  double fraction = 1, left = 0, right = 0, firstPay = 0, secondPay = 0;
};

struct Panel {
  Values pitch, weight, source, velocity, kinetic;
  std::vector<Face> faces;
  Values previous, current;
  double momentum = 0, lower = 0, upper = 0, volume = 0;
};

struct Sight { double momentum, pitch, factor; };
struct Exposure {
  double time, ace, soho;
  std::vector<Sight> aperture;
};

struct Line {
  const bool trackA;
  B::Frame frame;
  RC::Spectrum spectrum;
  B::FrozenWaves legacy;
  Values edges, common, seed;
  std::vector<Panel> panels;
  std::vector<Exposure> samples;
  int cells = 0, requestedPitch = 0;
  double length = 0, drift = 0, sourceScale = 0, slope = 0, dx = 0;
  double rateAudit = 0;

  Line(std::istream& in, bool useA) : trackA(useA) {
    int speeds = 0, nSample = 0;
    double lo = 0, hi = 0, slopePower = 0, referenceK = 0, power = 0;
    R::Background plasma;
    in >> cells >> requestedPitch >> speeds >> nSample >> length >> drift
       >> plasma.magneticFieldT >> plasma.massDensityKgPerM3 >> plasma.protonMassKg
       >> plasma.protonChargeC >> plasma.lightSpeedMPerS >> plasma.permeability
       >> lo >> hi >> referenceK >> power >> slopePower >> sourceScale >> slope;
    check(in.good() && cells > 1 && requestedPitch >= 4 && speeds > 1 &&
          nSample > 0 && hi > lo && lo > 0 && sourceScale > 0, "invalid tube deck");
    require(B::PrepareFrame(plasma, 1, 1, &frame));
    check(drift > frame.alfven, "wave inflow must be at the far boundary");
    dx = length/cells;
    // A physical volume of 1 m^3 is used for local rate and payment units.
    // State density is particles/m^3 or magnetic J/m^3 by bin. The volume
    // factor for the global ledger is dx times a unit tube cross section.
    spectrum.volumeM3 = legacy.volumeM3 = 1;
    spectrum.meanMagneticFieldT = plasma.magneticFieldT;
    spectrum.alfvenSpeedMPerS = frame.alfven;
    spectrum.vacuumPermeabilityHPerM = plasma.permeability;
    spectrum.polarizationResolved = true;
    spectrum.identity = "uniform Bastille Day pilot";
    spectrum.generation = 1;
    spectrum.domain.authority = RC::DomainAuthority::ValidationStudy;
    spectrum.domain.provenance = "nondispersive one-branch comparison";
    R::Background const& p = frame.plasma;
    B::ResolvedShape::Edges grid;
    for (int j=0; j<=bins; ++j) grid[j] = lo*std::pow(hi/lo, double(j)/bins);
    edges.assign(grid.begin(), grid.end());
    // Use a single physical seed. B reconstructs a piecewise linear PSD;
    // A receives the exact same bin integrals and uses flat in-bin PSDs.
    Values knots, shape;
    for (int j=0; j<=4*bins; ++j) {
      const double k = j == 4*bins ? grid.back() : lo*std::pow(hi/lo, double(j)/(4*bins));
      knots.push_back(k);
      shape.push_back(power*std::pow(k/referenceK, slopePower)*1e-18/(2*p.permeability));
    }
    require(B::ResolvedShape::Prepare(grid, knots, shape, &legacy.shape));
    legacy.resolved = true;
    for (int j=0; j<bins; ++j) common.push_back(legacy.shape->integral(j));
    if (trackA) {
      spectrum.kEdgesPerM = edges;
      for (auto& channel : spectrum.magneticEnergyJ) channel.assign(bins, 0);
      for (int j=0; j<bins; ++j) spectrum.magneticEnergyJ[0][j] =
          spectrum.magneticEnergyJ[1][j] = common[j]/2;
      seed = spectrum.magneticEnergyJ[0];
      seed.insert(seed.end(), spectrum.magneticEnergyJ[1].begin(), spectrum.magneticEnergyJ[1].end());
    } else {
      seed = common;
      std::copy(seed.begin(), seed.end(), legacy.magneticJ.begin());
    }
    // Momentum in units of m_p*c makes the angular and radial measures
    // well scaled. The two ends of the published trial source are finite.
    auto momentum = [&](double energy) {
      const double e = energy*mev/(p.protonMassKg*p.lightSpeedMPerS*p.lightSpeedMPerS);
      return std::sqrt(e*(e+2));
    };
    const double minP = momentum(.15), maxP = momentum(2.0);
    for (int i=0; i<speeds; ++i) {
      Panel panel;
      panel.lower = minP*std::pow(maxP/minP, double(i)/speeds);
      panel.upper = minP*std::pow(maxP/minP, double(i+1)/speeds);
      panel.momentum = std::sqrt(panel.lower*panel.upper);
      init(panel);
      panels.push_back(std::move(panel));
    }
    for (int i=0; i<nSample; ++i) {
      Exposure sample;
      int apertures = 0;
      in >> sample.time >> sample.ace >> sample.soho >> apertures;
      check(in.good() && sample.time >= 0 && sample.ace >= 0 && sample.ace < length &&
            sample.soho >= 0 && sample.soho < length && apertures > 0 &&
            (samples.empty() || sample.time > samples.back().time), "invalid spacecraft trajectory");
      for (int j=0; j<apertures; ++j) {
        Sight ray{};
        in >> ray.momentum >> ray.pitch >> ray.factor;
        check(in.good() && ray.factor > 0 && std::abs(ray.pitch) <= 1, "invalid aperture ray");
        sample.aperture.push_back(ray);
      }
      samples.push_back(std::move(sample));
    }
  }

  void init(Panel& p) {
    const auto& plasma = frame.plasma;
    const double mc = plasma.protonMassKg*plasma.lightSpeedMPerS;
    const double momentum = p.momentum*mc;
    const double gammaPrime = std::hypot(1., p.momentum);
    const double alpha = frame.alfven*p.momentum/(plasma.lightSpeedMPerS*gammaPrime);
    auto measure = [&](double lo, double hi) { return (hi-lo)*(1+alpha*(lo+hi)/2); };
    if (trackA) {
      RC::Orbit orbit;
      orbit.massKg = plasma.protonMassKg;
      orbit.chargeC = plasma.protonChargeC;
      orbit.waveSpeedMPerS = frame.alfven;
      orbit.waveGamma = frame.gamma;
      orbit.energyInWaveFrameJ = gammaPrime*mc*plasma.lightSpeedMPerS;
      orbit.momentumInWaveFrameKgMPerS = momentum;
      orbit.invariantJ = orbit.energyInWaveFrameJ/frame.gamma;
      const auto build = [&](const RC::Spectrum& waves) {
        const auto result = RC::BuildGenerator(waves, orbit, requestedPitch);
        require(result.status);
        return result.generator;
      };
      const auto base = build(spectrum);
      RC::Spectrum alternate = spectrum, probe = spectrum;
      for (int h=0; h<2; ++h) for (int j=0; j<bins; ++j) {
        if (j%2) alternate.magneticEnergyJ[h][j] *= 2;
        probe.magneticEnergyJ[h][j] *= .7+.01*((j+3*h)%41);
      }
      const auto doubled = build(alternate), checkRates = build(probe);
      p.pitch = base.centers;
      p.faces.resize(p.pitch.size()-1);
      for (std::size_t i=0; i<p.pitch.size(); ++i) p.weight.push_back(measure(base.edges[i], base.edges[i+1]));
      for (std::size_t j=0; j<p.faces.size(); ++j) {
        if (base.conductance[j] == 0) continue;
        const auto payment = RC::ProposeJump(base, p.pitch[j], p.pitch[j+1], 1);
        require(payment.status);
        check(payment.exchange.size() >= 1 && payment.exchange.size() <= 2, "unmapped A face");
        Face& face = p.faces[j];
        face.left = base.leftRatePerS[j+1];
        face.right = base.rightRatePerS[j];
        for (std::size_t k=0; k<payment.exchange.size(); ++k) {
          const auto& entry = payment.exchange[k];
          const int channel = bins*static_cast<int>(entry.helicity)+entry.bin;
          if (k == 0) { face.first = channel; face.firstPay = entry.magneticEnergyChangeJ; }
          else { face.second = channel; face.secondPay = entry.magneticEnergyChangeJ; }
        }
        if (face.second >= 0) {
          // A adds resistances through each bin crossed. Doubling one of
          // two adjacent bins halves its resistance. This readback gives
          // the exact fractional contribution without a second rate law.
          check((face.first%2) != (face.second%2), "A face does not span adjacent bins");
          const double r = 2*(1-base.conductance[j]/doubled.conductance[j]);
          check(r > -1e-13 && r < 1+1e-13, "invalid A resistance fraction");
          const double bounded = std::min(1., std::max(0., r));
          face.fraction = (face.first%2) ? bounded : 1-bounded;
        }
        const double scale = rateScale(face, probe.magneticEnergyJ[0].data(),
                                      probe.magneticEnergyJ[1].data());
        rateAudit = std::max(rateAudit, std::abs(scale*face.right/checkRates.rightRatePerS[j]-1));
      }
    } else {
      B::PitchMesh mesh;
      require(B::BuildPitchMesh(frame, momentum, 2./requestedPitch, &mesh, legacy.shape.get()));
      std::vector<B::LinkRates> rates;
      require(B::RateTable(frame, mesh, legacy, &rates));
      auto probe = legacy;
      for (int j=0; j<bins; ++j) probe.magneticJ[j] *= .7+.01*(j%41);
      std::vector<B::LinkRates> checkRates;
      require(B::RateTable(frame, mesh, probe, &checkRates));
      p.pitch.assign(mesh.pitch.begin(), mesh.pitch.end());
      p.faces.resize(p.pitch.size()-1);
      for (std::size_t i=0; i<p.pitch.size(); ++i) {
        const double mu=p.pitch[i];
        const double lo=i && mesh.linkBin[i-1]>=0 ? (mu+p.pitch[i-1])/2 : mu;
        const double hi=i+1<p.pitch.size() && mesh.linkBin[i]>=0 ? (mu+p.pitch[i+1])/2 : mu;
        p.weight.push_back(measure(lo,hi));
        if (i == p.faces.size() || mesh.linkBin[i] < 0) continue;
        auto& face = p.faces[i];
        face.first = mesh.linkBin[i];
        face.left = rates[i+1].leftPerS;
        face.right = rates[i].rightPerS;
        // B's link owns one bin; magnetic payment is -Delta K_plasma/2.
        face.firstPay = -frame.gamma*frame.alfven*momentum*(p.pitch[i+1]-mu)/2;
        const double scale = probe.magneticJ[face.first]/seed[face.first];
        rateAudit = std::max(rateAudit, std::abs(scale*face.right/static_cast<double>(checkRates[i].rightPerS)-1));
      }
      // Represent non-scattering pitch intervals by two streaming
      // quadrature points. These have no Markov links to either wall.
      for (std::size_t j=0; j<mesh.linkBin.size(); ++j) {
        if (mesh.linkBin[j] >= 0) continue;
        const double midpoint=(mesh.pitch[j]+mesh.pitch[j+1])/2, half=(mesh.pitch[j+1]-mesh.pitch[j])/2;
        for (double sign : {-1., 1.}) {
          const double mu=midpoint+sign*half/std::sqrt(3.);
          p.pitch.push_back(mu);
          p.weight.push_back(half*(1+alpha*mu));
        }
      }
    }
    const double c = plasma.lightSpeedMPerS;
    p.volume = 2*pi*(std::pow(p.upper,3)-std::pow(p.lower,3))/3*frame.gamma;
    for (std::size_t j=0; j<p.pitch.size(); ++j) {
      const auto v = B::Encode(frame, momentum, p.pitch[j]);
      B::Orbit decoded;
      require(B::Decode(frame, v, &decoded));
      p.velocity.push_back(v.parallel-drift);
      p.kinetic.push_back(decoded.kinetic);
      const double gamma = 1+decoded.kinetic/(mc*c);
      const double energy = decoded.kinetic/mev;
      // The shock reservoir prescribes gyrotropic f_v in the plasma
      // frame on incoming characteristics only. d^3p = m^3 gamma^5 d^3v.
      // f_v is in s^3 km^-6 and p' is dimensionless in p.volume.
      p.source.push_back(sourceScale*1e-18*std::pow(c,3)*std::pow(gamma,-5)*
                         std::pow(energy/.4834,-slope/2)*p.volume*p.weight[j]);
    }
    check(std::abs(std::accumulate(p.weight.begin(),p.weight.end(),0.)-2)<1e-12,
          "angular measure omitted a pitch interval");
  }

  double rateScale(const Face& face, const double* first, const double* second) const {
    auto relative = [&](int channel) {
      return (channel<bins ? first[channel] : second[channel-bins])/seed[channel];
    };
    const double a = relative(face.first);
    if (face.second < 0) return a;
    const double b = relative(face.second);
    return a*b/(face.fraction*b+(1-face.fraction)*a);
  }

  // Unsplit pitch transition weights from a backward Euler M-matrix.
  // Book energy using the same time-integrated face flux that moved the
  // population. The independently decoded K supplies the ledger check.
  void collide(Panel& p, double* population, const double* waves, double dt,
               Values& payment, Values& upper, Values& right, Values& left, long double& work) const {
    const std::size_t active = p.faces.size()+1;
    for (std::size_t j=0; j<p.faces.size(); ++j) {
      const auto& face=p.faces[j];
      const double scale=face.first<0 ? 0 : rateScale(face,waves,trackA ? waves+bins : waves);
      right[j]=dt*face.right*scale;
      left[j+1]=dt*face.left*scale;
    }
    right[active-1]=left[0]=0;
    double up=0, previous=0;
    for (std::size_t j=0; j<active; ++j) {
      work-=static_cast<long double>(population[j])*p.kinetic[j];
      const double lower=j ? right[j-1] : 0;
      const double diagonal=1+left[j]+right[j]-lower*up;
      up=j+1<active ? left[j+1]/diagonal : 0;
      upper[j]=up;
      previous=population[j]=(population[j]+lower*previous)/diagonal;
    }
    for (std::size_t j=active-1; j>0; --j) population[j-1]+=upper[j-1]*population[j];
    for (std::size_t j=0; j<active; ++j) {
      work+=static_cast<long double>(population[j])*p.kinetic[j];
      if (j==p.faces.size() || p.faces[j].first<0) continue;
      const auto& face=p.faces[j];
      const double crossings=right[j]*population[j]-left[j+1]*population[j+1];
      payment[face.first]+=crossings*face.firstPay;
      if (face.second>=0) payment[face.second]+=crossings*face.secondPay;
    }
  }

  double particle(const Sight& ray, int cell) const {
    auto ordinate = [&](const Panel& p) {
      double left=-2, right=2, low=0, high=0;
      for (std::size_t i=0; i<p.pitch.size(); ++i) {
        if (!(p.weight[i]>0)) continue;
        const double q=p.pitch[i];
        const double f=p.current[cell*p.pitch.size()+i]/(p.volume*p.weight[i]);
        if (q<=ray.pitch && q>left) { left=q; low=f; }
        if (q>=ray.pitch && q<right) { right=q; high=f; }
      }
      // No coefficients extend across the physical gap. This interpolation
      // reads the distribution only for the aperture, not for transport.
      if (left<-1) return high;
      if (right>1 || right==left) return low;
      return low+(high-low)*(ray.pitch-left)/(right-left);
    };
    const auto it=std::lower_bound(panels.begin(),panels.end(),ray.momentum,
        [](const Panel& p, double momentum) { return p.momentum<momentum; });
    check(it!=panels.begin() && it!=panels.end(), "HSTOF channel is outside modeled energies");
    const auto& lo=*(it-1);
    return ray.factor*(ordinate(lo)+(ordinate(*it)-ordinate(lo))*
        std::log(ray.momentum/lo.momentum)/std::log(it->momentum/lo.momentum));
  }

  void run(bool frozen) {
    for (auto& p : panels) {
      p.current.assign(cells*p.pitch.size(),0);
      p.previous=p.current;
    }
    const int channels=seed.size();
    Values waves(cells*channels), previous(waves.size()), payment(channels);
    for (int i=0;i<cells;++i) std::copy(seed.begin(),seed.end(),waves.begin()+i*channels);
    const auto& pMax=panels.back();
    const double fastest=std::max(std::abs(pMax.velocity.front()), std::abs(pMax.velocity.back()));
    const double maxDt=.85*dx/fastest;
    std::size_t maxPitch=0;
    for (const auto& p : panels) maxPitch=std::max(maxPitch,p.pitch.size());
    Values upper(maxPitch), right(maxPitch), left(maxPitch);
    double time=0, maxRatio=0, minSeedRatio=1, localLedger=0;
    long double work=0, requested=0, particleBoundary=0, waveBoundary=0;
    auto interpolation = [&](double z, auto value) {
      const double index=std::max(0., z/dx-.5);
      const int lo=std::min(cells-1,static_cast<int>(index)), hi=std::min(cells-1,lo+1);
      return value(lo)+(index-lo)*(value(hi)-value(lo));
    };
    for (const auto& sample : samples) {
      while (time<sample.time) {
        // End a shortened step on each recorded exposure sample.
        const double dt=std::min(maxDt,sample.time-time);
        for (auto& p : panels) {
          p.current.swap(p.previous);
          const auto n=p.pitch.size();
          for (std::size_t j=0; j<n; ++j) {
            const double frac=std::abs(p.velocity[j])*dt/dx;
            check(frac<=1, "particle CFL exceeded");
            const bool outward=p.velocity[j]>0;
            const double boundary=outward ? p.source[j] : 0;
            const double loss=p.previous[(outward ? cells-1 : 0)*n+j];
            particleBoundary+=frac*(boundary-loss)*dx;
            for (int i=0;i<cells;++i) {
              const int neighbor=i+(outward ? -1 : 1);
              const double incoming=neighbor<0 || neighbor>=cells ? boundary : p.previous[neighbor*n+j];
              p.current[i*n+j]=(1-frac)*p.previous[i*n+j]+frac*incoming;
            }
          }
        }
        waves.swap(previous);
        const double frac=(drift-frame.alfven)*dt/dx;
        for (int k=0;k<channels;++k) waveBoundary+=frac*(seed[k]-previous[k])*dx;
        for (int i=0;i<cells;++i) {
          double* advected=waves.data()+i*channels;
          const double* incoming=i==cells-1 ? seed.data() : previous.data()+(i+1)*channels;
          for (int k=0;k<channels;++k) advected[k]=(1-frac)*previous[i*channels+k]+frac*incoming[k];
          std::fill(payment.begin(), payment.end(), 0);
          long double cellWork=0;
          for (auto& p : panels)
            collide(p,p.current.data()+i*p.pitch.size(),advected,dt,payment,upper,right,left,cellWork);
          const long double transfer=std::accumulate(payment.begin(),payment.end(),0.L);
          localLedger=std::max(localLedger,static_cast<double>(std::abs(cellWork+2*transfer)));
          work+=cellWork*dx;
          requested+=transfer*dx;
          double magnetic=0;
          for (int k=0;k<channels;++k) {
            if (!frozen) advected[k]+=payment[k];
            check(advected[k]>0 && std::isfinite(advected[k]),"wave reservoir refused a signed payment");
            minSeedRatio=std::min(minSeedRatio,advected[k]/seed[k]);
            magnetic+=advected[k];
          }
          maxRatio=std::max(maxRatio,std::sqrt(2*frame.plasma.permeability*magnetic)/
                                   frame.plasma.magneticFieldT);
        }
        time+=dt;
      }
      auto view = [&](int i) {
        double f=0;
        for (const auto& direction : sample.aperture) f+=particle(direction,i);
        return f;
      };
      std::cout << frozen << ' ' << time << ' ' << interpolation(sample.soho,view);
      for (int j=0;j<bins;++j) {
        std::cout << ' ' << interpolation(sample.ace,[&](int i) {
          return waves[i*channels+j]+(trackA ? waves[i*channels+bins+j] : 0);
        });
      }
      std::cout << '\n';
    }
    long double stored=0, particles=0;
    for (int i=0;i<cells;++i)
      for (int k=0;k<channels;++k) stored+=(waves[i*channels+k]-seed[k])*dx;
    for (const auto& p : panels) particles+=std::accumulate(p.current.begin(),p.current.end(),0.L)*dx;
    const long double magneticResidual=stored-waveBoundary-(frozen ? 0 : requested);
    const auto ledger = std::abs(work+2*requested);
    check(rateAudit<1e-10 && ledger<1e-8*std::max(1.L,std::abs(work)) &&
          std::abs(magneticResidual)<1e-8*std::max(1.L,std::abs(stored)+std::abs(requested)) &&
          std::abs(particles-particleBoundary)<1e-8*std::max(1.L,particles),
          "line conservation or rate audit failed");
    std::cerr << std::setprecision(17) << frozen << ' ' << rateAudit << ' ' << dx << ' ' << maxDt
              << ' ' << maxRatio << ' ' << minSeedRatio << ' ' << work << ' ' << requested
              << ' ' << localLedger << ' ' << magneticResidual << ' ' << particles-particleBoundary << '\n';
  }
};
}  // namespace

int main(int argc, char** argv) {
  if (argc!=3 || (std::string(argv[1])!="A" && std::string(argv[1])!="B")) return 2;
  try {
    std::ifstream deck(argv[2]);
    Line run(deck,std::string(argv[1])=="A");
    std::cout << std::setprecision(16);
    run.run(false);
    run.run(true);
    return 0;
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
