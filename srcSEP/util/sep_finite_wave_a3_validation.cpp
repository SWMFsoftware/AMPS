#include "sep_finite_wave_a3_validation.h"
#include "sep_finite_wave_a3_reference.h"
#include "sep_finite_wave_jump_validation.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iterator>
#include <limits>
#include <locale>
#include <map>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace SEP { namespace Testing {
namespace {
namespace FWE = Validation::FiniteWaveEnergy;
namespace RC = Transport::ResonantCollision;
namespace FF = FiniteWaveFixture;
using Transport::KeyedRandomStream;
using Transport::KeyedRandomStreamState;
using FWE::InterfaceControl;
using FWE::JumpCode;

constexpr std::array<unsigned,3> InverseSteps{{64,128,256}};
constexpr std::size_t SamplePaths=FWE::A3MonteCarloPaths; // A3.7 D3 runtime choice, fixed before kernel runs.
constexpr std::size_t BoundaryPaths=4096;
constexpr std::size_t IdentityEvents=65536;
constexpr std::size_t MaxEvents=131072;
constexpr double Weight=1e6;
constexpr long double Light=299792458;
constexpr long double Binary64Epsilon=std::numeric_limits<double>::epsilon();
constexpr long double RateTolerance=128*Binary64Epsilon;
constexpr long double FullEvent=std::numeric_limits<long double>::infinity();
constexpr std::uint64_t DefaultSeed=20606;
constexpr std::uint64_t PathOperator=UINT64_C(0x4657454133504154); // FWEA3PAT
constexpr std::uint64_t IdentityOperator=UINT64_C(0x465745413349444e); // FWEA3IDN
constexpr std::uint64_t BoundaryOperator=UINT64_C(0x4657454133424e44); // FWEA3BND
constexpr std::uint64_t ReplayOperator=UINT64_C(0x465745413352504c); // FWEA3RPL

using ResultTable=std::ostringstream;

Result StartResult(const char* message, std::uint64_t purpose=0) {
  Result result;
  result.status=Status::Pass;
  result.message=message;
  result.configuration={"evidence=private-finite-wave-bin-interface", "fixture=approved-RC-FCT-proton-orbit",
    "coordinate=wave-frame pitch cosine", "time=plasma-frame seconds", "wave=magnetic J per bin",
    "sample_paths_F1=16384 (D3 pre-run freeze)", "inverse_h=64,128,256"};
  result.hasSeed=purpose!=0;
  if (result.hasSeed) result.seed=TestSeed(DefaultSeed,purpose);
  return result;
}

void Failed(Result& result, const std::string& description) {
  if (result.status==Status::Pass) result.message=description;
  result.status=Status::Fail;
}

void Bound(Result& result,const std::string& name,long double value,long double limit,
           const char* unit,const char* comparison="<=") {
  result.metrics.emplace_back(name,static_cast<double>(value),static_cast<double>(limit),comparison,unit);
  if (!std::isfinite(value) || (*comparison=='<' ? value>limit : value<limit))
    Failed(result,"A3 acceptance failed: "+name);
}

ResultTable Table() {
  ResultTable table;
  table.imbue(std::locale::classic());
  table << std::setprecision(std::numeric_limits<long double>::max_digits10);
  return table;
}

void Publish(Result& result, const std::string& name, const ResultTable& evidence) {
  // Each native rank/replicate and standalone mode gets an isolated directory.
  // Publish a complete table only after its private temporary file is closed.
  const auto& root=GetExecutionContext().artifactDirectory;
  if (root.empty()) throw std::runtime_error("missing A3 evidence directory");
  const std::string path=root+"/"+name, temporary=path+".tmp";
  std::ofstream stream(temporary);
  stream << evidence.str();
  stream.close();
  if (!stream || std::rename(temporary.c_str(),path.c_str())!=0)
    throw std::runtime_error("could not publish A3 evidence "+path);
  result.artifacts.push_back(path);
}

std::size_t Offset(RC::Branch branch,RC::Helicity helicity) {
  return 2*static_cast<std::size_t>(branch)+static_cast<std::size_t>(helicity);
}

long double ClampPitch(long double pitch,double lower,double upper) {
  return std::max(static_cast<long double>(lower),std::min(static_cast<long double>(upper),pitch));
}

bool SameBin(const FWE::BinAnchorState& a,const FWE::BinAnchorState& b) {
  return a.magneticEnergyJ==b.magneticEnergyJ && a.anchorWavePitch==b.anchorWavePitch &&
      a.anchorMagneticJ==b.anchorMagneticJ &&
      std::signbit(a.magneticEnergyJ)==std::signbit(b.magneticEnergyJ) &&
      std::signbit(a.anchorMagneticJ)==std::signbit(b.anchorMagneticJ);
}

bool SameState(const FWE::MultiBinState& a,const FWE::MultiBinState& b) {
  return a.wavePitch==b.wavePitch && a.bins.size()==b.bins.size() &&
      std::equal(a.bins.begin(),a.bins.end(),b.bins.begin(),SameBin);
}

bool SameStream(const KeyedRandomStreamState& a,const KeyedRandomStreamState& b) {
  return a.schema==b.schema && a.keyIdentity==b.keyIdentity && a.integerState==b.integerState &&
      a.hasSpareNormal==b.hasSpareNormal && a.spareNormal==b.spareNormal;
}

bool SameClock(const FWE::OneBinClock& a,const FWE::OneBinClock& b) {
  return a.nowS==b.nowS && a.anchorTimeS==b.anchorTimeS && a.anchorOpticalDepth==b.anchorOpticalDepth &&
      a.ratePerS==b.ratePerS && a.deadlineS==b.deadlineS && a.armed==b.armed;
}

bool SameParticle(const RC::Particle& a,const RC::Particle& b) {
  return a.massKg==b.massKg && a.chargeC==b.chargeC &&
      a.parallelMomentumKgMPerS==b.parallelMomentumKgMPerS &&
      a.perpendicularMomentumKgMPerS==b.perpendicularMomentumKgMPerS;
}

long double RelativeError(long double actual,long double expected) {
  if (expected==0) return actual==0?0:FullEvent;
  return std::fabs((actual-expected)/expected);
}

long double ScalePrimitive(long double z) {
  // Integral of 1/f = |z|/(1-z^2) on a fixed-sign wave-frame interval.
  return -std::copysign(0.5L,z)*std::log1p(-z*z);
}

long double Shape(long double z) {
  return (1-z)*(1+z)/std::fabs(z);
}

long double Beta(long double z) {
  return -(1+z*z)/(z*(1-z)*(1+z));
}

long double Jacobian(const RC::Orbit& orbit,long double z) {
  const long double gamma=orbit.waveGamma,p=orbit.momentumInWaveFrameKgMPerS;
  return gamma*gamma*p*(orbit.energyInWaveFrameJ+orbit.waveSpeedMPerS*p*z)/(Light*Light);
}

long double SignedConstraint(const RC::Orbit& orbit,double weight) {
  return (static_cast<long double>(weight)/2)*orbit.waveGamma*orbit.waveSpeedMPerS*
      orbit.momentumInWaveFrameKgMPerS; // magnetic J per unit pitch, includes weight exactly once
}

struct PhysicalBin {
  double lo=0,hi=0;
  long double dOverShape=0;
  bool supported=false;
};

struct Model {
  RC::Spectrum spectrum;
  RC::Orbit orbit;
  FWE::MultiBinOptions options;
  FWE::MultiBinState initial;
  FWE::PreparedMultiBin prepared;
  std::vector<PhysicalBin> geometry;
  long double a=0;
};

void SetOrbitAndGeometry(Model& model,RC::Branch branch) {
  const auto orbit=RC::PrepareOrbit(model.spectrum,branch,FF::MakeOrbitSource());
  if (!orbit.status.ok()) throw std::runtime_error("approved A3 RC orbit: "+orbit.status.message);
  model.orbit=orbit.orbit;
  model.a=SignedConstraint(model.orbit,model.options.particleWeight);
  const std::size_t count=model.spectrum.kEdgesPerM.size()-1;
  model.geometry.resize(count);
  for (std::size_t k=0;k<count;++k) {
    const auto interval=RC::MapResonancePitchInterval(model.spectrum,model.orbit,model.options.helicity,k);
    if (interval.status.ok()) {
      model.geometry[k].supported=true;
      model.geometry[k].lo=interval.lowerWavePitch;
      model.geometry[k].hi=interval.upperWavePitch;
    }
  }
}

FWE::MultiBinState StateAt(const Model& model,double z) {
  FWE::MultiBinState state=model.initial;
  state.wavePitch=z;
  // Reconstruct the test-side stored budget directly from the immutable
  // per-bin anchor and the clamped path length. Do not use the kernel's
  // state constructor to produce either the expected graph or its inputs.
  for (std::size_t k=0;k<state.bins.size();++k) {
    const auto& bin=model.geometry[k];
    if (!bin.supported) continue;
    auto& record=state.bins[k];
    const long double displacement=ClampPitch(z,bin.lo,bin.hi)-
        ClampPitch(record.anchorWavePitch,bin.lo,bin.hi);
    record.magneticEnergyJ=static_cast<double>(std::fma(-model.a,displacement,record.anchorMagneticJ));
  }
  return state;
}

void PrepareModel(Model& model) {
  const std::size_t offset=Offset(model.orbit.branch,model.options.helicity);
  auto& wave=model.spectrum.magneticEnergyJ[offset];
  for (std::size_t k=0;k<wave.size();++k) wave[k]=model.initial.bins[k].magneticEnergyJ;
  model.prepared=FWE::PrepareSupport(model.spectrum,model.orbit.branch,
      FF::MakeOrbitSource(),model.options,model.initial);
  for (std::size_t k=0;k<wave.size();++k) {
    auto& bin=model.geometry[k];
    const double lo=std::max(bin.lo,model.options.lowerWavePitch);
    const double hi=std::min(bin.hi,model.options.upperWavePitch);
    if (!bin.supported || wave[k]<=0 || !(lo<hi)) continue;
    // An interior RC witness independently supplies d at fixed wave power.
    // Divide by its magnetic joules and by f/J to transfer the coefficient
    // to the actual pitch, including when that pitch is a shared edge.
    const double witness=lo+(hi-lo)/2;
    const auto res=RC::EvaluateResonance(model.spectrum,model.orbit,witness);
    if (!res.status.ok() || !res.active || res.bin!=k || res.helicity!=model.options.helicity)
      throw std::runtime_error("A3 rate oracle could not resolve the RC interior witness");
    const long double gamma=model.orbit.waveGamma;
    const long double d=(1.0L-witness)*(1.0L+witness)*res.frequencyPerS/(2*gamma*gamma*wave[k]);
    bin.dOverShape=d*Jacobian(model.orbit,witness)/Shape(witness);
  }
}

Model ReferenceModel(int id,unsigned inverse,InterfaceControl control=InterfaceControl::None) {
  const auto& data=FWE::A3Fixture(id);
  Model model;
  model.spectrum=FF::BuildSpectrum(FF::ApprovedOneBinFixture());
  model.spectrum.kEdgesPerM=data.waveNumberEdges;
  const std::size_t count=data.waveNumberEdges.size()-1;
  for (auto& wave:model.spectrum.magneticEnergyJ) wave.assign(count,0);
  model.options.helicity=id>=6?RC::Helicity::Left:RC::Helicity::Right;
  model.options.lowerWavePitch=data.lowerPitch;
  model.options.upperWavePitch=data.upperPitch;
  model.options.lowerStops=!data.reflectLower;
  model.options.upperStops=!data.reflectUpper;
  model.options.maximumPitchStep=1.0/inverse;
  model.options.particleWeight=Weight;
  model.options.control=control;
  SetOrbitAndGeometry(model,RC::Branch::AlongB);
  model.initial.wavePitch=data.initialPitch;
  model.initial.bins.resize(count);
  for (std::size_t k=0;k<count;++k) {
    const std::size_t i=id>=6?k:count-1-k;
    model.initial.bins[k].anchorWavePitch=static_cast<double>(data.anchorPitch.at(i));
    model.initial.bins[k].anchorMagneticJ=data.anchorEnergyPerConstraint.at(i)*model.a;
  }
  model.initial=StateAt(model,data.initialPitch);
  if (id==3) {
    // Only the chosen helicity participates in A3. An occupied other side of
    // the finite-band gap proves that confinement is geometric.
    model.spectrum.magneticEnergyJ[Offset(model.orbit.branch,RC::Helicity::Left)][0]=
        model.initial.bins[0].magneticEnergyJ;
  }
  PrepareModel(model);
  return model;
}

struct OracleSide {
  double target=0;
  std::size_t bin=std::numeric_limits<std::size_t>::max();
  long double distance=0, diffusion=0, rate=0;
};

OracleSide Side(const Model& model,const FWE::MultiBinState& state,bool plus) {
  OracleSide side;
  const double z=state.wavePitch;
  for (std::size_t k=0;k<model.geometry.size();++k) {
    const auto& bin=model.geometry[k];
    const double lo=std::max(bin.lo,model.options.lowerWavePitch);
    const double hi=std::min(bin.hi,model.options.upperWavePitch);
    const bool inward=plus?(lo<=z && z<hi):(lo<z && z<=hi);
    const auto& stored=state.bins[k];
    if (!(bin.supported && inward && stored.magneticEnergyJ>0 && bin.dOverShape>0)) continue;
    const long double h=model.options.maximumPitchStep;
    long double endpoint=plus?std::min(static_cast<long double>(hi),z+h):
        std::max(static_cast<long double>(lo),z-h);
    // For the stopped fixtures the only further bound is the affine
    // depletion root; derive it without the candidate target geometry.
    const long double exact=std::fma(-model.a,ClampPitch(z,bin.lo,bin.hi)-
        ClampPitch(stored.anchorWavePitch,bin.lo,bin.hi),stored.anchorMagneticJ);
    if ((model.a>0)==plus) {
      const long double root=z+exact/model.a;
      endpoint=plus?std::min(endpoint,root):std::max(endpoint,root);
    }
    side.target=static_cast<double>(endpoint);
    side.bin=k;
    side.distance=std::fabs(static_cast<long double>(side.target)-z);
    side.diffusion=stored.magneticEnergyJ*bin.dOverShape*Shape(z)/Jacobian(model.orbit,z);
    return side;
  }
  return side;
}

bool Absorbing(const Model& model,double pitch) {
  return (model.options.lowerStops && pitch==model.options.lowerWavePitch) ||
      (model.options.upperStops && pitch==model.options.upperWavePitch);
}

std::array<OracleSide,2> OracleRow(const Model& model,const FWE::MultiBinState& state) {
  std::array<OracleSide,2> side{{Side(model,state,false),Side(model,state,true)}};
  auto& lo=side[0];
  auto& hi=side[1];
  // In a populated bin or at a populated interface, the test-side moments
  // are q±=D±(2±beta*h_opposite)/(h±(h-+h+)). At reflection the missing
  // half-cell has h=0, giving q_in=2D_in/h_in² and exactly zero outward rate.
  const long double beta=Beta(state.wavePitch), width=lo.distance+hi.distance;
  if (lo.distance>0) lo.rate=lo.diffusion*(2-beta*hi.distance)/(lo.distance*width);
  if (hi.distance>0) hi.rate=hi.diffusion*(2+beta*lo.distance)/(hi.distance*width);
  return side;
}

using SparseRow=std::map<std::size_t,long double>;
struct BackwardValues {
  std::vector<long double> hit;
  std::vector<long double> time;
  bool ready=false;
};

BackwardValues BackwardSolve(std::vector<SparseRow> matrix,
                             std::vector<long double> hit,std::vector<long double> time) {
  // (q_-+q_+) y_i - q_- y_left - q_+ y_right = r_i, r=0 for
  // probability and r=1 for time [s]. Boundary rows pin Dirichlet values.
  // This is a nonsingular M-matrix for the finite transient chain, so
  // diagonal elimination needs no pivot scaling or numerical clipping.
  // Using sparse rows also covers F2/F5, whose lattices can interleave.
  const std::size_t size=matrix.size();
  for (std::size_t k=0;k<size;++k) {
    const auto pivot=matrix[k].find(k);
    if (pivot==matrix[k].end() || !(pivot->second>0) || !std::isfinite(pivot->second)) return {};
    for (std::size_t i=k+1;i<size;++i) {
      const auto entry=matrix[i].find(k);
      if (entry==matrix[i].end()) continue;
      const long double multiplier=entry->second/pivot->second;
      matrix[i].erase(entry);
      for (auto j=std::next(pivot);j!=matrix[k].end();++j)
        matrix[i][j->first]-=multiplier*j->second;
      hit[i]-=multiplier*hit[k];
      time[i]-=multiplier*time[k];
    }
  }
  for (std::size_t row=size;row>0;--row) {
    const std::size_t i=row-1;
    const auto pivot=matrix[i].find(i);
    for (auto j=std::next(pivot);j!=matrix[i].end();++j) {
      hit[i]-=j->second*hit[j->first];
      time[i]-=j->second*time[j->first];
    }
    hit[i]/=pivot->second;
    time[i]/=pivot->second;
    if (!std::isfinite(hit[i]) || !std::isfinite(time[i])) return {};
  }
  BackwardValues solved;
  solved.hit=std::move(hit);
  solved.time=std::move(time);
  solved.ready=true;
  return solved;
}

struct Mesh {
  std::vector<double> points;
  BackwardValues reference, actual;
  long double maxRateError=0;
  std::size_t rateRows=0;
  bool allReachSoleStop=false;
  std::string failure;
};

bool AllReachSoleStop(const Model& model,const std::vector<double>& points,
                      const std::vector<SparseRow>& generator) {
  if (model.options.lowerStops==model.options.upperStops) return false;
  const double stop=model.options.lowerStops?model.options.lowerWavePitch:
      model.options.upperWavePitch;
  const auto endpoint=std::find(points.begin(),points.end(),stop);
  if (endpoint==points.end()) return false;
  std::vector<std::vector<std::size_t>> predecessors(points.size());
  for (std::size_t from=0;from<generator.size();++from) {
    // Off-diagonal entries of the backward matrix are -q (s^-1).
    // Reverse reachability on its positive-rate jumps excludes any closed
    // transient class. In this finite chain that proves P(stop) = 1.
    for (const auto& entry:generator[from])
      if (entry.first!=from && entry.second<0) predecessors[entry.first].push_back(from);
  }
  const auto stopIndex=static_cast<std::size_t>(endpoint-points.begin());
  std::vector<std::size_t> pending{stopIndex};
  std::vector<bool> reaches(points.size(),false);
  reaches[stopIndex]=true;
  for (std::size_t j=0;j<pending.size();++j) for (auto from:predecessors[pending[j]]) {
    if (reaches[from]) continue;
    reaches[from]=true;
    pending.push_back(from);
  }
  return pending.size()==points.size();
}

Mesh EvaluateMesh(const Model& model,bool checkSoleStop=false) {
  Mesh mesh;
  if (model.prepared.status.code!=JumpCode::Ok) {
    mesh.failure="A3 support preparation: "+model.prepared.status.message;
    return mesh;
  }
  // Enumerate the whole test-side graph from the independently encoded
  // geometry. Kernel targets are checked against this graph before solving
  // either operator, so a shared missing edge cannot mask a bad result.
  std::map<double,std::size_t> index;
  const auto add=[&](double point) {
    if (index.emplace(point,mesh.points.size()).second) mesh.points.push_back(point);
  };
  add(model.initial.wavePitch);
  std::vector<std::array<OracleSide,2>> oracle;
  for (std::size_t i=0;i<mesh.points.size();++i) {
    const double point=mesh.points[i];
    if (mesh.points.size()>2000) throw std::runtime_error("unexpected A3 reference graph size");
    if (Absorbing(model,point)) {
      oracle.emplace_back();
    } else {
      const auto row=OracleRow(model,StateAt(model,point));
      for (const auto& side:row) {
        if (side.distance!=0 && !(side.rate>0))
          throw std::runtime_error("unexpected nonpositive A3 reference rate");
        if (side.rate>0) add(side.target);
      }
      oracle.push_back(row);
    }
  }
  const std::size_t size=mesh.points.size();
  std::vector<SparseRow> expected(size),candidate(size);
  std::vector<long double> hit(size),time(size);
  for (std::size_t i=0;i<size;++i) {
    const double point=mesh.points[i];
    const auto row=FWE::PrepareMultiBinStep(model.prepared.context,StateAt(model,point));
    const bool stopped=Absorbing(model,point);
    if (stopped) {
      if (row.status.code!=JumpCode::Absorbing || row.rates.minusPerS!=0 || row.rates.plusPerS!=0) {
        mesh.failure="A3 kernel did not stop at a declared endpoint";
        return mesh;
      }
      expected[i][i]=candidate[i][i]=1;
      hit[i]=!model.options.lowerStops || !model.options.upperStops ||
          point==model.options.upperWavePitch ? 1:0;
      continue;
    }
    if (row.status.code!=JumpCode::Ok) {
      std::ostringstream message;
      message << "A3 node at " << std::hexfloat << point << " rejected: " << row.status.message;
      mesh.failure=message.str();
      return mesh;
    }
    const std::array<long double,2> rates{{row.rates.minusPerS,row.rates.plusPerS}};
    const std::array<double,2> targets{{row.minus.state.wavePitch,row.plus.state.wavePitch}};
    for (std::size_t j=0;j<2;++j) {
      const auto& side=oracle[i][j];
      mesh.maxRateError=std::max(mesh.maxRateError,RelativeError(rates[j],side.rate));
      if ((side.rate==0 && rates[j]!=0) || (side.rate>0 && (!(rates[j]>0) || targets[j]!=side.target))) {
        mesh.failure="A3 kernel changed the independently enumerated target topology";
        return mesh;
      }
      if (side.rate==0) continue;
      const std::size_t neighbor=index.at(side.target);
      expected[i][neighbor]-=side.rate;
      candidate[i][neighbor]-=rates[j];
      expected[i][i]+=side.rate;
      candidate[i][i]+=rates[j];
    }
    ++mesh.rateRows;
    time[i]=1;
  }
  if (checkSoleStop) mesh.allReachSoleStop=AllReachSoleStop(model,mesh.points,candidate);
  mesh.reference=BackwardSolve(std::move(expected),hit,time);
  mesh.actual=BackwardSolve(std::move(candidate),std::move(hit),std::move(time));
  if (!mesh.reference.ready) throw std::runtime_error("independent A3 chain failed its backward solve");
  if (!mesh.actual.ready) mesh.failure="A3 kernel operator failed its backward solve";
  return mesh;
}

long double FrozenRcHitError(int id,unsigned cells) {
  auto model=ReferenceModel(id,cells);
  // The fixed-wave RC comparison needs a spectrum with A0_i W_i proportional
  // to the stitched scale g_i. Set the first W from the edge and propagate
  // W_f[i+1]/W_f[i]=W_right(e)/W_left(e), cancelling A0 on both sides.
  auto& wave=model.spectrum.magneticEnergyJ[Offset(model.orbit.branch,model.options.helicity)];
  for (std::size_t k=wave.size()-1;k>0;--k) {
    const auto edge=StateAt(model,model.geometry[k].hi);
    if (k+1==wave.size()) wave[k]=edge.bins[k].magneticEnergyJ;
    wave[k-1]=static_cast<double>(static_cast<long double>(wave[k])*
        edge.bins[k-1].magneticEnergyJ/edge.bins[k].magneticEnergyJ);
  }
  const auto built=RC::BuildGenerator(model.spectrum,model.orbit,cells);
  if (!built.status.ok()) throw std::runtime_error("A3 frozen RC generator: "+built.status.message);
  const auto& rc=built.generator;
  const auto lower=static_cast<std::size_t>(std::lower_bound(rc.centers.begin(),rc.centers.end(),.25)-
      rc.centers.begin()-1);
  const auto upper=static_cast<std::size_t>(std::upper_bound(rc.centers.begin(),rc.centers.end(),.75)-
      rc.centers.begin());
  const long double lowPitch=rc.centers.at(lower), highPitch=rc.centers.at(upper);
  const auto scale=[&](long double pitch) {
    long double total=0;
    for (std::size_t k=0;k<wave.size();++k) {
      const auto& bin=model.geometry[k];
      const long double lo=std::max(lowPitch,static_cast<long double>(bin.lo));
      const long double hi=std::min(pitch,static_cast<long double>(bin.hi));
      if (!(lo<hi)) continue;
      const long double deltaK=static_cast<long double>(model.spectrum.kEdgesPerM[k+1])-
          model.spectrum.kEdgesPerM[k];
      total+=(ScalePrimitive(hi)-ScalePrimitive(lo))*deltaK/wave[k];
    }
    return total;
  };
  // Solve the stopped chain from the rates actually used to draw RC hops.
  // For P_j hitting the upper stop, q_right (P_{j+1}-P_j) =
  // q_left (P_j-P_{j-1}). Choose the first increment as 1 and normalize
  // their sum to enforce P_lower=0 and P_upper=1. Rates are in s^-1.
  std::vector<long double> increments(upper-lower,1);
  long double total=1;
  for (std::size_t j=lower+1;j<upper;++j) {
    const long double left=rc.leftRatePerS.at(j), right=rc.rightRatePerS.at(j);
    if (!(left>0 && right>0)) return FullEvent;
    const auto idx=j-lower;
    increments[idx]=increments[idx-1]*left/right;
    total+=increments[idx];
  }
  if (!(total>0) || !std::isfinite(total)) return FullEvent;
  const long double range=scale(highPitch);
  long double current=0, error=0;
  for (std::size_t j=lower+1;j<upper;++j) {
    current+=increments[j-lower-1];
    error=std::max(error,RelativeError(current/total,scale(rc.centers[j])/range));
  }
  return error;
}

struct Sample {
  std::size_t completed=0, upperHits=0, events=0, invalid=0;
  long double meanTimeS=0, squareDeviationS2=0;
  std::string firstFailure;
};

bool UnoccupiedBinsUnchanged(const Model& model,const FWE::MultiBinState& state) {
  if (state.bins.size()!=model.initial.bins.size()) return false;
  for (std::size_t k=0;k<state.bins.size();++k) {
    if (!model.prepared.context.bins[k].component && !SameBin(state.bins[k],model.initial.bins[k]))
      return false;
  }
  return true;
}

Sample RunPaths(const Model& model,std::uint64_t seed,std::uint64_t op,std::size_t count) {
  Sample sample;
  if (model.prepared.status.code!=JumpCode::Ok) {
    sample.firstFailure=model.prepared.status.message;
    sample.invalid=count;
    return sample;
  }
  for (std::size_t p=0;p<count;++p) {
    auto state=model.initial;
    FWE::OneBinClock clock;
    KeyedRandomStream rng(seed,p,op,0);
    bool completed=false;
    for (std::size_t event=0;event<MaxEvents;++event) {
      // This is the A3 event path, including target staging, binary64
      // reservoirs, the clock and the keyed mark. There is no rate-table
      // sampler in this Monte Carlo, so it exercises actual transmission.
      auto step=FWE::AdvanceMultiBin(model.prepared.context,state,clock,rng,FullEvent);
      if (step.status.code==JumpCode::Absorbing) {
        if (!step.jumped && Absorbing(model,state.wavePitch) &&
            SameState(step.state,state) && SameStream(step.random,rng.SaveState())) {
          completed=true;
          ++sample.completed;
          sample.upperHits+=!model.options.lowerStops || !model.options.upperStops ||
              state.wavePitch==model.options.upperWavePitch;
          const long double delta=clock.nowS-sample.meanTimeS;
          sample.meanTimeS+=delta/sample.completed;
          sample.squareDeviationS2+=delta*(clock.nowS-sample.meanTimeS);
        }
        break;
      }
      if (step.status.code!=JumpCode::Ok || !step.jumped || !(step.clock.nowS>clock.nowS) ||
          step.state.wavePitch<model.options.lowerWavePitch ||
          step.state.wavePitch>model.options.upperWavePitch ||
          !UnoccupiedBinsUnchanged(model,step.state) || !rng.RestoreState(step.random).ok()) {
        if (sample.firstFailure.empty()) sample.firstFailure=step.status.message;
        break;
      }
      ++sample.events;
      state=std::move(step.state);
      clock=step.clock;
    }
    sample.invalid+=!completed;
  }
  return sample;
}

std::string FixtureMesh(int id,unsigned inverse) {
  return "F"+std::to_string(id)+"_h"+std::to_string(inverse);
}

long double HitLimit(int id,std::size_t mesh) {
  const long double aligned[]={1.00e-6L,2.55e-7L,6.40e-8L};
  const long double unequal[]={1.36e-6L,3.20e-7L,6.75e-8L};
  if (id==1 || id==6) return aligned[mesh];
  if (id==5) return unequal[mesh];
  return mesh==2?1.25e-7L:FullEvent;
}

void Orders(Result& result,const std::string& tag,const std::array<long double,3>& errors,
            long double low,long double high) {
  for (std::size_t m=1;m<errors.size();++m) {
    const long double order=std::log2(errors[m-1]/errors[m]);
    Bound(result,tag+"_order_lower_"+std::to_string(m),order,low,"1",">=");
    Bound(result,tag+"_order_upper_"+std::to_string(m),order,high,"1");
  }
}

void StrictDecrease(Result& result,const std::string& label,const std::array<long double,3>& errors) {
  const unsigned bad=(errors[1]>=errors[0])+(errors[2]>=errors[1]);
  Bound(result,label+"_nondecreasing",bad,0,"count");
}

void CheckSample(Result& result,const Model& model,const Mesh& mesh,bool timeTest) {
  const auto sample=RunPaths(model,result.seed,PathOperator,SamplePaths);
  Bound(result,"F1_incomplete_kernel_paths",sample.invalid,0,"count");
  Bound(result,"F1_kernel_events",sample.events,SamplePaths,"count",">=");
  if (sample.completed<2) {
    Failed(result,"A3 stopped-path sample unavailable: "+sample.firstFailure);
    return;
  }
  const long double n=sample.completed;
  const long double target=timeTest?mesh.actual.time[0]:mesh.actual.hit[0];
  const long double value=timeTest?sample.meanTimeS:sample.upperHits/n;
  const long double se=timeTest?std::sqrt(sample.squareDeviationS2/(n*(n-1))):
      std::sqrt(target*(1-target)/n);
  Bound(result,timeTest?"F1_time_standard_errors":"F1_hit_standard_errors",
      std::fabs(value-target)/se,6,"1");
  result.metrics.emplace_back(timeTest?"F1_mean_exit_time":"F1_upper_hit_frequency",
      static_cast<double>(value),0,"",timeTest?"s":"1");
}

Result Convergence(bool timeTest) {
  auto result=StartResult(timeTest?"A3 plasma-time rates and signed exit-time convergence":
      "A3 transmitted hit probabilities, RC fixed-wave scale and kernel sampling",PathOperator);
  auto evidence=Table();
  evidence << "fixture,inverse_pitch_h,nodes,hit_probability,oracle_discrete_hit,continuum_hit,"
           "exit_seconds,oracle_discrete_seconds,continuum_seconds,max_rate_rel_error\n";
  // The two aligned mirror graphs use identical binary64 pitches with
  // reversed sign. For hit probabilities the mirrored rates have the same
  // mark ratios and the absorbing boundary values are swapped.
  std::array<std::map<double,long double>,3> positiveHit;
  Model sampleModel;
  Mesh sampleMesh;
  constexpr long double fineTime[] = {FullEvent,FullEvent,4.03L,46.70L,6.67L,5.15L,.568L,.0424L};
  for (int id=1;id<=7;++id) {
    if (!timeTest && (id==3 || id==4 || id==7)) continue;
    const auto& frozen=FWE::A3Reference(id);
    std::array<long double,3> errors{{0,0,0}};
    bool complete=true;
    for (std::size_t m=0;m<InverseSteps.size();++m) {
      const auto inverse=InverseSteps[m];
      const auto model=ReferenceModel(id,inverse);
      const auto mesh=EvaluateMesh(model);
      if (!mesh.failure.empty()) {
        Failed(result,FixtureMesh(id,inverse)+": "+mesh.failure);
        complete=false;
        continue;
      }
      const auto label=FixtureMesh(id,inverse);
      const auto hit=mesh.actual.hit[0],time=mesh.actual.time[0];
      Bound(result,label+"_p_discrete_identity",RelativeError(hit,mesh.reference.hit[0]),1e-10L,"1");
      Bound(result,label+"_t_discrete_identity",RelativeError(time,mesh.reference.time[0]),1e-10L,"1");
      Bound(result,label+"_oracle_p_frozen",RelativeError(mesh.reference.hit[0],frozen.discreteProbability[m]),
          1e-10L,"1");
      Bound(result,label+"_oracle_t_frozen",RelativeError(mesh.reference.time[0],frozen.discreteExitTimeS[m]),
          1e-10L,"1");
      if (timeTest) {
        Bound(result,label+"_rate_relative_error",mesh.maxRateError,RateTolerance,"1");
        const long double signedError=frozen.exitTimeS-time;
        const long double referenceError=frozen.exitTimeS-frozen.discreteExitTimeS[m];
        // Relative to the *signed discretization error* from the independent
        // backward chain. Absolute deviation accepts negative centres (F7)
        // and rejects an accidentally more accurate sticky-edge process.
        Bound(result,label+"_signed_exit_window",
            std::fabs(signedError-referenceError),.005L*std::fabs(referenceError),"s");
        errors[m]=std::fabs(signedError);
        if (m==2 && std::isfinite(fineTime[id])) Bound(result,label+"_fine_time",errors[m],fineTime[id],"s");
      } else {
        errors[m]=std::fabs(hit-frozen.probability);
        if (std::isfinite(HitLimit(id,m))) Bound(result,label+"_hit_error",errors[m],HitLimit(id,m),"1");
        if (id==1) {
          for (std::size_t i=0;i<mesh.points.size();++i)
            positiveHit[m].emplace(mesh.points[i],mesh.actual.hit[i]);
        }
        if (id==6) {
          long double maxError=0;
          for (std::size_t i=0;i<mesh.points.size();++i) {
            const auto mirror=positiveHit[m].find(-mesh.points[i]);
            if (mirror==positiveHit[m].end()) { maxError=FullEvent; break; }
            maxError=std::max(maxError,std::fabs(mirror->second+mesh.actual.hit[i]-1));
          }
          Bound(result,label+"_mirror_hit",maxError,1e-12L,"1");
        }
      }
      if (id==1 && m==0) {
        sampleModel=model;
        sampleMesh=mesh;
      }
      evidence << id << ',' << inverse << ',' << mesh.points.size() << ',' << hit << ','
          << mesh.reference.hit[0] << ',' << frozen.probability << ',' << time << ','
          << mesh.reference.time[0] << ',' << frozen.exitTimeS << ',' << mesh.maxRateError << '\n';
    }
    if (!complete) continue;
    const auto tag="F"+std::to_string(id);
    if (id==2 || id==5) {
      StrictDecrease(result,tag,errors);
    } else if (!timeTest) {
      Orders(result,tag,errors,1.980L,2.010L);
    } else if (id==1) {
      Orders(result,tag,errors,.965L,.990L);
    } else if (id==6) {
      Orders(result,tag,errors,.985L,1.000L);
    } else if (id==7) {
      Orders(result,tag,errors,1.980L,2.010L);
    } else {
      Orders(result,tag,errors,.990L,1.005L);
    }
  }
  if (!timeTest) for (int id:{1,2}) for (unsigned cells:{256,512,1024})
    Bound(result,FixtureMesh(id,cells)+"_fixed_rc_scale",FrozenRcHitError(id,cells),1e-12L,"1");
  // The stochastic trajectory cannot repair a deterministic failure. In
  // particular, a planted interface defect on F5 or F7 should produce a
  // focused FAIL without replaying the otherwise valid F1 ensemble.
  if (result.status==Status::Pass) CheckSample(result,sampleModel,sampleMesh,timeTest);
  Publish(result,timeTest?"FWE12-exit.csv":"FWE11-hit.csv",evidence);
  return result;
}

long double TotalEnergy(const RC::Particle& p) {
  return std::hypot(p.massKg*Light*Light,
      Light*std::hypot(static_cast<long double>(p.parallelMomentumKgMPerS),
                      static_cast<long double>(p.perpendicularMomentumKgMPerS)));
}

long double BoundRatio(long double residual,long double bound) {
  if (!(bound>=0) || !std::isfinite(residual) || !std::isfinite(bound)) return FullEvent;
  return bound==0?(residual==0?0:FullEvent):std::fabs(residual)/bound;
}

bool SameNonzeroSign(long double a,long double b) {
  return std::isfinite(a) && a!=0 && b!=0 && std::signbit(a)==std::signbit(b);
}

long double TransferResidual(const Model& model,const FWE::MultiBinState& before,
                             const FWE::OneBinTarget& target) {
  // Independent represented particle energy from the stored momentum
  // components. Rationalization avoids losing the transfer against mc².
  // Compare the actual stored wave delta and pseudomomentum, as well as
  // the canonical wire. FWE04's operand-based guards are in SI units.
  const std::size_t k=target.exchange.bin;
  if (k>=before.bins.size()) return FullEvent;
  const auto& p=target.before;
  const auto& q=target.after;
  const long double p0=p.parallelMomentumKgMPerS,p1=q.parallelMomentumKgMPerS;
  const long double s0=p.perpendicularMomentumKgMPerS,s1=q.perpendicularMomentumKgMPerS;
  const long double e0=TotalEnergy(p),e1=TotalEnergy(q),weight=model.options.particleWeight;
  const long double delta=static_cast<long double>(target.state.wavePitch)-before.wavePitch;
  const long double canonicalP=weight*model.orbit.waveGamma*model.orbit.momentumInWaveFrameKgMPerS*delta;
  const long double u=model.orbit.waveSpeedMPerS;
  const long double canonicalK=u*canonicalP, canonicalW=-canonicalK/2;
  const long double storedP=weight*(p1-p0);
  const long double storedK=weight*Light*Light*((p1-p0)*(p1+p0)+(s1-s0)*(s1+s0))/(e0+e1);
  const long double w0=before.bins[k].magneticEnergyJ,w1=target.state.magneticEnergyJ,storedW=w1-w0;
  if (!SameNonzeroSign(storedP,canonicalP) || !SameNonzeroSign(storedK,canonicalK) ||
      !SameNonzeroSign(storedW,canonicalW)) return FullEvent;
  const long double canonicalKBound=32*Binary64Epsilon*std::fabs(canonicalK);
  const long double canonicalPBound=32*Binary64Epsilon*std::fabs(canonicalP);
  const long double pBound=16*Binary64Epsilon*weight*(std::fabs(p0)+std::fabs(p1));
  const long double kBound=16*Binary64Epsilon*weight*Light*Light*
      ((p0*p0+s0*s0)/e0+(p1*p1+s1*s1)/e1);
  long double wBound=4*Binary64Epsilon*(std::fabs(w0)+std::fabs(w1));
  if (target.depletion) {
    const auto& bin=model.geometry[k];
    const auto& anchor=before.bins[k];
    // At a rounded depletion target the exact affine residue is the
    // independently reconstructed allowance for the endpoint displacement.
    const long double length=ClampPitch(target.state.wavePitch,bin.lo,bin.hi)-
        ClampPitch(anchor.anchorWavePitch,bin.lo,bin.hi);
    wBound+=std::fabs(std::fma(-model.a,length,anchor.anchorMagneticJ));
  }
  return std::max({
    BoundRatio(target.canonicalEnergyChangeJ-canonicalK,canonicalKBound),
    BoundRatio(target.exchange.particleEnergyChangeJ-canonicalK,canonicalKBound),
    BoundRatio(target.exchange.magneticEnergyChangeJ-canonicalW,canonicalKBound/2),
    BoundRatio(target.canonicalParallelMomentumChangeKgMPerS-canonicalP,canonicalPBound),
    BoundRatio(storedK-canonicalK,kBound+canonicalKBound),
    BoundRatio(storedP-canonicalP,pBound+canonicalPBound),
    BoundRatio(storedW-canonicalW,wBound+canonicalKBound/2),
    BoundRatio(storedK+2*storedW,kBound+2*wBound),
    BoundRatio(storedP+2*storedW/u,pBound+2*wBound/std::fabs(u)),
    BoundRatio(storedK+2*storedW,target.totalEnergyRoundoffBoundJ),
    BoundRatio(storedP+2*storedW/u,target.canonicalPseudomomentumRoundoffBoundKgMPerS)});
}

bool AtomicWithoutEvent(const FWE::MultiBinStep& step,const FWE::MultiBinState& state,
                        const FWE::OneBinClock& clock,const KeyedRandomStream& rng) {
  return !step.jumped && SameState(step.state,state) && SameClock(step.clock,clock) &&
      SameStream(step.random,rng.SaveState());
}

Result Controls() {
  auto result=StartResult("Interface controls fail the independently calibrated rate, law or partition gates");
  auto evidence=Table();
  evidence << "fixture,inverse_pitch_h,control,hit_error,signed_exit_error,max_rate_rel_error,ledger_bound_fraction\n";
  const InterfaceControl controls[]={InterfaceControl::ArithmeticMean,InterfaceControl::RCEdgeAssignment,
      InterfaceControl::WaveFree,InterfaceControl::Sticky};
  for (int id:{1,6}) for (std::size_t m=0;m<InverseSteps.size();++m) {
    const auto ref=FWE::A3Reference(id);
    const auto inverse=InverseSteps[m];
    const auto tag=FixtureMesh(id,inverse);
    for (std::size_t i=0;i<4;++i) {
      const auto model=ReferenceModel(id,inverse,controls[i]);
      const auto mesh=EvaluateMesh(model);
      if (!mesh.failure.empty()) {
        Failed(result,"rate control did not produce an auditable chain: "+mesh.failure);
        continue;
      }
      const auto suffix=tag+"_control_"+std::to_string(i);
      const auto row=FWE::PrepareMultiBinStep(model.prepared.context,model.initial);
      const long double ledger=std::max(TransferResidual(model,model.initial,row.minus),
          TransferResidual(model,model.initial,row.plus));
      Bound(result,suffix+"_ledger",ledger,1,"1");
      const long double pError=std::fabs(mesh.actual.hit[0]-ref.probability);
      const long double tError=ref.exitTimeS-mesh.actual.time[0];
      if (controls[i]==InterfaceControl::RCEdgeAssignment) {
        // The wrong RC-priority control has equal D on the two sides.
        // Its hit error alone cannot detect copying the wrong priority
        // bin at negative pitch. Audit the exact rates and holding time
        // using the higher-k bin selected by upper_bound at a sharp edge.
        const auto correct=OracleRow(model,model.initial);
        const auto priority=correct[0].bin>correct[1].bin?0:1;
        const auto sharedD=correct[priority].diffusion;
        const long double error=std::max(
            RelativeError(row.rates.minusPerS,correct[0].rate*sharedD/correct[0].diffusion),
            RelativeError(row.rates.plusPerS,correct[1].rate*sharedD/correct[1].diffusion));
        Bound(result,suffix+"_higher_k_priority_rates",error,RateTolerance,"1");
      }
      if (controls[i]==InterfaceControl::Sticky) {
        const long double expected=ref.exitTimeS-ref.discreteExitTimeS[m];
        Bound(result,suffix+"_sticky_hit_still_passes",pError,HitLimit(id,m),"1");
        Bound(result,suffix+"_sticky_rate_bound_detects",
            mesh.maxRateError>RateTolerance?1:0,1,"1",">=");
        Bound(result,suffix+"_sticky_time_window_detects",
            std::fabs(tError-expected)>.005L*std::fabs(expected)?1:0,1,"1",">=");
      } else {
        Bound(result,suffix+"_hit_criterion_detects",pError>HitLimit(id,m)?1:0,1,"1",">=");
      }
      evidence << id << ',' << inverse << ',' << i << ',' << pError << ',' << tError << ','
          << mesh.maxRateError << ',' << ledger << '\n';
    }
    if (id==1) {
      const auto incorrect=ReferenceModel(id,inverse,InterfaceControl::DepartureBin);
      const FWE::OneBinClock clock;
      const KeyedRandomStream rng(DefaultSeed,inverse,IdentityOperator,0);
      const auto rejected=FWE::AdvanceMultiBin(incorrect.prepared.context,incorrect.initial,clock,rng,FullEvent);
      Bound(result,tag+"_wrong_partition_rejected",
          incorrect.prepared.status.code==JumpCode::Ok && rejected.status.code==JumpCode::InvalidInput &&
          AtomicWithoutEvent(rejected,incorrect.initial,clock,rng)?1:0,1,"1",">=");
      // A wrong destination bin leaves the global canonical wire ledger
      // unchanged. Reproduce that attempted bookkeeping with an independent
      // RC proposal, while the actual C6 staging path rejects atomically.
      const auto pinned=RC::BuildGenerator(incorrect.spectrum,incorrect.orbit,2);
      if (!pinned.status.ok()) throw std::runtime_error("C6 fixed RC witness: "+pinned.status.message);
      const double edge=incorrect.initial.wavePitch;
      const auto physical=RC::ProposeJump(pinned.generator,edge,edge+incorrect.options.maximumPitchStep,Weight);
      if (!physical.status.ok() || physical.exchange.size()!=1)
        throw std::runtime_error("C6 independent RC proposal lacks a single debit");
      auto forged=physical.exchange.front();
      forged.bin=1-forged.bin;
      const long double residual=forged.particleEnergyChangeJ+2.0L*forged.magneticEnergyChangeJ;
      Bound(result,tag+"_forged_global_wire_residual",std::fabs(residual),
          Binary64Epsilon*std::fabs(forged.particleEnergyChangeJ),"J");
      evidence << id << ',' << inverse << ",C6,,,,"
          << BoundRatio(residual,Binary64Epsilon*std::fabs(forged.particleEnergyChangeJ)) << '\n';
    }
  }
  Publish(result,"FWE13-controls.csv",evidence);
  return result;
}

Model EdgeModel(RC::Branch branch,RC::Helicity helicity,double weight,bool strongUpper,
                bool nearbyDepletion=false) {
  Model model;
  model.spectrum=FF::BuildSpectrum(FF::ApprovedOneBinFixture());
  model.spectrum.kEdgesPerM=FWE::A3Fixture(1).waveNumberEdges;
  for (auto& wave:model.spectrum.magneticEnergyJ) wave.assign(2,0);
  model.options.helicity=helicity;
  model.options.maximumPitchStep=1.0/64;
  model.options.particleWeight=weight;
  model.options.lowerStops=model.options.upperStops=true;
  SetOrbitAndGeometry(model,branch);
  const bool positive=helicity==RC::Helicity::Right;
  const std::size_t above=positive?0:1,below=1-above;
  const double edge=model.geometry[above].lo;
  model.options.lowerWavePitch=edge-1.0/8;
  model.options.upperWavePitch=edge+1.0/8;
  model.initial.wavePitch=edge;
  model.initial.bins.resize(2);
  for (std::size_t k=0;k<2;++k) {
    auto& record=model.initial.bins[k];
    record.anchorWavePitch=edge;
    const long double width=static_cast<long double>(model.spectrum.kEdgesPerM[k+1])-
        model.spectrum.kEdgesPerM[k];
    const long double widthScale=static_cast<long double>(model.spectrum.kEdgesPerM[1])-
        model.spectrum.kEdgesPerM[0];
    // D(e) scales as W(e)/Delta k. Choose positive reservoirs giving
    // both jump directions for either branch, helicity, and weight.
    const bool strong=strongUpper?k==above:k==below;
    record.anchorMagneticJ=std::fabs(model.a)*(strong?1:.25L)*(width/widthScale);
  }
  if (nearbyDepletion) {
    // The draining target at distance h/2 gives an unequal edge stencil.
    // Anchor exactly at the zero so the reached bin is exactly depleted.
    const auto draining=model.a>0?above:below;
    model.initial.bins[draining].anchorWavePitch=edge+
        (model.a>0?1:-1)*model.options.maximumPitchStep/2;
    model.initial.bins[draining].anchorMagneticJ=0;
  }
  model.initial=StateAt(model,edge);
  PrepareModel(model);
  return model;
}

std::size_t IndependentBin(const Model& model,double from,double to) {
  const double lo=std::min(from,to),hi=std::max(from,to);
  if (!(lo<hi)) return model.geometry.size();
  for (std::size_t k=0;k<model.geometry.size();++k) {
    const auto& bin=model.geometry[k];
    if (bin.supported && lo>=bin.lo && hi<=bin.hi) return k;
  }
  return model.geometry.size();
}

bool AuditPartition(const Model& model,const RC::Generator& pinned,const FWE::MultiBinState& before,
                    const FWE::MultiBinStep& event) {
  const auto& target=event.event;
  const std::size_t selected=IndependentBin(model,before.wavePitch,event.state.wavePitch);
  if (selected>=before.bins.size() || event.state.bins.size()!=before.bins.size() ||
      target.exchange.bin!=selected || target.exchange.branch!=model.orbit.branch ||
      target.exchange.helicity!=model.options.helicity ||
      target.state.wavePitch!=event.state.wavePitch) return false;
  for (std::size_t k=0;k<before.bins.size();++k)
    if (k!=selected && !SameBin(event.state.bins[k],before.bins[k])) return false;
  const auto& after=event.state.bins[selected];
  if (after.magneticEnergyJ==before.bins[selected].magneticEnergyJ ||
      after.magneticEnergyJ!=target.state.magneticEnergyJ ||
      after.anchorWavePitch!=target.state.anchorWavePitch ||
      after.anchorMagneticJ!=target.state.anchorMagneticJ) return false;
  const auto p0=RC::ToPlasmaFrame(model.orbit,before.wavePitch);
  const auto p1=RC::ToPlasmaFrame(model.orbit,event.state.wavePitch);
  if (!p0.status.ok() || !p1.status.ok() ||
      !SameParticle(p0.particle,target.before) || !SameParticle(p1.particle,target.after)) return false;
  // Two uniform base cells plus the physical edges preserve the RC
  // same-or-neighbor precondition on any single-bin segment. The pinned
  // orbit avoids a fresh Lorentz round trip moving a canonical edge.
  const auto rc=RC::ProposeJump(pinned,before.wavePitch,event.state.wavePitch,model.options.particleWeight);
  return rc.status.ok() && rc.exchange.size()==1 && rc.exchange.front().bin==selected &&
      rc.exchange.front().helicity==model.options.helicity && rc.exchange.front().branch==model.orbit.branch;
}

void CheckPartitionAuditControls(Result& result,const Model& model) {
  const auto pinned=RC::BuildGenerator(model.spectrum,model.orbit,2);
  if (!pinned.status.ok()) throw std::runtime_error("A3 partition control RC fixture: "+pinned.status.message);
  const FWE::OneBinClock clock;
  const KeyedRandomStream rng(DefaultSeed,12,IdentityOperator,0);
  const auto& before=model.initial;
  const auto step=FWE::AdvanceMultiBin(model.prepared.context,before,clock,rng,FullEvent);
  const bool accepted=step.status.code==JumpCode::Ok && step.jumped &&
      AuditPartition(model,pinned.generator,before,step);
  Bound(result,"partition_audit_accepts_valid_step",accepted?1:0,1,"1",">=");
  if (!accepted) return;

  // C6 cannot get past the production staging guard. For this independent
  // witness, corrupt copies of an accepted edge event and call the partition
  // audit directly. Both copies retain the particle transfer and its sign.
  const auto selected=step.event.exchange.bin;
  const auto opposite=1-selected; // F1 has exactly two populated bins.
  auto mislabeled=step;
  mislabeled.event.exchange.bin=opposite;
  Bound(result,"partition_audit_rejects_wrong_label",
      AuditPartition(model,pinned.generator,before,mislabeled)?0:1,1,"1",">=");

  // Redirect the same represented magnetic change [J] to the opposite bin.
  // Delta(W_minus + W_plus) and the cell energy ledger are unchanged within
  // the event's magnetic roundoff bound, even though the partition is wrong.
  auto redirected=step;
  redirected.state.bins[selected]=before.bins[selected];
  const long double debit=static_cast<long double>(step.state.bins[selected].magneticEnergyJ)-
      before.bins[selected].magneticEnergyJ;
  auto& store=redirected.state.bins[opposite];
  store.anchorWavePitch=step.state.wavePitch;
  store.anchorMagneticJ=static_cast<long double>(before.bins[opposite].magneticEnergyJ)+debit;
  store.magneticEnergyJ=static_cast<double>(store.anchorMagneticJ);
  redirected.event.state.magneticEnergyJ=store.magneticEnergyJ;
  redirected.event.state.anchorWavePitch=store.anchorWavePitch;
  redirected.event.state.anchorMagneticJ=store.anchorMagneticJ;
  const long double redirectedDebit=static_cast<long double>(store.magneticEnergyJ)-
      before.bins[opposite].magneticEnergyJ;
  Bound(result,"partition_audit_redirected_debit_error",std::fabs(redirectedDebit-debit),
      step.event.magneticRoundoffBoundJ,"J");
  Bound(result,"partition_audit_rejects_wrong_store",
      AuditPartition(model,pinned.generator,before,redirected)?0:1,1,"1",">=");
  redirected.event.exchange.bin=opposite;
  Bound(result,"partition_audit_rejects_wrong_label_and_store",
      AuditPartition(model,pinned.generator,before,redirected)?0:1,1,"1",">=");
}

long double EdgeMomentResidual(const Model& model,const FWE::MultiBinState& state,
                                const FWE::PreparedMultiBinStep& prepared) {
  const auto exact=OracleRow(model,state);
  if (exact[0].rate==0 || exact[1].rate==0 || exact[0].bin==exact[1].bin) return 0;
  if (!prepared.atEdge) return FullEvent;
  // Equation 4.2 cancels the matched flux without pretending D is
  // continuous. Use physical one-sided D from RC, signed beta, and both
  // represented target distances. 64 unit roundoffs is 32 binary64 eps.
  const long double hm=static_cast<long double>(state.wavePitch)-prepared.minus.state.wavePitch;
  const long double hp=static_cast<long double>(prepared.plus.state.wavePitch)-state.wavePitch;
  const long double rm=prepared.rates.minusPerS/exact[0].diffusion;
  const long double rp=prepared.rates.plusPerS/exact[1].diffusion;
  const long double beta=Beta(state.wavePitch);
  const long double left=rm*hm*(1+beta*hm/2),right=rp*hp*(1-beta*hp/2);
  const long double time=rm*hm*hm+rp*hp*hp;
  const long double tolerance=32*Binary64Epsilon;
  return std::max(BoundRatio(left-right,tolerance*(std::fabs(left)+std::fabs(right))),
                  BoundRatio(time-2,2*tolerance));
}

Result Partition() {
  auto result=StartResult("Encoded two-sided event transfers preserve the per-bin partition and SI ledgers",
      IdentityOperator);
  std::vector<Model> fixtures;
  for (auto branch:{RC::Branch::AlongB,RC::Branch::AgainstB})
    for (double weight:{Weight,2*Weight})
      for (bool strongUpper:{false,true})
        fixtures.push_back(EdgeModel(branch,RC::Helicity::Right,weight,strongUpper));
  fixtures.push_back(EdgeModel(RC::Branch::AlongB,RC::Helicity::Left,Weight,false));
  fixtures.push_back(EdgeModel(RC::Branch::AgainstB,RC::Helicity::Left,2*Weight,true));
  fixtures.push_back(ReferenceModel(5,64));
  fixtures.push_back(EdgeModel(RC::Branch::AlongB,RC::Helicity::Right,Weight,true,true));
  auto evidence=Table();
  evidence << "fixture,initial_pitch,accepted_events,minus_events,plus_events,failed_events,"
              "max_transfer_bound_fraction,max_edge_moment_bound_fraction\n";
  std::size_t total=0;
  long double worst=0,worstMoments=0;
  for (std::size_t i=0;i<fixtures.size();++i) {
    const auto& model=fixtures[i];
    if (model.prepared.status.code!=JumpCode::Ok) {
      Failed(result,"FWE14 support: "+model.prepared.status.message);
      continue;
    }
    const auto rc=RC::BuildGenerator(model.spectrum,model.orbit,2);
    if (!rc.status.ok()) throw std::runtime_error("FWE14 RC partition fixture: "+rc.status.message);
    const double edge=model.initial.wavePitch,h=model.options.maximumPitchStep;
    const std::array<double,9> positions{{edge,edge-h/3,edge+h/3,edge-h/16,edge+h/16,
      edge-std::ldexp(1.0,-20),edge+std::ldexp(1.0,-20),
      edge-std::ldexp(1.0,-30),edge+std::ldexp(1.0,-30)}};
    const std::size_t quota=IdentityEvents/fixtures.size()+(i<IdentityEvents%fixtures.size());
    std::size_t plus=0,minus=0,fail=0;
    long double transfer=0,moments=0;
    for (std::size_t j=0;j<quota;++j) {
      double pitch=positions[j%positions.size()];
      if (i==fixtures.size()-2) {
        // F5's middle bin can be narrower than h/3. Exercise both of its
        // declared unequal edge stencils with distances anchored to them.
        pitch=j%2?model.geometry[1].lo:model.geometry[1].hi;
      }
      if (i==fixtures.size()-1) pitch=edge;
      const auto state=StateAt(model,pitch);
      const FWE::OneBinClock clock;
      const KeyedRandomStream random(result.seed,i*IdentityEvents+j,IdentityOperator,0);
      const auto row=FWE::PrepareMultiBinStep(model.prepared.context,state);
      const auto step=FWE::AdvanceMultiBin(model.prepared.context,state,clock,random,FullEvent);
      if (row.status.code!=JumpCode::Ok || step.status.code!=JumpCode::Ok || !step.jumped ||
          !AuditPartition(model,rc.generator,state,step)) {
        ++fail;
        if (fail==1) Failed(result,"A3 partition failed in fixture "+std::to_string(i)+": "+
                           (row.status.ok()?step.status.message:row.status.message));
        continue;
      }
      transfer=std::max(transfer,TransferResidual(model,state,step.event));
      moments=std::max(moments,EdgeMomentResidual(model,state,row));
      ++total;
      if (step.state.wavePitch>pitch) ++plus;
      else ++minus;
    }
    Bound(result,"fixture"+std::to_string(i)+"_both_marks",plus>0 && minus>0?1:0,1,"1",">=");
    worst=std::max(worst,transfer);
    worstMoments=std::max(worstMoments,moments);
    evidence << i << ',' << edge << ',' << plus+minus << ',' << minus << ',' << plus << ','
        << fail << ',' << transfer << ',' << moments << '\n';
  }
  Bound(result,"accepted_partition_events",total,IdentityEvents,"count",">=");
  Bound(result,"max_transfer_roundoff_fraction",worst,1,"1");
  Bound(result,"max_interface_moment_bound_fraction",worstMoments,1,"1");
  const auto fixture=ReferenceModel(1,64);
  const auto row=FWE::PrepareMultiBinStep(fixture.prepared.context,fixture.initial);
  if (row.status.code==JumpCode::Ok) {
    const auto& target=row.plus;
    const double before=fixture.initial.bins[target.exchange.bin].magneticEnergyJ;
    const auto doubled=FWE::AuditOneBinMagneticTransfer(before,
        static_cast<double>(before-target.canonicalEnergyChangeJ),
        target.canonicalEnergyChangeJ,2*target.exchange.magneticEnergyChangeJ,
        target.magneticRoundoffBoundJ);
    Bound(result,"doubled_debit_rejected",doubled.code==JumpCode::Unresolved?1:0,1,"1",">=");
  } else Failed(result,"doubled debit fixture did not stage");
  CheckPartitionAuditControls(result,fixture);
  const auto wrong=ReferenceModel(1,64,InterfaceControl::DepartureBin);
  const FWE::OneBinClock clock;
  const KeyedRandomStream rng(result.seed,12,IdentityOperator,0);
  const auto rejected=FWE::AdvanceMultiBin(wrong.prepared.context,wrong.initial,clock,rng,FullEvent);
  Bound(result,"wrong_bin_rejected",rejected.status.code==JumpCode::InvalidInput &&
      AtomicWithoutEvent(rejected,wrong.initial,clock,rng)?1:0,1,"1",">=");
  Publish(result,"FWE14-partition.csv",evidence);
  return result;
}

void Record(Result& result,ResultTable& evidence,const std::string& id,bool pass) {
  evidence << id << ',' << (pass?"PASS":"FAIL") << '\n';
  Bound(result,id,pass?1:0,1,"1",">=");
}

Model RootModel(RC::Branch branch,int test) {
  auto model=EdgeModel(branch,RC::Helicity::Right,Weight,true);
  const bool drainsPlus=model.a>0;
  const double e=model.initial.wavePitch;
  const double z=e+(drainsPlus?-1:1)*model.options.maximumPitchStep;
  const std::size_t drain=drainsPlus?1:0, survivor=1-drain;
  const double inside=std::nextafter(e,z);
  const double beyond=std::nextafter(e,drainsPlus?
      std::numeric_limits<double>::infinity():-std::numeric_limits<double>::infinity());
  long double delta=0;
  // Use exact dyadic offsets at or below the binary64 pitch rounding
  // cell, with branch-aware ULPs at the power-of-two edge. The arc's
  // anchor remains strictly within the previously occupied reservoir.
  if (test==0) delta=static_cast<long double>(inside)-e;
  if (test==1) delta=(static_cast<long double>(inside)-e)/4;
  if (test==3) delta=(static_cast<long double>(beyond)-e)/(drainsPlus?8:32);
  // In the mirrored drain the tiny bin has one sixth of the other width.
  // Keep its mark below the same keyed grid limit despite that factor.
  if (test==4) delta=static_cast<long double>(beyond)-e;
  auto& anchor=model.initial.bins[drain];
  anchor.anchorWavePitch=z;
  anchor.anchorMagneticJ=model.a*((static_cast<long double>(e)-z)+delta);
  model.initial.bins[survivor].anchorMagneticJ=std::fabs(model.a)/4;
  model.initial=StateAt(model,z);
  PrepareModel(model);
  return model;
}

bool SelectDrain(const Model& model,std::uint64_t seed,FWE::MultiBinStep* selected,
                 KeyedRandomStream* saved) {
  const bool drainsPlus=model.a>0;
  const FWE::OneBinClock clock;
  for (std::size_t trial=0;trial<256;++trial) {
    KeyedRandomStream rng(seed,trial,BoundaryOperator,0);
    auto step=FWE::AdvanceMultiBin(model.prepared.context,model.initial,clock,rng,FullEvent);
    if (step.status.code!=JumpCode::Ok || !step.jumped) return false;
    if ((step.state.wavePitch>model.initial.wavePitch)!=drainsPlus) continue;
    if (!rng.RestoreState(step.random).ok()) return false;
    *selected=std::move(step);
    *saved=rng;
    return true;
  }
  return false;
}

void DepletionChecks(Result& result,ResultTable& evidence) {
  for (auto branch:{RC::Branch::AlongB,RC::Branch::AgainstB}) {
    for (int j=0;j<5;++j) {
      const auto model=RootModel(branch,j);
      const bool drainsPlus=model.a>0;
      const std::size_t drain=drainsPlus?1:0, survivor=1-drain;
      const double edge=model.geometry[0].lo;
      const auto tag="depletion_b"+std::to_string(static_cast<int>(branch))+"_case"+std::to_string(j);
      auto row=FWE::PrepareMultiBinStep(model.prepared.context,model.initial);
      const auto& target=drainsPlus?row.plus:row.minus;
      KeyedRandomStream saved(result.seed,0,BoundaryOperator,0);
      FWE::MultiBinStep landing;
      bool ok=model.prepared.status.code==JumpCode::Ok && row.status.code==JumpCode::Ok &&
          target.exchange.bin==drain && target.depletion==(j<=2) &&
          (j!=0 ? target.state.wavePitch==edge : target.state.wavePitch!=edge) &&
          SelectDrain(model,result.seed,&landing,&saved);
      if (ok) {
        const auto& store=landing.state.bins[drain];
        const auto next=FWE::PrepareMultiBinStep(model.prepared.context,landing.state);
        const auto advanced=FWE::AdvanceMultiBin(model.prepared.context,landing.state,
            landing.clock,saved,FullEvent);
        ok=SameBin(model.initial.bins[survivor],landing.state.bins[survivor]);
        if (j<=2) ok=ok && store.magneticEnergyJ==0 && store.anchorMagneticJ==0 &&
                         store.anchorWavePitch==landing.state.wavePitch;
        else ok=ok && store.magneticEnergyJ>0 && store.anchorMagneticJ>0 &&
            SameBin(store,StateAt(model,edge).bins[drain]);
        if (j==0) ok=ok && next.status.code==JumpCode::Absorbing &&
            !landing.clock.armed && advanced.status.code==JumpCode::Absorbing &&
            AtomicWithoutEvent(advanced,landing.state,landing.clock,saved);
        if (j==1 || j==2) ok=ok && next.status.code==JumpCode::Ok && landing.clock.armed &&
            (drainsPlus?next.rates.minusPerS:next.rates.plusPerS)==0 &&
            (drainsPlus?next.rates.plusPerS:next.rates.minusPerS)>0 &&
            advanced.status.code==JumpCode::Ok && advanced.jumped &&
            advanced.event.exchange.bin==survivor &&
            SameBin(advanced.state.bins[drain],landing.state.bins[drain]);
        if (j==3) ok=ok && next.status.code==JumpCode::Unresolved &&
            next.status.message.find("mark")!=std::string::npos &&
            advanced.status.code==JumpCode::Unresolved &&
            AtomicWithoutEvent(advanced,landing.state,landing.clock,saved);
      }
      Record(result,evidence,tag,ok);
    }
  }
  // A declared exhausted interface remains a valid paused clock state.
  // The old residual tau=2 is retained at t=7 s on a finite cutoff without
  // any new depth or mark. A planted draw must change the keyed history.
  auto model=ReferenceModel(1,64);
  auto options=model.options;
  options.lowerStops=options.upperStops=false;
  auto empty=FWE::MakeMultiBinState(model.initial.wavePitch,{0,0});
  const auto exhausted=FWE::PrepareSupport(model.spectrum,model.orbit.branch,
      FF::MakeOrbitSource(),options,empty);
  FWE::OneBinClock clock;
  clock.armed=true;
  clock.anchorOpticalDepth=2;
  const KeyedRandomStream random(result.seed,0,BoundaryOperator,0);
  const auto waited=FWE::AdvanceMultiBin(exhausted.context,empty,clock,random,7);
  Record(result,evidence,"exhausted_interface_pauses_without_draw",exhausted.status.code==JumpCode::Absorbing &&
      waited.status.code==JumpCode::Absorbing && !waited.jumped && SameState(waited.state,empty) &&
      waited.clock.nowS==7 && waited.clock.armed && FWE::ResidualOpticalDepth(waited.clock)==2 &&
      SameStream(waited.random,random.SaveState()));
}

void SupportChecks(Result& result,ResultTable& evidence) {
  const auto f4=ReferenceModel(4,64);
  const auto row=FWE::PrepareMultiBinStep(f4.prepared.context,f4.initial);
  const auto empty=RC::EvaluateResonance(f4.spectrum,f4.orbit,.375);
  Record(result,evidence,"start_separate_from_orbit_in_empty_band",f4.orbit.initialWavePitch>.25 &&
      f4.orbit.initialWavePitch<.5 && f4.initial.wavePitch==.625 &&
      f4.prepared.status.code==JumpCode::Ok && row.status.code==JumpCode::Ok);
  Record(result,evidence,"empty_rc_witness_inactive",empty.status.ok() && !empty.active &&
      empty.zeroReason.find("zero energy")!=std::string::npos);
  const auto outside=FWE::PrepareSupport(f4.spectrum,f4.orbit.branch,FF::MakeOrbitSource(),
      f4.options,FWE::MakeMultiBinState(.375,f4.spectrum.magneticEnergyJ[1]));
  Record(result,evidence,"start_inside_empty_band_rejected",outside.status.code==JumpCode::InvalidInput);

  auto extended=f4.spectrum;
  extended.kEdgesPerM.insert(extended.kEdgesPerM.begin(),extended.kEdgesPerM.front()/2);
  for (auto& column:extended.magneticEnergyJ) column.insert(column.begin(),0);
  auto state=f4.initial;
  state.bins.insert(state.bins.begin(),FWE::BinAnchorState());
  const auto expanded=FWE::PrepareSupport(extended,f4.orbit.branch,FF::MakeOrbitSource(),f4.options,state);
  Record(result,evidence,"valid_bin_below_pitch_support_excluded",expanded.status.code==JumpCode::Ok &&
      expanded.context.bins.size()==4 && !expanded.context.bins.front().supported &&
      !expanded.context.bins.front().component);

  auto f1=ReferenceModel(1,64);
  auto collapsed=f1.spectrum;
  // Distinct adjacent k values can map to one encoded pitch. Find such a
  // pair inside the occupied lower interval using the frozen RC scale.
  const double scale=f1.spectrum.kEdgesPerM.front();
  double first=3.8*scale;
  double second=std::nextafter(first,std::numeric_limits<double>::infinity());
  for (unsigned i=0;i<128 && scale/first!=scale/second;++i) {
    first=second;
    second=std::nextafter(first,std::numeric_limits<double>::infinity());
  }
  if (scale/first!=scale/second) throw std::runtime_error("no collapsed reference k pair");
  collapsed.kEdgesPerM.insert(collapsed.kEdgesPerM.end()-1,{first,second});
  for (auto& column:collapsed.magneticEnergyJ) column.resize(4,0);
  auto wider=f1.initial;
  wider.bins.resize(4);
  const auto collapse=FWE::PrepareSupport(collapsed,f1.orbit.branch,FF::MakeOrbitSource(),f1.options,wider);
  Record(result,evidence,"distinct_k_collapsed_pitch_unresolved",collapse.status.code==JumpCode::Unresolved &&
      collapse.status.message.find("collapsed")!=std::string::npos);
  auto malformed=f1.spectrum;
  malformed.kEdgesPerM[1]=malformed.kEdgesPerM[0];
  const auto invalid=FWE::PrepareSupport(malformed,f1.orbit.branch,FF::MakeOrbitSource(),f1.options,f1.initial);
  Record(result,evidence,"zero_width_k_bin_rejected",invalid.status.code==JumpCode::InvalidInput);

  const FWE::OneBinClock clock;
  const KeyedRandomStream random(result.seed,1,BoundaryOperator,0);
  const auto reject=[&](const std::string& tag,const FWE::MultiBinContext& context,
                        const FWE::MultiBinState& start,JumpCode expected,
                        const std::string& reason) {
    const auto step=FWE::AdvanceMultiBin(context,start,clock,random,FullEvent);
    Record(result,evidence,tag,step.status.code==expected &&
        step.status.message.find(reason)!=std::string::npos && AtomicWithoutEvent(step,start,clock,random));
  };
  auto stale=f1.initial;
  stale.bins[0].magneticEnergyJ=std::nextafter(stale.bins[0].magneticEnergyJ,
      std::numeric_limits<double>::infinity());
  reject("fabricated_store_rejected",f1.prepared.context,stale,JumpCode::InvalidInput,"anchor");
  auto production=f1.prepared.context;
  production.settings.control=InterfaceControl::Sticky;
  production.validationStudy=false;
  reject("control_requires_validation_study",production,f1.initial,JumpCode::InvalidInput,"validation-study");

  // A1/A2 had no terminal-side assignment for exactly aligned particles.
  // D4 requires a prospective target at zeta=1 to fail with no draw.
  auto high=f1.options;
  high.upperStops=false;
  auto reservoir=FWE::MakeMultiBinState(63.0/64,{1e-8,1e-8});
  const auto aligned=FWE::PrepareSupport(f1.spectrum,f1.orbit.branch,FF::MakeOrbitSource(),high,reservoir);
  if (aligned.status.code!=JumpCode::Ok) Failed(result,"could not prepare aligned A3 fixture");
  else reject("field_aligned_target_unresolved",aligned.context,reservoir,JumpCode::Unresolved,"field-aligned");

  // At e=15/16 the signed beta=f'/f makes the plus numerator
  // D_plus(2+beta*h_minus) negative for h_minus=1/4 and 1/8, and
  // positive for 1/16. The upper stop truncates the plus target at 63/64
  // throughout, isolating the positivity check from the field-aligned rule.
  constexpr double edge=15.0/16;
  auto stiff=f1;
  stiff.spectrum.kEdgesPerM[1]=scale/edge;
  stiff.options.lowerWavePitch=.65;
  stiff.options.upperWavePitch=63.0/64;
  stiff.options.maximumPitchStep=1.0/4;
  stiff.initial=FWE::MakeMultiBinState(edge,{1e-8,1e-8});
  SetOrbitAndGeometry(stiff,f1.orbit.branch);
  if (stiff.geometry[0].lo!=edge || stiff.geometry[1].hi!=edge)
    throw std::runtime_error("FWE15 stiff-edge fixture lost its canonical pitch");
  for (unsigned halvings:{0U,1U}) {
    stiff.options.maximumHalvings=halvings;
    PrepareModel(stiff);
    if (stiff.prepared.status.code!=JumpCode::Ok) Failed(result,"could not prepare edge-halving A3 fixture");
    else reject(halvings==0?"edge_halving_limit_unresolved":"edge_halving_one_unresolved",
        stiff.prepared.context,stiff.initial,JumpCode::Unresolved,"halv");
  }
  stiff.options.maximumHalvings=2;
  PrepareModel(stiff);
  const auto refined=FWE::PrepareMultiBinStep(stiff.prepared.context,stiff.initial);
  const auto step=FWE::AdvanceMultiBin(stiff.prepared.context,stiff.initial,clock,random,FullEvent);
  // The oracle receives the analytically selected spacing and derives the
  // two D values from fixed-wave RC witnesses. It performs no halving itself.
  stiff.options.maximumPitchStep=1.0/16;
  const auto expected=OracleRow(stiff,stiff.initial);
  if (expected[0].target!=7.0/8 || expected[1].target!=63.0/64 ||
      !(expected[0].rate>0 && expected[1].rate>0))
    throw std::runtime_error("FWE15 stiff-edge oracle lost its positive stencil");
  const bool halved=stiff.prepared.status.code==JumpCode::Ok && refined.status.code==JumpCode::Ok &&
      refined.atEdge && refined.minus.state.wavePitch==expected[0].target &&
      refined.plus.state.wavePitch==expected[1].target &&
      step.status.code==JumpCode::Ok && step.jumped &&
      (step.state.wavePitch==expected[0].target || step.state.wavePitch==expected[1].target);
  Record(result,evidence,"edge_halving_two_pass",halved);
  if (halved) {
    Bound(result,"edge_halving_max_rate_rel_error",std::max(
        RelativeError(refined.rates.minusPerS,expected[0].rate),
        RelativeError(refined.rates.plusPerS,expected[1].rate)),RateTolerance,"1");
  }
}

void OneUlpChecks(Result& result,ResultTable& evidence) {
  for (auto branch:{RC::Branch::AlongB,RC::Branch::AgainstB}) {
    auto model=EdgeModel(branch,RC::Helicity::Right,Weight,true);
    const double edge=model.initial.wavePitch;
    // A3.7 froze outcomes from both staged directions using this same
    // pinned spectrum and per-bin edge energies. Checking a single
    // momentum component can miss a reversed encoded energy at this scale.
    model.initial.bins[0].anchorMagneticJ=std::fabs(model.a)/4;
    model.initial.bins[1].anchorMagneticJ=std::fabs(model.a)/16;
    model.initial=StateAt(model,edge);
    PrepareModel(model);
    for (bool above:{false,true}) {
      const auto x=std::nextafter(edge,above?std::numeric_limits<double>::infinity():
          -std::numeric_limits<double>::infinity());
      const auto state=StateAt(model,x);
      const auto prepared=FWE::PrepareMultiBinStep(model.prepared.context,state);
      const FWE::OneBinClock clock;
      const KeyedRandomStream random(result.seed,2,BoundaryOperator,0);
      const auto step=FWE::AdvanceMultiBin(model.prepared.context,state,clock,random,FullEvent);
      const bool against=branch==RC::Branch::AgainstB;
      const bool expect=FWE::A3OneUlpExpected(against,above);
      const bool pass=expect?prepared.status.code==JumpCode::Ok &&
          TransferResidual(model,state,prepared.minus)<=1 &&
          TransferResidual(model,state,prepared.plus)<=1 && step.status.code==JumpCode::Ok && step.jumped:
          prepared.status.code==JumpCode::Unresolved && step.status.code==JumpCode::Unresolved &&
          AtomicWithoutEvent(step,state,clock,random);
      Record(result,evidence,std::string("one_ulp_")+(against?"against":"along")+
          (above?"_above":"_below"),pass);
    }
  }
}

Result Boundaries() {
  auto result=StartResult("Reflecting gaps, represented depletion, and typed A3 failures preserve state",
      BoundaryOperator);
  auto evidence=Table();
  evidence << "condition,result\n";
  DepletionChecks(result,evidence);
  SupportChecks(result,evidence);
  OneUlpChecks(result,evidence);
  // F7's right-facing reflector is run through the same event path on
  // negative pitch. Each graph has one absorbing state and each transient
  // state can reach it, so the exact stopping probability is 1. The solve
  // comparison admits only arithmetic roundoff about that fixed value.
  for (int id:{3,4,7}) {
    const auto model=ReferenceModel(id,64);
    const auto mesh=EvaluateMesh(model,true);
    if (!mesh.failure.empty()) Failed(result,"FWE15 "+mesh.failure);
    Record(result,evidence,"F"+std::to_string(id)+"_sole_stop_guaranteed",
        mesh.failure.empty() && mesh.allReachSoleStop);
    if (mesh.failure.empty())
      Bound(result,"F"+std::to_string(id)+"_sole_stop_solve_error",
          RelativeError(mesh.actual.hit[0],1),1e-12L,"1");
    if (result.status==Status::Pass) {
      const auto sample=RunPaths(model,result.seed,BoundaryOperator+id,BoundaryPaths);
      if (sample.invalid!=0 && !sample.firstFailure.empty())
        Failed(result,"FWE15 confinement: "+sample.firstFailure);
      Bound(result,"F"+std::to_string(id)+"_paths_reaching_sole_stop",sample.completed,BoundaryPaths,"count",">=");
      Bound(result,"F"+std::to_string(id)+"_kernel_events",sample.events,BoundaryPaths,"count",">=");
    }
  }
  Publish(result,"FWE15-boundaries.csv",evidence);
  return result;
}

struct Trace {
  std::string bytes,error;
  std::size_t events=0,cuts=0,edgeDepartures=0;
};

void WriteEvent(ResultTable& out,const FWE::MultiBinStep& step,std::size_t event) {
  // Hexadecimal floats preserve every represented SI value, while explicit
  // fields avoid implementation padding. Include clock and RNG internals
  // and every bin's exact anchor so replay covers the complete restart.
  out << event << ',' << std::hexfloat << step.clock.nowS << ',' << step.state.wavePitch << ','
      << step.event.exchange.bin << ',' << step.event.exchange.magneticEnergyChangeJ << ','
      << step.event.after.parallelMomentumKgMPerS << ',' << step.event.after.perpendicularMomentumKgMPerS << ','
      << step.clock.anchorTimeS << ',' << step.clock.anchorOpticalDepth << ',' << step.clock.ratePerS << ','
      << step.clock.deadlineS << ',' << step.clock.armed << ',' << step.random.schema << ','
      << step.random.keyIdentity << ',' << step.random.integerState << ',' << step.random.hasSpareNormal << ','
      << step.random.spareNormal << ',' << step.state.bins.size();
  for (const auto& bin:step.state.bins)
    out << ',' << bin.magneticEnergyJ << ',' << bin.anchorWavePitch << ',' << bin.anchorMagneticJ;
  out << '\n';
}

Trace Replay(const Model& model,std::uint64_t seed,std::size_t particle,bool cut) {
  Trace trace;
  auto out=Table();
  const auto fail=[&](const std::string& error) {
    trace.bytes=out.str();
    trace.error="particle "+std::to_string(particle)+", event "+std::to_string(trace.events)+": "+error;
    return trace;
  };
  auto state=model.initial;
  FWE::OneBinClock clock;
  KeyedRandomStream rng(seed,particle,ReplayOperator,0);
  const auto& context=model.prepared.context;
  while (trace.events<MaxEvents) {
    auto event=FWE::AdvanceMultiBin(context,state,clock,rng,FullEvent);
    if (event.status.code==JumpCode::Absorbing) {
      if (!Absorbing(model,state.wavePitch) || !AtomicWithoutEvent(event,state,clock,rng))
        return fail("absorbing destination changed clock history or state");
      trace.bytes=out.str();
      return trace;
    }
    if (event.status.code!=JumpCode::Ok || !event.jumped || !(event.clock.nowS>clock.nowS))
      return fail("unresolved event: "+event.status.message);
    const auto atEdge=FWE::PrepareMultiBinStep(context,state);
    trace.edgeDepartures+=atEdge.atEdge;
    if (cut) {
      const long double now=clock.nowS, deadline=event.clock.nowS;
      const long double duration=deadline-now;
      // Non-dyadic time cuts require the original optical-depth anchor.
      // Repeated subtraction or a stale adjacent-bin rate changes this
      // continuation even when the instantaneous target still looks right.
      for (const long double fraction:{7.0L/29,3.0L/7,11.0L/13}) {
        const long double at=now+duration*fraction;
        const auto partial=FWE::AdvanceMultiBin(context,state,clock,rng,at);
        if (partial.status.code!=JumpCode::Ok || partial.jumped || partial.clock.nowS!=at ||
            !(FWE::ResidualOpticalDepth(partial.clock)>0) || !SameState(partial.state,state))
          return fail("finite cut lost the pending event");
        clock=partial.clock;
        rng=KeyedRandomStream(seed,particle,ReplayOperator,0);
        if (!rng.RestoreState(partial.random).ok()) return fail("corrupt RNG restore at a cut");
        ++trace.cuts;
      }
      event=FWE::AdvanceMultiBin(context,state,clock,rng,deadline);
      if (event.status.code!=JumpCode::Ok || !event.jumped || event.clock.nowS!=deadline)
        return fail("restarted clock missed the uncut deadline");
    }
    WriteEvent(out,event,trace.events++);
    state=std::move(event.state);
    clock=event.clock;
    if (!rng.RestoreState(event.random).ok()) return fail("invalid keyed event state");
  }
  return fail("clock path exceeded predeclared work guard");
}

Result ClockReplay() {
  auto result=StartResult("Complete keyed A3 tapes survive finite cuts, restore, and particle reorder",
      ReplayOperator);
  auto evidence=Table();
  evidence << "fixture,particle,event,time_s,wave_pitch,bin,debit_J,p_parallel_kg_m_per_s,p_perp_kg_m_per_s,"
     "anchor_s,anchor_tau,rate_per_s,deadline_s,armed,schema,key,state,spare_present,spare,bin_count,"
     "magnetic_J_anchor_pitch_anchor_J_repeated_by_bin\n";
  constexpr std::size_t particles=8;
  for (int id:{1,3,5,7}) {
    const auto model=ReferenceModel(id,64);
    // The registry reports fixture construction failures as ERROR. Replay
    // failures after this precondition are violations of a valid event tape.
    if (model.prepared.status.code!=JumpCode::Ok)
      throw std::runtime_error("FWE16 F"+std::to_string(id)+" setup: "+model.prepared.status.message);
    std::array<Trace,particles> first;
    std::size_t errors=0,differences=0,events=0,cuts=0,edges=0;
    const auto check=[&](const Trace& value) {
      if (value.error.empty()) return;
      ++errors;
      Failed(result,"FWE16 F"+std::to_string(id)+" "+value.error);
    };
    for (std::size_t i=0;i<particles;++i) {
      first[i]=Replay(model,result.seed,i,false);
      check(first[i]);
      events+=first[i].events;
      edges+=first[i].edgeDepartures;
      std::istringstream rows(first[i].bytes);
      for (std::string row;std::getline(rows,row);) evidence << id << ',' << i << ',' << row << '\n';
    }
    for (std::size_t i=0;i<particles;++i) {
      const auto repeat=Replay(model,result.seed,i,false);
      const auto restarted=Replay(model,result.seed,i,true);
      check(repeat);
      check(restarted);
      differences+=(repeat.bytes!=first[i].bytes)+(restarted.bytes!=first[i].bytes);
      cuts+=restarted.cuts;
    }
    for (std::size_t i=particles;i>0;--i) {
      const auto reordered=Replay(model,result.seed,i-1,false);
      check(reordered);
      differences+=reordered.bytes!=first[i-1].bytes;
    }
    const auto tag="F"+std::to_string(id);
    Bound(result,tag+"_path_invariants",errors,0,"count");
    Bound(result,tag+"_byte_differences",differences,0,"count");
    Bound(result,tag+"_events",events,particles,"count",">=");
    Bound(result,tag+"_cuts",cuts,3*events,"count",">=");
    Bound(result,tag+"_interface_or_reflection_departures",edges,1,"count",">=");
  }
  Publish(result,"FWE16-replay.csv",evidence);
  return result;
}

Descriptor Register(const char* id,const char* name,const char* description,
                    SeedCapability seed,TestCallback callback) {
  Descriptor descriptor;
  descriptor.id=id;
  descriptor.name=name;
  descriptor.group="FWE";
  descriptor.description=description;
  descriptor.initialization=InitializationLevel::None;
  descriptor.supportedBuildModes="standalone C++11 and linked AMPS MPI callbacks";
  descriptor.runtime=RuntimeClass::Routine;
  descriptor.seedPolicy=seed==SeedCapability::Context?
      "TestSeed schema1; fixed default 20606 and keyed independent paths":"deterministic controls and fixed witness keys";
  descriptor.seedCapability=seed;
  descriptor.repeatSupported=true;
  descriptor.stateIsolation="private connected-bin particle and wave state with rank-local evidence";
  descriptor.tags={"finite-wave-energy","controlled-verification","sharp-bin-interface"};
  descriptor.callback=std::move(callback);
  return descriptor;
}
} // namespace

std::vector<Descriptor> FiniteWaveA3Descriptors() {
  return {
    Register("FWE11","Finite-wave sharp-interface hit probability","Compare transmitted hit probabilities on both pitch signs with independent stopped scale, fixed-wave RC identity, and A3 kernel samples.",SeedCapability::Context,[]{return Convergence(false);}),
    Register("FWE12","Finite-wave sharp-interface exit time","Verify plasma-time rate normalization and signed exit-time convergence on transmitted and reflecting fixtures.",SeedCapability::Context,[]{return Convergence(true);}),
    Register("FWE13","Finite-wave sharp-interface incorrect controls","Reject arithmetic, priority-bin, W-free, sticky, and wrong-debit operators by their independent gates.",SeedCapability::Deterministic,Controls),
    Register("FWE14","Finite-wave sharp-interface per-bin transfer identities","Verify signed encoded particle and magnetic transfer, unequal edge moments, and RC's pinned per-bin partition.",SeedCapability::Context,Partition),
    Register("FWE15","Finite-wave disconnected support and typed failures","Exercise finite-band gaps, reflecting empty bands, depletion, and atomic failures across encoded edges.",SeedCapability::Context,Boundaries),
    Register("FWE16","Finite-wave sharp-interface clock replay","Compare full connected-bin event tapes across replay, restart cuts, and keyed path order.",SeedCapability::Context,ClockReplay)
  };
}
} }
