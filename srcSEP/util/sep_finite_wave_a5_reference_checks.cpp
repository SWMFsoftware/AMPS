#include "sep_finite_wave_a5_reference_checks.h"
#include "sep_finite_wave_a5_fwe24_fixture.h"
#include "sep_finite_wave_a5_reference.h"

#include "sep_finite_wave_a5_fwe24_digest.h"
#include "src/general/input/amps_input_digest.h"

#include <map>
#include <sstream>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>

namespace R = SEP::Validation::FiniteWaveEnergy::A5Reference;

namespace {

using namespace SEP::Validation::FiniteWaveEnergy::A5Fixture;

void Check(bool condition, const char* name) {
  if (!condition) throw std::runtime_error(name);
}

void Near(Real actual, Real expected, Real tolerance, const char* name) {
  if (std::abs(actual - expected) <= tolerance) return;
  std::cerr << name << " actual=" << actual << " expected=" << expected << " tolerance=" << tolerance << '\n';
  throw std::runtime_error(name);
}

// Every qualification coordinate has an independently derived value and an
// absolute allowance in its own units. Runtime verifies the exact serialized
// table and each independently generated parent before reading scientific data.
struct FrozenChecks {
  struct Entry { Real value, allowance; };
  std::map<std::string, Entry> entries;
  std::map<std::string, std::ofstream> outputs;
  std::vector<std::string> paths;
  const Entry& Get(const std::string& key) const {
    auto i=entries.find(key);
    if (i==entries.end()) throw std::ios_base::failure("missing FWE24 coordinate: "+key);
    return i->second;
  }
  void Open(const std::string& label, const std::string& directory) {
    const std::string path=directory+"/FWE24-"+label+".csv";
    auto& stream=outputs[label];
    stream.exceptions(std::ios::badbit | std::ios::failbit);
    stream.open(path);
    stream << std::scientific << std::setprecision(std::numeric_limits<Real>::max_digits10)
           << "delta,quantity,value,reference,difference,allowance,units,criterion\n";
    paths.push_back(path);
  }
  void Row(const std::string& label, Real delta, const std::string& key,
           Real value, Real reference, Real allowance, const char* units,
           const char* criterion) {
    outputs.at(label) << delta << ',' << key << ',' << value << ',' << reference
        << ',' << value-reference << ',' << allowance << ',' << units << ',' << criterion << '\n';
  }
  void Compare(const std::string& label, Real delta, const std::string& key, Real x, const char* units) {
    const auto& v=Get(key);
    Row(label,delta,key,x,v.value,v.allowance,units,"absolute");
    Near(x,v.value,v.allowance,key.c_str());
  }
};

std::string ReadArtifact(const std::string& path) {
  std::ifstream in(path,std::ios::binary);
  if (!in.is_open()) throw std::ios_base::failure("missing FWE24 input: "+path);
  std::ostringstream bytes;
  bytes << in.rdbuf();
  if (in.bad() || !bytes) throw std::ios_base::failure("unreadable FWE24 input: "+path);
  return bytes.str();
}

void LoadFrozen(const std::string& root,FrozenChecks& frozen) {
  const std::string limits=ReadArtifact(root+"/validation/physics/a5_reference/FWE24.limits");
  if (AMPS::InputDigest::Sha256Hex(limits)!=R::FWE24LimitsSha256)
    throw std::ios_base::failure("stale FWE24.limits");
  std::istringstream all(limits);
  std::string line;
  while (std::getline(all,line)) {
    std::istringstream row(line);
    std::string kind,key,hash,extra;
    if (!(row>>kind>>key)) throw std::ios_base::failure("invalid FWE24 manifest");
    if (kind=="sha256") {
      if (!(row>>hash) || (row>>extra) || AMPS::InputDigest::Sha256Hex(ReadArtifact(root+"/"+key))!=hash)
        throw std::ios_base::failure("stale FWE24 reference parent: "+key);
    } else {
      FrozenChecks::Entry e;
      if (kind!="value" || !(row>>e.value>>e.allowance) || (row>>extra) ||
          !std::isfinite(e.value) || !(e.allowance>=0) || !std::isfinite(e.allowance) ||
          !frozen.entries.emplace(key,e).second)
        throw std::ios_base::failure("invalid FWE24 numeric coordinate: "+key);
    }
  }
}

void StoppedOrbit(const char* output, FrozenChecks* frozen=nullptr) {
  const Real a0 = Pi * Mu0 * Q * Q / (V * 7 * KPlus);
  const Real wave = 1e6L * Plus.gamma * VA * Plus.waveMomentum / 8;
  const Real p = std::log(1.25L) / std::log(15.0L / 7);
  // Section 5.1's Green quadrature is independent of the FV mesh.
  const Real Exit = frozen ? frozen->Get("r1.green_s").value : 1104.282919482516L;
  Real previous = 0;
  for (unsigned faces : {8, 16, 32, 64, 128, 256, 512}) {
    R::State pitch(faces + 1);
    for (unsigned i = 0; i <= faces; ++i) pitch[i] = 0.25L + Real(i) / (2 * faces);
    const auto mesh = R::MakeOrbitMesh(Plus, C, pitch, std::vector<std::size_t>(faces, 0),
                                      {a0}, true, true);
    const Real hit = R::HitProbability(mesh, wave, faces / 2);
    const Real mean = R::MeanExitTime(mesh, wave, faces / 2);
    Near(hit, p, p * 1e-13L, "exact resistance hit probability");
    if (frozen) {
      const auto facesString=std::to_string(faces);
      const auto name="R1-"+facesString;
      const Real delta=1/(2*Real(faces));
      frozen->Compare(name,delta,"r1.hit",hit,"1");
      frozen->Compare(name,delta,"r1.exit."+facesString,mean,"s");
      frozen->Row(name,delta,"continuum_exit",mean,Exit,0,"s","spatial_error");
    }
    if (output) {
      std::ofstream csv(std::string(output) + "/r1-" + std::to_string(faces) + ".csv");
      csv << std::scientific << std::setprecision(std::numeric_limits<Real>::max_digits10);
      csv << "delta,quantity,cpp,reference,difference\n";
      csv << 1 / (2 * Real(faces)) << ",hit_probability," << hit << ',' << p << ',' << hit - p << '\n';
      csv << 1 / (2 * Real(faces)) << ",mean_exit_s," << mean << ',' << Exit << ',' << mean - Exit << '\n';
      csv.close();
      Check(bool(csv), "failed to write R1 mesh CSV");
    }
    if (faces < 16 || faces > 256) continue;
    const Real error = std::abs(Exit - mean);
    if (previous > 0) {
      const Real order = std::log2(previous / error);
      Check(order >= 1.985L && order <= 2.005L, "exit-time order");
    }
    previous = error;
    std::cout << "R1 faces=" << faces << " exit_error_s=" << error << '\n';
  }
  // Three keyed nonuniform chains with exactly pinned endpoints and start.
  std::mt19937_64 random(20261129);
  std::uniform_real_distribution<Real> unit(0, 1);
  for (std::size_t faces : {8U, 24U, 64U}) {
    R::State pitch(faces + 1);
    pitch[0] = 0.25L;
    pitch[faces / 2] = 0.5L;
    pitch[faces] = 0.75L;
    for (std::size_t i = 1; i < faces / 2; ++i) {
      pitch[i] = 0.25L + 0.25L * unit(random);
      pitch[faces / 2 + i] = 0.5L + 0.25L * unit(random);
    }
    std::sort(pitch.begin(), pitch.end());
    const auto mesh = R::MakeOrbitMesh(Plus, C, pitch, std::vector<std::size_t>(faces, 0),
                                      {a0}, true, true);
    Near(R::HitProbability(mesh, wave, faces / 2), p, p * 1e-13L, "nonuniform hit probability");
  }
  if (frozen) {
    for (unsigned trial=0; trial<3; ++trial) {
      R::State pitch;
      for (unsigned i=0; i<19; ++i)
        pitch.push_back(frozen->Get("r1.random."+std::to_string(trial)+"."+std::to_string(i)).value);
      const auto mesh=R::MakeOrbitMesh(Plus,C,pitch,std::vector<std::size_t>(pitch.size()-1,0),
                                       {a0},true,true);
      const auto value=R::HitProbability(mesh,wave,8);
      frozen->Compare("invariants",0,"r1.hit",value,"1");
    }
  }
  Check(previous <= 4.23e-4L, "exit-time error at finest mesh");
  Near(R::PitchConductance(-0.75L, -0.5L, a0), R::PitchConductance(0.5L, 0.75L, a0),
       1e-16L * a0, "negative pitch resistance");
}

void Equilibrium(FrozenChecks* frozen=nullptr) {
  const Real a0 = Pi * Mu0 * Q * Q / (V * KPlus);
  const R::State pitch{0.25L, 0.3125L, 0.5L, 0.625L, 0.75L};
  const auto mesh = R::MakeOrbitMesh(Plus, C, pitch, {0, 0, 1, 1}, {a0 / 6.4L, a0 / 0.6L},
                                    false, false);
  R::State n(mesh.nodes.size() + 2, 1e-9L);
  // Integrate the affine J analytically, independent of the midpoint
  // discrete measure. The density n/J must be stationary across the jump.
  const auto integratedJ = [](Real lo, Real hi) {
    return std::pow(Plus.gamma / C, 2) * Plus.waveMomentum *
        (Plus.waveEnergyJ * (hi - lo) + VA * Plus.waveMomentum * (hi * hi - lo * lo) / 2);
  };
  for (std::size_t i = 0; i < mesh.nodes.size(); ++i) {
    const Real lo = i == 0 ? pitch[i] : (pitch[i - 1] + pitch[i]) / 2;
    const Real hi = i + 1 == pitch.size() ? pitch[i] : (pitch[i] + pitch[i + 1]) / 2;
    n[i] = frozen ? frozen->Get("r1.measure."+std::to_string(i)).value : integratedJ(lo, hi);
  }
  const auto rhs = R::Derivative(mesh, n, Weight);
  Real outflow = 0;
  for (const auto& f : mesh.faces) outflow = std::max(outflow, n[5 + f.bin] * f.conductancePerJ);
  for (std::size_t i = 0; i < mesh.nodes.size(); ++i)
    if (frozen) frozen->Row("invariants",0,"I5.node."+std::to_string(i),rhs[i],0,
               16*std::numeric_limits<double>::epsilon()*outflow,"phase_measure/s","absolute");
  for (std::size_t i = 0; i < mesh.nodes.size(); ++i)
    Near(rhs[i], 0, 16 * std::numeric_limits<double>::epsilon() * outflow, "two-bin equilibrium");
}

void DirectedTransferIntegration() {
  // A directed transition of constant hazard lambda moves probability from
  // L to an absorbing R. Each move gains represented particle energy e,
  // so its magnetic payment is -e/2. This admits an exact trajectory
  // n_R(t) = 1-exp(-lambda*t), W(t) = W0-e*n_R(t)/2. It exercises a
  // nonsymmetric generator and the independent absolute units for n and W.
  constexpr Real lambda = 0.25L, duration = 8, energyJ = 1.25e-9L, W0 = 1e-9L;
  const R::ErrorControl tolerances{1e-13L, 1e-16L, 1e-25L, 1};
  const auto result = R::IntegrateRates({1, 0, W0}, 2, duration, tolerances,
      [&](const R::State& n, R::State& derivative) {
        const Real flux = lambda * n[0];
        derivative[0] = -flux;
        derivative[1] = flux;
        derivative[2] = -(energyJ / 2) * flux;
      });
  const Real absorbed = -std::expm1(-lambda * duration);
  Near(result[0], 1-absorbed, 1e-13L, "directed transfer survival");
  Near(result[1], absorbed, 1e-13L, "directed transfer absorption");
  Near(result[2], W0-energyJ*absorbed/2, W0*1e-13L, "directed transfer magnetic work");
}

// Independent time-dependent orbit reference for the W1 and E1 preparations
// (§§5.2–5.3). An absorbed fraction stays in the end node, keeps its energy,
// and never contributes outgoing flux. Each interior face evolves one
// magnetic bin via dW_b/dt = -(w/2) sum_{faces in b} DeltaE F. In E1 the
// change of k-bin at zeta=5/8 therefore assigns different powers to the two
// adjacent faces. In both fixtures the source is at zeta=1/2. These are
// reference-only histories. Production lattice rates enter FWE25 later.
void SharedOrbitHistories(const char* output, const std::vector<unsigned>& meshes = {16, 32}) {
  const Real wStat = 1e6L, a = wStat * Plus.gamma * VA * Plus.waveMomentum / 2;
  const Real base = Pi * Mu0 * Q * Q / (V * KPlus);
  const Real midEnergy = Plus.gamma * (Plus.waveEnergyJ + VA * Plus.waveMomentum / 2);
  const Real jac = Plus.gamma * midEnergy * Plus.waveMomentum / (C * C);
  const Real diffusionPerJ = base / 7 * 1.5L / jac;
  // Times are held fixed as the mesh changes. At zeta=1/2 the original
  // h0=1/32 holding time is h0^2/[2 (a/8) d(1/2)] in plasma seconds.
  const Real hold = 1 / (32 * 32 * 2 * (a / 8) * diffusionPerJ);
  const R::ErrorControl tol{1e-11L, 1e-16L, a * 1e-15L, hold};
  for (bool edge : {false, true}) {
    const char* name = edge ? "e1" : "w1";
    for (unsigned faces : meshes) {
      R::State pitch(faces + 1);
      for (unsigned i = 0; i <= faces; ++i) pitch[i] = 0.25L + Real(i) / (2 * faces);
      std::vector<std::size_t> bins(faces, 0);
      R::State coefficients{base / 7};
      if (edge) {
        coefficients = {base / 6.4L, base / 0.6L};
        for (unsigned i = 3 * faces / 4; i < faces; ++i) bins[i] = 1;
      }
      const auto mesh = R::MakeOrbitMesh(Plus, C, pitch, bins, coefficients, true, true);
      const auto n = pitch.size();
      R::State initial(n + coefficients.size());
      initial[faces / 2] = 1;
      initial[n] = a / 8;
      if (edge) initial[n + 1] = a / 16;
      auto state = initial;
      const auto e0 = R::PopulationMoments(mesh, initial).meanEnergyOffsetJ;
      std::ofstream csv;
      if (output) {
        csv.open(std::string(output) + "/" + name + "-" + std::to_string(faces) + ".csv");
        csv << std::setprecision(std::numeric_limits<Real>::max_digits10)
            << "cut,seconds,stopped,omega0";
        if (edge) csv << ",omega1";
        csv << '\n';
      }
      unsigned previous = 0;
      for (unsigned cut : {5U, 20U, 80U}) {
        state = R::Integrate(mesh, state, (cut - previous) * hold, wStat, tol);
        previous = cut;
        const auto moments = R::PopulationMoments(mesh, state);
        Near(moments.mass, 1, 1e-13L, "shared orbit probability");
        Real waveWork = 0;
        for (std::size_t b = 0; b < coefficients.size(); ++b)
          waveWork += 2 * (state[n + b] - initial[n + b]);
        Near(wStat * (moments.meanEnergyOffsetJ - e0) + waveWork, 0, 1e-13L * a,
             "shared orbit particle and wave energy");
        if (output) {
          csv << cut << ',' << cut * hold << ',' << state.front() + state[faces];
          for (std::size_t b = 0; b < coefficients.size(); ++b) csv << ',' << 32 * state[n+b]/a;
          csv << '\n';
        }
      }
      if (output) {
        csv.close();
        Check(bool(csv), "failed to write shared orbit receipt");
      }
    }
  }
}

void AuditFaces(const R::Mesh& mesh, const std::array<Real, 2>& waves,FrozenChecks* frozen) {
  // Every test activates exactly one face, independently measuring the
  // resulting I1-I3 receipts. A wrong bin, debit sign or factor 2 fails.
  std::mt19937_64 rng(20261129);
  std::uniform_real_distribution<Real> unit(0, 1);
  const Real eps = 16 * std::numeric_limits<double>::epsilon();
  Real maxEnergy=0,maxMomentum=0;
  for (unsigned k = 0; k < 4096; ++k) {
    const auto& f = mesh.faces[rng() % mesh.faces.size()];
    const auto& left = mesh.nodes[f.left];
    const auto& right = mesh.nodes[f.right];
    const Real u = mesh.waveSpeeds[f.bin];
    const R::Mesh one{{left, right}, {{0, 1, f.bin, f.conductancePerJ, f.deltaEnergyJ}}, mesh.waveSpeeds};
    const auto rhs = R::Derivative(one, {unit(rng), unit(rng), waves[0], waves[1]}, Weight);
    Near(rhs[0] + rhs[1], 0, 0, "face population receipt");
    Near(rhs[2 + 1 - f.bin], 0, 0, "untouched wave array");
    const Real waveEnergy = 2 * rhs[2 + f.bin];
    const Real dE = Weight * rhs[1] * (right.energyOffsetJ - left.energyOffsetJ);
    const Real dp = Weight * rhs[1] * (right.parallelMomentum - left.parallelMomentum);
    Near(dE + waveEnergy, 0, eps * std::max(std::abs(dE), std::abs(waveEnergy)), "face total energy");
    Near(dp + waveEnergy / u, 0, eps * std::max(std::abs(dp), std::abs(waveEnergy / u)),
         "face canonical momentum");
    if (waveEnergy!=0) {
      maxEnergy=std::max(maxEnergy,std::abs((dE+waveEnergy)/waveEnergy));
      maxMomentum=std::max(maxMomentum,std::abs((dp+waveEnergy/u)/(waveEnergy/u)));
    }
  }
  if (frozen) {
    frozen->Row("invariants",0,"independent_faces",4096,4096,0,"probes","exact");
    frozen->Row("invariants",0,"I2.max_operand_scaled",maxEnergy,0,eps,"1","upper");
    frozen->Row("invariants",0,"I3.max_operand_scaled",maxMomentum,0,eps,"1","upper");
  }
}

std::array<Real, 2> InitialRates(const R::Mesh& mesh, const R::State& n) {
  const auto rhs = R::Derivative(mesh, n, 0);
  const auto moments = R::PopulationMoments(mesh, n);
  std::array<Real, 2> rates{{0, 0}};
  for (std::size_t i = 0; i < mesh.nodes.size(); ++i) {
    const Real de = mesh.nodes[i].energyOffsetJ - moments.meanEnergyOffsetJ;
    rates[0] += de * rhs[i];
    rates[1] += de * de * rhs[i];
  }
  return rates;
}

std::array<Real, 2> BoundaryMass(const R::TensorMesh& tensor, const R::State& state) {
  Real edge = 0, outside = 0;
  for (std::size_t i = 0; i < tensor.support.size(); ++i) {
    const std::size_t a = i / tensor.side, b = i % tensor.side;
    if (a == 0 || b == 0 || a + 1 == tensor.side || b + 1 == tensor.side) edge += state[i];
    if (tensor.support[i] != 3) outside += state[i];
  }
  return {{edge, outside}};
}

void AuditColumns(const R::TensorMesh& tensor, const std::array<Real, 2>& w, FrozenChecks* frozen=nullptr,const std::string& branch="combined") {
  const auto& mesh = tensor.mesh;
  const auto n = mesh.nodes.size();
  const auto color = [&](std::size_t i) { return (i / tensor.side + 2 * (i % tensor.side)) % 5; };
  // In a nearest-neighbour tensor stencil, a row and its four neighbours
  // have five distinct colors. Therefore a color probe isolates each
  // possible coefficient in that row without issuing N dense derivatives.
  std::array<R::State, 5> columns;
  R::State basis(n + 2);
  basis[n] = w[0];
  basis[n + 1] = w[1];
  for (std::size_t c = 0; c < columns.size(); ++c) {
    for (std::size_t i = 0; i < n; ++i) basis[i] = color(i) == c ? 1 : 0;
    columns[c] = R::Derivative(mesh, basis, 0);
  }

  std::vector<std::array<bool, 5>> used(n);
  R::State sums(n);
  Real scale = 0;
  for (std::size_t i = 0; i < n; ++i) {
    used[i][color(i)] = true;
    sums[i] = columns[color(i)][i];
    Check(sums[i] <= 0, "negative generator diagonal");
    scale = std::max(scale, -sums[i]);
  }
  for (const auto& face : mesh.faces) {
    for (const auto i : {face.left, face.right}) {
      const auto j = i == face.left ? face.right : face.left;
      const auto c = color(i);
      Check(!used[j][c], "overlapping generator column probe");
      used[j][c] = true;
      const Real coefficient = columns[c][j];
      Check(coefficient >= 0, "generator off-diagonal sign");
      sums[i] += coefficient;
    }
  }
  for (std::size_t i = 0; i < n; ++i) {
    Near(sums[i], 0, 16 * std::numeric_limits<double>::epsilon() * scale, "generator column mass");
    for (std::size_t c = 0; c < columns.size(); ++c)
      if (!used[i][c]) Near(columns[c][i], 0, 0, "generator coefficient outside stencil");
  }
  if (frozen) {
    Real ratio=0;
    for (auto value : sums) ratio=std::max(ratio,std::abs(value)/scale);
    frozen->Row("F2-"+std::to_string(tensor.side),.48L/(tensor.side-1),
                "absolute_column_sum."+branch,ratio,0,16*std::numeric_limits<double>::epsilon(),"1","upper");
  }
  std::cout << "F2 side=" << tensor.side << " generator_columns_audited=" << n << '\n';
}

void ChartChecks(const char* output,FrozenChecks* frozen=nullptr) {
  const auto setup = PrepareChart();
  const auto& chart = setup.chart;
  const auto& w = setup.w;
  const Real t = setup.t;
  if (frozen) {
    // Review serializes deck inputs as binary64 decimals. Decode the text
    // through binary64 before promoting; an extended parser alone retains
    // decimal digits which were never part of the physical input.
    for (const auto& in : std::map<std::string,Real>{
          {"mass",M},{"charge",Q},{"field",B},{"va",VA},{"mu0",Mu0},{"volume",V},
          {"c",C},{"weight",Weight},{"p_parallel",Parallel},{"p_perp",Perpendicular},
          {"klo",chart.kLow},{"khi",chart.kHigh},{"wplus",w[0]},{"wminus",w[1]},{"time",t}}) {
      if (in.second!=Real(double(frozen->Get("si."+in.first).value)))
        throw std::ios_base::failure("mismatched FWE24 physical input: "+in.first);
    }
  }
  constexpr Real Sig = 0.02L;
  const auto quadrature = R::GaussianMomentRates(chart, Sig, w, 0.30L, 800);
  Near(quadrature[0], -8.7250134668e-20L, 1e-28L, "published planning mean-energy rate");
  Near(quadrature[1], 1.0157736908e-32L, 1e-41L, "published planning energy-variance rate");

  std::array<Real, 2> target=quadrature;
  if (frozen) {
    for (std::size_t j=0;j<2;++j) {
      const auto key="f2.rate."+std::to_string(j);
      frozen->Compare("invariants",0,key,quadrature[j],j==0?"J/s":"J^2/s");
      target[j]=frozen->Get(key).value;
    }
  }
  std::array<Real, 2> previous{{0, 0}};
  R::State baseT, base2T;
  const R::ErrorControl rk{1e-11L, 1e-19L, 1e-22L, 0.2L};
  for (const std::size_t radius : {40, 80, 160}) {
    const Real step = 0.24L / radius;
    const auto tensor = R::MakeChartMesh(chart, step, radius);
    const auto& mesh = tensor.mesh;
    const auto initial = R::InitialGaussian(tensor, step, Sig, w);
    const auto n = mesh.nodes.size();
    const Real direct = R::DirectPhaseMeasure(E0, C, VA, tensor.energyStepJ[0], tensor.energyStepJ[1]);
    Near(mesh.nodes[n / 2].measure, direct, direct * 1e-12L, "direct d^3 p");
    if (radius == 40) AuditFaces(mesh, w,frozen);
    const auto rates = InitialRates(mesh, initial);
    for (std::size_t j = 0; j < 2; ++j) {
      const Real error = std::abs((rates[j] - target[j]) / target[j]);
      if (frozen) {
        // The finest spatial error and the upper allowed order p=2.02
        // jointly imply this coarser limit. Evaluate it before integration
        // so an incorrect instantaneous diffusion scale is localized here.
        const Real maxRelative=(j==0?7.4e-6L:3.6e-6L)*std::pow(160.0L/radius,2.02L);
        frozen->Row("F2-"+std::to_string(tensor.side),step,"initial_rate."+std::to_string(j),
                    rates[j],target[j],maxRelative*std::abs(target[j]),j==0?"J/s":"J^2/s","absolute");
        Check(error<=maxRelative,"independent initial moment rate");
      }
      if (previous[j] > 0) {
        const Real order = std::log2(previous[j] / error);
        Check(order >= 1.98L && order <= 2.02L, "initial moment rate order");
      }
      previous[j] = error;
    }
    std::cout << "F2 side=" << tensor.side << " initial_rate_relative_errors="
              << previous[0] << ',' << previous[1] << '\n';

    if (frozen) {
      // Holding n fixed gives dW_b/dt = W_b A_b(n); varying another
      // branch cannot change its instantaneous magnetic work. Multiplying
      // its energy by an exact binary factor preserves the arithmetic path.
      const auto rhs=R::Derivative(mesh,initial,Weight);
      for (std::size_t b=0;b<2;++b) {
        auto scaled=initial;
        scaled[n+b]*=2;
        const auto rs=R::Derivative(mesh,scaled,Weight);
        Check(std::isfinite(rhs[n+b]/w[b]) && rhs[n+b]!=0,"bounded exercised energy factor");
        Near(rs[n+b],2*rhs[n+b],0,"own branch energy factor");
        Near(rs[n+1-b],rhs[n+1-b],0,"other branch energy factor");
      }
      frozen->Row("F2-"+std::to_string(tensor.side),step,"phase_volume",mesh.nodes[n/2].measure,
                  direct,direct*1e-12L,"(kg m/s)^3","absolute");
    }
    AuditColumns(tensor,w,frozen);
    if (frozen) {
      AuditColumns(tensor,{{w[0],0}},frozen,"plus");
      AuditColumns(tensor,{{0,w[1]}},frozen,"minus");
    }
    if (radius != 160) {
      // Uniformization provides an independent nonnegative trajectory for
      // fixed W. The weighted L1 comparison covers every chart node.
      const auto positive = R::Uniformize(mesh, initial, t, 1e-17L);
      const auto fixedRk = R::Integrate(mesh, initial, t, 0, rk);
      Real error = 0;
      for (std::size_t i = 0; i < n; ++i) {
        Check(positive[i] >= 0, "uniformization nonnegative");
        error += std::abs(positive[i] - fixedRk[i]);
      }
      // Development roundoff envelope for the population L1 comparison.
      // A5.9 derives the formal allowance from independent refinement.
      if (frozen) frozen->Compare("F2-"+std::to_string(tensor.side),step,
                     "f2."+std::to_string(tensor.side)+".fixed_L1",error,"1");
      else Check(error <= 64 * std::numeric_limits<double>::epsilon(), "uniformization vs RK");
      std::cout << "F2 side=" << tensor.side << " uniformization_RK_L1=" << error << '\n';
    }
    const auto atT = R::Integrate(mesh, initial, t, Weight, rk);
    const auto at2T = R::Integrate(mesh, atT, t, Weight, rk);
    const auto wall = BoundaryMass(tensor, atT), wall2 = BoundaryMass(tensor, at2T);
    const auto initialMoment = R::PopulationMoments(mesh, initial);
    const auto moment = R::PopulationMoments(mesh, at2T);
    Near(moment.mass, 1, 1e-13L, "trajectory population");
    Check(wall[0] <= 1e-10L && wall[1] <= 1e-9L, "chart walls at T");
    Check(wall2[0] <= 2e-7L && wall2[1] <= 1e-6L, "chart walls at 2T");
    const Real dE = Weight * (moment.meanEnergyOffsetJ - initialMoment.meanEnergyOffsetJ);
    Near(dE + 2 * (at2T[n] - w[0] + at2T[n + 1] - w[1]), 0, 1e-13L * w[0],
         "trajectory total energy");
    std::cout << "F2 side=" << tensor.side << " 2T_wave_ratios=" << at2T[n] / w[0] << ',' << at2T[n + 1] / w[1]
              << " 2T_delta_energy_variance_J2=" << moment.varianceEnergyJ2 - initialMoment.varianceEnergyJ2
              << " edge_mass=" << wall2[0] << " outside_mass=" << wall2[1]
              << " min_population=" << *std::min_element(at2T.begin(), at2T.begin() + n) << '\n';
    if (frozen) {
      const auto side=std::to_string(tensor.side);
      const std::string label="F2-"+side;
      for (unsigned cut=0;cut<2;++cut) {
        const auto& y=cut==0?atT:at2T;
        const auto& mass=cut==0?wall:wall2;
        const auto prefix="f2."+side+"."+(cut==0?"T.":"2T.");
        frozen->Compare(label,step,prefix+"plus_ratio",y[n]/w[0],"1");
        frozen->Compare(label,step,prefix+"minus_ratio",y[n+1]/w[1],"1");
        frozen->Compare(label,step,prefix+"delta_var_j2",
                        R::PopulationMoments(mesh,y).varianceEnergyJ2-initialMoment.varianceEnergyJ2,"J^2");
        frozen->Row(label,step,prefix+"outside_support",mass[1],0,cut==0?1e-9L:1e-6L,"1","upper");
        frozen->Row(label,step,prefix+"edge",mass[0],0,cut==0?1e-10L:2e-7L,"1","upper");
        frozen->Row(label,step,prefix+"min_population",*std::min_element(y.begin(),y.begin()+n),
                    0,0,"1","diagnostic_at_cut");
      }
    }
    if (output) {
      // Save unrounded C++ outputs with mesh and unit metadata for the
      // independently integrated Python chart. The comparison adds
      // reference values and differences to a separate receipt.
      std::ofstream csv(std::string(output) + "/f2-" + std::to_string(tensor.side) + ".csv");
      csv << std::scientific << std::setprecision(std::numeric_limits<Real>::max_digits10);
      csv << "delta,time,plus_ratio,minus_ratio,delta_var_j2,edge_mass,outside_mass\n";
      csv << step << ",T," << atT[n] / w[0] << ',' << atT[n + 1] / w[1] << ','
          << R::PopulationMoments(mesh, atT).varianceEnergyJ2 - initialMoment.varianceEnergyJ2
          << ',' << wall[0] << ',' << wall[1] << '\n';
      csv << step << ",2T," << at2T[n] / w[0] << ',' << at2T[n + 1] / w[1] << ','
          << moment.varianceEnergyJ2 - initialMoment.varianceEnergyJ2
          << ',' << wall2[0] << ',' << wall2[1] << '\n';
      csv.close();
      Check(bool(csv), "failed to write F2 mesh CSV");
    }
    if (radius == 40) {
      baseT = {atT[n], atT[n + 1]};
      base2T = {at2T[n], at2T[n + 1]};
      auto empty = initial;
      empty[n + 1] = 0;
      Check(R::Integrate(mesh, empty, 2 * t, Weight, rk).back() == 0, "zero-power bin invariant");
      if (frozen) {
        empty=initial;
        empty[n]=0;
        Near(R::Integrate(mesh,empty,2*t,Weight,rk)[n],0,0,"zero-power plus bin invariant");
      }
      auto half = rk;
      half.maximumStepS /= 2;
      const auto tighter = R::Integrate(mesh, initial, 2 * t, Weight, half);
      for (std::size_t b = 0; b < 2; ++b)
        Near(tighter[n + b], at2T[n + b], 1e-11L * w[b], "RK step cap convergence");
    }
  }
  Check(previous[0] <= 7.4e-6L && previous[1] <= 3.6e-6L, "finest moment quadrature error");
  for (const bool inward : {true, false}) {
    constexpr Real step = 0.006L;
    const auto tensor = R::MakeChartMesh(chart, step, inward ? 40 : 50, inward);
    const auto n = tensor.mesh.nodes.size();
    const auto initial = R::InitialGaussian(tensor, step, Sig, w);
    const auto atT = R::Integrate(tensor.mesh, initial, t, Weight, rk);
    const auto at2T = R::Integrate(tensor.mesh, atT, t, Weight, rk);
    for (std::size_t b = 0; b < 2; ++b) {
      Near(atT[n + b], baseT[b], w[b] * 1e-7L, "boundary perturbation at T");
      Near(at2T[n + b], base2T[b], w[b] * 1e-7L, "boundary perturbation at 2T");
      if (frozen) {
        const auto key=std::string(inward?"support_inward":"domain_enlarged")+".bin"+std::to_string(b);
        frozen->Row("invariants",step,key+".T",atT[n+b]/w[b],baseT[b]/w[b],1e-7L,"1","absolute");
        frozen->Row("invariants",step,key+".2T",at2T[n+b]/w[b],base2T[b]/w[b],1e-7L,"1","absolute");
      }
    }
  }
}

} // namespace


namespace SEP { namespace Validation { namespace FiniteWaveEnergy { namespace A5Reference {
std::vector<std::string> RunFrozenReference(const std::string& srcSepRoot,
                                       const std::string& artifactDirectory,bool development) {
  FrozenChecks frozen;
  LoadFrozen(srcSepRoot,frozen);
  frozen.Open("invariants",artifactDirectory);
  for (unsigned faces : {8,16,32,64,128,256,512})
    frozen.Open("R1-"+std::to_string(faces),artifactDirectory);
  for (unsigned side : {81,161,321}) frozen.Open("F2-"+std::to_string(side),artifactDirectory);
  const char* diagnostics=development?artifactDirectory.c_str():nullptr;
  StoppedOrbit(diagnostics,&frozen);
  Equilibrium(&frozen);
  DirectedTransferIntegration();
  if (development) SharedOrbitHistories(diagnostics);
  ChartChecks(diagnostics,&frozen);
  for (auto& item : frozen.outputs) item.second.close();
  return frozen.paths;
}
std::vector<std::string> RunFWE24Checks(const std::string& srcSepRoot,
                                       const std::string& artifactDirectory) {
  return RunFrozenReference(srcSepRoot,artifactDirectory,false);
}
void RunCombinedFWE24(const std::string& srcSepRoot,const std::string& directory) {
  RunFrozenReference(srcSepRoot,directory,true);
}
void RunDevelopmentReference(const char* directory) {
  StoppedOrbit(directory);
  Equilibrium();
  DirectedTransferIntegration();
  SharedOrbitHistories(directory);
  ChartChecks(directory);
}
void RunDevelopmentOrbit(unsigned faces, const char* directory) {
  SharedOrbitHistories(directory, {faces});
}
}}}}
