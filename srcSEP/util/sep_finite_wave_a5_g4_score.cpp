#include "sep_finite_wave_a5_g4_score.h"
#include "sep_finite_wave_a5_g4_digest.h"
#include "src/general/input/amps_input_digest.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <ios>
#include <limits>
#include <set>
#include <sstream>
#include <stdexcept>

namespace SEP { namespace Validation { namespace FiniteWaveEnergy { namespace A5G4 {
namespace {
constexpr unsigned Replicas = 65536;
const char* const Names[] = {"G4-K2","G4-K4","G4-2-K2","G4-2-K4"};

std::string Bytes(const std::string& path) {
  std::ifstream stream(path, std::ios::binary);
  if (!stream) throw std::ios_base::failure("missing FWE27 reference asset: " + path);
  std::ostringstream bytes;
  bytes << stream.rdbuf();
  if (stream.bad() || !bytes) throw std::ios_base::failure("unreadable FWE27 asset: " + path);
  return bytes.str();
}

void Manifest(bool ok) {
  if (!ok) throw std::ios_base::failure("invalid FWE27 frozen class or moment manifest");
}
}

Score::Score(const std::string& root) {
  const auto text = Bytes(root+"/validation/physics/a5_reference/FWE27.limits");
  if (AMPS::InputDigest::Sha256Hex(text) != G4LimitsSha256)
    throw std::ios_base::failure("stale FWE27 scoring limits");
  std::istringstream all(text);
  std::string line;
  while (std::getline(all,line)) {
    std::istringstream row(line);
    std::string type, extra;
    Manifest(bool(row >> type));
    if (type == "sha256") {
      std::string file, expected;
      Manifest(bool(row >> file >> expected));
      if (AMPS::InputDigest::Sha256Hex(Bytes(root+"/"+file)) != expected)
        throw std::ios_base::failure("stale FWE27 reference parent: "+file);
    } else {
      unsigned index;
      Manifest(bool(row >> index) && index < cases_.size());
      Case& c = cases_[index];
      if (type == "case") {
        Manifest(c.depth == 0 && bool(row >> c.depth) && c.depth == (index<2 ? 6U : 4U));
      } else if (type == "marginal") {
        unsigned n;
        long double p;
        Manifest(bool(row >> n >> p) && n == c.marginalProbability.size() &&
                 n <= c.depth+1 && p > 0 && p < 1);
        c.marginalProbability.push_back(p);
        c.marginalCounts.push_back(0);
      } else if (type == "class") {
        unsigned slot;
        Class entry;
        Manifest(bool(row >> slot >> entry.id >> entry.probability >> entry.low >> entry.high) &&
                 slot == c.classes.size() && entry.probability>0 && entry.probability<1 &&
                 entry.low<=entry.high && entry.high<=Replicas);
        c.classes.push_back(entry);
      } else if (type == "map") {
        unsigned n, plus, slot;
        Manifest(bool(row >> n >> plus >> slot) && plus<=n && n<=c.depth &&
                 slot<c.classes.size() && c.membership.emplace(std::make_pair(n,plus),slot).second);
      } else if (type == "moment") {
        unsigned b;
        Manifest(bool(row >> b) && b<2);
        auto& moment=c.moments[b];
        Manifest(moment.standardError==0 && bool(row >> moment.expected >> moment.expectedSquare
                                                >> moment.standardError) && moment.expected>0 &&
                 moment.expectedSquare>moment.expected*moment.expected && moment.standardError>0);
      } else {
        Manifest(false);
      }
    }
    Manifest(!(row >> extra));
  }
  for (unsigned index=0; index<cases_.size(); ++index) {
    const auto& c=cases_[index];
    Manifest(c.depth==(index<2 ? 6U : 4U) && c.classes.size()==(index<2 ? 25U : 16U) &&
             c.classes.back().id=="pooled" && c.membership.size()==(c.depth+1)*(c.depth+2)/2 &&
             c.marginalProbability.size()==c.depth+2 && c.moments[0].standardError>0 &&
             c.moments[1].standardError>0);
  }
  CheckDenominator();
}

long double Score::TruncatedMean(long double retainedSum, unsigned total, unsigned retained) {
  if (total==0 || retained>total || !(retainedSum>=0) || !std::isfinite(retainedSum))
    throw std::invalid_argument("invalid truncated magnetic energy sample");
  // E[Y] = sum_r W_r 1(n_r<=d) / N. The complementary paths contribute
  // exact zero, remain in the denominator, and affect the sampling variance.
  return retainedSum / total;
}

void Score::Accumulate(Case& c, const Sample& sample) {
  ++c.replicas;
  if (sample.events>c.depth) return;
  ++c.retained;
  c.moments[0].sum+=sample.plusJ;
  c.moments[1].sum+=sample.minusJ;
}

void Score::CheckDenominator() {
  Case eight;
  eight.depth=6;
  // A deliberately *nonzero* energy on each of the three overflow paths
  // distinguishes truncating Y from conditioning on the retained paths.
  for (unsigned i=0; i<8; ++i)
    Accumulate(eight,{i<5 ? 0U : 7U,0U,double(i+1),double(2*(i+1))});
  if (eight.replicas!=8 || eight.retained!=5 ||
      TruncatedMean(eight.moments[0].sum,eight.replicas,eight.retained)!=15.0L/8 ||
      TruncatedMean(eight.moments[1].sum,eight.replicas,eight.retained)!=30.0L/8)
    throw std::runtime_error("FWE27 eight-path truncated moment denominator");
}

void Score::Add(bool pair, unsigned cuts, unsigned replica, const Sample& sample) {
  if (cuts!=2 && cuts!=4) throw std::invalid_argument("unexpected FWE27 time partition");
  auto& c=cases_[(pair ? 2:0)+(cuts==4 ? 1:0)];
  if (replica!=c.replicas || replica>=Replicas || sample.plusEvents>sample.events ||
      !(sample.plusJ>=0) || !(sample.minusJ>=0) || !std::isfinite(sample.plusJ) ||
      !std::isfinite(sample.minusJ))
    throw std::invalid_argument("invalid FWE27 replica identity, mark counts or magnetic energy");
  const bool retained=sample.events<=c.depth;
  const auto slot=retained ? c.membership.at({sample.events,sample.plusEvents}) : c.classes.size()-1;
  ++c.classes[slot].observed;
  ++c.marginalCounts[retained ? sample.events : c.depth+1];
  Accumulate(c,sample);
}

Verdict Score::Write(const std::string& output) const {
  Verdict result;
  for (const auto& c:cases_) {
    if (c.replicas!=Replicas)
      throw std::invalid_argument("FWE27 requires all 65536 distinct paths in each of four cases");
  }
  for (unsigned i=0;i<cases_.size();++i) {
    const auto& c=cases_[i];
    const auto path=output+"/FWE27-"+Names[i]+".csv";
    std::ofstream csv;
    csv.exceptions(std::ios::badbit | std::ios::failbit);
    csv.open(path);
    csv << std::setprecision(std::numeric_limits<long double>::max_digits10)
        << "row,id,observed,exact,standard_error,z,observed_count,accepted_count_min,accepted_count_max,verdict,unit\n";
    for (const auto& cls:c.classes) {
      // Different class counts on a shared path are dependent. Each row
      // uses its own exact binomial law; the frozen family bound is their
      // Bonferroni sum. Near failures use frozen inclusive integer edges.
      const long double p=cls.probability;
      const long double observed=static_cast<long double>(cls.observed)/Replicas;
      const long double se=std::sqrt(p*(1-p)/Replicas);
      const long double z=(observed-p)/se;
      const bool pass=cls.low<=cls.observed && cls.observed<=cls.high;
      ++result.totalClasses;
      if (pass) ++result.passedClasses;
      else ++result.failedClasses[i];
      result.maxClassZ=std::max(result.maxClassZ,static_cast<double>(std::abs(z)));
      csv << "class," << cls.id << ',' << observed << ',' << p << ',' << se << ',' << z << ','
          << cls.observed << ',' << cls.low << ',' << cls.high << ',' << (pass?"PASS":"FAIL") << ",1\n";
    }
    for (unsigned b=0;b<2;++b) {
      const auto& m=c.moments[b];
      const auto observed=TruncatedMean(m.sum,c.replicas,c.retained);
      // The tree supplies E[Y²] and E[Y] in J² and J. Its reviewed
      // standard error is sqrt((E[Y²]-E[Y]²)/N); no fitted arm variance.
      const auto z=(observed-m.expected)/m.standardError;
      const bool pass=std::abs(z)<=6;
      ++result.totalMoments;
      if (pass) ++result.passedMoments;
      result.maxMomentZ=std::max(result.maxMomentZ,static_cast<double>(std::abs(z)));
      const char* branch=b==0 ? "plus":"minus";
      csv << "moment," << branch << "-EY," << observed << ',' << m.expected << ',' << m.standardError
          << ',' << z << ",,,," << (pass?"PASS":"FAIL") << ",J\n";
      csv << "conditional," << branch << ',';
      if (c.retained>0) csv << m.sum/c.retained;
      csv << ',' << m.expected/(1-c.marginalProbability.back())
          << ",,," << c.retained << ",,,DIAGNOSTIC,J\n";
    }
    for (unsigned n=0;n<c.marginalProbability.size();++n) {
      // The exact tree stops after depth d. All paths n>d share this last
      // observed marginal, including paths far beyond d+1.
      const std::string key=n<=c.depth ? "n"+std::to_string(n) : "overflow";
      csv << "marginal," << key << ',' << static_cast<long double>(c.marginalCounts[n])/Replicas
          << ',' << c.marginalProbability[n] << ",,," << c.marginalCounts[n] << ",,,DIAGNOSTIC,1\n";
    }
    csv.close();
    result.artifacts.push_back(path);
  }
  return result;
}
}}}}
