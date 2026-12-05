#ifndef SEP_FINITE_WAVE_A5_G4_SCORE_H
#define SEP_FINITE_WAVE_A5_G4_SCORE_H

#include <array>
#include <cstdint>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace SEP { namespace Validation { namespace FiniteWaveEnergy { namespace A5G4 {

// One independent path through the final material cut. Both branches return
// absolute magnetic energy [J]. An overflow path still counts in every
// denominator even though its truncated energy Y_b = 0 for both branches.
struct Sample {
  unsigned events, plusEvents;
  double plusJ, minusJ;
};

struct Verdict {
  unsigned passedClasses = 0, passedMoments = 0, totalClasses = 0, totalMoments = 0;
  double maxClassZ = 0, maxMomentZ = 0;
  std::array<unsigned,4> failedClasses{{0,0,0,0}}; // G4/K2,K4 then G4-2/K2,K4.
  std::vector<std::string> artifacts;
};

class Score {
 public:
  explicit Score(const std::string& srcSepRoot);
  void Add(bool pair, unsigned cuts, unsigned replica, const Sample& sample);
  Verdict Write(const std::string& artifactDir) const;
  // Same estimator invoked by both the live paths and the deterministic
  // eight-path check. A retained count of zero has a defined truncated mean.
  static long double TruncatedMean(long double retainedSum, unsigned total, unsigned retained);
  static void CheckDenominator();

 private:
  struct Class {
    std::string id;
    unsigned low = 0, high = 0, observed = 0;
    long double probability = 0;
  };
  struct Moment {
    long double expected = 0, expectedSquare = 0, standardError = 0, sum = 0;
  };
  struct Case {
    unsigned depth = 0, replicas = 0, retained = 0;
    std::vector<Class> classes;
    std::map<std::pair<unsigned,unsigned>,unsigned> membership;
    std::vector<long double> marginalProbability;
    std::vector<unsigned> marginalCounts;
    std::array<Moment,2> moments;
  };
  static void Accumulate(Case& target, const Sample& sample);
  std::array<Case,4> cases_;
};
}}}}
#endif
