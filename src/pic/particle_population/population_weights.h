#pragma once
#include "population_types.h"
namespace PIC::ParticlePopulation {
struct WeightResult {
  std::vector<double> weights;
  std::string error;
  int rank=0;
  long double objective=0,residual=0,condition=0;
  long double maxRatio=0;
  std::array<long double,5> scales{},pivots{};
  std::array<int,5> permutation{};
  explicit operator bool() const {return error.empty();}
};
// First p records survive, others are removed. p=5 is also the unique
// accurate solve. ratioLimit is the actual allowed reciprocal weight ratio,
// already multiplied by m/p where applicable. Zero disables ratio checking.
WeightResult SolveWeights(const Work& group,int p,double ratioLimit=0,double base=1);
// Validate the stored correction round trip and the original moment rows.
// Empty string denotes success. No input or proposed output is mutated.
std::string CheckTuple(const Work& before,const Work& after,double base=1);
}
