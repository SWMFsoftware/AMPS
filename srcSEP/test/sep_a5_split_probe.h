#ifndef SRCSEP_TEST_SEP_A5_SPLIT_PROBE_H
#define SRCSEP_TEST_SEP_A5_SPLIT_PROBE_H
#include <string>
#include <vector>

// FWE28 one-cell incidence, collision and donor readbacks. The public scorer
// pins the FWE25/WKB predecessors and the independent integration before use.
struct A5SplitRow {
  std::string scheme;
  int steps;
  long double omega,stopped;
  double maximumDonorFraction;
  unsigned donorCalls;
};
std::vector<A5SplitRow> RunA5SplitProbe(const std::string& deck,const std::string& initial,
                                       const std::string& csv);

#endif
