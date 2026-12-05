#ifndef SRCSEP_UTIL_FINITE_WAVE_A5_CSV_DIGEST_H
#define SRCSEP_UTIL_FINITE_WAVE_A5_CSV_DIGEST_H
#include "src/general/input/amps_input_digest.h"
#include <fstream>
#include <iterator>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

namespace SEP { namespace Testing {
// MPI rank and campaign paths are deliberately absent from this digest.
// The same independently qualified physics should reproduce the exact
// scientific rows on every replicated invocation, including a non-root rank.
inline std::string ScientificCsvDigest(const std::vector<std::string>& paths,
                                       const std::set<std::string>& expected,
                                       const std::string& root = "") {
  std::map<std::string,std::string> fingerprints;
  for (const auto& path : paths) {
    std::ifstream file(path, std::ios::binary);
    const std::string contents((std::istreambuf_iterator<char>(file)), {});
    if (!root.empty() && path.compare(0,root.size()+1,root+"/")!=0)
      throw std::ios_base::failure("scientific CSV outside the rank directory: "+path);
    const std::string name = root.empty() ? path.substr(path.find_last_of('/')+1) : path.substr(root.size()+1);
    if (!file.is_open() || file.bad() || contents.empty() || expected.count(name)==0 ||
        !fingerprints.emplace(name, AMPS::InputDigest::Sha256Hex(contents)).second)
      throw std::ios_base::failure("missing, empty, unexpected or duplicate scientific CSV: "+path);
  }
  if (fingerprints.size()!=expected.size()) throw std::ios_base::failure("incomplete scientific CSV set");
  std::ostringstream canonical;
  for (const auto& row : fingerprints) canonical << row.first << '\t' << row.second << '\n';
  return AMPS::InputDigest::Sha256Hex(canonical.str());
}
} }
#endif
