#include "fwe26_engine.h"
#include "../util/sep_finite_wave_a5_reference_checks.h"
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
namespace {
std::uint64_t Number(const char* input,std::uint64_t limit) {
  const std::string text(input);
  if(text.empty()||text.find_first_not_of("0123456789")!=std::string::npos)
    throw std::invalid_argument("expected unsigned decimal integer");
  const auto value=std::stoull(text);
  if(value>limit)throw std::invalid_argument("FWE26 operand out of range");
  return value;
}
}
int main(int argc,char** argv) {
  try {
    if(argc==4 && std::string(argv[1])=="--fwe24") {
      SEP::Validation::FiniteWaveEnergy::A5Reference::RunFWE24Checks(argv[2],argv[3]);
      return 0;
    }
    if(argc!=5) throw std::invalid_argument("usage: fwe26 N EFFECTIVE_SEED BEGIN END");
    const auto u=std::numeric_limits<unsigned>::max();
    WriteFwe26Shard(std::cout,Number(argv[1],u),Number(argv[2],UINT64_MAX),
                    Number(argv[3],u),Number(argv[4],u));
    return 0;
  } catch(const std::exception& e) { std::cerr<<e.what()<<'\n';return 2; }
}
