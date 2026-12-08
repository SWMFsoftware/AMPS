#include "fwe30_engine.h"
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
std::uint64_t Number(const char* text, std::uint64_t limit) {
  const std::string value(text);
  if (value.empty() || value.find_first_not_of("0123456789")!=std::string::npos)
    throw std::invalid_argument("expected an unsigned decimal integer");
  const auto n=std::stoull(value);
  if (n>limit) throw std::invalid_argument("FWE30 operand out of range");
  return n;
}
}

int main(int argc,char** argv) {
  try {
    if (argc!=4) throw std::invalid_argument("usage: fwe30 EFFECTIVE_SEED BEGIN END");
    Fwe30::WriteShard(std::cout,Number(argv[1],UINT64_MAX),
                     Number(argv[2],Fwe30::Replicas),Number(argv[3],Fwe30::Replicas));
    return 0;
  } catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 2;
  }
}
