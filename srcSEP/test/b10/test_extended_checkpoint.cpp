#include "sep_checkpoint_extended.h"

#include <cstdint>
#include <iostream>
#include <string>

namespace {
using namespace SEP::PhysicsCheckpoint::ExtendedCodec;

struct Bytes {
  std::string bytes;
  std::size_t at=0;
  void U(std::uint64_t value) {
    for(unsigned k=0;k<8;++k)bytes.push_back(static_cast<char>(value>>(8*k)));
  }
  void Need(std::size_t size) {
    if(size>bytes.size()-at)throw std::runtime_error("short input");
  }
  std::uint64_t U() {
    Need(8);
    std::uint64_t value=0;
    for(unsigned k=0;k<8;++k)value|=static_cast<std::uint64_t>(
        static_cast<unsigned char>(bytes[at++]))<<(8*k);
    return value;
  }
};

void Require(bool value,const char* condition) {
  if(!value)throw std::runtime_error(condition);
}
}

int main() {
  try {
    // A restart must retain exact hazard depths even when their difference
    // rounds to zero in binary64. Cover both signed zero encodings, the
    // representable neighbors of one, smallest subnormals and max values.
    const long double smallest=Extended::denorm_min();
    for(long double original:{0.L,-0.L,1.L,std::nextafter(1.L,0.L),std::nextafter(1.L,2.L),
            Extended::min(),Extended::max(),-Extended::max(),smallest,-smallest,
            std::nextafter(smallest,1.L)}) {
      Bytes buffer;
      PutExtended(buffer,original);
      const auto loaded=GetExtended<Bytes>(buffer);
      Require(original==loaded&&std::signbit(original)==std::signbit(loaded)&&
              buffer.at==buffer.bytes.size(),"exact extended round trip");
    }
    Bytes malformed;
    PutExtended(malformed,1.L);
    malformed.bytes[24]=0;
    bool rejected=false;
    try {GetExtended<Bytes>(malformed);}
    catch(const std::runtime_error&) {rejected=true;}
    Require(rejected,"noncanonical encoding accepted");
    std::cout<<"PASS B10 exact extended checkpoint values\n";
  } catch(const std::exception& error) {
    std::cerr<<"FAIL B10 "<<error.what()<<'\n';
    return 1;
  }
}
