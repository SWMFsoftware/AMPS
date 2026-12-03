#ifndef SRCSEP_UTIL_SEP_CHECKPOINT_EXTENDED_H
#define SRCSEP_UTIL_SEP_CHECKPOINT_EXTENDED_H

#include <cmath>
#include <limits>
#include <stdexcept>

namespace SEP { namespace PhysicsCheckpoint { namespace ExtendedCodec {

using Extended=std::numeric_limits<long double>;
constexpr int kMinimumBinaryExponent=Extended::min_exponent-Extended::digits+1;

// Persist floating-point VALUES in radix two. frexp supplies a normalized
// significand even for subnormals. Extract each bit using exact powers of
// two so neither ABI padding nor a conversion through binary64 can change
// the dimensionless residual hazard or the wave-frame pitch orbit.
template<class Writer>
void PutExtended(Writer& out,long double value) {
  if(Extended::radix!=2 || Extended::digits>128 || !std::isfinite(value))
    throw std::runtime_error("unsupported B10 extended floating-point value");
  out.U(std::signbit(value));
  int exponent=0;
  auto fraction=std::frexp(std::abs(value),&exponent);
  out.U(value!=0);
  if(value==0)return;
  out.U(exponent-kMinimumBinaryExponent);
  for(int start=0;start<Extended::digits;start+=8) {
    unsigned byte=0;
    for(int bit=0;bit<8 && start+bit<Extended::digits;++bit) {
      fraction*=2;
      if(fraction>=1) {byte|=1u<<(7-bit);fraction-=1;}
    }
    out.bytes.push_back(static_cast<char>(byte));
  }
}

template<class Writer,class Reader>
long double GetExtended(Reader& in) {
  const auto begin=in.at;
  const auto sign=in.U(),nonzero=in.U();
  if(sign>1 || nonzero>1)throw std::runtime_error("invalid B10 extended floating-point class");
  if(!nonzero)return sign ? -0.0L : 0.0L;
  const auto biased=in.U();
  if(biased>static_cast<unsigned>(Extended::max_exponent-kMinimumBinaryExponent))
    throw std::runtime_error("B10 extended floating-point exponent outside declared range");
  long double fraction=0;
  for(int start=0;start<Extended::digits;start+=8) {
    in.Need(1);
    const auto byte=static_cast<unsigned char>(in.bytes[in.at++]);
    fraction+=std::ldexp(static_cast<long double>(byte),-start-8);
  }
  const auto value=std::ldexp(sign ? -fraction : fraction,
      static_cast<int>(biased)+kMinimumBinaryExponent);
  Writer canonical;PutExtended(canonical,value);
  if(in.bytes.compare(begin,in.at-begin,canonical.bytes)!=0)
    throw std::runtime_error("noncanonical B10 extended floating-point value");
  return value;
}

}}}  // namespace SEP::PhysicsCheckpoint::ExtendedCodec
#endif
