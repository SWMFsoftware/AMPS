// sha256.cpp -- FIPS 180-4 SHA-256 (see amps_mhd/sha256.hpp).
//
// Notation follows FIPS 180-4 §4.1.2 and §6.2.2 literally so that the code
// can be audited line by line against the standard:
//   ROTR^n(x), SHR^n(x), Ch, Maj, Sigma0/1 (upper case, compression),
//   sigma0/1 (lower case, message schedule), constants K[0..63] (§4.2.2),
//   initial hash value H(0) (§5.3.3).
// All arithmetic is on std::uint32_t, i.e. modulo 2^32 as the standard
// requires; bytes are widened to std::uint32_t BEFORE shifting so that no
// shift is ever performed on a promoted (signed) int.
#include "amps_mhd/sha256.hpp"

#include <cstring>

namespace AMPS::MHD {

namespace {

// §4.2.2: first 32 bits of the fractional parts of the cube roots of the
// first 64 primes.
constexpr std::uint32_t kK[64] = {
    0x428a2f98u, 0x71374491u, 0xb5c0fbcfu, 0xe9b5dba5u, 0x3956c25bu, 0x59f111f1u, 0x923f82a4u,
    0xab1c5ed5u, 0xd807aa98u, 0x12835b01u, 0x243185beu, 0x550c7dc3u, 0x72be5d74u, 0x80deb1feu,
    0x9bdc06a7u, 0xc19bf174u, 0xe49b69c1u, 0xefbe4786u, 0x0fc19dc6u, 0x240ca1ccu, 0x2de92c6fu,
    0x4a7484aau, 0x5cb0a9dcu, 0x76f988dau, 0x983e5152u, 0xa831c66du, 0xb00327c8u, 0xbf597fc7u,
    0xc6e00bf3u, 0xd5a79147u, 0x06ca6351u, 0x14292967u, 0x27b70a85u, 0x2e1b2138u, 0x4d2c6dfcu,
    0x53380d13u, 0x650a7354u, 0x766a0abbu, 0x81c2c92eu, 0x92722c85u, 0xa2bfe8a1u, 0xa81a664bu,
    0xc24b8b70u, 0xc76c51a3u, 0xd192e819u, 0xd6990624u, 0xf40e3585u, 0x106aa070u, 0x19a4c116u,
    0x1e376c08u, 0x2748774cu, 0x34b0bcb5u, 0x391c0cb3u, 0x4ed8aa4au, 0x5b9cca4fu, 0x682e6ff3u,
    0x748f82eeu, 0x78a5636fu, 0x84c87814u, 0x8cc70208u, 0x90befffau, 0xa4506cebu, 0xbef9a3f7u,
    0xc67178f2u};

// §5.3.3: first 32 bits of the fractional parts of the square roots of the
// first 8 primes.
constexpr std::uint32_t kH0[8] = {0x6a09e667u, 0xbb67ae85u, 0x3c6ef372u, 0xa54ff53au,
                                  0x510e527fu, 0x9b05688cu, 0x1f83d9abu, 0x5be0cd19u};

// n is always in 1..31 here, so neither shift is by 32 (which would be UB).
inline std::uint32_t Rotr(std::uint32_t x, unsigned n) { return (x >> n) | (x << (32u - n)); }
inline std::uint32_t Ch(std::uint32_t x, std::uint32_t y, std::uint32_t z) { return (x & y) ^ (~x & z); }
inline std::uint32_t Maj(std::uint32_t x, std::uint32_t y, std::uint32_t z) {
  return (x & y) ^ (x & z) ^ (y & z);
}
inline std::uint32_t BigSigma0(std::uint32_t x) { return Rotr(x, 2) ^ Rotr(x, 13) ^ Rotr(x, 22); }
inline std::uint32_t BigSigma1(std::uint32_t x) { return Rotr(x, 6) ^ Rotr(x, 11) ^ Rotr(x, 25); }
inline std::uint32_t SmallSigma0(std::uint32_t x) { return Rotr(x, 7) ^ Rotr(x, 18) ^ (x >> 3); }
inline std::uint32_t SmallSigma1(std::uint32_t x) { return Rotr(x, 17) ^ Rotr(x, 19) ^ (x >> 10); }

}  // namespace

void Sha256::Reset() {
  for (int i = 0; i < 8; ++i) h_[i] = kH0[i];
  buffer_.fill(0);
  buffered_ = 0;
  total_bytes_ = 0;
}

void Sha256::Compress(const std::uint8_t* block) {
  // §6.2.2 step 1: message schedule W[0..63] from the big-endian block.
  std::uint32_t w[64];
  for (int t = 0; t < 16; ++t) {
    w[t] = (static_cast<std::uint32_t>(block[4 * t]) << 24) |
           (static_cast<std::uint32_t>(block[4 * t + 1]) << 16) |
           (static_cast<std::uint32_t>(block[4 * t + 2]) << 8) |
           static_cast<std::uint32_t>(block[4 * t + 3]);
  }
  for (int t = 16; t < 64; ++t)
    w[t] = SmallSigma1(w[t - 2]) + w[t - 7] + SmallSigma0(w[t - 15]) + w[t - 16];

  // Steps 2-3: working variables and 64 rounds.
  std::uint32_t a = h_[0], b = h_[1], c = h_[2], d = h_[3];
  std::uint32_t e = h_[4], f = h_[5], g = h_[6], h = h_[7];
  for (int t = 0; t < 64; ++t) {
    const std::uint32_t t1 = h + BigSigma1(e) + Ch(e, f, g) + kK[t] + w[t];
    const std::uint32_t t2 = BigSigma0(a) + Maj(a, b, c);
    h = g;
    g = f;
    f = e;
    e = d + t1;
    d = c;
    c = b;
    b = a;
    a = t1 + t2;
  }
  // Step 4: intermediate hash value.
  h_[0] += a;
  h_[1] += b;
  h_[2] += c;
  h_[3] += d;
  h_[4] += e;
  h_[5] += f;
  h_[6] += g;
  h_[7] += h;
}

void Sha256::Update(const void* data, std::size_t size) {
  if (size == 0) return;  // also avoids memcpy from a null pointer
  const std::uint8_t* p = static_cast<const std::uint8_t*>(data);
  total_bytes_ += static_cast<std::uint64_t>(size);
  if (buffered_ > 0) {
    const std::size_t take = (kBlockBytes - buffered_ < size) ? kBlockBytes - buffered_ : size;
    std::memcpy(buffer_.data() + buffered_, p, take);
    buffered_ += take;
    p += take;
    size -= take;
    if (buffered_ < kBlockBytes) return;
    Compress(buffer_.data());
    buffered_ = 0;
  }
  while (size >= kBlockBytes) {
    Compress(p);
    p += kBlockBytes;
    size -= kBlockBytes;
  }
  if (size > 0) {
    std::memcpy(buffer_.data(), p, size);
    buffered_ = size;
  }
}

Sha256::Digest Sha256::Finish() {
  // §5.1.1: append bit '1', then k zero bits with l + 1 + k = 448 (mod 512),
  // then the 64-bit big-endian message length l in bits.
  const std::uint64_t bit_length = total_bytes_ * 8u;
  buffer_[buffered_++] = 0x80u;
  if (buffered_ > kBlockBytes - 8) {
    while (buffered_ < kBlockBytes) buffer_[buffered_++] = 0u;
    Compress(buffer_.data());
    buffered_ = 0;
  }
  while (buffered_ < kBlockBytes - 8) buffer_[buffered_++] = 0u;
  for (int i = 0; i < 8; ++i)
    buffer_[kBlockBytes - 1 - i] = static_cast<std::uint8_t>((bit_length >> (8 * i)) & 0xffu);
  Compress(buffer_.data());

  Digest out{};
  for (int i = 0; i < 8; ++i) {
    out[4 * i] = static_cast<std::uint8_t>((h_[i] >> 24) & 0xffu);
    out[4 * i + 1] = static_cast<std::uint8_t>((h_[i] >> 16) & 0xffu);
    out[4 * i + 2] = static_cast<std::uint8_t>((h_[i] >> 8) & 0xffu);
    out[4 * i + 3] = static_cast<std::uint8_t>(h_[i] & 0xffu);
  }
  Reset();
  return out;
}

std::string DigestHex(const Sha256::Digest& digest) {
  static const char kHex[] = "0123456789abcdef";
  std::string s;
  s.reserve(2 * digest.size());
  for (std::uint8_t byte : digest) {
    s.push_back(kHex[(byte >> 4) & 0x0fu]);
    s.push_back(kHex[byte & 0x0fu]);
  }
  return s;
}

std::string Sha256Hex(const void* data, std::size_t size) {
  Sha256 h;
  h.Update(data, size);
  return DigestHex(h.Finish());
}

std::string Sha256Hex(const std::string& bytes) { return Sha256Hex(bytes.data(), bytes.size()); }

}  // namespace AMPS::MHD
