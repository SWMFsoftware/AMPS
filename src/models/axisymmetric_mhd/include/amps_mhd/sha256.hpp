// amps_mhd/sha256.hpp
//
// Self-contained SHA-256 (FIPS 180-4, §6.2) used for configuration digests,
// executable identities and, later, archive inventories (proposal Appendix C).
//
// Why a local implementation: the standalone library must not depend on
// OpenSSL or any other system crypto package (proposal §3.1/§3.2), and the
// digest must be byte-exact and platform independent.  The implementation
// uses only fixed-width unsigned 32/64-bit integer arithmetic, so it has no
// floating point, no locale dependence and no undefined behaviour from
// signed shifts.
//
// Verification: tests/test_config.cpp checks the FIPS 180-4 / NIST CSRC
// example vectors ("abc", the empty message, the 448-bit and 896-bit
// messages, one million 'a'), padding-boundary lengths 55/56/63/64/65 bytes
// against digests produced by an independent implementation (GNU coreutils
// sha256sum), and that every split of a message into Update() calls yields
// the one-shot digest.
//
// Limits and failure behaviour: FIPS 180-4 defines SHA-256 for messages
// shorter than 2^64 bits.  The byte counter is 64-bit, so the bit length is
// exact for messages below 2^61 bytes (2 EiB); larger inputs are outside the
// contract (not reachable by any configuration or archive of this library).
// No function in this header can fail or throw except through allocation of
// the returned std::string.
#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <string>

namespace AMPS::MHD {

class Sha256 {
 public:
  static constexpr std::size_t kDigestBytes = 32;
  static constexpr std::size_t kBlockBytes = 64;
  using Digest = std::array<std::uint8_t, kDigestBytes>;

  Sha256() { Reset(); }

  // Restore the FIPS 180-4 initial hash value H(0) and clear the message.
  void Reset();

  // Append `size` bytes.  `data` may be null only when `size` is zero.
  void Update(const void* data, std::size_t size);
  void Update(const std::string& bytes) { Update(bytes.data(), bytes.size()); }

  // Apply the FIPS 180-4 §5.1.1 padding, return the digest H(N) as 32 bytes
  // (big-endian words) and Reset() the object for reuse.
  Digest Finish();

 private:
  void Compress(const std::uint8_t* block);  // one 512-bit block, §6.2.2

  std::array<std::uint32_t, 8> h_{};
  std::array<std::uint8_t, kBlockBytes> buffer_{};
  std::size_t buffered_ = 0;        // bytes pending in buffer_ (0..63)
  std::uint64_t total_bytes_ = 0;   // message length so far, bytes
};

// 64-character lowercase hexadecimal rendering of a digest.
std::string DigestHex(const Sha256::Digest& digest);

// One-shot helpers: lowercase hex SHA-256 of the exact bytes given
// (std::string may contain NUL bytes; nothing is trimmed or normalized).
std::string Sha256Hex(const void* data, std::size_t size);
std::string Sha256Hex(const std::string& bytes);

}  // namespace AMPS::MHD
