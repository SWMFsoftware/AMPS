// tests/test_sha256.cpp -- known-answer tests of the SHA-256 used by the
// archive codec (proposal C1: "Hash exact bytes with a vetted SHA-256
// implementation isolated in the codec.  Include independent known-answer
// ... tests").
//
// Oracle: the example vectors of FIPS 180-4 / NIST CSRC "Secure Hash
// Standard, examples with intermediate values" (the empty message, "abc",
// the 448-bit and the 896-bit message, one million 'a').  The expected
// digests below are the published values; they were not produced by the code
// under test.  The 55/56/63/64/65-byte padding boundaries are compared with
// digests produced by GNU coreutils sha256sum.
//
// Links the codec library only.
#include <cstdio>
#include <string>

#include "amps_mhd/sha256.hpp"
#include "test_support.hpp"

int main() {
  using AMPS::MHD::Sha256;
  using AMPS::MHD::Sha256Hex;
  amhd_archive_test::Checker check;

  check.Equal("sha256.empty", Sha256Hex(std::string()),
              "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855");
  check.Equal("sha256.abc", Sha256Hex(std::string("abc")),
              "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad");
  check.Equal("sha256.nist_448_bit",
              Sha256Hex(std::string("abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq")),
              "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1");
  check.Equal("sha256.nist_896_bit",
              Sha256Hex(std::string("abcdefghbcdefghicdefghijdefghijkefghijklfghijklmghijklmn"
                                    "hijklmnoijklmnopjklmnopqklmnopqrlmnopqrsmnopqrstnopqrstu")),
              "cf5b16a778af8380036ce59e7b0492370b249b11e8f07a51afac45037afee9d1");
  check.Equal("sha256.million_a", Sha256Hex(std::string(1000000, 'a')),
              "cdc76e5c9914fb9281a1c7e284d73e67f1809a48a497200e046d39ccc7112cd0");

  // Padding boundaries (55, 56, 63, 64, 65 bytes of 'x'); expected values
  // from GNU coreutils: `head -c N /dev/zero | tr '\0' x | sha256sum`.
  const struct {
    std::size_t length;
    const char* digest;
  } boundaries[] = {
      {55, "d5e285683cd4efc02d021a5c62014694958901005d6f71e89e0989fac77e4072"},
      {56, "04c26261370ee7541549d16dee320c723e3fd14671e66a099afe0a377c16888e"},
      {63, "75220b47218278e656f2013bb8f0c455a25eaf01e86c64924e9d48d89776d6f2"},
      {64, "7ce100971f64e7001e8fe5a51973ecdfe1ced42befe7ee8d5fd6219506b5393c"},
      {65, "9537c5fdf120482f7d58d25e9ed583f52c02b4e304ea814db1633ad565aed7e9"},
  };
  for (const auto& boundary : boundaries) {
    check.Equal("sha256.padding_" + std::to_string(boundary.length) + "_bytes",
                Sha256Hex(std::string(boundary.length, 'x')), boundary.digest);
  }

  // The streaming interface must agree with the one-shot digest for every
  // split of a message that crosses block boundaries.
  const std::string message(200, 'q');
  const std::string one_shot = Sha256Hex(message);
  bool splits_agree = true;
  for (std::size_t cut = 0; cut <= message.size(); ++cut) {
    Sha256 hash;
    hash.Update(message.data(), cut);
    hash.Update(message.data() + cut, message.size() - cut);
    if (AMPS::MHD::DigestHex(hash.Finish()) != one_shot) splits_agree = false;
  }
  check.True("sha256.streaming_splits", splits_agree, "every 2-way split of a 200-byte message hashes alike");

  // A message with an embedded NUL is hashed in full (nothing is trimmed);
  // expected value from coreutils: `printf 'a\0b' | sha256sum`.
  check.Equal("sha256.embedded_nul", Sha256Hex(std::string("a\0b", 3)),
              "59b271ae1bbcb1d31d41929817f4b16fb439eb4f31520b5ad1d5ce98920a7138");

  return check.Finish("amhd-test-archive-sha256");
}
