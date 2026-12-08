#ifndef SRCSEP_TEST_FWE30_ENGINE_H
#define SRCSEP_TEST_FWE30_ENGINE_H
#include <cstdint>
#include <iosfwd>

namespace Fwe30 {
constexpr unsigned Replicas = 130442;
constexpr std::uint64_t DefaultSeed = 20261130;
constexpr std::uint64_t BoundedSeed = UINT64_C(0x4657453330424e44);

// A shard owns whole P1 replicas. The interval and seed determine all
// draws, including in a partition with no assigned replicas.
void WriteShard(std::ostream& output, std::uint64_t seed, unsigned begin, unsigned end);
}
#endif
