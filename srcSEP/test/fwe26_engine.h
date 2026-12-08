#ifndef SRCSEP_TEST_FWE26_ENGINE_H
#define SRCSEP_TEST_FWE26_ENGINE_H
#include <cstdint>
#include <iosfwd>

// Produce raw replica rows for one [begin,end) partition, including its
// header for an empty rank. Only a complete, frozen campaign can score them.
void WriteFwe26Shard(std::ostream& output, unsigned n, std::uint64_t effectiveSeed,
                     unsigned begin, unsigned end);
#endif
