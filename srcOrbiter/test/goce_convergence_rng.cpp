// Verify the generated AMPS CPU RNG and linked rnd_seed implementation.
// This program exercises RNG wiring only. It neither runs particle physics
// nor uses the short replay to infer independence of full flight streams.
#include "rnd.h"

#include <array>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <set>
#include <vector>

static_assert(_RND_MODE_ == _RND_MODE_MERSENNE_TWISTER_, "expected a generated MT build");
static_assert(_COMPILATION_MODE_ == _COMPILATION_MODE__MPI_, "expected a pure MPI build");
static_assert(_CUDA_MODE_ == _OFF_, "expected the host RNG");

MPI_Comm MPI_GLOBAL_COMMUNICATOR = MPI_COMM_NULL;

int main(int argc, char **argv) {
    MPI_Init(&argc, &argv);
    MPI_GLOBAL_COMMUNICATOR = MPI_COMM_WORLD;
    int rank, size;
    MPI_Comm_rank(MPI_GLOBAL_COMMUNICATOR, &rank);
    MPI_Comm_size(MPI_GLOBAL_COMMUNICATOR, &size);
    if (argc != 2 || size != 6) {
        if (rank == 0) std::fprintf(stderr, "Expected one base seed and six rank processes\n");
        MPI_Finalize();
        return EXIT_FAILURE;
    }
    char *end = nullptr;
    const long long base = std::strtoll(argv[1], &end, 10);
    if (end == argv[1] || *end || base < 1 || base > INT_MAX) {
        MPI_Finalize();
        return EXIT_FAILURE;
    }
    // Mirrors the runtime-selection rank receipt. The production source,
    // including its call to rnd_seed before startup, is audited separately.
    const int seed = 1 + static_cast<int>((base - 1 + rank) % INT_MAX);
    RandomNumberGenerator::NormalSpareAvailable = true;
    RandomNumberGenerator::NormalSpare = 19.0;
    rnd_seed(seed);
    int passed = !RandomNumberGenerator::NormalSpareAvailable && RandomNumberGenerator::NormalSpare == 0.0;
    std::mt19937 expected(seed);
    std::uniform_real_distribution<double> distribution(0.0, 1.0);
    std::array<double, 8> samples{};
    for (double &value : samples) {
        value = rnd();
        passed &= value == distribution(expected);
    }
    rnd_seed(seed);
    for (const double value : samples) passed &= value == rnd();

    std::vector<double> first_draws(size);
    MPI_Allgather(samples.data(), 1, MPI_DOUBLE, first_draws.data(), 1, MPI_DOUBLE, MPI_GLOBAL_COMMUNICATOR);
    const std::set<double> distinct(first_draws.begin(), first_draws.end());
    passed &= distinct.size() == static_cast<std::size_t>(size);
    int all_passed;
    MPI_Allreduce(&passed, &all_passed, 1, MPI_INT, MPI_MIN, MPI_GLOBAL_COMMUNICATOR);
    std::printf("rank=%d size=%d seed=%d first_draw=%.17g replay_and_reference=%s\n",
                rank, size, seed, samples.front(), passed ? "PASS" : "FAIL");
    MPI_Finalize();
    return all_passed ? EXIT_SUCCESS : EXIT_FAILURE;
}
