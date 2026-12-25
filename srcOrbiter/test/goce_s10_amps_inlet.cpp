// Stand-alone observer for the archived pure-oxygen AMPS S=10 sampler.
// The two linked native object files supply the inlet draw and RNG.
#include "rnd.h"
#include "NormalFlux.h"

#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <stdexcept>
#include <vector>

// Emulate the rank query used by rnd_seed for the single-rank diagnostic.
// This process has no MPI transport or model particle storage.
MPI_Comm MPI_GLOBAL_COMMUNICATOR = MPI_COMM_NULL;
extern "C" int __wrap_MPI_Comm_rank(MPI_Comm, int* rank) {
    *rank = 0;
    return MPI_SUCCESS;
}

namespace PIC {
namespace MolecularData {
double MolMass[1];  // Initialized by the audited S=10 state, in kg.
}
namespace Distribution {
double InjectMaxwellianDistribution(double*, const double*, double, double*, int, int);
}
}

void exit(long line, const char* path, const char* message) {
    std::fprintf(stderr, "%s:%ld: %s\n", path, line, message);
    std::abort();
}

namespace {

using Vector = std::array<double, 3>;

double dot(const Vector& lhs, const Vector& rhs) {
    return (lhs[0]*rhs[0]+lhs[1]*rhs[1])+lhs[2]*rhs[2];
}

struct Panel {
    Vector n;
    double area;
};

struct State {
    Vector velocity;
    double temperature, mass, density, boltzmann, tangent, spacing, kY, kZ;
    std::vector<Panel> panels;
    std::vector<double> recoil;
};

State loadState(const char* path, const char* lookup) {
    State state;
    std::ifstream input(path);
    std::size_t panels, nodes;
    if (!(input >> state.velocity[0] >> state.velocity[1] >> state.velocity[2]
          >> state.temperature >> state.mass >> state.density >> state.boltzmann
          >> state.tangent >> state.spacing >> state.kY >> state.kZ >> panels >> nodes)
        || panels != 6 || nodes < 2 || state.spacing <= 0)
        throw std::runtime_error("Bad slab diagnostic state");
    state.panels.resize(panels);
    for (Panel& panel : state.panels) {
        if (!(input >> panel.n[0] >> panel.n[1] >> panel.n[2] >> panel.area)
            || panel.area <= 0 || std::abs(dot(panel.n, panel.n)-1) > 1e-12)
            throw std::runtime_error("Bad slab panel");
    }
    std::ifstream table(lookup, std::ios::binary);
    state.recoil.resize(nodes);
    if (!table.read(reinterpret_cast<char*>(state.recoil.data()), nodes*sizeof(double))
        || table.peek() != EOF)
        throw std::runtime_error("Bad conditional recoil table");
    return state;
}

double meanRecoil(const State& state, double speed) {
    const double index = speed/state.spacing;
    const std::size_t i = static_cast<std::size_t>(index);
    if (i+1 >= state.recoil.size())
        throw std::runtime_error("Incoming speed outside conditional recoil table");
    return state.recoil[i]+(index-i)*(state.recoil[i+1]-state.recoil[i]);
}

} // namespace

int main(int argc, char** argv) {
    if (argc != 6) {
        std::fprintf(stderr, "Usage: inlet STATE LOOKUP SEED SAMPLES PREFIX_DRAWS\n");
        return EXIT_FAILURE;
    }
    const auto state = loadState(argv[1], argv[2]);
    const int seed = std::stoi(argv[3]);
    const auto samples = std::stoull(argv[4]);
    const int prefix = std::stoi(argv[5]);
    if (seed <= 0 || samples == 0 || (prefix != 0 && prefix != 3))
        return EXIT_FAILURE;
    PIC::MolecularData::MolMass[0] = state.mass;
    rnd_seed(seed);
    // Check the actual generator initialization before the independent run,
    // then reseed so the guard consumes none of its production draws.
    std::mt19937 expected(seed);
    std::uniform_real_distribution<double> uniform(0., 1.);
    for (int i = 0; i < 16; ++i)
        if (rnd() != uniform(expected)) {
            std::fprintf(stderr, "Frozen RNG initialization disagrees with rank zero\n");
            return EXIT_FAILURE;
        }
    rnd_seed(seed);
    Vector normal{1., 0., 0.}, dir = state.velocity;
    const double speed = std::sqrt(dot(dir, dir));
    for (double& coordinate : dir) coordinate /= speed;
    double flux;
    if (!Orbiter::NormalFlux::FaceNumberFlux(state.density, state.temperature,
            state.mass, state.boltzmann, state.velocity.data(), normal.data(), flux))
        return EXIT_FAILURE;
    const double thermal = std::sqrt(2*state.boltzmann*state.temperature/state.mass);

    std::array<long double, 8> sum{};
    unsigned long long outside = 0;
    for (unsigned long long i = 0; i < samples; ++i) {
        // Companion stress schedule discards one interarrival and two
        // position draws immediately before each isolated velocity call.
        // In production there are additional draws between emissions.
        for (int j = 0; j < prefix; ++j) (void)rnd();
        Vector v{};
        double weight = PIC::Distribution::InjectMaxwellianDistribution(
            v.data(), state.velocity.data(), state.temperature, normal.data(), 0, -1);
        if (!(v[0] < 0 && std::abs(v[0]-state.velocity[0]) <= 10*thermal
              && weight == 1. && std::isfinite(v[1]) && std::isfinite(v[2])))
            return EXIT_FAILURE;
        for (int axis = 0; axis < 3; ++axis) {
            const double deviation = v[axis] - state.velocity[axis];
            sum[axis] += deviation;
            sum[axis+3] += deviation*deviation;
        }
        // This condition ensures all points of the slab trace backwards
        // to +X. Exclude the rare complement from the +X drag observable.
        if (!(std::abs(v[1]) < -state.kY*v[0] && std::abs(v[2]) < -state.kZ*v[0])) {
            ++outside;
            continue;
        }
        for (const Panel& panel : state.panels) {
            const double vn = -dot(v, panel.n);
            if (vn <= 0) continue;
            const double hitProxy = panel.area*vn/(-v[0]);
            const double normalImpulse = (1-state.tangent)*vn+meanRecoil(state, vn);
            const double impulse = state.mass*(state.tangent*dot(v, dir)
                                    -normalImpulse*dot(panel.n, dir));
            sum[6] += hitProxy;
            sum[7] += hitProxy*impulse;
        }
    }
    std::printf("%d,%llu,%d,%llu,%.17g", seed, samples, prefix, outside, flux);
    for (long double value : sum) std::printf(",%.17Lg", value/samples);
    std::puts("");
    return EXIT_SUCCESS;
}
