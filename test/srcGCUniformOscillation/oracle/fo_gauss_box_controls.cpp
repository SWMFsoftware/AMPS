// Focused MPI controls for the same candidate that runs in the AMPS pilot.
// Only the driver bindings (communicator, rank, and fatal-error handler)
// are supplied here. The projection and the centre-CIC derivative are the
// real C++ implementations. A single marker on rank zero leaves all other
// ranks without marker rows. They must still participate in all reductions.
#include <mpi.h>
#include <cstdio>
#include <cstdlib>
#include <numeric>

namespace PIC { int ThisThread = 0; }
static MPI_Comm MPI_GLOBAL_COMMUNICATOR = MPI_COMM_WORLD;
[[noreturn]] static void exit(int line, const char* file, const char* message) {
  std::fprintf(stderr, "%s:%d %s\n", file, line, message);
  MPI_Abort(MPI_COMM_WORLD, 1);
  std::abort();
}
#include "../fo_gauss_box_direction.h"

int main(int argc, char** argv) {
  using namespace FullOrbitGaussBox;
  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &PIC::ThisThread);
  std::vector<PG::Row> rows;
  if (PIC::ThisThread == 0) {
    PG::Row row{};
    if (PG::BuildRow({1.75, 1.75, 1.75}, {0, 0, 0}, {1, 1, 1}, {4, 4, 4}, 1, row)
        != PG::RowStatus::Ready) exit(__LINE__, __FILE__, "bad control geometry");
    rows.push_back(row);
  }
  GC::Region domain{{}, 1., "domain"}, right{{}, 1., "right"};
  domain.centres.resize(64);
  std::iota(domain.centres.begin(), domain.centres.end(), 0);
  for (int i = 2; i < 64; i += 4) right.centres.push_back(i);
  const double cap = 1./64;
  bool good = true;
  for (double demand : {cap/2, 8*cap, 0.}) {
    Field b(64);
    // Unit positive charge and unit cell volume. Displacing by demand in x
    // transfers demand times the transverse hat products between planes 1
    // and 2. The two transverse weights at the launch are 3/4 and 1/4.
    // Summing over the four right-hand centres gives exactly demand, and
    // the same sum applied to *any* tangent direction gives dx, independent
    // of its y,z components. This yields an independent bound for a refusal.
    for (int z = 1; z <= 2; ++z) for (int y = 1; y <= 2; ++y) {
      const int base = 4*y + 16*z;
      b[2+base] = demand*(y == 1 ? .75 : .25)*(z == 1 ? .75 : .25);
      b[1+base] = -b[2+base];
    }
    std::vector<Vec> dx(rows.size(), Vec{});
    const bool proposed = Propose(rows, b, {domain, right}, {1, 1, 1}, cap, dx);
    if (demand == 0) good &= !proposed;
    else if (proposed) {
      if (!rows.empty()) {
        for (double component : dx[0]) good &= std::abs(component) <= cap;
        // At 5% relative error in the right plane, Cauchy–Schwarz gives
        // |sum(error)| <= 2 ||error|| <= .1 ||b_right||. For the reachable
        // case the optimizer must actually move the initially stationary
        // trial. For 8 caps, at least 7 caps must remain unserved in sum.
        if (demand < cap) good &= std::abs(demand-dx[0][0]) <= .1*.625*demand;
        else good &= demand-dx[0][0] >= 7*cap;
      }
    } else good = false;
  }
  int verdict = good ? 1 : 0;
  MPI_Allreduce(MPI_IN_PLACE, &verdict, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
  if (PIC::ThisThread == 0)
    std::printf("GAUSS_BOX_CONTROLS reachable,cap-obstruction,zero-radius %s\n",
                verdict ? "PASS" : "FAIL");
  MPI_Finalize();
  return verdict ? 0 : 1;
}
