// Conditional Bastille geometry replay. Use the native reduced application's
// ambient queries, magnetic tracer, material advector and intersection
// kernels without initializing an SEP source or observer response.
#include "sep_reduced_geometry.h"
#include "sep_reduced_source.h"
#include "sep_coronal_cme/constants.h"

#include <mpi.h>
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>

namespace {
namespace RS = SEP::ReducedShock;
namespace K = SEP::CoronalCME::Constants;

template<class T>
T Checked(SEP::Core::Result<T> result, const char* operation) {
  if (!result.ok())
    throw std::runtime_error(std::string(operation) + ": " + result.status.message);
  return std::move(result.value);
}

double Radius(const RS::Position& point) {
  return std::hypot(point[0], point[1], point[2]);
}
}

int main(int argc, char** argv) {
  MPI_Init(&argc,&argv);
  int rank = 0, ranks = 0;
  MPI_Comm_rank(MPI_COMM_WORLD,&rank);
  MPI_Comm_size(MPI_COMM_WORLD,&ranks);
  double epoch = 0;
  try {
    if (argc != 2) throw std::runtime_error("usage: line-geometry CONDITIONAL_EVENT_PATH");
    std::string error;
    if (!RS::Configure(argv[1], &error) || !RS::Prepare(0, &error))
      throw std::runtime_error(error);
    const double stop = RS::EventEndS();
    const auto interval = Checked(RS::CapturePhysicalStep(0, stop, RS::EventIdentity()),
                                  "capture continuous background");
    // Start on the field line through the 1 AU virtual observer at t=0.
    // Use arclength increments of 1% of the current radius until the line
    // first extends past 2 AU. Finite chord width is a numerical choice.
    const RS::GeometryControls trace{1.0, 1.0, 1e9, 10000000};
    constexpr double au = 149597870700.0;  // IAU au in metres, as in conditional.event.
    const auto base = Checked(RS::TraceSunwardToRadius(
        interval, {au, 0, 0}, 1.1*K::kSolarRadiusM, 0, trace, 1.0),
        "sunward magnetic trace");
    std::vector<RS::Position> line{base};
    while (Radius(line.back()) < 2*au) {
      const auto& tail = line.back();
      const auto ambient = Checked(interval.PrimitiveAt(tail, 0), "initial tube");
      if (!ambient.materialQualified || ambient.magneticSector == 0 || line.size() > 5000)
        throw std::runtime_error("cannot extend a supported open material tube");
      RS::Position reverse = ambient.magneticFieldT;
      for (double& component : reverse) component *= -ambient.magneticSector;
      const auto next = Checked(RS::TraceMagnetic(
          interval, tail, reverse, 0.01*Radius(tail), 0, trace), "outward magnetic trace");
      if (!(Radius(next) > Radius(tail))) throw std::runtime_error("tube folds in radius");
      line.push_back(next);
    }

    // Parallelize only the independent material vertex maps. Keep the
    // original vertex ordering exactly on all ranks. Stepping the line
    // does not involve a floating-point reduction or a rank-specific RNG.
    std::vector<int> counts(ranks), displacements(ranks);
    for (int i = 0; i < ranks; ++i) {
      displacements[i] = 3*(line.size()*i/ranks);
      counts[i] = 3*(line.size()*(i+1)/ranks)-displacements[i];
    }
    std::vector<double> local(counts[rank]), staged(3*line.size());
    if (rank == 0) std::cout << std::setprecision(17)
              << "elapsed_s,inner_radius_m,outer_radius_m,vertices,shock_arclength_m,"
                 "surface_residual_m,observer_arclength_m,fast_mach,compression,"
                 "swept_protons_per_s_per_Wb,classification\n";
    for (;;) {
      if (rank == 0) {
        const auto roots = Checked(RS::ConnectLine(interval, line, epoch, 1000),
                                   "moving line/front intersection");
        if (roots.size() != 1 || roots.front().tangent)
          throw std::runtime_error("expected one transverse leading root on the material line");
        const auto& root = roots.front();
        if (!root.front.upstreamValid ||
            (root.front.fastMach > 1 && !root.front.acceptedShock))
          throw std::runtime_error("missing upstream state or regular superfast jump");
        if (!(Radius(line.front()) < au && Radius(line.back()) > au))
          throw std::runtime_error("virtual observer outside material support");
        // Score a virtual radial crossing of the line at 1 AU. No spacecraft
        // longitude or time shift enters this interpolation. Native roots and
        // the detector interpolation use the same instantaneous line chords.
        auto prev = line.cbegin();
        double arc = 0;
        for (auto current = prev+1; current != line.cend(); ++current, ++prev) {
          const auto& a = *prev;
          const auto& b = *current;
          const double length = std::hypot(b[0]-a[0], b[1]-a[1], b[2]-a[2]);
          if (Radius(b) >= au) {
            double lo = 0, hi = 1;
            for (int i = 0; i < 45; ++i) {
              const double fraction = (lo+hi)/2;
              const RS::Position point{a[0]+fraction*(b[0]-a[0]),
                                       a[1]+fraction*(b[1]-a[1]),
                                       a[2]+fraction*(b[2]-a[2])};
              if (Radius(point) < au) lo = fraction;
              else hi = fraction;
            }
            arc += length*(lo+hi)/2;
            break;
          }
          arc += length;
        }
        const double swept = root.front.acceptedShock
            ? Checked(SEP::ReducedParticles::SweptProtonRate(root.front,1.0),
                      "swept upstream protons per unit flux") : 0;
        std::cout << epoch << ',' << Radius(line.front()) << ',' << Radius(line.back())
                  << ',' << line.size() << ',' << root.arcLengthM << ','
                  << root.surfaceResidualM << ',' << arc << ',' << root.front.fastMach << ','
                  << root.front.compressionRatio << ',' << swept << ','
                  << root.front.classification << '\n';
        std::cout.flush();
        if (!std::cout) throw std::runtime_error("cannot write geometry receipt");
      }
      if (epoch == stop) break;
      const double next = std::min(stop, epoch+60);
      const RS::GeometryControls move{1.0, 60.0, 1e9, 100000};
      for (int i = 0; i < counts[rank]; i+=3) {
        const auto& vertex = line[(displacements[rank]+i)/3];
        const auto nextVertex = Checked(RS::MoveVertex(interval, vertex, epoch, next, move),
                                        "advection");
        std::copy(nextVertex.begin(),nextVertex.end(),local.begin()+i);
      }
      MPI_Allgatherv(local.data(),counts[rank],MPI_DOUBLE,staged.data(),counts.data(),
                     displacements.data(),MPI_DOUBLE,MPI_COMM_WORLD);
      for (std::size_t i = 0; i < line.size(); ++i)
        std::copy_n(staged.begin()+3*i,3,line[i].begin());
      epoch = next;
    }
    MPI_Finalize();
    return 0;
  } catch (const std::exception& error) {
    std::cerr << "line geometry rank " << rank << " stopped at " << epoch
              << " s: " << error.what() << '\n';
    // A rank with an invalid trajectory must not leave peers waiting in
    // publication. This standalone driver has no particle state to commit.
    MPI_Abort(MPI_COMM_WORLD,1);
    return 1;
  }
}
