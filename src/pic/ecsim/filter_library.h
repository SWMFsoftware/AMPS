#ifndef AMPS_ECSIM_FILTER_LIBRARY_H
#define AMPS_ECSIM_FILTER_LIBRARY_H

#include <array>
#include <string>
#include <string_view>
#include <vector>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::SpatialFilter {

// Startup selection. The axis is the normal to an artificial cut between
// sites N-1 and 0 on both field lattices. It is independent of the wind or
// magnetic-field direction. Only FlatSeam takes an axis. BoundedBody reads
// the actual box and optional stationary sphere from the mesh registry.
// All three Cartesian field components use the same scalar spatial map.
enum class Kind { Off, FullPeriodic, FlatSeam, BoundedBody };
enum class Axis { None=-1, X=0, Y=1, Z=2 };
struct Settings {
  Kind kind=Kind::Off;
  Axis axis=Axis::None;
};

// Call collectively after PIC::InitMPI(). ReadInputFile reads a filter-only
// AMPS runtime document on rank zero, expands includes, and broadcasts its
// typed selection. Applications with other owned blocks can use ParseBlock
// in filter_input.h on their already parsed document. Reading is side-effect
// free. Configure installs the selected operator on the initialized mesh,
// before the first deposit or solve. Leaving it uncalled gives native ECSIM.
Settings ReadInputFile(const std::string& path);
void Configure(Settings settings);

namespace Library {
using Shape=std::array<int,3>;
using Field=std::vector<double>;

// Execute F on one canonical lattice of corner E or centre B. Each field is
// [site][component] with x fastest and three Cartesian components per site.
// ECSIM supplies distinct preallocated arrays (3*Nx*Ny*Nz doubles each) and
// a uniform, validated shape. Rows and scratch arrays have no MPI aliases.
// Supported kernels are self-adjoint in the uniform-volume work pairing, so
// this same apply function is also the transpose scatter.
using Kernel=void (*)(const Shape&,Axis,const Field&,Field&,Field&,Field&);
enum class Assembly { OrderedAdjoint, PeriodicCompact };
using Position=std::array<double,3>;
struct Sphere {
  Position center{};
  double radius=0; // zero denotes no registered body
};
struct Link { int target; double weight; };
using Graph=std::vector<std::vector<Link>>;
using GraphBuilder=Graph (*)(const Shape&,const Position&,const Position&,double,const Sphere&);
struct Entry {
  Kind kind;
  const char* name;
  bool needsAxis;
  Assembly assembly;
  Kernel apply;
  // A geometry-dependent entry builds each staggered graph once. ECSIM
  // uses the same symmetric two-pass graph action for gather and scatter.
  GraphBuilder buildGraph=nullptr;
};

// One immutable catalogue drives both input spelling and numerical dispatch.
// OrderedAdjoint is the general coupling c C^T F_B^T m. PeriodicCompact also
// selects a specialized diagonal of F^T M F for the existing periodic taps.
const Entry* Find(Kind kind);
const Entry* Find(std::string_view name);
const char* AxisName(Axis axis);
// Null indicates a valid selection. Used by the parser and API before
// installation so they reject the same missing, extraneous or invalid axis.
const char* Validate(Settings settings);
}
}
#endif
