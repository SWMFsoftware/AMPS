#pragma once

#include <array>
#include <cstdint>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::BoundedMagnetic {

// These control the particle-facing old B only. They do not prescribe
// the flux through a cell or add a boundary equation to the E solve.
// Bit 2*d denotes the low face of Cartesian axis d, bit 2*d+1 the high
// face. A corner belongs to the union of its incident selected faces.
constexpr unsigned AllFaces=0x3fu;
enum class Reconstruction { Constrained, LevelLocal };
struct Settings {
  unsigned prescribedFaces=0;
  Reconstruction reconstruction=Reconstruction::Constrained;
  // Faces behind which one layer of ghost cells is taken to hold the
  // uniform background, i.e. a zero magnetic perturbation (same bit
  // layout as prescribedFaces). The ghost layer is the mirror image of
  // the cell layer touching the face. A wall node of such a face then
  // takes the volume average over its interior cells and their ghost
  // images. The ghost cells are not stored: their perturbation is zero,
  // so only the weight of the interior cells changes (1/2 on a face, 1/4
  // on an edge of two ghost faces, 1/8 at a corner of three). A face
  // cannot be both prescribed and ghost. Zero keeps the earlier samples.
  // Declared last so that existing aggregate initializers keep their
  // meaning.
  unsigned ghostFaces=0;

  bool IsDefault() const {
    return !prescribedFaces && !ghostFaces && reconstruction==Reconstruction::Constrained;
  }
};
}

namespace PIC::FieldSolver::Electromagnetic::ECSIM::BoundedCompositeNodal {

enum class Current { Laboratory, Comoving };

struct Settings {
  // Gaussian NORM components in the same Cartesian frame as the particles.
  // The initial E and both B slots contain these uniform backgrounds.
  std::array<double,3> electric{}, magnetic{}, exteriorDrift{};
  Current current=Current::Laboratory;
  // Permit one stationary, absorbing particle surface on a full-cell
  // mesh. The sphere and its contact support must lie inside one fine
  // level. E and B still evolve inside the sphere at vacuum material
  // coefficients. The trajectory mode accounts for charge at contact.
  // Endpoint mode supplies only a collection tally. Neither mode adds a
  // retained-charge source or dielectric jump condition to the field step.
  bool fieldThroughAbsorbingSphere=false;
  // Trailing defaults preserve the original bounded deposit and mover
  // for applications that supply only the background and material data.
  BoundedMagnetic::Settings magneticGather{};
  // The default fixes E to its background on all six faces. This opt-in
  // closure keeps the wall rows and sets the incoming perturbation
  // characteristic to zero using the vacuum impedance.
  bool openFields=false;
  // With openFields: the outer faces that use that closure (bit layout
  // of BoundedMagnetic::Settings::prescribedFaces; default all six). The
  // electric field of every node that lies on a face outside this set
  // is fixed to the background, also where that node lies on a selected
  // face as well (edges and corners). Ignored without openFields.
  // Declared last so that existing aggregate initializers keep their
  // meaning.
  unsigned openFaces=63u;
  // Wall-treatment library (experimental, added 2026-12-28; srcMoonPlasma/BOUNDARIES.md). Assigned after
  // aggregate initialization; the defaults leave the advance unchanged.
  //  periodicAxes: bit d set = axis d is periodic. The electric masters of opposite faces of that axis are
  //    identified (PeriodicFieldKeys) and stay free; the comoving drift filter wraps instead of mirroring.
  //    Requires no open, ghost or prescribed face on that axis and the distributed or replicated field
  //    partition; x (bit 0) is refused.
  //  relaxFaces, relaxLayers, relaxElectric, relaxMagnetic: sponge layer of relaxLayers base cells next to
  //    the listed faces (face bit layout above). After each field update, on free masters at distance d <
  //    relaxLayers base cells from a listed face, with w=((N-d)/N)^2:
  //      e <- (1 - relaxElectric w) e   and   b <- b - dt L(eta J),  J = L^T V_B b / D,  eta = relaxMagnetic w h^2/dt.
  //    b changes only through the curl L, so the discrete divergence of B is unchanged. The removed field
  //    energy is printed every step; an increase stops the run.
  unsigned periodicAxes=0u;
  unsigned relaxFaces=0u;
  int relaxLayers=0;
  double relaxElectric=0., relaxMagnetic=0.;
};

struct StepReport {
  unsigned long long step=0;
  long long pushed=0;
  int iterations=0;
  double relativeResidual=0., fieldDefect=0., sourceDefect=0.;
  double maxElectricPerturbation=0., maxMagneticPerturbation=0.;
  long double laboratoryWork=0., omittedWork=0.;
  std::array<long double,3> omittedCurrent{};
  long double representedCharge=0.;
  // The constrained assembly counts physical operator actions separately
  // from Arnoldi columns and records a paired solve if requested.
  int restarts=0,actions=0;
  double shadowFieldNorm=0.,shadowResidual=0.,shadowMatrixError=0.;
  // Integrated perturbation Poynting work flowing outward, in Gaussian
  // NORM, ordered x-low, x-high, y-low, y-high, z-low, z-high.
  std::array<long double,6> outgoingFieldWork{};
};

// Call collectively once, after the fixed mesh, ECSIM fields and mover
// have been initialized and before PIC::TimeStep. Requires the scalar
// AMPS_LINKED_COCHAIN_PUSH build. The application owns loading, inflow
// and particle boundary callbacks. PIC::TimeStep owns the push and MPI
// exchange. This backend replaces the native Maxwell step and deposit.
void Enable(const Settings& settings);
const StepReport& LastStep();

// Manufactured B1 impulse in physical Gaussian NORM coordinates. This
// entry is present only in the opt-in compact linked research build.
struct PulseSpecification {
  std::array<double,3> start,finish;
  double sign;
  int coarseCount;
  const char* fault;
  // Optional prescribed insulating sphere fixture. Paths and quadrature
  // data are read from this file by the compact verification build.
  const char* sphereInput=nullptr;
  // Number of unforced steps after the prescribed source stops. Only
  // the verification fixture can request the 512-unit endurance window.
  unsigned sphereQuietSteps=8;
  bool spherePreserveScalar=false;
  const char* sphereCheckpoint=nullptr;
  unsigned sphereSaveStep=0,sphereResumeStep=0;
};
void EnablePrescribedPulse(const Settings&,bool native,const PulseSpecification&);

// Compact loaded B1 verification owns the coefficients of the enriched
// field on the fixed bounded mesh. The source law is frozen at launch.
struct LoadedSpecification {
  int coarseCount;
  const char* source;
  const char* fault;
  // Optional immutable ID carried with the marker through MPI exchange.
  long particleIdOffset=-1;
  // Optional compact cavity seed sampled at centred physical masters in
  // Gaussian NORM. This seeds the vector part with zero scalar potential.
  // The solver projects it onto the original interior divergence rows.
  std::array<double,3> (*initialElectric)(const std::array<double,3>&)=nullptr;
};
void EnableLoadedField(const Settings&,bool native,const LoadedSpecification&);
// Research-only torus fixture. Its loaded field lives on the identified
// periodic masters; the ordinary periodic and bounded selections are separate.
void EnablePeriodicLoadedField(const Settings&,const LoadedSpecification&);
void RecordLoadedArrival(bool delivered,std::uint64_t id,double signedCharge,
                         const std::array<double,3>& face,const std::array<double,3>& endpoint,
                         const std::array<double,3>& velocity,double age);
void LoadedCellMean(const std::array<double,3>& lower,std::array<double,3>& electric,
                    std::array<double,3>& magnetic);
}

namespace PIC::FieldSolver::Electromagnetic::ECSIM::NativeAMR {
// Experimental fixed-mesh native assembly. The shared settings describe
// the same physical problem as the compact matrix-free reference.
void Enable(const BoundedCompositeNodal::Settings& settings,bool compareReference=false);
bool Enabled();
void PrepareNext();
void Step();
void Finish();
const BoundedCompositeNodal::StepReport& LastStep();
}
