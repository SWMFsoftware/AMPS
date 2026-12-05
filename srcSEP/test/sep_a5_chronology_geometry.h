#ifndef SRCSEP_TEST_SEP_A5_CHRONOLOGY_GEOMETRY_H
#define SRCSEP_TEST_SEP_A5_CHRONOLOGY_GEOMETRY_H
#include "sep_a5_material_map.h"
#include "../util/sep_material_tube_kinematics.h"
#include "../util/sep_polarized_wkb_transport.h"

namespace SEP { namespace Validation { namespace FiniteWaveEnergy { namespace A5 {
namespace PW = Turbulence::Polarized;
namespace WKB = PW::WKB;
namespace MT = FieldLine::MaterialTube;

// Reference labels [m] are measured from the fixed origin of the affine
// map. Shifting an X cell changes U.P at each of its caps. Each test deck
// must supply the endpoints even if it only exercises the spectral stage.
struct TubeDeck {
  MaterialFlow flow = MaterialFlow::Static;
  double ratePerS = 0;
  std::vector<double> faceLabelsM;
  bool spectralOnly = false; // P only; full interval also supports P.
};
struct GeometryStage {
  Transport::Status status;
  WKB::TubeInterval tube;
  std::vector<std::shared_ptr<const MT::GeometryCandidate>> geometry;
};
// Affine reference is the immutable time-zero snapshot. Epochs are plasma
// seconds. The result supplies per-face characteristic integrals from the
// analytic flow and independent cap/side sweeps from the production GCL.
GeometryStage PrepareGeometry(const TubeDeck& deck,const PW::Snapshot& origin,
                              const PW::Snapshot& before,double endS);
} } } }
#endif
