#include "bounded_filter_graph.h"

namespace PIC::FieldSolver::Electromagnetic::ECSIM::SpatialFilter::Library {
namespace {

void BinomialAxis(const Shape& shape,Axis seam,const Field& in,Field& out,int axis) {
  const int stride=axis==0 ? 1 : (axis==1 ? shape[0] : shape[0]*shape[1]);
  const int period=stride*shape[axis];
  const int sites=shape[0]*shape[1]*shape[2];
  const bool cut=static_cast<int>(seam)==axis;
  for (int site=0;site<sites;++site) {
    const int location=(site%period)/stride;
    // Each bulk 1-D row S_d is [1/4,1/2,1/4]. At a seam a partial
    // interval has only one vertex. Its share is returned to that vertex:
    // the two end rows have 3/4 on self and 1/4 inward. Tangential rows
    // still wrap. This cut belongs to F only; Maxwell/particle transport
    // use their ordinary periodic coordinates. The face vertex at zero
    // is represented once on its positive side.
    const int left=location==0 ? (cut ? site : site+period-stride) : site-stride;
    const int right=location+1==shape[axis] ? (cut ? site : site+stride-period) : site+stride;
    for (int d=0;d<3;++d) {
      const int at=3*site+d;
      // Taking differences first preserves uniform fields exactly.
      out[at]=in[at]+0.25*((in[3*left+d]-in[at])+(in[3*right+d]-in[at]));
    }
  }
}

void CompensatedBinomial(const Shape& shape,Axis seam,const Field& input,
                         Field& output,Field& once,Field& work) {
  // S=S_z S_y S_x; F=2S-S^2. The periodic Fourier symbol of S is
  // product_d cos^2(k_d h_d/2). F suppresses a grid checkerboard while
  // its long-wave attenuation starts at fourth order. At a cut the
  // one-sided rows still give a symmetric, constant-preserving S, with
  // spectrum in [0,1]. F is therefore a contraction in the volume norm
  // on either lattice. Its signed taps can still overshoot locally.
  BinomialAxis(shape,seam,input,once,0);
  BinomialAxis(shape,seam,once,work,1);
  BinomialAxis(shape,seam,work,once,2);
  BinomialAxis(shape,seam,once,work,0);
  BinomialAxis(shape,seam,work,output,1);
  BinomialAxis(shape,seam,output,work,2);
  for (std::size_t i=0;i<input.size();++i) output[i]=once[i]+(once[i]-work[i]);
}

// Adding a self-adjoint fixed-grid kernel requires a Kind and a row here.
// The periodic and flat-seam entries share directional sweeps. The bounded
// entry builds the centre/corner graphs from the actual box and sphere.
// Only FullPeriodic uses the translation-invariant current/diagonal shortcut.
constexpr Entry entries[]{
  {Kind::Off,"off",false,Assembly::OrderedAdjoint,nullptr},
  {Kind::FullPeriodic,"full-periodic",false,Assembly::PeriodicCompact,CompensatedBinomial},
  {Kind::FlatSeam,"flat-seam",true,Assembly::OrderedAdjoint,CompensatedBinomial},
  {Kind::BoundedBody,"bounded-body",false,Assembly::OrderedAdjoint,nullptr,MakeBoundedGraph}
};
}

const Entry* Find(Kind kind) {
  for (const auto& entry:entries) if (entry.kind==kind) return &entry;
  return nullptr;
}

const Entry* Find(std::string_view name) {
  for (const auto& entry:entries) if (entry.name==name) return &entry;
  return nullptr;
}

const char* AxisName(Axis axis) {
  switch (axis) {
    case Axis::None: return "none";
    case Axis::X: return "x";
    case Axis::Y: return "y";
    case Axis::Z: return "z";
  }
  return nullptr;
}

const char* Validate(Settings settings) {
  const auto* entry=Find(settings.kind);
  if (!entry) return "unknown ECSIM spatial filter";
  if (!AxisName(settings.axis)) return "invalid ECSIM seam axis; expected x, y or z";
  if (entry->needsAxis && settings.axis==Axis::None) return "this filter requires seam_axis = x, y or z";
  if (!entry->needsAxis && settings.axis!=Axis::None) return "seam_axis is only valid for a filter with a seam";
  return nullptr;
}
}
