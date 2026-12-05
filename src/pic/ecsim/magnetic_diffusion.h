#ifndef AMPS_ECSIM_MAGNETIC_DIFFUSION_H
#define AMPS_ECSIM_MAGNETIC_DIFFUSION_H

#include "../pic.h"
#include <array>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::MagneticDiffusion {
using Vector = std::array<double,3>;
enum class Reconstruction { Off, PiecewiseConstant, Minmod };

// Collective startup API for the experimental, 3-D uniform periodic NEW
// laboratory-current Maxwell step. Speeds are the nonnegative fractions
// a_d/c of the solver light speed. The default is Off. Configure before
// the first ECSIM timestep, using identical settings on every MPI rank.
void Configure(Reconstruction method,const Vector& speedOverC);
bool Enabled();
const char* Name();

// Freeze a single corner E_u(B^n) for the entire solve. Publish the resulting
// centre increment dB_u=-c dt curl_h(E_u). Ampere samples theta*dB_u in its
// old-B RHS and Faraday adds the full dB_u. Both increments have Gaussian
// solver field units internally; native magnetic storage uses dB_u/B_conv.
void Prepare();
void RequireFrozen();
const Vector& Increment(Mesh::cDataCenterNode* center);
void RecordWork();

// Read-only last-step diagnostics. LowerCornerEMF indexes the corner by its
// co-indexed centre on the uniform mesh. The values returned are Gaussian E.
const Vector& LowerCornerEMF(Mesh::cDataCenterNode* center);
struct Work { long double oldField, change; };
Work LastWork();
}
#endif
