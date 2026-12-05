#ifndef AMPS_ECSIM_MAGNETIC_DIFFUSION_H
#define AMPS_ECSIM_MAGNETIC_DIFFUSION_H

#include "magnetic_reconstruction.h"
#include "../pic.h"
#include <array>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::MagneticDiffusion {
using Vector = std::array<double,3>;
enum class Reconstruction { Off, PiecewiseConstant, Minmod, MidpointConstant };

// Collective startup API for the experimental, 3-D uniform periodic NEW
// laboratory-current Maxwell step. Speeds are the nonnegative fractions
// a_d/c of the solver light speed. The default is Off. Configure before
// the first ECSIM timestep, using identical settings on every MPI rank.
// Parse a magnetic_diffusion-only runtime file on rank zero, distribute the
// validated selection and install it through the same collective API.
void ConfigureFromFile(const std::string& path);
void Configure(const Settings& settings);
void Configure(Reconstruction method,const Vector& speedOverC);
bool Enabled();
const char* Name();

// Lagged methods freeze a single corner E_u(B^n) for the solve and publish its
// centre increment dB_u=-c dt curl_h(E_u). Ampere samples theta*dB_u in its
// old-B RHS and Faraday adds the full dB_u. MidpointConstant instead recovers
// this increment from the solved electric field. All increments have Gaussian
// solver field units internally; native magnetic storage uses dB_u/B_conv.
void Prepare();
void RequireFrozen();
const Vector& Increment(Mesh::cDataCenterNode* center);
void RecordWork();

// MidpointConstant requires one spatially constant kappa = (a_d/c)*h_d/2
// in solver length units on every axis. The three routines below apply the
// sparse product to the assembled increment RHS, add its Krylov action, and
// recover the midpoint EMF before the single physical Faraday update.
bool IsMidpoint();
void TransformMidpointRhs();
void AddMidpointAction(const double* input,double* output,int length);
void RecoverMidpointEMF();

// Read-only last-step diagnostics. LowerCornerEMF indexes the corner by its
// co-indexed centre on the uniform mesh. The values returned are Gaussian E.
const Vector& LowerCornerEMF(Mesh::cDataCenterNode* center);
struct Work { long double oldField, change; };
Work LastWork();
}
#endif
