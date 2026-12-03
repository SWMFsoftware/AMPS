#ifndef AMPS_ECSIM_SPATIAL_FILTER_H
#define AMPS_ECSIM_SPATIAL_FILTER_H

#include "../pic.h"
#include "filter_library.h"

namespace PIC::FieldSolver::Electromagnetic::ECSIM::SpatialFilter {

using System = cLinearSystemCornerNode<Mesh::cDataCornerNode,3,
    _PIC_STENCIL_NUMBER_,_PIC_STENCIL_NUMBER_+1,16,1,1>;

// Leave room below the independent 1e-12 SW-1 residual limit for
// rounding in the composed matrix-free action and residual replay.
inline constexpr double MaxSolveTolerance=9e-13;

// ECSIM assembly and time advance call these only for the opt-in arm.
// History fields are separate from the raw fields and raw deposit slots.
void CheckEnableStage();
void BeforeDeposit();
void CaptureMagnetization(int offset,int components);
void PrepareSolve();
double RhsCurrent(Mesh::cDataCornerNode* corner,int component);
void AddMassAction(const double* input,double* output,int length);
double DiagonalElement(System::cMatrixRow* row,int element);
void AfterSolve();
void AfterFieldUpdate();

}

#endif
