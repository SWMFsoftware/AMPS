#pragma once
#include "pic.h"

// One particle's contribution to the ECSIM centre charge. The caller supplies
// the destination block (or a routable allocated periodic image) and the
// signed represented charge q_s*w_block*w_individual. Leave the volume
// normalization and reduction to the caller. The normal deposit accumulates
// charge in block order before dividing by V. Scratch trial deposition uses
// the identical AMPS stencil, including its surviving-weight normalization
// at a bounded face, without modifying live centre or particle storage.
namespace PIC::FieldSolver::Electromagnetic::ECSIM::CentreChargeShape {
template<class Add> inline void Deposit(double* x,cTreeNodeAMR<Mesh::cDataBlockAMR>* node,double charge,Add add) {
  InterpolationRoutines::CellCentered::cStencil stencil(false);
  stencil=*InterpolationRoutines::CellCentered::Linear::InitStencil(x,node);
  for (int j=0;j<stencil.Length;++j)
    add(stencil.LocalCellID[j],stencil.cell[j],stencil.Weight[j]*charge);
}
}
