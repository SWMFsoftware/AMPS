#pragma once

// Qualification option for a standalone, uniform, bounded, full-orbit
// calculation. Electromagnetic fields continue through an internal body.
// Its material model is independent of the ownership of a grid corner.
// Enable on ALL ranks before the first field solve, for both members of a
// physical OFF/ON comparison. The legacy solver uses its existing exchange.
namespace PIC::FieldSolver::Electromagnetic::ECSIM::BoundedFullOrbitFields {
inline bool enabled=false;
inline void (*observeAdvanceExchange)(bool before)=nullptr;
void Enable();
}
