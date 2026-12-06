#pragma once

// Corner ownership for a standalone, uniform, bounded full-orbit calculation.
// The outer-face field callbacks set the physical BC. An internal particle
// sphere leaves the Cartesian Maxwell grid filled on both sides. Enable on
// all ranks before the first field solve in both arms of a paired comparison.
//
// After a solve/callback, copy both three-component E buffers from each
// physical corner owner to its replicas. The theta-level field enters
// Faraday's curl and the particle kick. The advanced current-slot value is
// E^(n+1) = [E^(n+theta) - (1-theta) E^n]/theta and is used next cycle.
// Summing boundary values or sending the upper corner from two neighbours
// could replace a fresh value with the other block's stale copy. Select
// indices [0,N) on each block axis and also N at the physical high face,
// independently per axis so that outer edges and vertices have an owner.
// This exchange carries six doubles per published corner; charge, Jhat,
// the mass matrix and centre B follow their own storage/exchange paths.
namespace PIC::FieldSolver::Electromagnetic::ECSIM::BoundedFullOrbitFields {
inline bool enabled=false;
inline void (*observeAdvanceExchange)(bool before)=nullptr;
void Enable();
}
