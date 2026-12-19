#ifndef ORBITER_FACET_FORCES_H
#define ORBITER_FACET_FORCES_H

namespace CutCell { class cTriangleFace; }

namespace Orbiter { namespace FacetForces {

// Set from the resolved runtime input before initialization. The default
// path does not allocate the sampler or create its files.
extern bool Enabled;

// Call once after the loaded triangles and outward normals are finalized.
// All ranks establish the same mapping from array index to native geometry.
void Init();

// Observe an existing momentum transfer from one call to the Orbiter wall
// callback. The supplied quantities are already weighted and divided by
// the particle's local time step. Each OpenMP thread owns its accumulators.
void AddHit(const CutCell::cTriangleFace &face,int species,int thread,
    const double *force,double hitRate,double gasPower);

// MPI collective, called at the same window boundary as force-history.jsonl.
void OutputAndReset(int outputNumber,long sampleLength);

} }

#endif
