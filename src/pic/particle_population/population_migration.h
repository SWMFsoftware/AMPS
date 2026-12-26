#pragma once

namespace PIC::ParticlePopulation {
// Peer-local wire ordinal is implicit in the call sequence. The transfer
// is observed during serial MPI packing or receive allocation, never on
// mover workers. No particle data are changed and no MPI calls occur from
// this hook. The bounded caller exchanges its own diagnostic IDs only
// after the regular AMPS exchange is complete. Keep the ID bytes out of
// the checksum that determines the ordering of the numerical deposit.
inline void (*observeMigration)(int peer,long slot,bool sending)=nullptr;
}
