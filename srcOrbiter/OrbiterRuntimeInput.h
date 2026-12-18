//$Id$
//The runtime input of the Orbiter application (the drag-coefficient test, DragCoefficientTest in main.cpp):
//
//   ./amps -i FILE -case NAME
//
//FILE uses the generic AMPS runtime-input grammar (src/INPUT_FILE.md, reader src/general/input/amps_input.h).  It holds
//exactly one block 'application: orbiter':
//
//   #begin application: orbiter
//     schema = 1
//     #begin upstream                          ! the free stream injected through the boundary of the domain
//       velocity_m_s = -3000, 0, 0
//       temperature_k = 293
//       #begin species: H2O
//         number_density_m-3 = 1.5e21          ! every species of the executable
//       #end species
//     #end upstream
//     #begin time_step
//       characteristic_speed_m_s = 5000        ! the time step of a block is 0.3 (cell size)/(this speed)
//     #end time_step
//     #begin run
//       iterations = 100                       ! the run ends at the first output after this number of iterations
//       seed = 7                               ! optional: the random-number seed of the run (see below)
//     #end run
//     #begin physics: gas_surface_interaction  ! owned by src/models/surface (Surface.h)
//       ...
//     #end physics
//     #begin case: NAME                        ! named cases (AMPS::Input::ResolveCase): -case selects one
//       ...
//     #end case
//   #end application
//
//When the file has cases, -case is required; an unknown case is an error.  Every key is required except run.seed, an
//unknown key or block is an error, and the file is checked before the mesh is built.
//
//run.seed (optional, an integer in [1, 2147483647]; change 1a of studies/spacecraft_drag/CAMPAIGN_PLAN.md, WP1):
//  Without it nothing is reseeded, and the run is the same as before the key existed: in the MPI mode every process
//  keeps the generator's built-in state (std::mt19937 seeded with 42 in src/general/rnd.cpp, the same on every process),
//  in the hybrid mode main() calls rnd_seed(100).  The archived nightly references were made that way.
//  With it, MPI process r restarts its generator, before the mesh is read or built, with the seed
//      RankSeed(r) = 1 + ((seed - 1 + r) mod INT_MAX)
//  (the rule of the plate-scattering test, PlateScatteringTest.cpp), so the processes draw from distinct streams and
//  process 0 uses the seed itself.  Different seeds give statistically independent replicates of one case, which a
//  convergence or uncertainty statement needs.
//  It is refused (an input error, before the mesh is built) in two builds:
//   - the plate-scattering test, whose seed is run.wall_seed (its Run() reseeds every process with that seed);
//   - the hybrid MPI+OpenMP mode: rnd_seed() derives the seeds of the OpenMP threads of a process from the process seed
//     as seed+thread+rank*nThreads, so with the per-process seeds above a thread of one process can get the seed of
//     thread 0 of another (e.g. rank 0 thread 1 and rank 1 thread 0 both get seed+1) and the streams would repeat.

#ifndef _ORBITER_RUNTIME_INPUT_H_
#define _ORBITER_RUNTIME_INPUT_H_

#include <string>

namespace Orbiter {
  namespace RuntimeInput {
    enum class Action { Run, ListCases, ListWalls, CheckInput, CheckAll };

    // Every MPI process reads and resolves the request. Only Run installs the
    // result. Lists and preflights return their output for rank zero to print.
    bool Process(const std::string &path,const std::string &caseName,const std::string &wallName,
        Action action,std::string *output,std::string *error);

    extern bool Loaded;
    extern std::string LoadedPath,SelectedCase,SelectedWall;
    // Schema 2 hashes cover the resolved tree and the selected names.
    extern std::string ResolvedDigest;

    //run.iterations
    extern int nTotalIterations;

    //run.seed: 0 when the key is not given (nothing is reseeded), otherwise the seed in [1, INT_MAX]
    extern int Seed;

    //the seed of MPI process 'rank' for run.seed (valid only when Seed>0): 1+((Seed-1+rank) mod INT_MAX), in [1, INT_MAX]
    int RankSeed(int rank);

    //a description of the installed input (for the run log and the test result file)
    std::string Describe();
  }
}

#endif
