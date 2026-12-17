//$Id$
//The machine-readable force record of the Orbiter application (change 1c of studies/spacecraft_drag/CAMPAIGN_PLAN.md, WP1).
//
//At every output of the drag sampling (Orbiter::Sampling::DragCoefficient::PrintOutputFile(), Orbiter.cpp) MPI process 0
//writes the sample that has just ended as one JSON object:
//
//   PT/plots/force.json            the last sample (replaced at every output; written to force.json.tmp and renamed, so a
//                                  reader never sees a partial file)
//   PT/plots/force-history.jsonl   every sample of the run, one JSON object per line (emptied at the first output of a run)
//   PT/plots/force-components.jsonl
//                                  matching output numbers, local-normal and tangential force vectors in the mesh
//                                  frame [N], with the signed translational kinetic power gained by gas and wall [W]
//
//What a record holds (schema "amps-orbiter-force-record/1"; all values SI; numbers with 17 significant digits, a value that
//is not finite is written as null):
//   - the sample: output number, length in iterations L, MPI processes and OpenMP threads, the run seed (run.seed and the
//     rule of the per-process seeds, or null when the run was not reseeded), the runtime input and case;
//   - the gas-surface interaction (the model of every species and the wall temperature) when a runtime input was loaded;
//   - the inflow of the sample: the upstream velocity vector and speed, the temperature, the total mass density and, per
//     species, the number density and the mass that the executable uses;
//   - the projected area that the drag coefficient uses (Orbiter::CalculateProjectionArea(): a 2000x2000 pixel map of the
//     faces projected along the upstream velocity);
//   - per species and in total: the number of hits, the hit rate [1/s], the sum over the sample of the momentum transfer
//     rates (momentum_rate_sum_N: the "dp/dt" that the text outputs print), the sum of their absolute values (the scale of
//     the round-off), the force on the body F = momentum_rate_sum/L [N], its statistical covariance and standard
//     deviations, the drag F.U/|U| and its standard deviation; in total also Cd and sigma_Cd exactly as printed.
//
//Frame: the Cartesian axes of the surface mesh as AMPS reads it (after SurfaceMeshScalingFactor), i.e. the body axes of the
//mesh. The force is the force exerted by the gas on the body: the momentum gained by the surface per unit time.
//
//Statistical uncertainty: the covariance is (sum over the hits of dp_i dp_j)/L^2, with dp the momentum transfer rate of one
//hit. It is the variance of the sample mean when the hits are independent events (a compound Poisson process), which holds
//when no model molecule hits the body twice, e.g. for a convex body in free-molecular flow. For a concave body (a molecule
//can hit it again after re-emission) the hits of one molecule are correlated and the value is an estimate only; replicate
//runs with different run.seed (OrbiterRuntimeInput.h) give a model-free one.
//
//The total is taken from the existing accumulators (DragCoefficient::dpX... in Orbiter.h), so it equals the text outputs;
//the per-species values are the sums of change 1b. The sum over the species equals the total to round-off, which
//srcOrbiter/test/sphere_drag_check.py checks with the bound gamma_N sum|dp| (N the number of additions).
//In force-components.jsonl, abs_normal_force_N and abs_tangential_force_N give mean sums of absolute contributions
//for the analogous closure check. They are distinct from either the vector magnitude or the absolute component
//of the net force. The associated gas and wall powers concern translational kinetic energy transfer only.
//
//Failure behaviour: if a file cannot be written, the run stops (exit()), because a missing record would silently lose the
//result that the study's tables are made from.

#ifndef _ORBITER_FORCE_RECORD_H_
#define _ORBITER_FORCE_RECORD_H_

namespace Orbiter {
  namespace Sampling {
    namespace DragCoefficient {
      namespace ForceRecord {
        //one sample, as PrintOutputFile() has reduced it on MPI process 0
        struct cSample {
          int OutputNumber;               //the output number (nfile of PrintOutputFile)
          long int SampleLength;          //L: the number of iterations of the sample
          double MomentumRateSum[3];      //sum over the sample of the momentum transfer rates, all species [N] (dpX,dpY,dpZ)
          double DpProjection2Sum;        //sum over the hits of (dp.U/|U|)^2, all species [N^2] (dpProjection2)
          double HitRate;                 //the hit rate averaged over the sample, all species [1/s] (Flux/L)
          long int HitCounter;            //the number of hits counted by the existing int counter (ModelParticleCounter)
          double DragForce;               //U.MomentumRateSum/(|U| L) [N], as printed ("dpProjection")
          double Cd,CdSigma;              //the drag coefficient and its standard deviation, as printed
          double MassDensity;             //the total upstream mass density [kg/m^3]
          double ProjectionArea;          //the projected area used by Cd [m^2]
          const double *SpeciesSums;      //the per-species sums of all processes: [spec*nSpeciesSumFields+field] (Orbiter.h)
          const long long *SpeciesHits;   //the per-species numbers of hits of all processes: [spec]
        };

        //write the record of the sample (MPI process 0 only; not collective)
        void Write(const cSample &sample);

        // Append force-components.jsonl on rank zero. The output number and sample length match the
        // corresponding force-history.jsonl entry. The component sums in mesh axes are divided by
        // the number of iterations of this window to report mean force [N] and energy transfer [W].
        void WriteComponents(int outputNumber,long int sampleLength,const double *componentSums);
      }
    }
  }
}

#endif
