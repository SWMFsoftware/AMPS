#include "population_controller.h"
#include "pic.h"
#include <cmath>
#include <cstring>
#include <limits>
#include <new>

namespace PIC::ParticlePopulation {
namespace {
using Count=std::uint64_t;

Count Bits(double v) {
  static_assert(sizeof(v)==sizeof(Count),"population controller expects binary64");
  Count bits;
  std::memcpy(&bits,&v,sizeof(bits));
  return bits;
}

// These are small fixed-size reductions, even for the native owned layout.
// Each field has an explicit wire type. Never transmit a padded C++ object.
template<std::size_t N>
void Reduce(const Count (&local)[N], Count (&global)[N], MPI_Op op) {
  MPI_Allreduce(local,global,N,MPI_UINT64_T,op,MPI_GLOBAL_COMMUNICATOR);
}
}

OwnerReport OwnerController::Run(const OwnerRequest& request,OwnerPlanner& planner) noexcept {
  OwnerReport report;
  report.step=request.step;
  const auto& step=report.step;
  std::unique_ptr<Detail::PreparedOwner> prepared;
  const Count limit=std::numeric_limits<Count>::max();
  // Detect an inconsistent mode as well as mismatched push or geometry.
  // Otherwise one rank might shadow while a peer modifies the next response.
  Count identity[]{step.push,step.meshEpoch,step.ownerEpoch,step.populationEpoch,
                   Count(request.mode),request.configuration,Count(nTotalSpecies),
                   Bits(request.lengthUnitM),Bits(request.numberUnit),Bits(request.referenceVelocityPerUnit)};
  decltype(identity) minimum{}, maximum{};
  Reduce(identity,minimum,MPI_MIN);
  Reduce(identity,maximum,MPI_MAX);
  if (std::memcmp(minimum,maximum,sizeof(minimum))) report.localError=OwnerError::Disagreement;
  else if (!request.exchangeComplete || !request.claimsComplete) report.localError=OwnerError::UnfinishedPush;
  else if (request.mode!=OwnerMode::Shadow && request.mode!=OwnerMode::IsolatedCommit)
    report.localError=OwnerError::Unsupported;
  else if (!step.push || step.push==limit || step.populationEpoch==limit ||
           (initialized && (step.push!=previous.push+1 ||
             step.populationEpoch!=previous.populationEpoch+1 ||
             step.meshEpoch!=previous.meshEpoch || step.ownerEpoch!=previous.ownerEpoch ||
             request.configuration!=configuration || request.localMeshRevision!=localMeshRevision)))
    report.localError=OwnerError::Stale;
  else try {
    prepared=Detail::PrepareOwner(request,planner,report);
    if (!prepared) throw OwnerError::Unsupported;
    // Even rank totals must fit the global receipt. Conservatively bound
    // each operand before the sum, including the planner's refusal counters.
    const auto& a=report.local;
    const Count bound=limit/Count(PIC::nTotalThreads);
    for (Count n:{a.before,a.arrivals,a.added,a.removed,a.refused,a.cells,Count(report.localMaximum)})
      if (n>bound) throw OwnerError::Count;
    const auto maxWeight=std::numeric_limits<long double>::max()/PIC::nTotalThreads;
    for (const auto& s:report.localSpecies)
      for (long double w:{s.weightBefore,s.weightAfter,s.arrivalWeight})
        if (!std::isfinite(w) || w>maxWeight) throw OwnerError::Count;
  }
  catch (OwnerError cause) {
    // A callback cannot issue a commit token by throwing a success value.
    report.localError=cause>OwnerError::None && cause<=OwnerError::Exception ?
                      cause : OwnerError::Exception;
  }
  catch (const std::bad_alloc&) { report.localError=OwnerError::Allocation; }
  catch (...) { report.localError=OwnerError::Exception; }

  // A locally invalid plan never returns early. No local error path can
  // leave another rank blocked in a sum or, worse, admitting a partial edit.
  int error=int(report.localError),globalError=0;
  MPI_Allreduce(&error,&globalError,1,MPI_INT,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  report.error=OwnerError(globalError);
  MPI_Allreduce(&report.transientSlots,&report.globalPeakDemand,1,MPI_UINT64_T,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  if (globalError) return report;
  auto& a=report.local;
  Count values[]{a.before,a.arrivals,a.added,a.removed,a.refused,a.cells,Count(report.localMaximum)};
  decltype(values) totals{};
  Reduce(values,totals,MPI_SUM);
  report.global={totals[0],totals[1],totals[2],totals[3],totals[4],totals[5]};
  report.globalMaximum=totals[6];
  for (int s=0;s<nTotalSpecies;++s) {
    const auto& input=report.localSpecies[s];
    Count counts[]{input.before,input.after,input.arrivals},sum[3]{};
    Reduce(counts,sum,MPI_SUM);
    long double weight[]{input.weightBefore,input.weightAfter,input.arrivalWeight},result[3]{};
    MPI_Allreduce(weight,result,3,MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    report.globalSpecies[s]={sum[0],sum[1],sum[2],result[0],result[1],result[2]};
  }
  if (request.mode==OwnerMode::Shadow) return report;

  // The sole commit path is immediately below unanimous admission. No user
  // callback, worker, new scratch allocation or mutable plan crosses it.
  // The owner has already validated all links, storage and the *ordered*
  // allocation prefix. An unexpected postcondition failure is terminal.
  const int failed=!prepared->ApplyAndVerify();
  int anyFailure=0;
  MPI_Allreduce(&failed,&anyFailure,1,MPI_INT,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  if (anyFailure) {
    std::fputs("population owner: terminal post-commit storage inconsistency\n",stderr);
    MPI_Abort(MPI_GLOBAL_COMMUNICATOR,1);
    std::abort();
  }
  initialized=true;
  previous=step;
  localMeshRevision=request.localMeshRevision;
  configuration=request.configuration;
  report.committed=true;
  return report;
}
}
