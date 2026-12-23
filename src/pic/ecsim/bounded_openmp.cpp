#include "../pic.h"
#include "bounded_openmp.h"
#include "../../general/input/amps_input.h"

#include <algorithm>
#include <charconv>
#include <cstdio>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::BoundedOpenMP {

AMPS::Input::Status ParseBlock(const AMPS::Input::Block& block,Settings& selection) {
  namespace In=AMPS::Input;
  if(block.Label()!="bounded_openmp: ecsim")
    return In::ErrorAt(block.begin,"expected #begin bounded_openmp: ecsim");
  const auto* mode=block.Find("mode");
  const auto* field=block.Find("operator");
  const auto* deposit=block.Find("deposit");
  const auto* mover=block.Find("mover");
  const auto* gather=block.Find("gather");
  const auto* assembly=block.Find("assembly");
  const auto* fieldThreads=block.Find("field_threads");
  const auto* diagnostics=block.Find("diagnostics");
  const auto* chunks=block.Find("krylov_vectors");
  const auto* shape=block.Find("shape");
  const auto* curl=block.Find("curl");
  const auto* order=block.Find("particle_order");
  const auto* partition=block.Find("field_partition");
  const auto* sums=block.Find("field_sums");
  if(!mode || !field || !deposit || !mover || !diagnostics || !block.blocks.empty() ||
     block.assignments.size()!=std::size_t(5+bool(chunks)+bool(shape)+bool(curl)+bool(order)+bool(gather)+bool(assembly)+bool(fieldThreads)+bool(partition)+bool(sums)) ||
     (mode->value!="reference" && mode->value!="hybrid") ||
     (field->value!="serial" && field->value!="threaded") ||
     (deposit->value!="serial" && deposit->value!="cells") ||
     (gather && gather->value!="serial" && gather->value!="samples") ||
     (assembly && assembly->value!="serial" && assembly->value!="threaded") ||
     (mover->value!="blocks" && mover->value!="cells") ||
     (diagnostics->value!="summary" && diagnostics->value!="trace" && diagnostics->value!="witness") ||
     (chunks && chunks->value!="serial" && chunks->value!="fixed_chunks") ||
     (shape && shape->value!="ordered-map" && shape->value!="compact") ||
     (curl && curl->value!="ordered-map" && curl->value!="packed") ||
     (order && order->value!="exchange" && order->value!="sorted") ||
     (partition && partition->value!="replicated" && partition->value!="distributed" && partition->value!="owned") ||
     (sums && sums->value!="allreduce" && sums->value!="ordered" && sums->value!="owner"))
    return In::ErrorAt(block.begin,"unsupported bounded_openmp: ecsim settings");
  Settings parsed{mode->value=="hybrid" ? Mode::Hybrid : Mode::Reference,
      field->value=="threaded",deposit->value=="cells",mover->value=="cells",
      diagnostics->value=="summary" ? Diagnostics::Summary :
      diagnostics->value=="trace" ? Diagnostics::Trace : Diagnostics::Witness,
      chunks && chunks->value=="fixed_chunks",
      shape && shape->value=="compact",curl && curl->value=="packed"};
  parsed.gatherSamples=gather && gather->value=="samples";
  parsed.threadedAssembly=assembly && assembly->value=="threaded";
  parsed.fieldThreads=0; // Omitted value inherits the mover team size.
  if(fieldThreads) {
    const char* first=fieldThreads->value.data();
    const char* end=first+fieldThreads->value.size();
    const auto read=std::from_chars(first,end,parsed.fieldThreads);
    if(read.ec!=std::errc{} || read.ptr!=end || parsed.fieldThreads<1)
      return In::ErrorAt(fieldThreads->where,"field_threads requires a positive decimal integer",fieldThreads->text);
  }
  parsed.sortedParticles=order && order->value=="sorted";
  // field_partition = owned keeps the distributed partition objects (the
  // reference path and the parts of the step not yet owned).
  parsed.ownedField=partition && partition->value=="owned";
  parsed.distributedField=partition && (partition->value=="distributed" || parsed.ownedField);
  // field_sums = owner keeps the ordered vector sums and adds owner-blocked
  // scalar sums (Settings::ownerSums).
  parsed.ownerSums=sums && sums->value=="owner";
  parsed.orderedSums=sums && (sums->value=="ordered" || parsed.ownerSums);
  if(parsed.orderedSums && !parsed.distributedField)
    return In::ErrorAt(sums->where,"field_sums = ordered or owner requires field_partition = distributed or owned",
                       sums->text);
  if(parsed.ownedField && !parsed.ownerSums)
    return In::ErrorAt(partition->where,"field_partition = owned requires field_sums = owner",partition->text);
  if(parsed.ownedField) {
    // Stage 3 (design section 9): field_partition = owned admits only the
    // configuration that is tested. Each refusal names its key; a key that
    // may be absent is refused only when present with another value.
    const auto require=[&](const In::Assignment* key,bool ok,const char* message) -> In::Status {
      if(ok) return {};
      return key ? In::ErrorAt(key->where,message,key->text) : In::ErrorAt(partition->where,message,partition->text);
    };
    const In::Status checks[]{
      require(mode,mode->value=="reference","field_partition = owned requires mode = reference"),
      require(field,field->value=="serial","field_partition = owned requires operator = serial"),
      require(deposit,deposit->value=="serial","field_partition = owned requires deposit = serial"),
      require(gather,!gather || gather->value=="serial","field_partition = owned requires gather absent or serial"),
      require(assembly,!assembly || assembly->value=="serial",
               "field_partition = owned requires assembly absent or serial"),
      require(mover,mover->value=="blocks","field_partition = owned requires mover = blocks"),
      require(chunks,!chunks || chunks->value=="serial",
               "field_partition = owned requires krylov_vectors absent or serial"),
      require(shape,shape && shape->value=="compact","field_partition = owned requires shape = compact"),
      require(curl,curl && curl->value=="packed","field_partition = owned requires curl = packed")};
    for(const auto& check:checks) if(!check.ok()) return check;
  }
  selection=parsed;
  return {};
}

// Keep the execution policy separate from the application's physical
// settings and from the GMRES options. Use an explicit MPI integer record
// for flags and enum values instead of sending C++ layout or padding.
void BroadcastSettings(Settings& selection) {
  int wire[]{static_cast<int>(selection.mode),static_cast<int>(selection.diagnostics),
      selection.threadedOperator,selection.cellDeposit,selection.cellMover,
      selection.fixedChunks,selection.compactShape,selection.packedCurl,
      selection.gatherSamples,selection.threadedAssembly,selection.sortedParticles,
      // field_partition: 0 replicated, 1 distributed, 2 owned.
      selection.fieldThreads,selection.ownedField ? 2 : int(selection.distributedField),
      // field_sums: 0 allreduce, 1 ordered, 2 owner.
      selection.ownerSums ? 2 : int(selection.orderedSums)};
  MPI_Bcast(wire,14,MPI_INT,0,MPI_GLOBAL_COMMUNICATOR);
  if(wire[0]<0 || wire[0]>static_cast<int>(Mode::Hybrid) ||
     wire[1]<0 || wire[1]>static_cast<int>(Diagnostics::Witness) ||
     std::any_of(wire+2,wire+11,[](int flag){return flag!=0 && flag!=1;}) || wire[11]<0 ||
     wire[12]<0 || wire[12]>2 || wire[13]<0 || wire[13]>2 || (wire[13] && !wire[12]) ||
     (wire[12]==2 && wire[13]!=2))
    exit(__LINE__,__FILE__,"ECSIM_BOUNDED_OPENMP_INVALID_SELECTION");
  selection={static_cast<Mode>(wire[0]),bool(wire[2]),bool(wire[3]),bool(wire[4]),
      static_cast<Diagnostics>(wire[1]),bool(wire[5]),bool(wire[6]),bool(wire[7]),
      bool(wire[8]),bool(wire[9]),wire[11],bool(wire[10]),wire[12]!=0,wire[13]!=0,wire[13]==2,wire[12]==2};
}

void Configure(const Settings& selection) {
  if(selection.mode==Mode::Absent) return;
  int provided=0,mainThread=0;
  MPI_Query_thread(&provided);
  MPI_Is_thread_main(&mainThread);
  const int threads=PIC::nTotalThreadsOpenMP;
  int minimum=threads,maximum=threads;
  MPI_Allreduce(MPI_IN_PLACE,&minimum,1,MPI_INT,MPI_MIN,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(MPI_IN_PLACE,&maximum,1,MPI_INT,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  const bool fieldWorkers=selection.threadedOperator || selection.cellDeposit ||
      selection.gatherSamples || selection.threadedAssembly;
  const int fieldThreads=selection.fieldThreads>0 ? selection.fieldThreads : threads;
  bool valid=minimum==maximum && mainThread && !selection.fixedChunks;
  if(selection.mode==Mode::Reference)
    valid=valid && threads==1 && !selection.cellMover && !fieldWorkers;
  else {
    valid=valid && provided>=MPI_THREAD_FUNNELED &&
      _COMPILATION_MODE_==_COMPILATION_MODE__HYBRID_ &&
      _PIC__OPENMP_THREAD_SPLIT_MODE_==_PIC__OPENMP_THREAD_SPLIT_MODE__BLOCKS_ &&
      _PIC_TEMP_PARTICLE_LIST_MODE_==_PIC_TEMP_PARTICLE_LIST_MODE__UNIQUE_ &&
      _PIC_DYNAMIC_LOAD_BALANCING_MODE_!=_PIC_DYNAMIC_LOAD_BALANCING_EXECUTION_TIME_ &&
      _PIC_PARTICLE_TRACKER_MODE_==_PIC_MODE_OFF_;
#if defined(_OPENMP)
    valid=valid && !omp_get_dynamic() && omp_get_max_active_levels()==1;
    if(fieldWorkers) {
      valid=valid && fieldThreads>1 && fieldThreads<=omp_get_num_procs() &&
          fieldThreads<=omp_get_thread_limit() && omp_get_level()==0;
      int actual=0;
      if(valid) {
        #pragma omp parallel num_threads(fieldThreads)
        {
          #pragma omp master
          actual=omp_get_num_threads();
        }
      }
      valid=valid && actual==fieldThreads;
    }
#else
    valid=false;
#endif
  }
  int bad=!valid;
  MPI_Allreduce(MPI_IN_PLACE,&bad,1,MPI_INT,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  if(bad) exit(__LINE__,__FILE__,"ECSIM_BOUNDED_OPENMP_UNQUALIFIED_CONFIGURATION");
  settings=selection;
  settings.fieldThreads=fieldWorkers ? fieldThreads : 1;
  // The production exchange sorter is shared by the serial and hybrid
  // arms. A witness can fix list order before either arm begins loading.
  if(selection.sortedParticles) PIC::Parallel::DeterministicParticleExchangeOrder=true;
  if(!PIC::ThisThread)
    std::printf("ECSIM_BOUNDED_PARTICLE_ORDER sorted=%d\n",
                int(PIC::Parallel::DeterministicParticleExchangeOrder));
  char library[MPI_MAX_LIBRARY_VERSION_STRING]{};
  int length=0;
  MPI_Get_library_version(library,&length);
  std::printf("BOUNDED_OPENMP rank=%d world=%d workers=%d mode=%s mover=%s "
              "operator=%s deposit=%s krylov_vectors=serial shape=%s curl=%s gather=%s "
              "assembly=%s field_workers=%d field_partition=%s field_sums=%s mpi=%.*s\n",
              PIC::ThisThread,PIC::nTotalThreads,threads,Hybrid() ? "hybrid" : "reference",
              selection.cellMover ? "cells" : "blocks",selection.threadedOperator ? "threaded" : "serial",
              selection.cellDeposit ? "cells" : "serial",selection.compactShape ? "compact" : "ordered-map",
              selection.packedCurl ? "packed" : "ordered-map",selection.gatherSamples ? "samples" : "serial",
              selection.threadedAssembly ? "threaded" : "serial",settings.fieldThreads,
              selection.ownedField ? "owned" : selection.distributedField ? "distributed" : "replicated",
              selection.ownerSums ? "owner" : selection.orderedSums ? "ordered" : "allreduce",length,library);
}

}
