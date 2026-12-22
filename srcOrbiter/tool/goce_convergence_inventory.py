"""Source transforms for the isolated GOCE particle-accounting diagnostic build."""

from pathlib import Path

INVENTORY_PREFIX = "GOCE_CONVERGENCE_INVENTORY "
SAMPLE_PREFIX = "GOCE_CONVERGENCE_SAMPLE_COUNT "
MAIN = Path("srcOrbiter/main.cpp")
BND = Path("srcOrbiter/BoundaryInjection.cpp")
MOVER = Path("src/pic/pic_mover_force_free_cut_surface.cpp")
SAMPLING = Path("srcOrbiter/Orbiter.cpp")
BUFFER = Path("src/pic/pic_pbuffer.cpp")
GENERATED_PATHS = {MAIN: Path("build/main/main.cpp"), BND: Path("build/main/BoundaryInjection.cpp"),
                   MOVER: Path("build/pic/pic_mover_force_free_cut_surface.cpp"), SAMPLING: Path("build/main/Orbiter.cpp"),
                   BUFFER: Path("build/pic/pic_pbuffer.cpp")}


def once(raw, anchor, insert):
    if raw.count(anchor) != 1:
        raise ValueError(f"Expected one study instrumentation anchor {anchor!r}")
    return raw.replace(anchor, insert)


RECORD = br'''namespace GoceConvergenceInventory {
  static_assert(_COMPILATION_MODE_ == _COMPILATION_MODE__MPI_, "GOCE inventory needs one thread per rank");
  static_assert(_PIC_PARTICLE_DOMAIN_BOUNDARY_INTERSECTION_PROCESSING_MODE_ ==
                _PIC_PARTICLE_DOMAIN_BOUNDARY_INTERSECTION_PROCESSING_MODE__DELETE_, "GOCE inventory expects escape");
  long int reflected_offset=-1;
  unsigned long long first_reflections=0,reflected_escapes=0,reflected_absorbed=0;
  unsigned long long injected=0,initial=0;
  unsigned long long injected_by_species[PIC::nTotalSpecies]={};
  unsigned long long escaped_by_species[PIC::nTotalSpecies]={};
  unsigned long long absorbed_by_species[PIC::nTotalSpecies]={};

  void CheckLayout() {
    const long int alignment=alignof(int);
    const long int native_source=((reflected_offset+alignment-1)/alignment)*alignment;
    const long int source=Exosphere::Sampling::ParticleData_SourceProcessID_Offset;
    const long int origin=Exosphere::Sampling::ParticleData_OriginSurfaceElementNumber_Offset;
    const long int record=PIC::ParticleBuffer::GetParticleDataLength();
    // In this D3 configuration the native exosphere fields align after the
    // base particle data. Reserve one existing padding byte and prove that
    // the native offsets and serialized record length were not shifted.
    if (reflected_offset<0 || reflected_offset<static_cast<long int>(_PIC_PARTICLE_DATA__FULL_DATA_LENGTH_) || reflected_offset>=native_source ||
        source!=native_source || origin!=source+sizeof(int) || record!=origin+sizeof(int)) {
      exit(__LINE__,__FILE__,"The GOCE inventory marker is not in unchanged native particle padding");
    }
    if (PIC::ThisThread==0) printf("GOCE_CONVERGENCE_LAYOUT {\"reflected_marker_offset\":%ld,\"source_process_offset\":%ld,\"origin_surface_offset\":%ld,\"particle_record_bytes\":%ld}\n",
        reflected_offset,source,origin,record);
  }

  long int CountInjection(cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node) {
    const long int count=Orbiter::UpstreamBC::BoundingBoxInjection(node);
    injected+=count;
    return count;
  }

  void Write() {
    unsigned long long remaining_reflected=0;
    unsigned long long remaining_by_species[PIC::nTotalSpecies]={};
    for (long int p=0;p<PIC::ParticleBuffer::GetMaxNPart();p++) {
      if (PIC::ParticleBuffer::IsParticleAllocated(p)) {
        const auto* data=PIC::ParticleBuffer::GetParticleDataPointer(p);
        remaining_reflected+=(data[reflected_offset]!=0);
        remaining_by_species[PIC::ParticleBuffer::GetI(p)]++;
      }
    }
    const unsigned long long local[]={initial,injected,static_cast<unsigned long long>(PIC::ParticleBuffer::GetAllPartNum()),
        first_reflections,reflected_escapes,reflected_absorbed,remaining_reflected};
    unsigned long long global[7]={};
    MPI_Reduce(local,global,7,MPI_UNSIGNED_LONG_LONG,MPI_SUM,0,MPI_GLOBAL_COMMUNICATOR);
    unsigned long long local_species[4*PIC::nTotalSpecies]={},global_species[4*PIC::nTotalSpecies]={};
    for (int s=0;s<PIC::nTotalSpecies;s++) {
      local_species[4*s]=injected_by_species[s];
      local_species[4*s+1]=escaped_by_species[s];
      local_species[4*s+2]=absorbed_by_species[s];
      local_species[4*s+3]=remaining_by_species[s];
    }
    MPI_Reduce(local_species,global_species,4*PIC::nTotalSpecies,MPI_UNSIGNED_LONG_LONG,MPI_SUM,0,MPI_GLOBAL_COMMUNICATOR);
    if (PIC::ThisThread==0) {
      printf("GOCE_CONVERGENCE_INVENTORY {\"initial\":%llu,\"injected\":%llu,\"remaining\":%llu,\"first_reflections\":%llu,\"reflected_escapes\":%llu,\"reflected_absorbed\":%llu,\"remaining_reflected\":%llu,\"species\":[",
          global[0],global[1],global[2],global[3],global[4],global[5],global[6]);
      for (int s=0;s<PIC::nTotalSpecies;s++) {
        printf("%s{\"name\":\"%s\",\"injected\":%llu,\"escaped\":%llu,\"absorbed\":%llu,\"remaining\":%llu}",
            s ? "," : "",PIC::MolecularData::GetChemSymbol(s),global_species[4*s],global_species[4*s+1],
            global_species[4*s+2],global_species[4*s+3]);
      }
      printf("]}\n");
    }
  }
}

'''
EXTERN = b"""namespace GoceConvergenceInventory {
  extern long int reflected_offset;
  extern unsigned long long injected_by_species[PIC::nTotalSpecies];
}

"""
MOVER_EXTERN = b"""namespace GoceConvergenceInventory {
  extern long int reflected_offset;
  extern unsigned long long first_reflections,reflected_escapes,reflected_absorbed;
  extern unsigned long long escaped_by_species[PIC::nTotalSpecies],absorbed_by_species[PIC::nTotalSpecies];
}

"""


def instrument_main(raw):
    anchor = b"namespace DragCoefficientTest {\n"
    raw = once(raw, anchor, RECORD + anchor)
    anchor = b"  PIC::Init_BeforeParser();\n"
    raw = once(raw, anchor, anchor + b"  PIC::ParticleBuffer::RequestDataStorage(GoceConvergenceInventory::reflected_offset,1);\n")
    raw = once(raw, b"PIC::BC::userDefinedBoundingBlockInjectionFunction=Orbiter::UpstreamBC::BoundingBoxInjection;",
               b"PIC::BC::userDefinedBoundingBlockInjectionFunction=GoceConvergenceInventory::CountInjection;")
    anchor = b"    PIC::DataOutputFileNumber=0;\n"
    raw = once(raw, anchor, b"    GoceConvergenceInventory::CheckLayout();\n"
                           b"    GoceConvergenceInventory::initial=PIC::ParticleBuffer::GetAllPartNum();\n" + anchor)
    anchor = b"    //output the particle statistics for the nightly tests\n"
    return once(raw, anchor, b"    GoceConvergenceInventory::Write();\n" + anchor)


def instrument_boundary(raw):
    anchor = b'#include "pic.h"\n'
    raw = once(raw, anchor, anchor + b"\n" + EXTERN)
    anchor = b"           PIC::ParticleBuffer::SetIndividualStatWeightCorrection(1.0,newParticleData);\n"
    return once(raw, anchor, anchor + b"           newParticleData[GoceConvergenceInventory::reflected_offset]=0;\n"
                                   b"           GoceConvergenceInventory::injected_by_species[spec]++;\n")


def instrument_mover(raw):
    anchor = b"namespace PIC {\n"
    raw = once(raw, anchor, MOVER_EXTERN + anchor)
    anchor = b"          Count(Diag::Counters.Absorbed);\n"
    raw = once(raw, anchor, anchor + b"          Count(GoceConvergenceInventory::absorbed_by_species[spec]);\n"
                               b"          if (ParticleData[GoceConvergenceInventory::reflected_offset])\n"
                               b"            Count(GoceConvergenceInventory::reflected_absorbed);\n")
    # The event counts as a first reflection only after the callback has
    # returned an outgoing velocity accepted by the existing mover.
    anchor = b"      lastFace=face;\n      continue;\n"
    raw = once(raw, anchor, b"      if (!ParticleData[GoceConvergenceInventory::reflected_offset]) {\n"
                           b"        ParticleData[GoceConvergenceInventory::reflected_offset]=1;\n"
                           b"        Count(GoceConvergenceInventory::first_reflections);\n"
                           b"      }\n\n" + anchor)
    anchor = b"      if (Diag::ReportDomainBoundary) Report(\"the particle leaves the domain\",ptr,x,v,xStart,vStart);\n"
    return once(raw, anchor, b"      Count(GoceConvergenceInventory::escaped_by_species[spec]);\n"
                             b"      if (ParticleData[GoceConvergenceInventory::reflected_offset])\n"
                             b"        Count(GoceConvergenceInventory::reflected_escapes);\n" + anchor)


def instrument_sampling(raw):
    anchor = b"  MPI_Reduce(ComponentSums,ComponentSumsTotal.data(),nComponentFields,MPI_DOUBLE,MPI_SUM,0,MPI_GLOBAL_COMMUNICATOR);\n"
    # TimeStep samples before moving the next particles. Compare cumulative
    # events at this exact boundary, not after the final call returns.
    return once(raw, anchor, anchor + br'''
  PIC::Mover::ForceFreeCutSurfaceDiagnostics::cCounters mover_at_sample;
  PIC::Mover::ForceFreeCutSurfaceDiagnostics::Reduce(mover_at_sample);
  if (PIC::ThisThread==0) printf("GOCE_CONVERGENCE_SAMPLE_COUNT %i %llu\n",nfile,mover_at_sample.Interactions);
''')


def instrument_buffer(raw):
    include = b'#include "pic.h"\n'
    raw = once(raw, include, include + b"\nnamespace GoceConvergenceInventory { extern long int reflected_offset; }\n")
    anchor = b"    SetNext(0,buffer);\n    sig->add(buffer,ParticleDataLength);\n"
    return once(raw, anchor, b"    SetNext(0,buffer);\n"
                            b"    // Restore native zero padding in the temporary canonical sort input.\n"
                            b"    if (GoceConvergenceInventory::reflected_offset>=0) buffer[GoceConvergenceInventory::reflected_offset]=0;\n"
                            b"    sig->add(buffer,ParticleDataLength);\n")


def instrument_sources(tree):
    """Change the isolated source copies before normal AMPS regeneration."""
    for relative, transform in ((MAIN, instrument_main), (BND, instrument_boundary), (MOVER, instrument_mover),
                                (SAMPLING, instrument_sampling), (BUFFER, instrument_buffer)):
        path = tree / relative
        path.write_bytes(transform(path.read_bytes()))
