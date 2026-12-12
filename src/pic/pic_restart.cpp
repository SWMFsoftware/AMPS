//$Id$
//the restart procedures of AMPS

#include <memory>
#include "pic.h"
#if _PIC_GYROKINETIC_MODEL_MODE_ == _PIC_MODE_ON_ && _PIC_FIELD_SOLVER_MODE_ == _PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_
#include "ecsim/gc_inlet.h"
#endif

namespace {
std::uint64_t SamplingRestartLayoutIdentity() {
  return PIC::PersistentFormat::LayoutIdentity({
    1,static_cast<std::uint64_t>(DIM),_BLOCK_CELLS_X_,_BLOCK_CELLS_Y_,
    _BLOCK_CELLS_Z_,sizeof(cAMRnodeID),
    static_cast<std::uint64_t>(PIC::Mesh::cDataCenterNode_static_data::totalAssociatedDataLength),
    static_cast<std::uint64_t>(PIC::Mesh::cDataCornerNode_static_data::totalAssociatedDataLength)});
}
std::uint64_t BaseParticleRestartLayoutIdentity() {
  // Preserve the revision-2 identity for the established global-weight
  // payload. Local weights append per-owner block bytes even for empty
  // blocks; give that distinct payload a separate identity containing its
  // complete block-slice size and weight mode. Equal particle-record lengths
  // alone cannot establish restart compatibility.
  if (_SIMULATION_PARTICLE_WEIGHT_MODE_ ==
      _SPECIES_DEPENDENT_LOCAL_PARTICLE_WEIGHT_) {
    return PIC::PersistentFormat::LayoutIdentity({
      3,static_cast<std::uint64_t>(DIM),_BLOCK_CELLS_X_,_BLOCK_CELLS_Y_,
      _BLOCK_CELLS_Z_,_TOTAL_SPECIES_NUMBER_,sizeof(cAMRnodeID),
      static_cast<std::uint64_t>(PIC::ParticleBuffer::ParticleDataLength),
      static_cast<std::uint64_t>(_COMPILATION_MODE_),
      static_cast<std::uint64_t>(_SIMULATION_TIME_STEP_MODE_),
      static_cast<std::uint64_t>(_SIMULATION_PARTICLE_WEIGHT_MODE_),
      static_cast<std::uint64_t>(
        PIC::Mesh::cDataBlockAMR_static_data::totalAssociatedDataLength-
        PIC::Mesh::cDataBlockAMR_static_data::UserAssociatedDataOffset),
      sizeof(bool),sizeof(unsigned long int)});
  }
  return PIC::PersistentFormat::LayoutIdentity({
    2,static_cast<std::uint64_t>(DIM),_BLOCK_CELLS_X_,_BLOCK_CELLS_Y_,
    _BLOCK_CELLS_Z_,_TOTAL_SPECIES_NUMBER_,sizeof(cAMRnodeID),
    static_cast<std::uint64_t>(PIC::ParticleBuffer::ParticleDataLength),
    static_cast<std::uint64_t>(_COMPILATION_MODE_),
    static_cast<std::uint64_t>(_SIMULATION_TIME_STEP_MODE_),sizeof(bool),
    sizeof(unsigned long int)});
}

constexpr bool HasGuidingCenterRestartExtensions() {
  return _PIC_GYROKINETIC_MODEL_MODE_ == _PIC_MODE_ON_ &&
      _PIC_FIELD_SOLVER_MODE_ == _PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_ &&
      (_PIC_GC_INLET_MODE_ == _PIC_MODE_ON_ || _PIC_GC_MARKER_ID_MODE_ == _PIC_MODE_ON_ ||
       _PIC_GC_DBDT_MODE_ == _PIC_GC_DBDT_MODE__LAGGED_);
}

std::uint64_t ParticleRestartLayoutIdentity() {
  const auto base=BaseParticleRestartLayoutIdentity();
#if _PIC_GYROKINETIC_MODEL_MODE_ == _PIC_MODE_ON_ && _PIC_FIELD_SOLVER_MODE_ == _PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_
  if (HasGuidingCenterRestartExtensions())
    return PIC::PersistentFormat::LayoutIdentity({4,base,
        PIC::FieldSolver::Electromagnetic::ECSIM::Inlet::ParticleLayoutTag(),
        PIC::GYROKINETIC::Dbdt::ParticleLayoutTag()});
#endif
  return base;
}

bool AllowLegacyParticleRestart() {
  return PIC::Restart::AllowLegacyRestartFiles && !HasGuidingCenterRestartExtensions();
}

bool PersistentOpenAccepted(PIC::PersistentFormat::Status status) {
  return status==PIC::PersistentFormat::Status::Success ||
         status==PIC::PersistentFormat::Status::LegacyAccepted;
}
}

int PIC::Restart::ParticleRestartAutosaveIterationInterval=1;
bool PIC::Restart::AllowLegacyRestartFiles=true;
char PIC::Restart::SamplingData::RestartFileName[_MAX_STRING_LENGTH_PIC_]="SampleData.restart";

char PIC::Restart::saveParticleDataRestartFileName[200]="ParticleData.restart";
char PIC::Restart::recoverParticleDataRestartFileName[_MAX_STRING_LENGTH_PIC_]="ParticleData.restart";
bool PIC::Restart::ParticleDataRestartFileOverwriteMode=true;

int PIC::Restart::SamplingData::minReadFileNumber=-1;
int PIC::Restart::SamplingData::maxReadFileNumber=-1;
PIC::Restart::SamplingData::fDataRecoveryManager PIC::Restart::SamplingData::DataRecoveryManager=NULL;
bool PIC::Restart::SamplingData::PreplotRecoveredData=false;

//additional used-defined data saved in the restart file
PIC::Restart::fUserAdditionalRestartData PIC::Restart::UserAdditionalRestartDataSave=NULL;
PIC::Restart::fUserAdditionalRestartData PIC::Restart::UserAdditionalRestartDataRead=NULL;

char PIC::Restart::UserAdditionalRestartDataCompletedMarker[PIC::Restart::UserAdditionalRestartDataCompletedMarkerLength]="PARTICLE-RESTART-FILE--END-USER-ADDITIONAL";

//flag: read particle restart file when run as a component of the SWMF
bool PIC::Restart::LoadRestartSWMF=false;

//-------------------------------------- Set user function for saving.reading additional restart data ---------------------------------
void PIC::Restart::SetUserAdditionalRestartData(PIC::Restart::fUserAdditionalRestartData fRead,PIC::Restart::fUserAdditionalRestartData fSave) {
  UserAdditionalRestartDataSave=fSave;
  UserAdditionalRestartDataRead=fRead;
}

//-------------------------------------- Save/Load Sampling Data Restart File ---------------------------------------------------------
//save sampling data
void PIC::Restart::SamplingData::Save(const char* fname) {
  FILE *fRestart=NULL;
  int BlockDataSize=0,mpiBufferSize=0;


  //determine the size of the data vector associated with a block
  BlockDataSize=_BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_*PIC::Mesh::sampleSetDataLength;
  mpiBufferSize=max((int)10.0*BlockDataSize,(int)10000000);

  //init the MPI channel and open the restart file
  char fname_full[500];  
  
  sprintf(fname_full,"%s.thread=%i.tmp",fname,PIC::ThisThread);
  fRestart=fopen(fname_full,"wb");

  if (fRestart==NULL) exit(__LINE__,__FILE__,"Error: cannot open file");

  if (PIC::ThisThread==0) {
    if (fwrite(&PIC::LastSampleLength,sizeof(PIC::LastSampleLength),1,fRestart)!=1) exit(__LINE__,__FILE__,"Error: fwrite has failed"); 
    if (fwrite(&PIC::DataOutputFileNumber,sizeof(PIC::DataOutputFileNumber),1,fRestart)!=1) exit(__LINE__,__FILE__,"Error: fwrite has failed"); 

    if (fwrite(&PIC::Mesh::cDataCenterNode_static_data::totalAssociatedDataLength,sizeof(PIC::Mesh::cDataCenterNode_static_data::totalAssociatedDataLength),1,fRestart)!=1) exit(__LINE__,__FILE__,"Error: fwrite has failed"); 
    if (fwrite(&PIC::Mesh::cDataCornerNode_static_data::totalAssociatedDataLength,sizeof(PIC::Mesh::cDataCornerNode_static_data::totalAssociatedDataLength),1,fRestart)!=1) exit(__LINE__,__FILE__,"Error: fwrite has failed"); 
  }
  
  //save the restart information
  SaveBlock(PIC::Mesh::mesh->rootTree,fRestart);


  fclose (fRestart);
  MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);

  //combine separated restart files in a single files 
  if (ThisThread==0) {
    std::vector<std::string> parts;
    for (int thread=0;thread<PIC::nTotalThreads;thread++) {
      sprintf(fname_full,"%s.thread=%i.tmp",fname,thread);
      parts.emplace_back(fname_full);
    }
    const auto status=PIC::PersistentFormat::WriteAtomicConcat(
      fname,PIC::PersistentFormat::Kind::SamplingRestart,
      PIC::PersistentFormat::NativeLayout,SamplingRestartLayoutIdentity(),parts);
    if (status!=PIC::PersistentFormat::Status::Success)
      exit(__LINE__,__FILE__,"Error: atomic sampling-restart publication failed");
    for (const auto& part:parts) remove(part.c_str());
  }
  
  MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
}

void PIC::Restart::SamplingData::SaveBlock(cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* node,FILE* fRestart) {
  int nAllocatedCells,nAllocatedCorners,i,j,k;

  //save the data
  if (node->lastBranchFlag()==_BOTTOM_BRANCH_TREE_) {
    if (node->Thread==PIC::ThisThread) {
      int LocalCellNumber, LocalCornerNumber;
      PIC::Mesh::cDataCenterNode *cell;
      PIC::Mesh::cDataCornerNode *corner;
      char* SamplingData;

      //Calculate the number of the allocated cells in the block and send it to the root processor
      nAllocatedCells=0;
      nAllocatedCorners=0;
      
      if (node->block!=NULL) for (i=0;i<_BLOCK_CELLS_X_;i++) for (j=0;j<_BLOCK_CELLS_Y_;j++) for (k=0;k<_BLOCK_CELLS_Z_;k++) {
        LocalCellNumber=_getCenterNodeLocalNumber(i,j,k);
        cell=node->block->GetCenterNode(LocalCellNumber);              

        if (cell!=NULL) nAllocatedCells++;
      }
        
      if (node->block!=NULL) for (i=0;i<_BLOCK_CELLS_X_+1;i++) for (j=0;j<_BLOCK_CELLS_Y_+1;j++) for (k=0;k<_BLOCK_CELLS_Z_+1;k++) {
        LocalCornerNumber=_getCornerNodeLocalNumber(i,j,k);
        corner=node->block->GetCornerNode(LocalCornerNumber);              

        if (corner!=NULL) nAllocatedCorners++;
      }
      

      if (fwrite(&node->AMRnodeID,sizeof(cAMRnodeID),1,fRestart)!=1) exit(__LINE__,__FILE__,"Error: fwrite has failed"); 
      if (fwrite(&nAllocatedCells,sizeof(int),1,fRestart)!=1) exit(__LINE__,__FILE__,"Error: fwrite has failed"); 
      if (fwrite(&nAllocatedCorners,sizeof(int),1,fRestart)!=1) exit(__LINE__,__FILE__,"Error: fwrite has failed");      

      //save the sampling data
      if (node->block!=NULL) for (i=0;i<_BLOCK_CELLS_X_;i++) for (j=0;j<_BLOCK_CELLS_Y_;j++) for (k=0;k<_BLOCK_CELLS_Z_;k++) {
        LocalCellNumber=_getCenterNodeLocalNumber(i,j,k);
        cell=node->block->GetCenterNode(LocalCellNumber);

        if (cell==NULL) continue;

        SamplingData=cell->GetAssociatedDataBufferPointer();
        if (fwrite(SamplingData,sizeof(char),PIC::Mesh::cDataCenterNode_static_data::totalAssociatedDataLength,fRestart)!=PIC::Mesh::cDataCenterNode_static_data::totalAssociatedDataLength) exit(__LINE__,__FILE__,"Error: fwrite has failed"); 
      }
        
      if (node->block!=NULL) for (i=0;i<_BLOCK_CELLS_X_+1;i++) for (j=0;j<_BLOCK_CELLS_Y_+1;j++) for (k=0;k<_BLOCK_CELLS_Z_+1;k++) {
        LocalCornerNumber=_getCornerNodeLocalNumber(i,j,k);
        corner=node->block->GetCornerNode(LocalCornerNumber);
              
        if (corner==NULL) continue;
             
        SamplingData=corner->GetAssociatedDataBufferPointer();
        if (fwrite(SamplingData,sizeof(char),PIC::Mesh::cDataCornerNode_static_data::totalAssociatedDataLength,fRestart)!=PIC::Mesh::cDataCornerNode_static_data::totalAssociatedDataLength) exit(__LINE__,__FILE__,"Error: fwrite has failed");  
      }
    }
  }
  else {
    // An AMR node has 2^DIM children.  Iterating over the historical 3-D
    // constant reads beyond downNode[] in DIM1/DIM2 restart traversals.
    for (int nDownNode=0;nDownNode<(1<<DIM);nDownNode++) if (node->downNode[nDownNode]!=NULL) SamplingData::SaveBlock(node->downNode[nDownNode],fRestart);
  }
}

void PIC::Restart::SamplingData::Read(const char* fname) {
  FILE *fRestart=NULL;

  std::uint64_t payloadSize=0;
  const auto persistentStatus=PIC::PersistentFormat::OpenValidated(
    fname,PIC::PersistentFormat::Kind::SamplingRestart,
    SamplingRestartLayoutIdentity(),PIC::Restart::AllowLegacyRestartFiles,
    fRestart,payloadSize);
  if (!PersistentOpenAccepted(persistentStatus)) {
    char msg[200];

    sprintf(msg,"Error: restart file %s is not found",fname);
    exit(__LINE__,__FILE__,msg);
  }
  if (persistentStatus==PIC::PersistentFormat::Status::LegacyAccepted &&
      PIC::ThisThread==0)
    printf("$PREFIX: Warning: accepting unversioned same-build sampling restart: %s\n",fname);

  if (fread(&PIC::LastSampleLength,sizeof(PIC::LastSampleLength),1,fRestart)!=1) exit(__LINE__,__FILE__,"Error: fread has failed"); 
  if (fread(&PIC::DataOutputFileNumber,sizeof(PIC::DataOutputFileNumber),1,fRestart)!=1) exit(__LINE__,__FILE__,"Error: fread has failed"); 

  int t;

  if (fread(&t,sizeof(int),1, fRestart)!=1) exit(__LINE__,__FILE__,"Error: fread has failed"); 
  if (t!=PIC::Mesh::cDataCenterNode_static_data::totalAssociatedDataLength) exit(__LINE__,__FILE__,"Error: PIC::Mesh::cDataCenterNode_static_data::totalAssociatedDataLength has changed");

  if (fread(&t,sizeof(int),1,fRestart)!=1) exit(__LINE__,__FILE__,"Error: fread has failed"); 
  if (t!=PIC::Mesh::cDataCornerNode_static_data::totalAssociatedDataLength) exit(__LINE__,__FILE__,"Error: PIC::Mesh::cDataCornerNode_static_data::totalAssociatedDataLength has changed");

  SamplingData::ReadBlock(fRestart);
  fclose(fRestart);

  MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);

  //reset the sampling buffer
  PIC::CollectingSampleCounter=0;

  for (cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=PIC::Mesh::mesh->ParallelNodesDistributionList[PIC::Mesh::mesh->ThisThread];node!=NULL;node=node->nextNodeThisThread) {
    PIC::Mesh::cDataBlockAMR *block=node->block;

    if (!block) continue;
    for (int k=0;k<_BLOCK_CELLS_Z_;k++) {
      for (int j=0;j<_BLOCK_CELLS_Y_;j++) {
        for (int i=0;i<_BLOCK_CELLS_X_;i++) {
          int LocalCellNumber=_getCenterNodeLocalNumber(i,j,k);
          PIC::Mesh::flushCollectingSamplingBuffer(block->GetCenterNode(LocalCellNumber));
        }

        if (DIM==1) break;
      }

      if ((DIM==1)||(DIM==2)) break;
    }
  }

}

void PIC::Restart::SamplingData::ReadBlock(FILE* fRestart) {
  int nAllocatedCells, nAllocatedCorners;
  cAMRnodeID NodeId;
  cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* Node;


  while (feof(fRestart)==0) {
    if (fread(&NodeId,sizeof(cAMRnodeID),1,fRestart)==0) return;
    if (fread(&nAllocatedCells,sizeof(int),1,fRestart)==0) return;
    if (fread(&nAllocatedCorners,sizeof(int),1,fRestart)==0) return;

    Node=PIC::Mesh::mesh->findAMRnodeWithID(NodeId);

    if (Node->Thread!=PIC::ThisThread) {
      if (fseek(fRestart,PIC::Mesh::cDataCenterNode_static_data::totalAssociatedDataLength*nAllocatedCells,SEEK_CUR)!=0) return;
      if (fseek(fRestart,PIC::Mesh::cDataCornerNode_static_data::totalAssociatedDataLength*nAllocatedCorners,SEEK_CUR)!=0) return;
 
      continue;
    }

    //read the data for this block
    int i,j,k,LocalCellNumber, LocalCornerNumber;
    PIC::Mesh::cDataCenterNode *cell;
    PIC::Mesh::cDataCornerNode *corner;
    char* SamplingData;

    for (i=0;i<_BLOCK_CELLS_X_;i++) for (j=0;j<_BLOCK_CELLS_Y_;j++) for (k=0;k<_BLOCK_CELLS_Z_;k++) {
      LocalCellNumber=_getCenterNodeLocalNumber(i,j,k);
      cell=Node->block->GetCenterNode(LocalCellNumber);
            
      if (cell!=NULL) {
        SamplingData=cell->GetAssociatedDataBufferPointer();
        if (fread(SamplingData,sizeof(char),PIC::Mesh::cDataCenterNode_static_data::totalAssociatedDataLength,fRestart)!=PIC::Mesh::cDataCenterNode_static_data::totalAssociatedDataLength) exit(__LINE__,__FILE__,"Error: fread failed");
      }
    }
      
    for (i=0;i<_BLOCK_CELLS_X_+1;i++) for (j=0;j<_BLOCK_CELLS_Y_+1;j++) for (k=0;k<_BLOCK_CELLS_Z_+1;k++) {
      LocalCornerNumber=_getCornerNodeLocalNumber(i,j,k);
      corner=Node->block->GetCornerNode(LocalCornerNumber);
            
      if (corner!=NULL) {
        SamplingData=corner->GetAssociatedDataBufferPointer();
        if (fread(SamplingData,sizeof(char),PIC::Mesh::cDataCornerNode_static_data::totalAssociatedDataLength,fRestart)!=PIC::Mesh::cDataCornerNode_static_data::totalAssociatedDataLength) exit(__LINE__,__FILE__,"Error: fread failed");
      }
    }
  }
}

//-------------------------------------- Save/Load Particle Data Restart File ---------------------------------------------------------
void PIC::Restart::SaveParticleData(const char* fname) {
#if _PIC_GYROKINETIC_MODEL_MODE_ == _PIC_MODE_ON_ && _PIC_FIELD_SOLVER_MODE_ == _PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_
  if (!PIC::FieldSolver::Electromagnetic::ECSIM::Inlet::CanCheckpoint())
    exit(__LINE__,__FILE__,"Error: cannot checkpoint GC inlet before owner validation");
#endif
  FILE *fRestart=NULL;
  int nSavedParticles,nTotalSavedParticles,nSavedBlocks=0,nTotalSavedBlocks,nSavedBytes=0,nTotalSavedBytes;

  //open the restart file
  char fname_full[300];

  sprintf(fname_full,"%s.thread=%i.tmp",fname,PIC::ThisThread);
  fRestart=fopen(fname_full,"wb");

  //call the user-defined function for saving additional data into the restart file
  if (PIC::ThisThread==0) {
    if (UserAdditionalRestartDataSave!=NULL)  UserAdditionalRestartDataSave(fRestart);

    if (fwrite(UserAdditionalRestartDataCompletedMarker,sizeof(char),UserAdditionalRestartDataCompletedMarkerLength,fRestart)!=UserAdditionalRestartDataCompletedMarkerLength) exit(__LINE__,__FILE__,"Error: fwrite has failed"); 
    nSavedBytes+=sizeof(char)*UserAdditionalRestartDataCompletedMarkerLength;

    if (fwrite(&PIC::ParticleBuffer::ParticleDataLength,sizeof(long int),1,fRestart)!=1) exit(__LINE__,__FILE__,"Error: fwrite has failed");  
    nSavedBytes+=sizeof(long int);

    // Save the global weight cache in both supported species-dependent modes.
    // In local mode the authoritative per-block weights are serialized below;
    // this table is still needed for core minimum-weight bookkeeping.
    if (_SIMULATION_PARTICLE_WEIGHT_MODE_ == _SPECIES_DEPENDENT_GLOBAL_PARTICLE_WEIGHT_ ||
        _SIMULATION_PARTICLE_WEIGHT_MODE_ == _SPECIES_DEPENDENT_LOCAL_PARTICLE_WEIGHT_) {
      if (fwrite(PIC::ParticleWeightTimeStep::GlobalParticleWeight,sizeof(double),_TOTAL_SPECIES_NUMBER_,fRestart)!=_TOTAL_SPECIES_NUMBER_) exit(__LINE__,__FILE__,"Error: fwrite has failed"); 
      nSavedBytes+=sizeof(double)*_TOTAL_SPECIES_NUMBER_;
    }
    else {
      exit(__LINE__,__FILE__,"Error: not implemented");
    } 

    // AMPSPF1 particle payload revision 2 closes deterministic one-rank
    // continuation state that the legacy stream omitted.  Global time steps
    // have SI units of seconds.  The initialized flag is serialized because a
    // table of sentinel values is not equivalent to an initialized table.
    // The MPI generator's scalar seed is the exact next-event state; hybrid
    // per-thread RNG arrays require a separate collective format and remain a
    // documented unsupported continuation mode.
#if _SIMULATION_TIME_STEP_MODE_ == _SPECIES_DEPENDENT_GLOBAL_TIME_STEP_
    if (fwrite(PIC::ParticleWeightTimeStep::GlobalTimeStep,sizeof(double),
        _TOTAL_SPECIES_NUMBER_,fRestart)!=_TOTAL_SPECIES_NUMBER_)
      exit(__LINE__,__FILE__,"Error: fwrite has failed");
    if (fwrite(&PIC::ParticleWeightTimeStep::GlobalTimeStepInitialized,
        sizeof(bool),1,fRestart)!=1)
      exit(__LINE__,__FILE__,"Error: fwrite has failed");
    nSavedBytes+=sizeof(double)*_TOTAL_SPECIES_NUMBER_+sizeof(bool);
#endif
#if _COMPILATION_MODE_ == _COMPILATION_MODE__MPI_
    if (fwrite(&RandomNumberGenerator::rndLastSeed,
        sizeof(RandomNumberGenerator::rndLastSeed),1,fRestart)!=1)
      exit(__LINE__,__FILE__,"Error: fwrite has failed");
    nSavedBytes+=sizeof(RandomNumberGenerator::rndLastSeed);
#endif

    // Species-local runs need the complete application-owned block state on
    // restart: local timesteps, local weights, and any registered model data
    // such as comet systematic residual phases. Global-weight restart layout
    // remains byte-for-byte unchanged.
    if (_SIMULATION_PARTICLE_WEIGHT_MODE_ == _SPECIES_DEPENDENT_LOCAL_PARTICLE_WEIGHT_) {
      const int BlockUserDataLength=
          PIC::Mesh::cDataBlockAMR_static_data::totalAssociatedDataLength-
          PIC::Mesh::cDataBlockAMR_static_data::UserAssociatedDataOffset;
      if (BlockUserDataLength<0 ||
          fwrite(&BlockUserDataLength,sizeof(int),1,fRestart)!=1)
        exit(__LINE__,__FILE__,"Error: cannot write local block restart layout");
      nSavedBytes+=sizeof(int);
    }
  }

  //save the restart information
  nSavedParticles=SaveParticleDataBlock(PIC::Mesh::mesh->rootTree,fRestart,nSavedBlocks,nSavedBytes);
  fclose(fRestart);

  //combine the multiple files in a single restart file
  MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
  MPI_Reduce(&nSavedParticles,&nTotalSavedParticles,1,MPI_INT,MPI_SUM,0,MPI_GLOBAL_COMMUNICATOR);
  MPI_Reduce(&nSavedBlocks,&nTotalSavedBlocks,1,MPI_INT,MPI_SUM,0,MPI_GLOBAL_COMMUNICATOR);
  MPI_Reduce(&nSavedBytes,&nTotalSavedBytes,1,MPI_INT,MPI_SUM,0,MPI_GLOBAL_COMMUNICATOR);

  if (ThisThread==0) {
    printf("$PREFIX: Saving restart file: particles saved - %i; blocks - %i; bytes - %i\n", nTotalSavedParticles,nTotalSavedBlocks,nTotalSavedBytes);
    std::vector<std::string> parts;
    for (int thread=0;thread<PIC::nTotalThreads;thread++) {
      sprintf(fname_full,"%s.thread=%i.tmp",fname,thread);
      parts.emplace_back(fname_full);
    }
    const auto status=PIC::PersistentFormat::WriteAtomicConcat(
      fname,PIC::PersistentFormat::Kind::ParticleRestart,
      PIC::PersistentFormat::NativeLayout,ParticleRestartLayoutIdentity(),parts);
    if (status!=PIC::PersistentFormat::Status::Success)
      exit(__LINE__,__FILE__,"Error: atomic particle-restart publication failed");
    for (const auto& part:parts) remove(part.c_str());
  }

  MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);

  if (PIC::ThisThread==0) printf("$PREFIX: Saving particle restart file: %s\n",fname);
  GetParticleDataCheckSum();
}

int PIC::Restart::SaveParticleDataBlock(cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* node,FILE* fRestart,int &nSavedBlocks,int &nSavedBytes) {
  int res=0;

  //save the data
  if (node->lastBranchFlag()==_BOTTOM_BRANCH_TREE_) {
    if (node->Thread==PIC::ThisThread) {
      int i,j,k;
      long int ptr;

      //determine the number of the model particle in the each cell of the block
      int nTotalParticleNumber=0;
      if (node->block!=NULL) {
        // The file stores contiguous counts in [i][j][k] order (k fastest).
        // Keep this layout irrespective of block dimensions or process stack size.
        using CountPlane=int[_BLOCK_CELLS_Y_][_BLOCK_CELLS_Z_];
        std::unique_ptr<CountPlane[]> ParticleNumberTable(new CountPlane[_BLOCK_CELLS_X_]);
        nSavedBlocks++;
        const long int* FirstCellParticleTable=node->block->FirstCellParticleTable;

        for (i=0;i<_BLOCK_CELLS_X_;i++) for (j=0;j<_BLOCK_CELLS_Y_;j++) for (k=0;k<_BLOCK_CELLS_Z_;k++) {
          ParticleNumberTable[i][j][k]=0;
          ptr=FirstCellParticleTable[i+_BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k)];

          while (ptr!=-1) {
            ParticleNumberTable[i][j][k]++;
            nTotalParticleNumber++;
            ptr=PIC::ParticleBuffer::GetNext(ptr);
          }
        }

        // Global-weight files retain their historical sparse layout. A local-
        // weight file must also contain empty owner blocks because an empty
        // block still owns timestep, weight, and application state that can
        // affect the first particle entering it after restart.
        if (nTotalParticleNumber!=0 ||
            _SIMULATION_PARTICLE_WEIGHT_MODE_ ==
                _SPECIES_DEPENDENT_LOCAL_PARTICLE_WEIGHT_) {
          if (fwrite(&node->AMRnodeID,sizeof(cAMRnodeID),1,fRestart)!=1) exit(__LINE__,__FILE__,"Error: fwrite has failed"); 
          nSavedBytes+=sizeof(cAMRnodeID); 

          if (fwrite(&nTotalParticleNumber,sizeof(int),1,fRestart)!=1) exit(__LINE__,__FILE__,"Error: fwrite has failed"); 
          nSavedBytes+=sizeof(int);

          if (_SIMULATION_PARTICLE_WEIGHT_MODE_ ==
              _SPECIES_DEPENDENT_LOCAL_PARTICLE_WEIGHT_) {
            const int BlockUserDataLength=
                PIC::Mesh::cDataBlockAMR_static_data::totalAssociatedDataLength-
                PIC::Mesh::cDataBlockAMR_static_data::UserAssociatedDataOffset;
            char *BlockUserData=node->block->GetAssociatedDataBufferPointer()+
                PIC::Mesh::cDataBlockAMR_static_data::UserAssociatedDataOffset;
            if (BlockUserDataLength<0 ||
                fwrite(BlockUserData,sizeof(char),BlockUserDataLength,fRestart)!=
                    static_cast<std::size_t>(BlockUserDataLength))
              exit(__LINE__,__FILE__,"Error: cannot write local block restart data");
            nSavedBytes+=BlockUserDataLength;
          }

          if (nTotalParticleNumber!=0) {
            if (fwrite(&ParticleNumberTable[0][0][0],sizeof(int),_BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_,fRestart)!=_BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_) exit(__LINE__,__FILE__,"Error: fwrite has failed");
	    nSavedBytes+=sizeof(int)*_BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_;

            //save the particle data into the restart file
            //IMPORTANT: save the partilce data in the reverse order so, when thay are read back from the restart file they are in the seme order as
            //in the memory before saving --> the checksum of the particle data is the same
            for (i=0;i<_BLOCK_CELLS_X_;i++) for (j=0;j<_BLOCK_CELLS_Y_;j++) for (k=0;k<_BLOCK_CELLS_Z_;k++) {
              char tempParticleData[PIC::ParticleBuffer::ParticleDataLength];
              int n;

              for (n=0;n<ParticleNumberTable[i][j][k];n++) {
                if (n==0) {
                  ptr=FirstCellParticleTable[i+_BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k)];
                  for (int t=0;t<ParticleNumberTable[i][j][k]-1;t++) ptr=PIC::ParticleBuffer::GetNext(ptr);
                }
                else ptr=PIC::ParticleBuffer::GetPrev(ptr);

#if _PIC_GYROKINETIC_MODEL_MODE_ == _PIC_MODE_ON_ && _PIC_FIELD_SOLVER_MODE_ == _PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_ && _PIC_GC_INLET_MODE_ == _PIC_MODE_ON_
                PIC::FieldSolver::Electromagnetic::ECSIM::Inlet::CheckCheckpointParticle(PIC::ParticleBuffer::GetParticleDataPointer(ptr));
#endif
                memcpy(tempParticleData,PIC::ParticleBuffer::GetParticleDataPointer(ptr),PIC::ParticleBuffer::ParticleDataLength);
                if (fwrite(tempParticleData,sizeof(char),PIC::ParticleBuffer::ParticleDataLength,fRestart)!=PIC::ParticleBuffer::ParticleDataLength) exit(__LINE__,__FILE__,"Error: fwrite has failed");
	        nSavedBytes+=sizeof(char)*PIC::ParticleBuffer::ParticleDataLength;

                ++res;
              }
            }
          }
        }
      }
    }
  }
  else {
    // Use the configured mesh dimension; 2^3 is an out-of-bounds traversal
    // for the generic DIM1/DIM2 mesh layouts.
    for (int nDownNode=0;nDownNode<(1<<DIM);nDownNode++) if (node->downNode[nDownNode]!=NULL) res+=SaveParticleDataBlock(node->downNode[nDownNode],fRestart,nSavedBlocks,nSavedBytes);
  }

  return res;
}


long int PIC::Restart::GetRestartFileParticleNumber(const char *fname) {
  long int res=0;
  FILE* fRestart=nullptr;
  std::uint64_t payloadSize=0;
  const auto status=PIC::PersistentFormat::OpenValidated(
    fname,PIC::PersistentFormat::Kind::ParticleRestart,
    ParticleRestartLayoutIdentity(),AllowLegacyParticleRestart(),
    fRestart,payloadSize);
  if (HasGuidingCenterRestartExtensions() && status==PIC::PersistentFormat::Status::IncompatibleLayout)
    exit(__LINE__,__FILE__,"Error: GC particle restart IncompatibleLayout");
  if (!PersistentOpenAccepted(status) ||
      (status==PIC::PersistentFormat::Status::LegacyAccepted &&
       _SIMULATION_PARTICLE_WEIGHT_MODE_ == _SPECIES_DEPENDENT_LOCAL_PARTICLE_WEIGHT_))
    exit(__LINE__,__FILE__,"Error: incompatible or corrupt particle restart");

  if (UserAdditionalRestartDataRead!=NULL) UserAdditionalRestartDataRead(fRestart);

  char msg[UserAdditionalRestartDataCompletedMarkerLength];
  if (fread(msg,sizeof(char),UserAdditionalRestartDataCompletedMarkerLength,fRestart)!=UserAdditionalRestartDataCompletedMarkerLength) exit(__LINE__,__FILE__,"Error: fread failed"); 
  if (memcmp(msg,UserAdditionalRestartDataCompletedMarker,
      sizeof(char)*UserAdditionalRestartDataCompletedMarkerLength)!=0)
    exit(__LINE__,__FILE__,"Error: invalid user-data marker in particle restart");

  long int t;
  if (fread(&t,sizeof(long int),1,fRestart)!=1) exit(__LINE__,__FILE__,"Error: fread failed"); 
  if (t!=PIC::ParticleBuffer::ParticleDataLength)
    exit(__LINE__,__FILE__,"Error: incompatible particle record length");

  //read the particle weight table
  if (_SIMULATION_PARTICLE_WEIGHT_MODE_ == _SPECIES_DEPENDENT_GLOBAL_PARTICLE_WEIGHT_ ||
      _SIMULATION_PARTICLE_WEIGHT_MODE_ == _SPECIES_DEPENDENT_LOCAL_PARTICLE_WEIGHT_) {
    double tt[_TOTAL_SPECIES_NUMBER_];

    if (fread(tt,sizeof(double),_TOTAL_SPECIES_NUMBER_,fRestart)!=_TOTAL_SPECIES_NUMBER_) exit(__LINE__,__FILE__,"Error: fread failed"); 
  }
  else {
    exit(__LINE__,__FILE__,"Error: not implemented");
  }

  if (status==PIC::PersistentFormat::Status::Success) {
#if _SIMULATION_TIME_STEP_MODE_ == _SPECIES_DEPENDENT_GLOBAL_TIME_STEP_
    double timeStep[_TOTAL_SPECIES_NUMBER_];
    bool initialized=false;
    if (fread(timeStep,sizeof(double),_TOTAL_SPECIES_NUMBER_,fRestart)!=
        _TOTAL_SPECIES_NUMBER_ || fread(&initialized,sizeof(bool),1,fRestart)!=1)
      exit(__LINE__,__FILE__,"Error: truncated time-step restart state");
#endif
#if _COMPILATION_MODE_ == _COMPILATION_MODE__MPI_
    unsigned long int seed=0;
    if (fread(&seed,sizeof(seed),1,fRestart)!=1)
      exit(__LINE__,__FILE__,"Error: truncated RNG restart state");
#endif
  }
  
  int BlockUserDataLength=0;
  if (_SIMULATION_PARTICLE_WEIGHT_MODE_ ==
      _SPECIES_DEPENDENT_LOCAL_PARTICLE_WEIGHT_) {
    if (fread(&BlockUserDataLength,sizeof(int),1,fRestart)!=1 ||
        BlockUserDataLength<0)
      exit(__LINE__,__FILE__,"Error: invalid local block restart layout");
  }

  const long payloadBegin=(status==PIC::PersistentFormat::Status::Success) ?
      static_cast<long>(PIC::PersistentFormat::HeaderSize) : 0L;
  while (true) {
    const long position=ftell(fRestart);
    if (position<0) exit(__LINE__,__FILE__,"Error: ftell failed");
    const std::uint64_t consumed=static_cast<std::uint64_t>(position-payloadBegin);
    if (consumed==payloadSize) break;
    if (consumed>payloadSize || payloadSize-consumed<sizeof(cAMRnodeID)+sizeof(int))
      exit(__LINE__,__FILE__,"Error: truncated particle restart block header");
    int nTotalParticleNumber=0;
    cAMRnodeID NodeId;

    if (fseek(fRestart,sizeof(cAMRnodeID),SEEK_CUR)!=0)
      exit(__LINE__,__FILE__,"Error: fseek failed");
    if (fread(&nTotalParticleNumber,sizeof(int),1,fRestart)!=1) exit(__LINE__,__FILE__,"Error: fread failed"); 
    if (nTotalParticleNumber<0) exit(__LINE__,__FILE__,"Error: negative particle count in restart");
    // Bounds-check the local slice before seeking: an empty block still owns
    // this state, and must not let a truncated payload look like clean EOF.
    const long blockStatePosition=ftell(fRestart);
    if (blockStatePosition<0 ||
        std::uint64_t(blockStatePosition-payloadBegin)+
            static_cast<std::uint64_t>(BlockUserDataLength)>payloadSize ||
        (BlockUserDataLength>0 &&
         fseek(fRestart,BlockUserDataLength,SEEK_CUR)!=0))
      exit(__LINE__,__FILE__,"Error: invalid local block restart data length");

    res+=nTotalParticleNumber;

    if (nTotalParticleNumber!=0) {
      //skip the data for this block
      const std::uint64_t skip=
        std::uint64_t(_BLOCK_CELLS_X_)*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_*sizeof(int)+
        std::uint64_t(nTotalParticleNumber)*PIC::ParticleBuffer::ParticleDataLength;
      const long afterHeader=ftell(fRestart);
      if (afterHeader<0 || std::uint64_t(afterHeader-payloadBegin)+skip>payloadSize ||
          skip>static_cast<std::uint64_t>(std::numeric_limits<long>::max()) ||
          fseek(fRestart,static_cast<long>(skip),SEEK_CUR)!=0)
        exit(__LINE__,__FILE__,"Error: invalid particle restart block length");
    }
  }

  fclose(fRestart);

  return res;
}

int PIC::Restart::ReadParticleDataBlock(FILE* fRestart,int &nReadBlocks,int &nReadBytes,int st_size) {
  int res=0;
  const int BlockUserDataLength=
      (_SIMULATION_PARTICLE_WEIGHT_MODE_ ==
          _SPECIES_DEPENDENT_LOCAL_PARTICLE_WEIGHT_) ?
      PIC::Mesh::cDataBlockAMR_static_data::totalAssociatedDataLength-
          PIC::Mesh::cDataBlockAMR_static_data::UserAssociatedDataOffset : 0;

  // Read the concatenated per-rank block records. In local-weight mode even
  // empty blocks have a record because their associated state is physical.
  // Reuse the on-disk count layout for every record, including skipped remote blocks.
  using CountPlane=int[_BLOCK_CELLS_Y_][_BLOCK_CELLS_Z_];
  std::unique_ptr<CountPlane[]> ParticleNumberTable(new CountPlane[_BLOCK_CELLS_X_]);
  while ((!feof(fRestart))&&(nReadBytes<st_size)) {
    int nTotalParticleNumber=0;
    long int *FirstCellParticleTable;
    cAMRnodeID NodeId;
    cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* Node;

    if (fread(&NodeId,sizeof(cAMRnodeID),1,fRestart)!=1) break;
    nReadBytes+=sizeof(cAMRnodeID);

    if (fread(&nTotalParticleNumber,sizeof(int),1,fRestart)!=1) exit(__LINE__,__FILE__,"Error: fread failed"); 
    nReadBytes+=sizeof(int);

    if (nTotalParticleNumber<0)
      exit(__LINE__,__FILE__,"Error: negative restart particle count");
    Node=PIC::Mesh::mesh->findAMRnodeWithID(NodeId);
    if (Node==NULL)
      exit(__LINE__,__FILE__,"Error: restart block is absent from the mesh");

    const long int ParticlePayloadLength=(nTotalParticleNumber!=0) ?
        _BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_*sizeof(int)+
        nTotalParticleNumber*PIC::ParticleBuffer::ParticleDataLength : 0;
    if (Node->Thread!=PIC::ThisThread) {
      const long int SkipLength=BlockUserDataLength+ParticlePayloadLength;
      nReadBytes+=SkipLength;
      if (SkipLength>0 && fseek(fRestart,SkipLength,SEEK_CUR)!=0) return res;
      continue;
    }

    if (Node->block==NULL)
      exit(__LINE__,__FILE__,"Error: restart owner block is not allocated");
    nReadBlocks++;

    if (BlockUserDataLength>0) {
      char *BlockUserData=Node->block->GetAssociatedDataBufferPointer()+
          PIC::Mesh::cDataBlockAMR_static_data::UserAssociatedDataOffset;
      if (fread(BlockUserData,sizeof(char),BlockUserDataLength,fRestart)!=
          static_cast<std::size_t>(BlockUserDataLength))
        exit(__LINE__,__FILE__,"Error: cannot read local block restart data");
      nReadBytes+=BlockUserDataLength;
    }

    if (nTotalParticleNumber!=0) {
      if (fread(&ParticleNumberTable[0][0][0],sizeof(int),_BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_,fRestart)!=_BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_) exit(__LINE__,__FILE__,"Error: file reading error");
      FirstCellParticleTable=Node->block->FirstCellParticleTable;
      nReadBytes+=_BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_*sizeof(int);

      int i,j,k,np;
      char tempParticleData[PIC::ParticleBuffer::ParticleDataLength];
      long int ptr;

      // The block is allocated: rebuild each list in the saved order.
      for (i=0;i<_BLOCK_CELLS_X_;i++) for (j=0;j<_BLOCK_CELLS_Y_;j++) for (k=0;k<_BLOCK_CELLS_Z_;k++) {
        for (np=0;np<ParticleNumberTable[i][j][k];np++) {
          if (fread(tempParticleData,sizeof(char),PIC::ParticleBuffer::ParticleDataLength,fRestart)!=PIC::ParticleBuffer::ParticleDataLength) exit(__LINE__,__FILE__,"Error: file reading error");
#if _PIC_GYROKINETIC_MODEL_MODE_ == _PIC_MODE_ON_ && _PIC_FIELD_SOLVER_MODE_ == _PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_ && _PIC_GC_INLET_MODE_ == _PIC_MODE_ON_
          PIC::FieldSolver::Electromagnetic::ECSIM::Inlet::CheckCheckpointParticle(reinterpret_cast<const PIC::ParticleBuffer::byte*>(tempParticleData));
#endif
          ptr=PIC::ParticleBuffer::GetNewParticle(FirstCellParticleTable[i+_BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k)]);
          res++;
          nReadBytes+=PIC::ParticleBuffer::ParticleDataLength;

          PIC::ParticleBuffer::CloneParticle((PIC::ParticleBuffer::byte*) PIC::ParticleBuffer::GetParticleDataPointer(ptr),(PIC::ParticleBuffer::byte*) tempParticleData);

          //in case when particle tracking is on -> apply the particle tracking conditions if needed
          if (_PIC_PARTICLE_TRACKER_MODE_ ==_PIC_MODE_ON_) {
            PIC::ParticleBuffer::byte *ParticleData;
            PIC::ParticleTracker::cParticleData *DataRecord;

            ParticleData=PIC::ParticleBuffer::GetParticleDataPointer(ptr);
            DataRecord=(PIC::ParticleTracker::cParticleData*)(PIC::ParticleTracker::ParticleDataRecordOffset+(PIC::ParticleBuffer::byte*)ParticleData);
            DataRecord->TrajectoryTrackingFlag=false;

            if (_PIC_PARTICLE_TRACKER__RESTART_LOADED_PARTICLES__APPLY_TRACKING_CONDITION_MODE_==_PIC_MODE_ON_) {
              //apply the particle tracking condition if needed
              double x[3],v[3];
              int spec;

              PIC::ParticleBuffer::GetX(x,ParticleData);
              PIC::ParticleBuffer::GetV(v,ParticleData);
              spec=PIC::ParticleBuffer::GetI(ParticleData);

              PIC::ParticleTracker::ApplyTrajectoryTrackingCondition(x,v,spec,(void *)ParticleData,(void*)Node);
            }
          }
        }
      }
    }
  }

  return res;
}


void PIC::Restart::ReadParticleData(const char* fname) {
  FILE *fRestart=NULL;
  int nReadBlocks=0,nReadBytes=0;
  std::uint64_t payloadSize=0;
  const auto persistentStatus=PIC::PersistentFormat::OpenValidated(
    fname,PIC::PersistentFormat::Kind::ParticleRestart,
    ParticleRestartLayoutIdentity(),AllowLegacyParticleRestart(),
    fRestart,payloadSize);
  if (HasGuidingCenterRestartExtensions() && persistentStatus==PIC::PersistentFormat::Status::IncompatibleLayout)
    exit(__LINE__,__FILE__,"Error: GC particle restart IncompatibleLayout");
  if (!PersistentOpenAccepted(persistentStatus) ||
      (persistentStatus==PIC::PersistentFormat::Status::LegacyAccepted &&
       _SIMULATION_PARTICLE_WEIGHT_MODE_ == _SPECIES_DEPENDENT_LOCAL_PARTICLE_WEIGHT_)) {
    char msg[200];

    sprintf(msg,"Error: restart file %s is not found",fname);
    exit(__LINE__,__FILE__,msg);
  }
  if (payloadSize>static_cast<std::uint64_t>(std::numeric_limits<int>::max()))
    exit(__LINE__,__FILE__,"Error: particle restart exceeds legacy reader size limit");
  if (persistentStatus==PIC::PersistentFormat::Status::LegacyAccepted &&
      PIC::ThisThread==0)
    printf("$PREFIX: Warning: accepting unversioned same-build particle restart: %s\n",fname);

  //call the user function for recovering the additional user information
#if _PIC_GYROKINETIC_MODEL_MODE_ == _PIC_MODE_ON_ && _PIC_FIELD_SOLVER_MODE_ == _PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_
  // The particle payload alone carries no B^n/B^{n-1} history. Mark this
  // provenance before calling any application restore callback. A regular
  // startup declaration cannot certify a particle-only continuation.
  PIC::GYROKINETIC::Dbdt::MarkParticleOnlyRestart();
#endif
  if (UserAdditionalRestartDataRead!=NULL) UserAdditionalRestartDataRead(fRestart);
  const long userDataEnd=ftell(fRestart);
  const long payloadBegin=(persistentStatus==PIC::PersistentFormat::Status::Success) ?
      static_cast<long>(PIC::PersistentFormat::HeaderSize) : 0L;
  if (userDataEnd<payloadBegin) exit(__LINE__,__FILE__,"Error: invalid user restart reader position");
  nReadBytes=static_cast<int>(userDataEnd-payloadBegin);

  //read the end-of-the-user-data-marker
  char msg[UserAdditionalRestartDataCompletedMarkerLength];
  if (fread(msg,sizeof(char),UserAdditionalRestartDataCompletedMarkerLength,fRestart)!=UserAdditionalRestartDataCompletedMarkerLength) exit(__LINE__,__FILE__,"Error: fread failed"); 
  nReadBytes+=sizeof(char)*UserAdditionalRestartDataCompletedMarkerLength;

  long int t;
  if (fread(&t,sizeof(long int),1,fRestart)!=1) exit(__LINE__,__FILE__,"Error: fread failed"); 
  nReadBytes+=sizeof(long int);
  if (t!=PIC::ParticleBuffer::ParticleDataLength) exit(__LINE__,__FILE__,"Error: the value of the PIC::ParticleBuffer::ParticleDataLength haschanged");

  //recover the particle weight table
  if (_SIMULATION_PARTICLE_WEIGHT_MODE_ == _SPECIES_DEPENDENT_GLOBAL_PARTICLE_WEIGHT_ ||
      _SIMULATION_PARTICLE_WEIGHT_MODE_ == _SPECIES_DEPENDENT_LOCAL_PARTICLE_WEIGHT_) {
    if (fread(PIC::ParticleWeightTimeStep::GlobalParticleWeight,sizeof(double),_TOTAL_SPECIES_NUMBER_,fRestart)!=_TOTAL_SPECIES_NUMBER_) exit(__LINE__,__FILE__,"Error: fread failed"); 
    nReadBytes+=sizeof(double)*_TOTAL_SPECIES_NUMBER_;
  }
  else {
    exit(__LINE__,__FILE__,"Error: particle restart weight mode is not implemented");
  }

  if (persistentStatus==PIC::PersistentFormat::Status::Success) {
#if _SIMULATION_TIME_STEP_MODE_ == _SPECIES_DEPENDENT_GLOBAL_TIME_STEP_
    if (fread(PIC::ParticleWeightTimeStep::GlobalTimeStep,sizeof(double),
        _TOTAL_SPECIES_NUMBER_,fRestart)!=_TOTAL_SPECIES_NUMBER_)
      exit(__LINE__,__FILE__,"Error: truncated time-step restart state");
    nReadBytes+=sizeof(double)*_TOTAL_SPECIES_NUMBER_;
    if (fread(&PIC::ParticleWeightTimeStep::GlobalTimeStepInitialized,
        sizeof(bool),1,fRestart)!=1)
      exit(__LINE__,__FILE__,"Error: truncated time-step initialization state");
    nReadBytes+=sizeof(bool);
#endif
#if _COMPILATION_MODE_ == _COMPILATION_MODE__MPI_
    if (fread(&RandomNumberGenerator::rndLastSeed,
        sizeof(RandomNumberGenerator::rndLastSeed),1,fRestart)!=1)
      exit(__LINE__,__FILE__,"Error: truncated RNG restart state");
    nReadBytes+=sizeof(RandomNumberGenerator::rndLastSeed);
#endif
  }

  // The common versioned time/RNG state precedes this local-only descriptor
  // in the writer. Read in exactly that order; treating RNG bytes as the
  // descriptor would corrupt a perfectly valid local-weight continuation.
  if (_SIMULATION_PARTICLE_WEIGHT_MODE_ ==
      _SPECIES_DEPENDENT_LOCAL_PARTICLE_WEIGHT_) {
    int blockUserDataLength=0;
    const int expectedBlockUserDataLength=
        PIC::Mesh::cDataBlockAMR_static_data::totalAssociatedDataLength-
        PIC::Mesh::cDataBlockAMR_static_data::UserAssociatedDataOffset;
    if (fread(&blockUserDataLength,sizeof(int),1,fRestart)!=1 ||
        blockUserDataLength<0 || blockUserDataLength!=expectedBlockUserDataLength)
      exit(__LINE__,__FILE__,"Error: incompatible local block restart layout");
    nReadBytes+=sizeof(int);
  }

  if (memcmp(msg,UserAdditionalRestartDataCompletedMarker,sizeof(char)*UserAdditionalRestartDataCompletedMarkerLength)!=0) {
    exit(__LINE__,__FILE__,"Error: the end-of-the additional used data in the input file is mislocated. Something wrong with the user-defined additional restart data save/read procedures.");
  }

  int nLoadedParticles,nTotalLoadedParticles;

  nLoadedParticles=ReadParticleDataBlock(
    fRestart,nReadBlocks,nReadBytes,static_cast<int>(payloadSize));
  fclose(fRestart);

  // Particle-restart records are restored only by each block's current owner.
  // Local timesteps, local weights, and application-owned bytes are also
  // consumed by ghost blocks during face transport, so publish the restored
  // owner state before the next mover step.  Global-weight files retain their
  // historical behavior because they have no authoritative block payload.
  if (_SIMULATION_PARTICLE_WEIGHT_MODE_ ==
      _SPECIES_DEPENDENT_LOCAL_PARTICLE_WEIGHT_)
    PIC::Mesh::mesh->ParallelBlockDataExchange();

  MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
  MPI_Reduce(&nLoadedParticles,&nTotalLoadedParticles,1,MPI_INT,MPI_SUM,0,MPI_GLOBAL_COMMUNICATOR);

  if (PIC::ThisThread==0) {
    printf("$PREFIX: Reading particle restart file: %s\n",fname);
    printf("$PREFIX: Reading particle restart file: the total number of locaded particles is %i\n",nTotalLoadedParticles);
  } 

  GetParticleDataCheckSum();
}

//calculate the check sum of the particle data
//-------------------------------------- Calculate the checlsum of the particle buffer ------------------------------------------------
unsigned long PIC::Restart::GetParticleDataCheckSum() {
  CRC32 CheckSum;

  //the thread number that was processed last: the checkSum object is sent from PrevNodeThread directly to node->Thread
  //at the begining of the calculation CheckSum is located on the root thread
  int PrevNodeThread=0;

  GetParticleDataBlockCheckSum(PIC::Mesh::mesh->rootTree,&CheckSum,PrevNodeThread);
  MPI_Bcast(&CheckSum,sizeof(CRC32),MPI_CHAR,PrevNodeThread,MPI_GLOBAL_COMMUNICATOR);

  if (PIC::ThisThread==0) {
    printf("$PREFIX:The particle data CRC32 checksum=0x%lx (%i@%s):\n",CheckSum.checksum(),__LINE__,__FILE__);
  }

  MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
  return CheckSum.checksum();
}


void PIC::Restart::GetParticleDataBlockCheckSum(cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* node,CRC32* CheckSum,int &PrevNodeThread) {
  //save the data
  if (node->lastBranchFlag()==_BOTTOM_BRANCH_TREE_) {
    //recieve the CheckSum object

    if ((node->Thread==PIC::ThisThread)||(PIC::ThisThread==PrevNodeThread)) {
      if (node->Thread!=PrevNodeThread) {
        if (PIC::ThisThread==PrevNodeThread) {
          //send CheckSum to node->Thread
          MPI_Send(CheckSum,sizeof(CRC32),MPI_CHAR,node->Thread,0,MPI_GLOBAL_COMMUNICATOR);
        }
        else {
          //recieve CheckSum from PrevNodeThread
          MPI_Status status;
          MPI_Recv(CheckSum,sizeof(CRC32),MPI_CHAR,PrevNodeThread,0,MPI_GLOBAL_COMMUNICATOR,&status);

        }
      }
    }

    PrevNodeThread=node->Thread;

    //calculate the chekc sum
    if (node->Thread==PIC::ThisThread) {
      int i,j,k;
      long int ptr;
      char tempParticleData[PIC::ParticleBuffer::ParticleDataLength];

      if (node->block!=NULL) {
        const long int* FirstCellParticleTable=node->block->FirstCellParticleTable;

        for (i=0;i<_BLOCK_CELLS_X_;i++) for (j=0;j<_BLOCK_CELLS_Y_;j++) for (k=0;k<_BLOCK_CELLS_Z_;k++) {
          ptr=FirstCellParticleTable[i+_BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k)];

          while (ptr!=-1) {
            memcpy(tempParticleData,PIC::ParticleBuffer::GetParticleDataPointer(ptr),PIC::ParticleBuffer::ParticleDataLength);

            PIC::ParticleBuffer::GetParticleSignature(ptr,CheckSum,false);

     //       CheckSum->add(tempParticleData,sizeof(unsigned char));
     //       CheckSum->add(tempParticleData+sizeof(unsigned char)+2*sizeof(long int),PIC::ParticleBuffer::ParticleDataLength-sizeof(unsigned char)-2*sizeof(long int)); 

            ptr=PIC::ParticleBuffer::GetNext(ptr);
          }
        }
      }

    }
  }
  else {
    for (int nDownNode=0;nDownNode<(1<<DIM);nDownNode++) if (node->downNode[nDownNode]!=NULL) GetParticleDataBlockCheckSum(node->downNode[nDownNode],CheckSum,PrevNodeThread);
  }
}








#if _PIC_FIELD_SOLVER_MODE_ == _PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_
#include "ecsim/standalone_restart.h"
#include "ecsim/sphere_material.h"
#include "ecsim/bounded_full_orbit_fields.h"
#include "ecsim/gauss_correction.h"
#if _MESH_DIMENSION_ == 3
#include "ecsim/insulating_body_charge.h"
#endif
#include "ecsim/comoving_current.h"
#include "ecsim/magnetic_diffusion.h"
#include <sys/stat.h>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::StandaloneRestart {
namespace {
namespace PF=PIC::PersistentFormat;
// Keep the descriptor separate from generic sampling/particle readers. Their
// payload formats and all existing restart users retain their usual behavior.
// Every word is a little-endian uint64, including binary64 reinterpreted as
// bits. The two paired native payloads still require the writer's ABI.
enum Word { Schema,Completed,Step,PhysicalTime,Interval,Slot,MeshID,ConfigID,
            DriverID,FieldLength,FieldCRC,FieldLayout,ParticleLength,ParticleCRC,
            ParticleLayout,NumberOfWords };
using Words=std::array<std::uint64_t,NumberOfWords>;
constexpr std::uint64_t schemaVersion=1;
std::uint64_t Bits(double value) {
  static_assert(sizeof(double)==sizeof(std::uint64_t));
  std::uint64_t bits;
  std::memcpy(&bits,&value,sizeof bits);
  return bits;
}

void CheckScope(const std::string& directory) {
  // Generic restart writers still construct per-rank temporary names in
  // fixed-size buffers. Reject an overlength prefix before reaching them.
  Mover::RequireECSIMFullOrbitMover();
  if (directory.empty() || directory.size()>150 ||
      _MESH_DIMENSION_!=3 || _PIC_COUPLER_MODE_!=_PIC_COUPLER_MODE__OFF_ ||
      _PIC_GYROKINETIC_MODEL_MODE_!=_PIC_MODE_OFF_ ||
      _SIMULATION_TIME_STEP_MODE_!=_SINGLE_GLOBAL_TIME_STEP_ ||
      _PIC_FIELD_SOLVER_B_MODE_!=_PIC_FIELD_SOLVER_B_CENTER_BASED_ ||
      _AMR_MESH_TYPE_!=_AMR_MESH_TYPE__UNIFORM_ || _PIC_PARTICLE_MOVER__RELATIVITY_MODE_!=_PIC_MODE_OFF_ ||
      DoDivECorrection || GaussCorrection::Enabled() || ComovingCurrent::Enabled() || MagneticDiffusion::Enabled() ||
      !std::isfinite(dtTotal) || dtTotal<=0)
    exit(__LINE__,__FILE__,"ECSIM_RESTART_UNSUPPORTED_CONFIGURATION");
}

std::uint64_t Config(int capIdentity=LinearSolverSettings.EffectiveMaxIterPerCall()) {
  // Changing the Krylov dimension can change the returned field and every
  // later particle push. Fingerprint the effective dimension so a deck
  // fallback and an explicit request for the same solve can interoperate.
  auto identity=PF::LayoutIdentity({DIM,_BLOCK_CELLS_X_,_BLOCK_CELLS_Y_,_BLOCK_CELLS_Z_,
      _PIC_BC__PERIODIC_MODE_,_PIC_ECSIM_MODE_,_PIC_STENCIL_NUMBER_,
      _PIC_FIELD_SOLVER_B_MODE_,_PIC_FIELD_SOLVER_INPUT_UNIT_,_SIMULATION_PARTICLE_WEIGHT_MODE_,
      static_cast<unsigned>(BoundedFullOrbitFields::enabled),Bits(theta),Bits(corrCoeff),Bits(LightSpeed),Bits(E_conv),Bits(B_conv),Bits(length_conv),
      Bits(LinearSolverSettings.Tol),static_cast<unsigned>(capIdentity),
      static_cast<unsigned>(LinearSolverSettings.MaxRestarts),static_cast<unsigned>(LinearSolverSettings.Preconditioner),
      static_cast<unsigned>(LinearSolverSettings.ResidualPolicy),SamplingRestartLayoutIdentity(),ParticleRestartLayoutIdentity()});
  // The free-charge absorption policy and dielectric constant affect the
  // next physical sweep even for two equally sized native field records.
  // Preserve the verified pre-material identity for the historical unity /
  // absorb configuration. For the ambipolar scheme, an equal-sized centre
  // buffer need not contain the same physical record. Bind its version and
  // byte offset explicitly before any old history can be reinterpreted.
  if (SphereParticleBoundary::Selection()!=SphereParticleBoundary::Policy::Absorb ||
      SphereMaterial::RelativePermittivity()!=1.) {
    const int budget=SphereParticleBoundary::BudgetOffset();
    if (SphereParticleBoundary::Selection()==SphereParticleBoundary::Policy::Ambipolar && budget<0)
      exit(__LINE__,__FILE__,"ECSIM_RESTART_AMBIPOLAR_LAYOUT_UNREGISTERED");
    identity=PF::LayoutIdentity({identity,1,Bits(SphereMaterial::RelativePermittivity()),
        static_cast<unsigned>(SphereParticleBoundary::Selection()),static_cast<std::uint64_t>(budget)});
  }
  // Bind the endpoint option independently. A historical trajectory
  // checkpoint (including ambipolar admission) preserves its old identity.
  if (SphereParticleBoundary::Geometry()!=SphereParticleBoundary::GeometryModel::Trajectory)
    identity=PF::LayoutIdentity({identity,0x53504847454f0001ULL,
        static_cast<unsigned>(SphereParticleBoundary::Geometry())});
#if _MESH_DIMENSION_ == 3
  // Equal centre-buffer lengths do not establish the meaning of two
  // doubles. Bind use of the insulating reservoir, schema and OLD/NEW
  // offsets to the manifest; its geometry is part of the driver's ID.
  if (InsulatingBodyCharge::Enabled()) {
    const auto offset=InsulatingBodyCharge::SlotsOffset();
    if (offset<0) exit(__LINE__,__FILE__,"ECSIM_RESTART_BODY_CHARGE_LAYOUT_UNREGISTERED");
    identity=PF::LayoutIdentity({identity,1,1,static_cast<std::uint64_t>(offset),
        static_cast<std::uint64_t>(offset+sizeof(double))});
  }
  else identity=PF::LayoutIdentity({identity,0});
#endif
  for (int s=0;s<PIC::nTotalSpecies;++s) identity=PF::LayoutIdentity({identity,Bits(MolecularData::GetMass(s)),
      Bits(MolecularData::GetElectricCharge(s)),Bits(ParticleWeightTimeStep::GlobalParticleWeight[s])});
  return identity;
}

// Read the envelope identities into the manifest. The ordinary file readers
// subsequently validate the complete payload CRCs, file kinds and layouts.
void Member(const std::string& name,PF::Kind kind,std::uint64_t* out) {
  unsigned char header[PF::HeaderSize];
  FILE* stream=std::fopen(name.c_str(),"rb");
  if (!stream || std::fread(header,1,sizeof header,stream)!=sizeof header ||
      std::fclose(stream)!=0 || std::memcmp(header,PF::Magic,sizeof PF::Magic) ||
      PF::Get16(header+12)!=static_cast<unsigned>(kind) ||
      PF::Crc32(header,52)!=PF::Get32(header+52))
    exit(__LINE__,__FILE__,"ECSIM_RESTART_INVALID_PAIR_MEMBER");
  out[0]=PF::Get64(header+40);
  out[1]=PF::Get32(header+48);
  out[2]=PF::Get64(header+32);
}
}

void BeginResume() {
  if (phase!=Phase::Fresh || _PIC_COUPLER_MODE_!=_PIC_COUPLER_MODE__OFF_)
    exit(__LINE__,__FILE__,"ECSIM_RESTART_INVALID_SETUP_PHASE");
  phase=Phase::AwaitingFiles;
}

void Save(const std::string& directory,std::uint64_t driverIdentity) {
  CheckScope(directory);
  const long cycle=CPLR::FLUID::iCycle;
  if (cycle<=0 || !std::isfinite(cycle*dtTotal) ||
      !ValidMagneticSlots(PrevBOffset,CurrentBOffset) ||
      (phase!=Phase::Fresh && phase!=Phase::Running))
    exit(__LINE__,__FILE__,"ECSIM_RESTART_NOT_COMPLETED_STEP");
  // A new directory reserves one generation. Its manifest is the final
  // atomic publication; partial writes cannot damage an earlier generation.
  int ready=1;
  if (!PIC::ThisThread) ready=(::mkdir(directory.c_str(),0770)==0);
  MPI_Bcast(&ready,1,MPI_INT,0,MPI_GLOBAL_COMMUNICATOR);
  if (!ready) exit(__LINE__,__FILE__,"ECSIM_RESTART_GENERATION_ALREADY_EXISTS_OR_UNWRITABLE");
  const std::string fields=directory+"/fields",particles=directory+"/particles";
  Restart::SamplingData::Save(fields.c_str());
  Restart::SaveParticleData(particles.c_str());
  const auto meshID=Mesh::mesh->getMeshSignature();
  // Check the physical clock and history roles on all MPI ranks before a
  // root-only descriptor is allowed to describe the distributed state.
  const std::uint64_t local[]={static_cast<std::uint64_t>(cycle),Bits(dtTotal),
      static_cast<std::uint64_t>(CurrentBOffset),Config(),driverIdentity};
  std::uint64_t minima[5],maxima[5];
  MPI_Allreduce(local,minima,5,MPI_UINT64_T,MPI_MIN,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(local,maxima,5,MPI_UINT64_T,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  if (!std::equal(minima,minima+5,maxima))
    exit(__LINE__,__FILE__,"ECSIM_RESTART_RANK_STATE_MISMATCH");
  if (!PIC::ThisThread) {
    Words w{};
    w[Schema]=schemaVersion; w[Completed]=1; w[Step]=cycle;
    w[PhysicalTime]=Bits(cycle*dtTotal); w[Interval]=Bits(dtTotal);
    w[Slot]=CurrentBOffset/(3*sizeof(double)); w[MeshID]=meshID;
    w[ConfigID]=Config(); w[DriverID]=driverIdentity;
    Member(fields,PF::Kind::SamplingRestart,&w[FieldLength]);
    Member(particles,PF::Kind::ParticleRestart,&w[ParticleLength]);
    std::vector<unsigned char> data(8*w.size());
    for (unsigned i=0;i<w.size();++i) PF::Put64(&data[8*i],w[i]);
    if (PF::WriteAtomic(directory+"/complete",PF::Kind::EcsimCompletedStep,PF::CanonicalLittleEndian,
        schemaVersion,data)!=PF::Status::Success)
      exit(__LINE__,__FILE__,"ECSIM_RESTART_DESCRIPTOR_WRITE_FAILED");
  }
  MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
}

long Restore(const std::string& directory,std::uint64_t driverIdentity) {
  CheckScope(directory);
  if (phase!=Phase::AwaitingFiles || ParticleBuffer::GetAllPartNum()!=0)
    exit(__LINE__,__FILE__,"ECSIM_RESTART_REQUIRES_EMPTY_RESUME_PROCESS");
  std::uint64_t size=0;
  FILE* stream=nullptr;
  std::array<unsigned char,8*NumberOfWords> payload{};
  if (PF::OpenValidated(directory+"/complete",PF::Kind::EcsimCompletedStep,schemaVersion,false,stream,size)
      !=PF::Status::Success || size!=payload.size() ||
      std::fread(payload.data(),1,payload.size(),stream)!=payload.size() || std::fclose(stream)!=0)
    exit(__LINE__,__FILE__,"ECSIM_RESTART_INVALID_OR_MISSING_DESCRIPTOR");
  Words w{};
  for (unsigned i=0;i<w.size();++i) w[i]=PF::Get64(&payload[8*i]);
  const auto meshID=Mesh::mesh->getMeshSignature();
  // Old standalone descriptors stored -1 for an inherited budget and could
  // not distinguish custom FLUID values. Read that legacy encoding only at
  // the historical standalone default of 200. New writers always store a
  // hash of the resolved value, even when the application inherits 200.
  const bool configMatches=w[ConfigID]==Config() ||
      (LinearSolverSettings.EffectiveMaxIterPerCall()==200 && w[ConfigID]==Config(-1));
  if (w[Schema]!=schemaVersion || w[Completed]!=1 || w[Step]==0 ||
      w[Step]>static_cast<unsigned long>(std::numeric_limits<long>::max()) ||
      w[Slot]>1 || w[Interval]!=Bits(dtTotal) || w[PhysicalTime]!=Bits(w[Step]*dtTotal) ||
      w[MeshID]!=meshID || !configMatches || w[DriverID]!=driverIdentity)
    exit(__LINE__,__FILE__,"ECSIM_RESTART_INCOMPATIBLE_DESCRIPTOR");
  const std::string fields=directory+"/fields",particles=directory+"/particles";
  Words members{};
  Member(fields,PF::Kind::SamplingRestart,&members[FieldLength]);
  Member(particles,PF::Kind::ParticleRestart,&members[ParticleLength]);
  if (!std::equal(w.begin()+FieldLength,w.end(),members.begin()+FieldLength))
    exit(__LINE__,__FILE__,"ECSIM_RESTART_GENERATION_MISMATCH");
  Restart::SamplingData::Read(fields.c_str());
  Restart::ReadParticleData(particles.c_str());
  CurrentBOffset=w[Slot]*3*sizeof(double);
  PrevBOffset=(1-w[Slot])*3*sizeof(double);
  CPLR::FLUID::iCycle=static_cast<long>(w[Step]);
  PublishRestoredFields();
  phase=Phase::NeedsRebuild;
  return CPLR::FLUID::iCycle;
}
}
#endif
