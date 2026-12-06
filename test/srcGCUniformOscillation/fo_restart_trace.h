// Included in ApplicationScreen after its mesh/particle helpers. Compare the
// actual state handed to each successive operation in the split and unbroken
// runs. One file per rank avoids changing reduction or particle-list ordering.
namespace RestartTrace {
inline bool enabled=false,legacyExchange=false,rearm=false;
inline long idOffset=-1;
inline int freshFieldCalls=0,freshLoadCalls=0;
inline std::string writeDirectory,readDirectory;

// The physical collection count is cumulative and is part of this driver's
// restart contract. The root writes global counts into the existing
// application extension. On read, retain that history on the root only so
// the next MPI sum includes it exactly once.
inline long long savedHits[2]{};
inline void WriteCounters(FILE* stream) {
  Check(std::fwrite(savedHits,sizeof(long long),2,stream)==2,"K1 hit history write failed");
}
inline void ReadCounters(FILE* stream) {
  Check(std::fread(savedHits,sizeof(long long),2,stream)==2 &&
      savedHits[0]>=0 && savedHits[1]>=0,"K1 hit history read failed");
  for (int s=0;s<2;++s) sphereHits[s]=PIC::ThisThread ? 0 : savedHits[s];
}
inline void RegisterCounters() {
  Check(!PIC::Restart::UserAdditionalRestartDataRead && !PIC::Restart::UserAdditionalRestartDataSave,
        "K1 application restart extension already in use");
  PIC::Restart::SetUserAdditionalRestartData(ReadCounters,WriteCounters);
}

inline void Tag(long particle,int cell,int sample,int sp) {
  if (!enabled) return;
  const std::uint64_t key=(static_cast<std::uint64_t>(cell)*markersPerCell+sample)*2+sp;
  std::memcpy(PB::GetParticleDataPointer(particle)+idOffset,&key,sizeof key);
}

inline std::uint64_t Configuration() {
  auto bits=[](double v){std::uint64_t u;std::memcpy(&u,&v,sizeof u);return u;};
  auto id=PIC::PersistentFormat::LayoutIdentity({1,static_cast<unsigned>(cells[0]),
      static_cast<unsigned>(cells[1]),static_cast<unsigned>(cells[2]),bits(h),
      seed,static_cast<unsigned>(markersPerCell),static_cast<unsigned>(counterStride),
      static_cast<unsigned>(gyrophaseStream),static_cast<unsigned>(periodicScreen),
      static_cast<unsigned>(enabled),static_cast<std::uint64_t>(idOffset),bits(vt[0]),bits(vt[1]),bits(b0)});
  for (int d=0;d<3;++d)
    id=PIC::PersistentFormat::LayoutIdentity({id,bits(axis[d]),bits(flow[d]),
        bits(sphereCenter[d])});
  id=PIC::PersistentFormat::LayoutIdentity({id,static_cast<unsigned>(absorbingBody!=nullptr),bits(sphereRadius)});
  if (FS::SphereMaterial::RelativePermittivity()!=1. || FS::SphereParticleBoundary::Selection()!=FS::SphereParticleBoundary::Policy::Absorb)
    id=PIC::PersistentFormat::LayoutIdentity({id,bits(FS::SphereMaterial::RelativePermittivity()),
        static_cast<unsigned>(FS::SphereParticleBoundary::Selection())});
  return id;
}

// Observe the owner component that first diverged on the legacy bounded
// exchange. On [0,8]^3 cell 423 is (7,4,6). Its lower corner lies on an
// internal block seam although x=7 is in the last physical cell.
inline void ObserveAdvance(bool before) {
  if (step!=1) return;
  ForOwnedCells([&](Block* node,int i,int j,int k,const Index& xyz) {
    if (CellID(xyz)==423)
      std::printf("K1_E_OWNER %d %s %.17g\n",PIC::ThisThread,before ? "pre-exchange" : "post-exchange",
                  Corner(node,i,j,k)[FS::CurrentEOffset/sizeof(double)]);
  });
}

inline void Write(bool firstUse=false) {
  if (!enabled) return;
  namespace SR=FS::StandaloneRestart;
  const std::string suffix=std::to_string(step)+"-"+std::to_string(PIC::ThisThread)+".bin";
  FILE* fields=std::fopen(((firstUse ? "k1-rebuilt-" : "k1-fields-")+suffix).c_str(),"wbx");
  FILE* corners=firstUse ? nullptr : std::fopen(("k1-corners-"+suffix).c_str(),"wbx");
  FILE* markers=firstUse ? nullptr : std::fopen(("k1-markers-"+suffix).c_str(),"wbx");
  Check(fields && (firstUse || (corners && markers)),"K1 trace file creation failed");
  auto write=[&](FILE* f,const double* data,std::size_t n) {
    Check(std::fwrite(data,sizeof(double),n,f)==n,"K1 trace write failed");
  };
  ForOwnedCells([&](Block* node,int i,int j,int k,const Index& xyz) {
    const double id=CellID(xyz);
    const auto* e=Corner(node,i,j,k);
    write(fields,&id,1);
    if (!firstUse) {
      // A bounded grid has an additional physical high face. Assign each
      // such corner to the cell on its negative side in that direction;
      // all other corners belong to the co-indexed cell. Save every
      // independent physical DOF once for an owner-only divergence oracle.
      int extent[3];
      for (int d=0;d<3;++d) extent[d]=!periodicScreen && xyz[d]==cells[d]-1 ? 2 : 1;
      for (int z=0;z<extent[2];++z) for (int y=0;y<extent[1];++y) for (int x=0;x<extent[0];++x) {
        const int nx=cells[0]+int(!periodicScreen), ny=cells[1]+int(!periodicScreen);
        const double key=xyz[0]+x+nx*(xyz[1]+y+ny*(xyz[2]+z));
        const auto* c=Corner(node,i+x,j+y,k+z);
        write(corners,&key,1);
        write(corners,c+FS::CurrentEOffset/sizeof(double),3);
        write(corners,c+FS::OffsetE_HalfTimeStep/sizeof(double),3);
      }
      write(fields,e+FS::CurrentEOffset/sizeof(double),3);
      write(fields,e+FS::OffsetE_HalfTimeStep/sizeof(double),3);
      const auto* b=Centre(node,i,j,k);
      write(fields,b+FS::CurrentBOffset/sizeof(double),3);
      write(fields,b+FS::PrevBOffset/sizeof(double),3);
      write(fields,b+FS::netChargeOldIndex,1);
      write(fields,b+FS::netChargeNewIndex,1);
      write(fields,b+FS::divEIndex,1);
      const int cell=i+blockCells[0]*(j+blockCells[1]*k);
      for (long p=node->block->FirstCellParticleTable[cell];p!=-1;p=PB::GetNext(p)) {
        auto* data=PB::GetParticleDataPointer(p);
        std::uint64_t key;
        std::memcpy(&key,data+idOffset,sizeof key);
        const int sp=PB::GetI(data);
        const double meta[]={double(key),id,double(sp),node->block->GetLocalParticleWeight(sp)*PB::GetIndividualStatWeightCorrection(data)};
        write(markers,meta,4); write(markers,PB::GetX(data),3); write(markers,PB::GetV(data),3);
      }
    }
    write(fields,e+FS::JxOffsetIndex,3);
    write(fields,e+FS::MassMatrixOffsetIndex,243);
  });
  Check(std::fclose(fields)==0 && (!markers || std::fclose(markers)==0) && (!corners || std::fclose(corners)==0),"K1 trace close failed");
  if (!firstUse) {
    long long hits[2]{};
    MPI_Allreduce(sphereHits,hits,2,MPI_LONG_LONG_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    if (!PIC::ThisThread) std::printf("K1_HITS %d %lld %lld\n",step,hits[0],hits[1]);
  }
  if (!firstUse)
    std::printf("K1_SETUP %d %d %d %d %d %d %u %u\n",step,PIC::ThisThread,FS::CurrentBOffset,FS::PrevBOffset,
        freshFieldCalls,freshLoadCalls,SR::deposits,SR::builds);
}
}
