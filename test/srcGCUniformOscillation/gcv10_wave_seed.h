// Optional test fixture. Included inside GCV05 after the periodic geometry
// helpers. Fields and velocities are in the compiled mover's code units.
#ifndef AMPS_GCV10_DIAGONAL_WAVE_SEED_H
#define AMPS_GCV10_DIAGONAL_WAVE_SEED_H

namespace WaveSeed {

namespace FS=PIC::FieldSolver::Electromagnetic::ECSIM;
namespace PB=PIC::ParticleBuffer;
using Complex=std::complex<double>;
using FourierVector=std::array<Complex,3>;

constexpr int Cells=8;
constexpr int SiteAxis=2;
constexpr int Sites=SiteAxis*SiteAxis*SiteAxis;
constexpr int GridPoints=Cells*Cells*Cells;
constexpr int StateValues=(2+Sites)*3*2;
long int IonKeyOffset=-1;
FourierVector Electric,ElectricPreviousHalf,Magnetic,MagneticPrevious;
std::array<FourierVector,Sites> IonVelocity;
FILE *modeFile=nullptr;

bool Enabled() {
  return P.case_label=="W" || P.case_label=="W-db";
}

Complex Phase(int cell,double stagger) {
  const int index=(cell%Cells+(cell/Cells)%Cells+cell/(Cells*Cells))%Cells;
  // Positive k=(1,1,1) Fourier coefficient, referenced to the box lower
  // corner. A centre phase includes the half shift on all three axes.
  const double phase=2*Pi*(index+stagger)/Cells;
  return {std::cos(phase),std::sin(phase)};
}

void Read() {
  const bool directionLag=P.case_label=="W-db";
  const bool compiledLag=_PIC_GC_DBDT_MODE_==_PIC_GC_DBDT_MODE__LAGGED_;
  if (directionLag!=compiledLag)
    Fatal(__LINE__,"diagonal W needs DBDT OFF and diagonal W-db needs DBDT LAGGED");
#ifndef AMPS_GCV10_DBDT_WITNESS
  if (directionLag) Fatal(__LINE__,"diagonal W-db needs AMPS_GCV10_DBDT_WITNESS");
#endif
  if (P.cells_per_dim!=Cells || P.particles_per_cell_dim!=SiteAxis || P.gcv13_norm ||
      !(P.B0[0]>0) || P.B0[0]!=P.B0[1] || P.B0[0]!=P.B0[2] ||
      _PIC_GC_BM_PAIR_MODE_!=_PIC_GC_BM_PAIR_MODE__S2_CENTRE_)
    Fatal(__LINE__,"diagonal wave needs the declared S2 8^3 mesh, 2^3 sites and B0 along (1,1,1)");

  std::ifstream in("gcv10_wave.seed");
  std::string tag,unit,which,polarization,extra;
  int version=0;
  double step=0.0,spacing=0.0,background=0.0,density=0.0;
  if (!(in>>tag>>version>>unit>>which>>polarization>>step>>spacing>>background>>density) ||
      tag!="GCV10_DIAGONAL_WAVE" || version!=1 || unit!=P.unit_mode ||
      which!=P.case_label || polarization!=P.polarization)
    Fatal(__LINE__,"missing or incompatible gcv10_wave.seed");
  const auto matches=[](double stated,double value) {
    return std::isfinite(stated) &&
      std::abs(stated-value)<=8*std::numeric_limits<double>::epsilon()*std::abs(value);
  };
  if (!matches(step,P.dt) || !matches(spacing,h) || !matches(background,absB0) ||
      !matches(density,P.number_density))
    Fatal(__LINE__,"gcv10_wave.seed was generated for different parameters");
  const auto readVector=[&](FourierVector& vector) {
    for (auto& value:vector) {
      double real,imag;
      if (!(in>>real>>imag) || !std::isfinite(real) || !std::isfinite(imag))
        Fatal(__LINE__,"invalid Fourier coefficient in gcv10_wave.seed");
      value={real,imag};
    }
  };
  readVector(Electric);
  readVector(ElectricPreviousHalf);
  readVector(Magnetic);
  readVector(MagneticPrevious);
  for (auto& value:IonVelocity) readVector(value);
  if (in>>extra) Fatal(__LINE__,"unexpected coefficients in gcv10_wave.seed");

  // Opt-in fixture label, stored with the marker through MPI transport.
  // The material label anchors the linear ion sidebands to their original
  // cell and sublattice. It is independent of the particle-list order.
  PB::RequestDataStorage(IonKeyOffset,sizeof(int),alignof(int));
}

void SetCorner(char *offset,int cell) {
  auto *current=reinterpret_cast<double*>(offset+FS::CurrentEOffset);
  auto *previousHalf=reinterpret_cast<double*>(offset+FS::OffsetE_HalfTimeStep);
  const Complex phase=Phase(cell,0.0);
  for (int d=0;d<3;++d) {
    current[d]=std::real(Electric[d]*phase);
    previousHalf[d]=std::real(ElectricPreviousHalf[d]*phase);
  }
}

void SetCentre(char *offset,int cell) {
  auto *current=reinterpret_cast<double*>(offset+FS::CurrentBOffset);
  auto *previous=reinterpret_cast<double*>(offset+FS::PrevBOffset);
  const Complex phase=Phase(cell,1.5);
  for (int d=0;d<3;++d) {
    current[d]=P.B0[d]+std::real(Magnetic[d]*phase);
    previous[d]=P.B0[d]+std::real(MagneticPrevious[d]*phase);
  }
}

void SeedIonVelocity(int cell,int site,double *velocity) {
  // The eigenvector already contains the CIC gather phase of this site.
  // Multiply by the cell phase once.
  const Complex phase=Phase(cell,0.0);
  for (int d=0;d<3;++d) velocity[d]+=std::real(IonVelocity[site][d]*phase);
}

void TagIon(long ptr,int cell,int site) {
  const int key=cell*Sites+site;
  std::memcpy(PB::GetParticleDataPointer(ptr)+IonKeyOffset,&key,sizeof(key));
}

void Observe(int step) {
  if (FS::theta!=0.5 || FS::corrCoeff!=0.0)
    Fatal(__LINE__,"diagonal wave requires theta=1/2 and corrCoeff=0");
  if (PIC::ThisThread==0 && step==0) {
    modeFile=std::fopen("gcv10_wave_modes.dat","w");
    if (!modeFile) Fatal(__LINE__,"could not create gcv10_wave_modes.dat");
    std::fprintf(modeFile,"# GCV10_DIAGONAL_WAVE_MODES 1\n");
  }
  std::array<double,StateValues> local{};
  std::array<int,2+Sites> localCount{};
  // The real field contains a conjugate pair at +/-k. The factor of
  // 2/N below reconstructs the complex amplitude in Re(a exp(ikx)).
  const auto accumulate=[&](int term,const double *values,const double *background,Complex phase) {
    for (int d=0;d<3;++d) {
      const Complex value=(values[d]-(background ? background[d] : 0.0))*std::conj(phase);
      local[6*term+2*d]+=value.real();
      local[6*term+2*d+1]+=value.imag();
    }
    ++localCount[term];
  };
  for (int n=0;n<PIC::DomainBlockDecomposition::nLocalBlocks;++n) {
    auto *node=PIC::DomainBlockDecomposition::BlockTable[n];
    if (!node->block || node->Thread!=PIC::ThisThread || IsPeriodicGhostBlock(node)) continue;
    for (int k=0;k<_BLOCK_CELLS_Z_;++k) for (int j=0;j<_BLOCK_CELLS_Y_;++j)
      for (int i=0;i<_BLOCK_CELLS_X_;++i) {
        const int cell=GlobalCornerIndex(node,i,j,k);
        auto *corner=node->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k));
        auto *centre=node->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
        const auto *e=reinterpret_cast<const double*>(corner->GetAssociatedDataBufferPointer()+
          PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset+FS::CurrentEOffset);
        const auto *b=reinterpret_cast<const double*>(centre->GetAssociatedDataBufferPointer()+
          PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset+FS::CurrentBOffset);
        accumulate(0,e,nullptr,Phase(cell,0.0));
        accumulate(1,b,P.B0,Phase(cell,1.5));
      }
    for (int cell=0;cell<_BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_;++cell) {
      for (long ptr=node->block->FirstCellParticleTable[cell];ptr!=-1;ptr=PB::GetNext(ptr)) {
        auto *data=PB::GetParticleDataPointer(ptr);
        if (PB::GetI(data)!=iIon) continue;
        int key;
        std::memcpy(&key,data+IonKeyOffset,sizeof(key));
        if (key<0 || key>=GridPoints*Sites) Fatal(__LINE__,"invalid diagonal wave ion label");
        double velocity[3];
        PB::GetV(velocity,data);
        accumulate(2+key%Sites,velocity,nullptr,Phase(key/Sites,0.0));
      }
    }
  }
  std::array<int,2+Sites> count;
  std::array<double,StateValues> state;
  MPI_Reduce(localCount.data(),count.data(),count.size(),MPI_INT,MPI_SUM,0,MPI_GLOBAL_COMMUNICATOR);
  MPI_Reduce(local.data(),state.data(),state.size(),MPI_DOUBLE,MPI_SUM,0,MPI_GLOBAL_COMMUNICATOR);
  if (PIC::ThisThread==0) {
    for (const int actual:count) if (actual!=GridPoints)
      Fatal(__LINE__,"incomplete diagonal wave Fourier state");
    std::fprintf(modeFile,"%d",step);
    for (const double value:state) std::fprintf(modeFile," %a",value*(2.0/GridPoints));
    std::fputc('\n',modeFile);
    if (step==P.n_steps) {
      std::fprintf(modeFile,"# GCV10_WAVE_COMPLETED %d\n",step);
      std::fclose(modeFile);
      modeFile=nullptr;
    }
  }
}

}

#endif
