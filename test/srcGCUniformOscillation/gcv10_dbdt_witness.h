// Included in GCV05 only for the coupled phase-2 direction-lag witness.
#ifndef AMPS_GCV10_DBDT_WITNESS_H
#define AMPS_GCV10_DBDT_WITNESS_H

#if _PIC_GC_DBDT_MODE_ != _PIC_GC_DBDT_MODE__LAGGED_
#error "The periodic direction-lag witness requires DBDT LAGGED."
#endif

namespace DirectionWitness {

namespace FS=PIC::FieldSolver::Electromagnetic::ECSIM;
namespace PB=PIC::ParticleBuffer;
namespace GC=PIC::GYROKINETIC;

void CommitTransport();

// A transverse periodic corner E on the C2 quiet lattice. The prior
// centre magnetic field is one negative Faraday interval from B^0,
// holding this initial E fixed. The test subsequently solves both
// fields self-consistently. This prepares a bounded history without
// assuming a warm-plasma eigenfrequency.
void Prepare() {
  if (P.case_label!="C2" || P.unit_mode!="NORM" || !GC::Implicit::PolarizationEnabled ||
      P.cells_per_dim!=8 || P.B0[0]!=0.006 || P.B0[1]!=0.0 || P.B0[2]!=0.0 ||
      !(P.dt>0.0) || P.dt>0.0625)
    Fatal(__LINE__,"GCV-10 direction witness needs the declared NORM C2 dt, polarization and axial B0");

  constexpr double relativeAmplitude=0.005;
  const auto cornerEy=[&](int i) {
    const int n=P.cells_per_dim;
    const int wrapped=(i%n+n)%n;
    return relativeAmplitude*P.B0[0]*std::sin(2.0*std::acos(-1.0)*wrapped/n);
  };
  const double faraday=FS::LightSpeed*FS::E_conv*P.dt/(h*FS::length_conv*FS::B_conv);
  for (int n=0;n<PIC::DomainBlockDecomposition::nLocalBlocks;++n) {
    auto* node=PIC::DomainBlockDecomposition::BlockTable[n];
    if (!node->block) continue;
    const int first=std::lround((node->xmin[0]-P.xmin)/h);
    for (int k=-_GHOST_CELLS_Z_;k<=_BLOCK_CELLS_Z_+_GHOST_CELLS_Z_;++k)
      for (int j=-_GHOST_CELLS_Y_;j<=_BLOCK_CELLS_Y_+_GHOST_CELLS_Y_;++j)
        for (int i=-_GHOST_CELLS_X_;i<=_BLOCK_CELLS_X_+_GHOST_CELLS_X_;++i) {
          const double e=cornerEy(first+i);
          auto* corner=node->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k));
          if (corner) {
            auto* field=corner->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset;
            reinterpret_cast<double*>(field+FS::CurrentEOffset)[FS::EyOffsetIndex]=e;
            reinterpret_cast<double*>(field+FS::OffsetE_HalfTimeStep)[FS::EyOffsetIndex]=e;
          }
        }
    for (int k=-_GHOST_CELLS_Z_;k<_BLOCK_CELLS_Z_+_GHOST_CELLS_Z_;++k)
      for (int j=-_GHOST_CELLS_Y_;j<_BLOCK_CELLS_Y_+_GHOST_CELLS_Y_;++j)
        for (int i=-_GHOST_CELLS_X_;i<_BLOCK_CELLS_X_+_GHOST_CELLS_X_;++i) {
          auto* centre=node->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
          if (centre) {
            auto* prior=reinterpret_cast<double*>(centre->GetAssociatedDataBufferPointer()+
                PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset+FS::PrevBOffset);
            prior[FS::BzOffsetIndex]=faraday*(cornerEy(first+i+1)-cornerEy(first+i));
          }
        }
  }
  PIC::BC::ExternalBoundary::UpdateData();
  CommitTransport();
}

// Both direction-lag fixtures prepare E^0, B^0, and B^-1 before calling
// this routine. Initialize D34 from the GC-only response with the same
// S2/CIC gathers the first deposit will use. Keep the direction lag and
// exclude electric polarization in the committed transport.
void CommitTransport() {
  GC::Dbdt::DeclareMagneticHistory(P.dt);
  const double mass=CodeMass(iElectron);
  const double charge=CodeCharge(iElectron);
  for (int n=0;n<PIC::DomainBlockDecomposition::nLocalBlocks;++n) {
    auto* node=PIC::DomainBlockDecomposition::BlockTable[n];
    if (!node->block || IsPeriodicGhostBlock(node)) continue;
    for (int cell=0;cell<_BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_;++cell) {
      for (long p=node->block->FirstCellParticleTable[cell];p!=-1;p=PB::GetNext(p)) {
        auto* data=PB::GetParticleDataPointer(p);
        if (PB::GetI(data)!=iElectron) continue;
        auto* x=PB::GetX(data);
        FS::Magnetization::Stencil stencil;
        FS::Magnetization::BuildStencil(x,node,stencil,iElectron);
        double field[3],previous[3],grad[3][3],electric[3],rate[3];
        FS::Magnetization::Gather(stencil,FS::CurrentBOffset,field,grad);
        FS::Magnetization::Gather(stencil,FS::PrevBOffset,previous,nullptr);
        FS::GetGCElectricField(electric,x,node,FS::CurrentEOffset);
        GC::Implicit::cResponse response;
        if (GC::Implicit::ComputeTangentDirectionRate(field,previous,P.dt,rate)!=GC::Implicit::Status::Success ||
            GC::Implicit::ComputeImplicitResponse(field,grad,PB::GetVParallel(data),PB::GetMagneticMoment(data),
                charge,mass,P.dt,FS::theta,nullptr,false,response,rate)!=GC::Implicit::Status::Success)
          Fatal(__LINE__,"GCV-10 direction witness startup response failed");
        double vparallel,transport[3];
        GC::Implicit::Evaluate(response,electric,vparallel,transport);
        GC::Dbdt::CommitGCVelocity(data,transport);
      }
    }
  }
}

}

#endif
