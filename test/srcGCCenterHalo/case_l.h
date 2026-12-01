// GCV-02 case L uses the same periodic mesh, field initialization and
// UpdateJMassMatrix as the other production fixtures. The analytic S2,
// C2 and CIC reference is in check_case_l.py.
namespace CaseL {

constexpr double parallelFraction=0x1p-12;
constexpr double perpendicularFraction=0x1p-12;
constexpr double eCrossBFraction=0x1p-5;

double Magnetic() {return 4.0*(si ? reference_tesla : 1.0);}
double VelocityScale() {return si ? light_si : 1.0;}
double Drift() {return eCrossBFraction*VelocityScale();}

void Prescribe() {
  if (!periodic || _PIC_GC_DBDT_MODE_ != _PIC_GC_DBDT_MODE__LAGGED_ ||
      (PIC::nTotalThreads!=1 && PIC::nTotalThreads!=2))
    Fail("GCV-02 case L requires periodic LAGGED with one or two ranks");
  // E^n=E^{n+theta}=+E0 xhat, B^n=B^{n-1}=+B0 zhat. The
  // uniform E has zero discrete Faraday curl, so this is an exact
  // constant history, with V_E=-E0/B0 yhat in both mover unit systems.
  const double magnetic=Magnetic(),electric=magnetic*Drift();
  for (auto* leaf=PIC::Mesh::mesh->BranchBottomNodeList;leaf;leaf=leaf->nextBranchBottomNode) {
    if (!leaf->block) continue;
    for (int k=-1;k<=block_side+1;++k) for (int j=-1;j<=block_side+1;++j)
      for (int i=-1;i<=block_side+1;++i) {
        auto* corner=leaf->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k));
        if (!corner) continue;
        auto* data=corner->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset;
        for (const auto time:{Solver::CurrentEOffset,Solver::OffsetE_HalfTimeStep}) {
          auto* E=reinterpret_cast<double*>(data+time);
          E[0]=electric;
          E[1]=E[2]=0.0;
        }
      }
    for (int k=-1;k<=block_side;++k) for (int j=-1;j<=block_side;++j)
      for (int i=-1;i<=block_side;++i) {
        auto* centre=leaf->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
        if (!centre) continue;
        auto* data=centre->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset;
        for (const auto time:{Solver::CurrentBOffset,Solver::PrevBOffset}) {
          auto* B=reinterpret_cast<double*>(data+time);
          B[0]=B[1]=0.0;
          B[2]=magnetic;
        }
      }
  }
  PIC::Parallel::UpdateGhostBlockData();
}

void Vector(FILE* output,const double* vector) {
  for (int d=0;d<3;++d) std::fprintf(output," %a",vector[d]);
}

void Seed(FILE* output,int electron,bool doubled,double mass) {
  // sin(2 pi (x+1/2)/8) expressed with the two rounded radicals
  // sqrt(2 ± sqrt(2))/2. Antisymmetry is exact in the loaded bits.
  constexpr double small=0x1.87de2a6aea963p-2,large=0x1.d906bcf328d46p-1;
  constexpr double sine[8]={small,large,large,small,-small,-large,-large,-small};
  const double v0=parallelFraction*VelocityScale(), vperp=perpendicularFraction*VelocityScale();
  const double mu=0.5*mass*vperp*vperp/Magnetic();
  const double committed[3]={0.0,-Drift(),0.0};
  for (int b=0;b<PIC::DomainBlockDecomposition::nLocalBlocks;++b) {
    auto* node=PIC::DomainBlockDecomposition::BlockTable[b];
    if (!Physical(node)) continue;
    const auto origin=Origin(node);
    for (int k=0;k<block_side;++k) for (int j=0;j<block_side;++j)
      for (int i=0;i<block_side;++i) {
        const Index cell{origin[0]+i,origin[1]+j,origin[2]+k};
        double x[3]={cell[0]+0.5,cell[1]+0.5,cell[2]+0.5};
        const double up=v0*sine[cell[0]];
        double v[3]={0.0,-Drift(),up},correction=doubled ? 2.0 : 1.0;
        const long pointer=Particle::InitiateParticle(x,v,&correction,&electron,nullptr,
            _PIC_INIT_PARTICLE_MODE__ADD2LIST_,node);
        auto* data=Particle::GetParticleDataPointer(pointer);
        Particle::SetVParallel(up,data);
        Particle::SetVNormal(vperp,data);
        Particle::SetMagneticMoment(mu,data);
        PIC::GYROKINETIC::Dbdt::CommitGCVelocity(data,committed);
        const double weight=node->block->GetLocalParticleWeight(electron)*Particle::GetIndividualStatWeightCorrection(data);
        std::fprintf(output,"P %d %d %d %a %a %a",cell[0],cell[1],cell[2],
            Particle::GetVParallel(data),Particle::GetMagneticMoment(data),weight);
#if _PIC_GC_DBDT_MODE_ == _PIC_GC_DBDT_MODE__LAGGED_
        double stored[3];
        PIC::GYROKINETIC::Dbdt::ReadCommittedGCVelocity(data,stored);
        Vector(output,stored);
#endif
        Vector(output,Particle::GetX(data));
        std::fputc('\n',output);
      }
  }
}

void Dump(FILE* output) {
  VisitWorkingSet([&](const Index& origin,const Index& raw,Center* centre) {
    const auto* field=centre->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset;
    const auto* moment=Magnetization::MomentSlot(centre);
    std::fprintf(output,"L %d %d %d %d %d %d",origin[0],origin[1],origin[2],raw[0],raw[1],raw[2]);
    Vector(output,reinterpret_cast<const double*>(field+Solver::CurrentBOffset));
    Vector(output,reinterpret_cast<const double*>(field+Solver::PrevBOffset));
    Vector(output,moment);
    Vector(output,moment+3);
    std::fputc('\n',output);
  });
  const int electric=PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset;
  for (int b=0;b<PIC::DomainBlockDecomposition::nLocalBlocks;++b) {
    auto* node=PIC::DomainBlockDecomposition::BlockTable[b];
    if (!Physical(node)) continue;
    const auto origin=Origin(node);
    for (int k=0;k<=block_side;++k) for (int j=0;j<=block_side;++j)
      for (int i=0;i<=block_side;++i) {
        auto* corner=node->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k));
        const auto* data=corner->GetAssociatedDataBufferPointer();
        const auto* diagnostic=reinterpret_cast<const double*>(data+Magnetization::CornerCurrentOffset);
        std::fprintf(output,"K %d %d %d %d %d %d",origin[0],origin[1],origin[2],origin[0]+i,origin[1]+j,origin[2]+k);
        Vector(output,diagnostic);     // total diagnostic J_M
        Vector(output,diagnostic+3);   // intrinsic diagnostic J_M,mu
        Vector(output,diagnostic+6);   // moving diagnostic J_M,v
        Vector(output,reinterpret_cast<const double*>(data+electric)+Solver::JxOffsetIndex);
        Vector(output,reinterpret_cast<const double*>(data+electric+Solver::OffsetE_DepositSnapshot));
        std::fputc('\n',output);
      }
  }
}

void Run(FILE* output,int electron,bool doubled) {
  const auto unit=Solver::Units::ParticleChargeMass(electron);
  if (Magnetization::MomentComponents!=6 || Magnetization::CornerCurrentComponents!=9 ||
      !(unit.qCode<0.0 && unit.mCode>0.0)) Fail("invalid case L particle or diagnostic configuration");
  std::fprintf(output,"Q %d %d %a %a %a %a %a %a %a %a %a %a\n",si,doubled,Magnetic(),Magnetic()*Drift(),
      VelocityScale(),Solver::dtTotal,PIC::MolecularData::GetElectricCharge(electron),PIC::MolecularData::GetMass(electron),
      unit.qCode,unit.mCode,unit.qGaussian,unit.mGaussian);
  PIC::GYROKINETIC::Dbdt::DeclareMagneticHistory(Solver::dtTotal);
  Seed(output,electron,doubled,unit.mCode);
  Solver::UpdateJMassMatrix();
  Dump(output);
  DumpCurrentRhs(output);
}

}
