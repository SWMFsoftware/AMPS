#pragma once

namespace ApplicationScreen {
inline bool windSourceCapture=false;

inline void SelectWindSourceCapture() {
  // This witness only reads owner arrays and writes rank-local files. All
  // ranks enter the existing observer whether or not a capture is requested.
  const int option=OptionalInteger("AMPS_SCREEN_WIND_SOURCE",0);
  Check(option==0 || option==1,"wind source: expected selector 0 or 1");
  windSourceCapture=option==1;
  if (!windSourceCapture) return;
  const auto arm=FS::ComovingCurrent::Selection();
  // Capturing solve 2 during the longer temperature run ties the current
  // spectrum and thermal history to the very same particles and fields.
  Check(fullOrbitElectrons && periodicScreen && steps>=2 &&
      _PIC_FIELD_SOLVER_INPUT_UNIT_==_PIC_FIELD_SOLVER_INPUT_UNIT_NORM_ &&
      _PIC_ECSIM_MODE_==_PIC_ECSIM_MODE_NEW_ &&
      (arm==FS::ComovingCurrent::Mode::Advective || arm==FS::ComovingCurrent::Mode::LocalSmoothed),
      "wind source: requires at least two NORM periodic full-orbit NEW current steps");
}

inline FILE* WindSourceFile(const char* quantity) {
  const auto name=std::string("wind-source-v1-")+quantity+"-"+std::to_string(PIC::ThisThread)+".bin";
  FILE* file=std::fopen(name.c_str(),"wbx");
  Check(file!=nullptr,"wind source: cannot create a new capture");
  return file;
}

template<std::size_t N> void WriteWindSource(FILE* file,const std::array<double,N>& values) {
  Check(std::fwrite(values.data(),sizeof(double),N,file)==N,"wind source: short capture write");
}

inline void CaptureWindSource() {
  // AfterSolve still has the incoming X^(3/2), v^1 and B^1, the exact
  // Jhat/M used by solve 2, and the returned E^(3/2) that RecordWork used.
  // Take one coherent snapshot before UpdateB, UpdateE or the second push.
  // Rank files consist of native float64 rows. Grid keys are x-fast periodic
  // indices; solver rows have their own ownership. Never count ghost copies.
  FILE* grid=WindSourceFile("grid");
  FILE* particles=WindSourceFile("particles");
  FILE* rows=WindSourceFile("rhs");
  ForOwnedCells([&](Block* b,int i,int j,int k,const Index& x) {
    const double* f=Corner(b,i,j,k);
    const double* magnetic=Centre(b,i,j,k)+FS::CurrentBOffset/sizeof(double);
    std::array<double,13+243> g{};
    g[0]=CellID(x);
    for (int d=0;d<3;++d) {
      g[1+d]=FS::B_conv*magnetic[d];
      g[4+d]=FS::E_conv*f[FS::OffsetE_HalfTimeStep/sizeof(double)+d];
      g[7+d]=f[FS::JxOffsetIndex+d];
      g[10+d]=FS::ComovingCurrent::Explicit(reinterpret_cast<const char*>(f),d);
    }
    // Store M[g,d,e,offset] by physical component, irrespective of its
    // internal compact coefficient index. offset=x+3y+9z, offsets 0,-1,+1.
    for (int d=0;d<3;++d) for (int a=0;a<81;++a)
      g[13+81*d+a]=f[FS::MassMatrixOffsetIndex+FS::MassMatrixOffsetTable[d][a]];
    WriteWindSource(grid,g);
    int cell=i+blockCells[0]*(j+blockCells[1]*k);
    for (long id=b->block->FirstCellParticleTable[cell];id!=-1;id=PB::GetNext(id)) {
      auto* data=PB::GetParticleDataPointer(id);
      const int spec=PB::GetI(data);
      const auto unit=FS::Units::ParticleChargeMass(spec);
      std::array<double,9> p{};
      PB::GetX(p.data(),data);
      PB::GetV(p.data()+3,data);
      p[6]=b->block->GetLocalParticleWeight(spec)*PB::GetIndividualStatWeightCorrection(data);
      p[7]=unit.qGaussian;
      p[8]=unit.mGaussian;
      WriteWindSource(particles,p);
    }
  });
  // Isolate the actually assembled explicit source: b_row = other + a Jhat.
  // Sum E, B and M E^n separately; the observer never calls SampleRhsScalar
  // for J. This catches a prepared source that the production RHS ignored.
  using Quantity=FS::RhsEntry::Quantity;
  const auto* system=FS::Solver;
  for (int i=0;i<system->MatrixRowTableLength;++i) {
    const auto* row=system->MatrixRowTable[i];
    long double other=0,absolute=0;
    double coefficient=0;
    int terms=0;
    auto accumulate=[&](const FS::RhsEntry& s) {
      if (s.quantity==Quantity::J) {
        Check(s.component==row->iVar,"wind source: off-component explicit current");
        coefficient=s.coeff;
        ++terms;
      } else {
        const long double term=static_cast<long double>(s.coeff)*FS::SampleRhsScalar(s);
        other+=term;
        absolute+=std::abs(term);
      }
    };
    for (const auto& s:row->support_center_vector) accumulate(s);
    for (const auto& s:row->support_corner_vector) accumulate(s);
    Check(terms==1 && coefficient!=0,"wind source: missing or duplicate explicit RHS term");
    WriteWindSource(rows,std::array<double,6>{double(3*CellID(RowIndex(row))+row->iVar),
        system->SubdomainPartialRHS[i],double(other),coefficient,double(absolute),double(row->iVar)});
  }
  for (FILE* f:{grid,particles,rows}) Check(std::fclose(f)==0,"wind source: incomplete rank capture");
}
} // namespace ApplicationScreen
