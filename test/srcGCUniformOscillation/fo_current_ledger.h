#pragma once

// Read-only witnesses for the periodic, NORM, full-orbit two-push ledger.
// The solver, mover, communication and subsequent deposit run through
// PIC::TimeStep. The witness only sets the specified launch, records unique
// physical owners, and asks ComputeNetCharge to refresh its diagnostic slot.
namespace FullOrbitLedger {
using namespace ApplicationScreen;
namespace Current=FS::ComovingCurrent;

template<std::size_t N> void Write(FILE* f,const std::array<double,N>& row) {
  Check(std::fwrite(row.data(),sizeof(double),N,f)==N,"ledger: incomplete binary snapshot");
}
FILE* Open(const char* field,int step) {
  const auto name=std::string(field)+"-"+std::to_string(step)+"-"+std::to_string(PIC::ThisThread)+".bin";
  auto* f=std::fopen(name.c_str(),"wbx");
  Check(f!=nullptr,"ledger: cannot create unique binary snapshot");
  return f;
}

// Centre charge is initialized at X^0 = X^(1/2) - U dt/2. Integrate the
// staggered 1-D Gauss law E[g+1]-E[g]=4*pi*h*rho[g] along the periodic
// coordinate. The transverse sheets are identical, so one line and no FFT
// suffices. Remove the constant E mode and check periodic compatibility.
void SetLaunch(int direction,bool work) {
  const int n=cells[direction];
  std::vector<double> charge(n),field(n);
  ForOwnedCells([&](Block* block,int i,int j,int k,const Index& cell) {
    if (cell[2]!=0 || cell[1-direction]!=0) return;
    for (long id=block->block->FirstCellParticleTable[i+blockCells[0]*(j+blockCells[1]*k)];id!=-1;id=PB::GetNext(id)) {
      auto* data=PB::GetParticleDataPointer(id);
      const int s=PB::GetI(data);
      const double q=FS::Units::ParticleChargeMass(s).qGaussian*block->block->GetLocalParticleWeight(s)
          *PB::GetIndividualStatWeightCorrection(data);
      Vec x; PB::GetX(x.data(),data);
      const double u=(x[direction]-0.5*dt*flow[direction])/h-0.5;
      const int lo=static_cast<int>(std::floor(u));
      charge[Wrap(lo,n)]+=q*(lo+1-u)/(h*h*h);
      charge[Wrap(lo+1,n)]+=q*(u-lo)/(h*h*h);
    }
  });
  MPI_Allreduce(MPI_IN_PLACE,charge.data(),n,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  double mean=0;
  for (int i=1;i<n;++i) {
    field[i]=field[i-1]+4*Pi*h*charge[i-1]; mean+=field[i]/n;
  }
  double absq=0;
  for (double q:charge) absq+=std::abs(q);
  const double closure=field.back()+4*Pi*h*charge.back();
  // Net charge is a sum of signed species weights. Bound rounding using
  // the charge of BOTH species before cancellation, also for the neutral run.
  const double bound=128*std::numeric_limits<double>::epsilon()*4*Pi*h*(absq+n*2./16);
  Check(std::abs(closure)<=bound,"ledger: incompatible mean Gauss charge");
  // Initialize all allocated images: the interpolation and Maxwell stencils
  // can address a neighbour copy at an MPI or periodic face.
  for (int b=0;b<PIC::DomainBlockDecomposition::nLocalBlocks;++b) {
    auto* block=PIC::DomainBlockDecomposition::BlockTable[b];
    if (!block->block) continue;
    const auto origin=BlockOrigin(block);
    for (int k=-ghostCells[2];k<=blockCells[2]+ghostCells[2];++k)
    for (int j=-ghostCells[1];j<=blockCells[1]+ghostCells[1];++j)
    for (int i=-ghostCells[0];i<=blockCells[0]+ghostCells[0];++i) {
      if (!block->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k))) continue;
      const int g=Wrap(direction==0 ? origin[0]+i : origin[1]+j,n);
      for (int offset:{FS::CurrentEOffset,FS::OffsetE_HalfTimeStep}) {
        double* e=Corner(block,i,j,k)+offset/sizeof(double);
        std::copy(electric.begin(),electric.end(),e);
        e[direction]+=field[g]-mean;
        if (work) e[0]+=std::cos(2*Pi*g/n)/1024.;
      }
    }
  }
  PIC::BC::ExternalBoundary::UpdateData();
}

void Snapshot(int step) {
  FS::ComputeNetCharge(false);
  FILE* grid=Open("grid",step);
  FILE* markers=Open("markers",step);
  ForOwnedCells([&](Block* block,int i,int j,int k,const Index& cell) {
    const double key=CellID(cell);
    const auto* e=Corner(block,i,j,k);
    const auto* b=Centre(block,i,j,k);
    std::array<double,11> row{key,b[FS::netChargeNewIndex]};
    for (int d=0;d<3;++d) {
      row[2+d]=e[FS::CurrentEOffset/sizeof(double)+d];
      row[5+d]=b[FS::CurrentBOffset/sizeof(double)+d];
      row[8+d]=e[FS::OffsetE_HalfTimeStep/sizeof(double)+d];
    }
    Write(grid,row);
    for (long id=block->block->FirstCellParticleTable[i+blockCells[0]*(j+blockCells[1]*k)];id!=-1;id=PB::GetNext(id)) {
      auto* data=PB::GetParticleDataPointer(id);
      const int s=PB::GetI(data);
      // This short cold fixture never crosses its original cell. The offline
      // scorer checks that (species, cell) remains a bijection and that each
      // displacement equals the actual production push.
      std::array<double,10> p{key,double(s==species[0] ? 0 : 1),block->block->GetLocalParticleWeight(s),
          PB::GetIndividualStatWeightCorrection(data)};
      PB::GetX(p.data()+4,data); PB::GetV(p.data()+7,data); Write(markers,p);
    }
  });
  Check(std::fclose(grid)==0 && std::fclose(markers)==0,"ledger: snapshot close failed");
}

template<class Visitor> void VisitReturnedRows(int step,Visitor visit) {
  // b and the rounded assembled coefficients survive the end-of-push deposit.
  // Halo columns use the solver's own remote ordering. An extended-precision
  // evaluation bounds b-A*x for the returned unknown, including cancellations
  // that would be lost by reconstructing x from the rounded stored fields.
  static_assert(std::numeric_limits<long double>::digits>=64,"ledger needs extended precision");
  auto* system=FS::Solver;
  double* x=system->SubdomainPartialUnknownsVector;
  Check(x && system->SubdomainPartialRHS && FS::LinearSolverReport.nSolves==step,"ledger: missing solve");
  double** peers=nullptr;
  system->ExchangeIntermediateUnknownsData(x,peers);
  for (int n=0;n<system->MatrixRowTableLength;++n) {
    auto* row=system->MatrixRowTable[n];
    const double rhs=system->SubdomainPartialRHS[n];
    Check(3*row->CornerNode->LinearSolverUnknownVectorIndex+row->iVar==n && rhs==row->Rhs,"ledger: solver row order changed");
    long double residual=rhs,scale=std::abs(rhs);
    for (int j=0;j<row->nNonZeroElements;++j) {
      const auto& a=row->ElementDataTable[j];
      const auto* v=(a.Thread==PIC::ThisThread) ? x : peers[a.Thread];
      const long double term=static_cast<long double>(a.MatrixElementValue)*v[3*a.UnknownVectorIndex+a.iVar];
      residual-=term; scale+=std::abs(term);
    }
    const double err=(2*row->nNonZeroElements+10)*std::numeric_limits<long double>::epsilon()*scale
        +std::numeric_limits<double>::epsilon()*std::abs(residual);
    visit(RowIndex(row),row->iVar,x[n],rhs,double(residual),err);
  }
  for (int rank=0;rank<PIC::nTotalThreads;++rank) delete[] peers[rank];
  amps_free_managed(peers);
}

void ReturnedSolve(int step) {
  FILE* f=Open("solve",step);
  VisitReturnedRows(step,[&](const Index& cell,int component,double x,double rhs,double residual,double err) {
    Write(f,std::array<double,6>{double(CellID(cell)),double(component),x,rhs,residual,err});
  });
  Check(std::fclose(f)==0,"ledger: solver snapshot close failed");
}

int Run(int argc,char** argv) {
  PIC::InitMPI();
  Check(argc==6,"usage: amps --fo-current-ledger full|taper moving|rest -2|0|2 axial|work");
  const std::string shape=argv[2],frame=argv[3],level=argv[4],control=argv[5];
  Check((shape=="full" || shape=="taper") && (frame=="moving" || frame=="rest") &&
      (level=="-2" || level=="0" || level=="2") && (control=="axial" ||
      (control=="work" && shape=="full" && frame=="moving" && level=="2")),
      "ledger: unsupported fixture");
  FullOrbitSparse::Initialize(frame);
  Check(periodicScreen && FS::corrCoeff==0 && FS::theta==0.5 && !FS::DoDivECorrection &&
      _PIC_ECSIM_MODE_==_PIC_ECSIM_MODE_NEW_ && FS::E_conv==1 && FS::B_conv==1 &&
      (Current::Selection()==Current::Mode::Laboratory || Current::Selection()==Current::Mode::Advective),
      "ledger: requires periodic NORM compact full-orbit laboratory or advective current");
  FS::LinearSolverSettings.Tol=5e-13;
  FS::LinearSolverSettings.MaxIterPerCall=200;
  FS::LinearSolverSettings.MaxRestarts=3;
  const int axisIndex=control=="work" ? 1 : 0;
  FullOrbitSparse::LoadMarkers(shape,std::stoi(level),axisIndex);
  SetLaunch(axisIndex,control=="work");
  if (!PIC::ThisThread) {
    std::printf("FO_LEDGER_V1 %s %s %s %s %s %d %.17g",Current::Name(Current::Selection()),
        shape.c_str(),frame.c_str(),level.c_str(),control.c_str(),PIC::nTotalThreads,dt);
    for (int s:species) {
      const auto u=FS::Units::ParticleChargeMass(s); std::printf(" %.17g %.17g",u.qGaussian,u.mGaussian);
    }
    std::putchar('\n');
  }
  Snapshot(0);
  for (int n=1;n<=2;++n) {
    PIC::TimeStep();
    ReturnedSolve(n); Snapshot(n);
    if (!PIC::ThisThread) std::printf("FO_LEDGER_WORK %d %.21Le\n",n,Current::LastWork());
  }
  MPI_Finalize();
  return 0;
}
}
