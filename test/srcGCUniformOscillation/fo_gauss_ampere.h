#pragma once

#include "ecsim/ampere_audit.h"
#include <fstream>

// Diagnostic for the frozen body-free NORM taper. It audits two complete
// periodic transverse faces of the normal electric flux, using the actual
// NEW assembly and returned linear-solver vector of one field step.
namespace FullOrbitGaussAmpere {
using namespace ApplicationScreen;
namespace Audit=FS::AmpereAudit;
inline constexpr int side=16, faceSize=side*side;
inline constexpr int left=8, right=9; // x=4 and 4.5 for the half-unit mesh
enum Column {
  OldE, StoredThetaE, Unknown, CurlOld, VacuumOld, VacuumIncrement, Explicit,
  MassOld, MassIncrement, Residual, RhsRound, MatrixRound, AbsTermScale,
  NewE, ColumnCount
};
inline std::ofstream trace, currentTrace;
inline std::vector<double> frame, oldB;
inline bool allCurrent=false;
inline std::uint64_t step=0;

inline void Reduce(std::vector<double>& owner) {
  MPI_Allreduce(MPI_IN_PLACE,owner.data(),owner.size(),MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
}
inline int Slot(const Index& x) {
  const int index=CellID(x);
  const int ix=index%side;
  return ix==left || ix==right ? (ix-left)*faceSize+index/side : -1;
}
inline std::vector<double> MagneticSlabs() {
  // Each row of the centre-to-corner curl uses the old and new B on
  // x-adjacent physical centres at indices 7, 8, 9. Save the canonical
  // fields independently of the centre pointers sampled during RHS
  // assembly, allowing a separate periodic stencil evaluation offline.
  std::vector<double> values(3*faceSize*3);
  ForOwnedCells([&](Block* b,int i,int j,int k,const Index& x) {
    const int slab=x[0]-(left-1);
    if(slab>=0 && slab<3) {
      const int index=3*(slab*faceSize+x[1]+side*x[2]);
      std::copy_n(Centre(b,i,j,k)+FS::CurrentBOffset/sizeof(double),3,values.data()+index);
    }
  });
  Reduce(values);
  return values;
}
inline void CaptureRows() {
  oldB=MagneticSlabs();
  frame.assign(2*faceSize*ColumnCount,0.);
  std::array<int,2*faceSize> seen{};
  auto* solver=FS::Solver;
  double* solution=solver->SubdomainPartialUnknownsVector;
  const double* rhs=solver->SubdomainPartialRHS;
  double** neighbours=nullptr;
  // The actual returned x is in original solve units. A fresh unknown
  // exchange retrieves the same remote columns that the assembled A uses.
  // This communication has its own scratch and never publishes fields.
  solver->ExchangeIntermediateUnknownsData(solution,neighbours);
  const double beta=4*Pi*FS::dtTotal*FS::theta;
  using Quantity=FS::RhsEntry::Quantity;
  std::vector<double> current(allCurrent ? 9*CellCount() : 0);
  std::vector<int> coverage(allCurrent ? 3*CellCount() : 0);
  for(int i=0;i<solver->MatrixRowTableLength;++i) {
    const auto* row=solver->MatrixRowTable[i];
    if(!row->CornerNode || !row->node || (!allCurrent && row->iVar!=0)) continue;
    const Index corner=RowIndex(row);
    const int slot=row->iVar==0 ? Slot(corner) : -1;
    if(slot<0 && !allCurrent) continue;
    if(slot>=0) ++seen[slot];
    std::array<long double,ColumnCount> values{};
    const auto* e=reinterpret_cast<const double*>(row->CornerNode->GetAssociatedDataBufferPointer()+
        PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset);
    values[OldE]=e[FS::CurrentEOffset/sizeof(double)+row->iVar];
    values[StoredThetaE]=e[FS::OffsetE_HalfTimeStep/sizeof(double)+row->iVar];
    values[Unknown]=solution[i];
    values[Residual]=rhs[i];
    values[AbsTermScale]=std::abs(rhs[i]);
    for(const auto& el:row->support_center_vector) {
      Check(el.quantity==Quantity::B && el.center,"Ampere audit: unexpected centre source");
      const long double term=static_cast<long double>(el.coeff)*FS::SampleRhsScalar(el);
      values[CurlOld]+=term;
      values[AbsTermScale]+=std::abs(term);
    }
    for(const auto& el:row->support_corner_vector) {
      // E^n and Jhat are the actual raw RHS samples. The MassMatrix
      // sampler returns M_ij E^n_j, with its native binary64 rounding,
      // and coeff already contains -beta, theta and unit factors.
      Column bucket=VacuumOld;
      switch(el.quantity) {
        case Quantity::E: break;
        case Quantity::J: bucket=Explicit; break;
        case Quantity::MassMatrix: bucket=MassOld; break;
        default: Check(false,"Ampere audit: unexpected corner source");
      }
      const long double term=static_cast<long double>(el.coeff)*FS::SampleRhsScalar(el);
      values[bucket]+=term;
      values[AbsTermScale]+=std::abs(term);
    }
    values[RhsRound]=static_cast<long double>(rhs[i])-(values[CurlOld]+values[VacuumOld]+values[Explicit]+values[MassOld]);
    int diagonal=0;
    for(int j=0;j<row->nNonZeroElements;++j) {
      const auto& element=row->ElementDataTable[j];
      const auto& samples=row->Elements[j];
      const auto* columns=element.Thread==PIC::ThisThread ? solution : neighbours[element.Thread];
      const int key=3*element.UnknownVectorIndex+element.iVar;
      const long double x=columns[key];
      const bool identity=element.Thread==PIC::ThisThread && key==i;
      diagonal+=int(identity);
      const long double vacuum=samples.MatrixElementParameterTable[0];
      const long double mass=samples.MatrixElementSupportTable[0] ?
        static_cast<long double>(*reinterpret_cast<const double*>(samples.MatrixElementSupportTable[0]))*beta : 0.;
      const long double assembled=element.MatrixElementValue;
      values[VacuumIncrement]+=(vacuum-int(identity))*x;
      values[MassIncrement]+=mass*x;
      values[Residual]-=assembled*x;  // signed b-A*x, BEFORE any storage
      values[MatrixRound]+=(vacuum+mass-assembled)*x;
      values[AbsTermScale]+=(std::abs(vacuum)+std::abs(mass)+std::abs(assembled))*std::abs(x);
    }
    Check(diagonal==1 && !row->support_center_vector.empty(),"Ampere audit: missing physical vacuum row");
    if(slot>=0) std::copy(values.begin(),values.end(),frame.data()+slot*ColumnCount);
    if(allCurrent) {
      const int key=3*CellID(corner)+row->iVar;
      ++coverage[key];
      // Three signed pieces of the actual time-centred current, on each
      // canonical corner. Jhat and M E_old enter the right hand side with
      // negative beta. The mass coefficient independently acts on the
      // returned increment xhat=E_theta-E_old with positive beta in A.
      current[3*key]=-values[Explicit]/beta;
      current[3*key+1]=-values[MassOld]/beta;
      current[3*key+2]=values[MassIncrement]/beta;
    }
  }
  for(int rank=0;rank<PIC::nTotalThreads;++rank) delete[] neighbours[rank];
  amps_free_managed(neighbours);
  MPI_Allreduce(MPI_IN_PLACE,seen.data(),seen.size(),MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  Check(std::all_of(seen.begin(),seen.end(),[](int count){return count==1;}),
      "Ampere audit: missing or duplicate physical row");
  Reduce(frame);
  if(allCurrent) {
    MPI_Allreduce(MPI_IN_PLACE,coverage.data(),coverage.size(),MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    Check(std::all_of(coverage.begin(),coverage.end(),[](int count){return count==1;}),
          "Ampere audit: missing or duplicate physical current row");
    Reduce(current);
    if(!PIC::ThisThread) {
      const std::uint64_t solve=step+1;
      currentTrace.write(reinterpret_cast<const char*>(&solve),sizeof(solve));
      currentTrace.write(reinterpret_cast<const char*>(current.data()),current.size()*sizeof(double));
      Check(bool(currentTrace),"Ampere audit: failed to write current frame");
    }
  }
}
inline void Observe(Audit::Stage stage) {
  if(stage==Audit::Stage::AfterSolve) {
    Check(frame.empty(),"Ampere audit: duplicate solve stage");
    CaptureRows();
    return;
  }
  Check(!frame.empty(),"Ampere audit: update without solve");
  std::vector<double> owner(2*faceSize);
  ForOwnedCells([&](Block* b,int i,int j,int k,const Index& x) {
    const int slot=Slot(x);
    if(slot>=0) owner[slot]=Corner(b,i,j,k)[FS::CurrentEOffset/sizeof(double)];
  });
  Reduce(owner);
  for(int slot=0;slot<2*faceSize;++slot) frame[slot*ColumnCount+NewE]=owner[slot];
  const auto newB=MagneticSlabs();
  ++step;
  if(!PIC::ThisThread) {
    trace.write(reinterpret_cast<const char*>(&step),sizeof(step));
    for(const std::vector<double>* array:std::array<const std::vector<double>*,3>{&frame,&oldB,&newB})
      trace.write(reinterpret_cast<const char*>(array->data()),array->size()*sizeof(double));
    Check(bool(trace),"Ampere audit: could not write complete frame");
  }
  frame.clear();
}
inline void Open(bool recordAllCurrent=false) {
  Check(PIC::nTotalThreads==4 && cells==Index{side,side,side} && h==.5 && dt==.125,
      "Ampere audit: requires the four-rank 16^3 physical taper");
  Check(_PIC_GYROKINETIC_MODEL_MODE_==_PIC_MODE_OFF_ && _PIC_ECSIM_MODE_==_PIC_ECSIM_MODE_NEW_ &&
        _PIC_FIELD_SOLVER_B_MODE_==_PIC_FIELD_SOLVER_B_CENTER_BASED_ && _PIC_STENCIL_NUMBER_==81 &&
        FS::theta==.5 && FS::corrCoeff==0. && FS::E_conv==1. && FS::B_conv==1. &&
        !FS::ComovingCurrent::Enabled() && !FS::MagneticDiffusion::Enabled(),
      "Ampere audit: requires native nonrelativistic periodic NORM assembly");
  allCurrent=recordAllCurrent;
  if(!PIC::ThisThread) {
    trace.open("gauss-ampere.bin",std::ios::out|std::ios::binary|std::ios::trunc);
    Check(bool(trace),"Ampere audit: cannot open diagnostic file");
    if(allCurrent) {
      currentTrace.open("taper-current.bin",std::ios::out|std::ios::binary|std::ios::trunc);
      Check(bool(currentTrace),"Ampere audit: cannot open current diagnostic file");
    }
  }
  Audit::observe=Observe;
}
inline void Close(int expected) {
  Audit::observe=nullptr;
  Check(step==static_cast<std::uint64_t>(expected) && frame.empty(),"Ampere audit: incomplete solve sequence");
  if(!PIC::ThisThread) {
    trace.close();
    Check(bool(trace),"Ampere audit: cannot close diagnostic file");
    if(allCurrent) {
      currentTrace.close();
      Check(bool(currentTrace),"Ampere audit: cannot close current diagnostic file");
    }
    std::printf("FO_GAUSS_AMPERE_V1 steps=%llu spacing=%.17g dt=%.17g theta=%.17g left=%d right=%d columns=%d\n",
      static_cast<unsigned long long>(step),h,FS::dtTotal,FS::theta,left,right,ColumnCount);
  }
  allCurrent=false;
}
}
