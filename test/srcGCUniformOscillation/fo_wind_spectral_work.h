// Included inside ApplicationScreen after the common CIC scatter. The work is
// sampled in the laboratory/grid frame, in Gaussian NORM. Maxwell and each
// full-orbit mover use their ordinary data paths. The observer allocates a
// dense grid only for the small, opt-in four-rank AS_WIND_WORK_1 experiment.
#pragma once
namespace SpectralWork {
inline bool enabled=false;
inline FILE* file=nullptr;
enum Column { MidpointE=0, NativeCurrent=3, ExplicitChange=6,
              ElectronCurrent=9, IonCurrent=12, OwnerCount=15, Columns=16 };
inline std::vector<double> grid;
inline double* Row(const Index& x) {return grid.data()+Columns*CellID(x);}

inline void Start() {
  Check(SignedWind::level==0 && (seed==101 || seed==203) && steps==32 && PIC::nTotalThreads==4,
        "SW-1 spectral work: expected the frozen unseeded 32-step four-rank wind");
  grid.resize(Columns*CellCount());
  if (PIC::ThisThread==0) {
    file=std::fopen("sw1-spectral-work.bin","wbx");
    // A native uint32 endian tag lets the reader choose the byte order of
    // both the uint32 headers and the interleaved IEEE binary64 data.
    const std::uint32_t header[]{0x01020304,1,Columns,unsigned(cells[0]),unsigned(cells[1]),
                                unsigned(cells[2]),unsigned(steps)};
    Check(file && std::fwrite(header,sizeof(header),1,file)==1,"SW-1: cannot create spectral work file");
  }
}

inline void Push(const double* position,int speciesIndex,double qWeight,const double* vMid) {
  // Corner CIC is the transpose of the electric gather in this unfiltered
  // fixture. Therefore dt*h³ sum_g E_theta[g]·J_s[g] equals the signed work
  // dt sum_p q_p w_p E_theta(X_half)·v_mid on this species. The caller
  // supplies the original push position and measured (v_old+v_new)/2.
  // Contributions cross process boundaries: sum every rank's partial row.
  const int first=(speciesIndex==0 ? ElectronCurrent : IonCurrent);
  std::lock_guard<std::mutex> lock(pushLock);
  Continuity::ScatterTo(position,qWeight,vMid,[first](const Index& x){return Row(x)+first;});
}

inline void Solve(const Index& x,const double* midpoint,const long double* native,const double* corner) {
  // Called once per physical owner on AfterSolve. E_theta includes the mean
  // motional field. Subtracting that mean loses work at k=0. The two current
  // estimators share M. Adding their prepared explicit difference once to
  // native = Jhat_lab + M E_theta gives the current supplied to Maxwell.
  // The scorer reconstructs the same result independently from push records.
  auto* row=Row(x);
  row[OwnerCount]+=1;
  for (int d=0;d<3;++d) {
    row[MidpointE+d]=midpoint[d];
    row[NativeCurrent+d]=static_cast<double>(native[d]);
    row[ExplicitChange+d]=FS::ComovingCurrent::Explicit(reinterpret_cast<const char*>(corner),d)
                          -corner[FS::JxOffsetIndex+d];
  }
}

inline void FinishStep() {
  // x varies fastest in CellID. Only field owners write E/J_native/delta;
  // any rank can scatter marker current to a seam. One sum handles both.
  // Persist a numbered frame after the push, before reusing its accumulator.
  MPI_Reduce(PIC::ThisThread ? grid.data() : MPI_IN_PLACE,grid.data(),int(grid.size()),
             MPI_DOUBLE,MPI_SUM,0,MPI_GLOBAL_COMMUNICATOR);
  if (PIC::ThisThread==0) {
    const std::uint32_t index=step;
    Check(std::fwrite(&index,sizeof(index),1,file)==1 &&
          std::fwrite(grid.data(),sizeof(double),grid.size(),file)==grid.size() && std::fflush(file)==0,
          "SW-1: cannot write complete spectral work frame");
  }
  std::fill(grid.begin(),grid.end(),0.);
}
} // namespace SpectralWork
