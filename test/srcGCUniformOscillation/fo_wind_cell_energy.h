// Opt-in AS_WIND_CELL_1 full-orbit diagnostic. Included inside ApplicationScreen.
// State() supplies integer-time marker velocities and the post-exchange owning
// cell at the stored half-time position. No interpolation of velocity, field
// gather, deposition, change of marker weight or force evaluation takes place.
#pragma once
namespace CellEnergy {
inline bool enabled=false;
inline FILE* file=nullptr;
constexpr int SpeciesColumns=7, Columns=2*SpeciesColumns+1;
inline std::vector<double> grid;

struct Moments {
  unsigned int count=0;
  long double mass=0, mean[3]{}, centered[2]{};

  void Add(long double markerMass,const Vec& v) {
    // Fixed orthonormal axes (b, y, b × y) apply to the x-z guide-field
    // geometry of SW-1. A varying local field would also rotate the basis
    // between markers, changing the variance we are trying to measure.
    const long double velocity[]{axis[0]*v[0]+axis[2]*v[2],v[1],
                                 axis[0]*v[2]-axis[2]*v[0]};
    // Weighted Welford update. For a sample of mass a added to mass M,
    // u' = u + a/(M+a) (v-u) and M2' = M2 + M a/(M+a) |v-u|².
    // This avoids subtracting two large bulk kinetic energies in cold
    // drifting cells. markerMass = species mass times represented weight,
    // never signed charge or marker count. The direction 1 sum contains
    // BOTH perpendicular degrees of freedom; no factor 1/2 is in M2.
    Check(markerMass>0 && std::isfinite(markerMass),"SW-1 cell energy: invalid marker mass");
    const long double fraction=markerMass/(mass+markerMass);
    for (int d=0;d<3;++d) {
      const long double delta=velocity[d]-mean[d];
      centered[d==0 ? 0 : 1]+=mass*fraction*delta*delta;
      mean[d]+=fraction*delta;
    }
    mass+=markerMass;
    ++count;
  }

  void Store(double* out) const {
    out[0]=count;
    out[1]=mass;
    for (int d=0;d<3;++d) out[2+d]=mean[d];
    out[5]=centered[0];
    out[6]=centered[1];
  }
};

inline void Start() {
  // Exact unequal-mass two-marker population. v=(3,4,0),(-1,0,0)
  // with masses 1 and 3 has mean (0,1,0). Its centered Cartesian
  // x² and y² sums are both 12. The fixed b projects x into two
  // directions, so a swapped axis or unweighted variance is observable.
  Moments warm,cold;
  warm.Add(1,Vec{3,4,0});
  warm.Add(3,Vec{-1,0,0});
  cold.Add(1,Vec{3,4,0});
  cold.Add(3,Vec{3,4,0});
  Check(warm.mass==4 && std::abs(warm.mean[1]-1)<1e-14 &&
        std::abs(warm.centered[0]-12*axis[0]*axis[0])<1e-13 &&
        std::abs(warm.centered[1]-12*(1+axis[2]*axis[2]))<1e-13 &&
        cold.centered[0]==0 && cold.centered[1]==0,"SW-1 cell energy: known populations");
  grid.resize(Columns*CellCount());
  if (!PIC::ThisThread) {
    file=std::fopen("sw1-cell-energy.bin","wbx");
    // Same endian convention as the spectral grid. Version 2 denotes a
    // CELL grid with 33 integer states starting at zero (launch included).
    const std::uint32_t header[]{0x01020304,2,Columns,unsigned(cells[0]),unsigned(cells[1]),
                                unsigned(cells[2]),unsigned(steps+1)};
    Check(file && std::fwrite(header,sizeof(header),1,file)==1,"SW-1: cannot create cell energy file");
  }
}

inline void StoreCell(const Index& index,const Moments (&speciesMoments)[2]) {
  // The actual cell partition, including empty cells, is part of the
  // measurement. A duplicated or missing owner is an evidence error.
  double* row=grid.data()+Columns*CellID(index);
  Check(row[Columns-1]==0,"SW-1: repeated local cell energy owner");
  row[Columns-1]=1;
  for (int s=0;s<2;++s) speciesMoments[s].Store(row+s*SpeciesColumns);
}

inline void FinishState() {
  // Only the physical owner has supplied this whole cell. Summing one
  // nonzero row across ranks makes the file independent of rank layout.
  // The scorer verifies the owner column before forming a species mean.
  MPI_Reduce(PIC::ThisThread ? grid.data() : MPI_IN_PLACE,grid.data(),int(grid.size()),
             MPI_DOUBLE,MPI_SUM,0,MPI_GLOBAL_COMMUNICATOR);
  if (!PIC::ThisThread) {
    const std::uint32_t index=step;
    Check(std::fwrite(&index,sizeof(index),1,file)==1 &&
          std::fwrite(grid.data(),sizeof(double),grid.size(),file)==grid.size() &&
          std::fflush(file)==0,"SW-1: incomplete cell energy frame");
  }
  std::fill(grid.begin(),grid.end(),0.);
}
} // namespace CellEnergy
