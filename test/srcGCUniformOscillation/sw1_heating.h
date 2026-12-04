// Periodic SW-1 diagnostics, included inside the ApplicationScreen namespace.
// All velocities, weights, fields and particle work use the deck's Gaussian
// NORM units (c=1). Load controls change only the declared initial particle
// sample. The time-dependent measurement arrays never feed back into ECSIM.
#pragma once
inline bool fullOrbitElectrons=false;
inline int gyrophaseStream=0;
inline bool quietCIC=false;
inline double worstQuietMoment=0;
inline long double orbitWork=0;
inline std::vector<double> workGrid;
inline FILE* workStream=nullptr;
constexpr int workColumns=13;

using LoadColumn=std::array<double,maxMarkersPerCell>;
// A cell's eight corner CIC weights span the trilinear polynomials evaluated
// at the actual marker positions. Project the thermal columns into their
// orthogonal complement. Then sum_p W_ip (v_p-U)=0 at EVERY corner, while
// linear combinations/normalization can still enforce the cell covariance.
// This deliberately correlates position and velocity. It is an opt-in
// loading experiment, never a change to a particle mover or an inflow law.
using CornerBasis=std::array<LoadColumn,8>;
void RemoveComponents(LoadColumn& column,const CornerBasis& basis,int count) {
  for (int pass=0;pass<2;++pass) for (int j=0;j<count;++j) {
    double a=0;
    for (int p=0;p<markersPerCell;++p) a+=basis[j][p]*column[p];
    for (int p=0;p<markersPerCell;++p) column[p]-=a*basis[j][p];
  }
}
void BalanceThermalCurrent(std::uint64_t key,CornerBasis& basis,
                          std::array<Vec,maxMarkersPerCell>& ion,LoadColumn& parallel) {
  for (int j=0;j<8;++j) {
    auto& column=basis[j];
    for (int p=0;p<markersPerCell;++p) {
      double value=1;
      for (int d=0;d<3;++d) if (j&(1<<d)) value*=2*Uniform(key+24*p+d)-1;
      column[p]=value;
    }
    RemoveComponents(column,basis,j);
    double norm=0;
    for (int p=0;p<markersPerCell;++p) norm+=column[p]*column[p];
    Check(norm>1e-20 && std::isfinite(norm),"SW-1: rank-deficient CIC load");
    for (int p=0;p<markersPerCell;++p) column[p]/=std::sqrt(norm);
  }
  RemoveComponents(parallel,basis,8);
  for (int d=0;d<3;++d) {
    LoadColumn column;
    for (int p=0;p<markersPerCell;++p) column[p]=ion[p][d];
    RemoveComponents(column,basis,8);
    for (int p=0;p<markersPerCell;++p) ion[p][d]=column[p];
  }
}

// Independent launch check: evaluate the actual tensor-product W at the
// rounded physical launch coordinate and measure each normalized thermal
// current, including both perpendicular components of full-orbit electrons.
void CheckQuietCell(std::uint64_t key,const Index& cell,const std::array<Vec,maxMarkersPerCell>& ion,
                    const LoadColumn& parallel,double variance,const std::array<LoadColumn,2>& perpendicular) {
  for (int j=0;j<8;++j) {
    std::array<long double,6> sum{};
    for (int p=0;p<markersPerCell;++p) {
      double weight=1;
      for (int d=0;d<3;++d) {
        const double x=h*(cell[d]+Uniform(key+24*p+d));
        const double f=x/h-cell[d];
        weight*=j&(1<<d) ? f : 1-f;
      }
      for (int d=0;d<3;++d) sum[d]+=weight*ion[p][d];
      sum[3]+=weight*parallel[p]/std::sqrt(variance);
      if (fullOrbitElectrons) for (int d=0;d<2;++d) sum[4+d]+=weight*perpendicular[d][p];
    }
    for (long double value:sum)
      worstQuietMoment=std::max(worstQuietMoment,double(std::abs(value)/markersPerCell));
  }
}

// Keep exactly the GC fixture's parallel column. Generate gyrophases from a
// separate counter, then centre and orthogonalize the two perpendicular
// columns against parallel and each other. Each cell has zero thermal mean
// and unit isotropic covariance. Moment matching changes individual radii,
// so the matched distributions have equal temperatures, not identical mu_p.
void PerpendicularLoad(std::uint64_t key,const LoadColumn& parallel,double variance,
                       const LoadColumn& moment,const CornerBasis& basis,std::array<LoadColumn,2>& perpendicular) {
  for (int p=0;p<markersPerCell;++p) {
    const double phase=2*pi*Uniform(key+24*p+13+0xd1342543de82ef95ULL*gyrophaseStream);
    const double radius=std::sqrt(2*moment[p]);
    perpendicular[0][p]=radius*std::cos(phase);
    perpendicular[1][p]=radius*std::sin(phase);
  }
  for (int d=0;d<2;++d) {
    auto& a=perpendicular[d];
    if (quietCIC) RemoveComponents(a,basis,8);
    double mean=0,projection=0;
    for (int p=0;p<markersPerCell;++p) mean+=a[p]/markersPerCell;
    for (int p=0;p<markersPerCell;++p) {
      a[p]-=mean;
      projection+=a[p]*parallel[p]/(markersPerCell*variance);
    }
    for (int p=0;p<markersPerCell;++p) a[p]-=projection*parallel[p];
    if (d==1) {
      double cross=0;
      for (int p=0;p<markersPerCell;++p) cross+=a[p]*perpendicular[0][p]/markersPerCell;
      for (int p=0;p<markersPerCell;++p) a[p]-=cross*perpendicular[0][p];
    }
    double norm=0;
    for (int p=0;p<markersPerCell;++p) norm+=a[p]*a[p]/markersPerCell;
    Check(norm>0 && std::isfinite(norm),"SW-1: degenerate perpendicular electron load");
    for (int p=0;p<markersPerCell;++p) a[p]/=std::sqrt(norm);
  }
}

double OrbitParallel(const Vec& velocity,double* x,Block* node) {
  // FO uses trilinear centre B. Read the CURRENT integer level explicitly:
  // B buffers exchange roles during a field step. Reusing PrevBOffset here
  // would measure an earlier direction than the sampled endpoint state.
  PIC::InterpolationRoutines::CellCentered::cStencil stencil;
  PIC::InterpolationRoutines::CellCentered::Linear::InitStencil(x,node,stencil);
  Vec field{};
  for (int p=0;p<stencil.Length;++p) {
    const auto* buffer=stencil.cell[p]->GetAssociatedDataBufferPointer();
    const auto* b=reinterpret_cast<const double*>(buffer+PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset+FS::CurrentBOffset);
    for (int d=0;d<3;++d) field[d]+=stencil.Weight[p]*b[d];
  }
  const double magnitude=std::sqrt(Dot(field,field));
  Check(magnitude>0 && std::isfinite(magnitude),"SW-1: missing FO diagnostic magnetic direction");
  return Dot(velocity,field)/magnitude;
}

// Independent transpose of periodic corner CIC. Its grid inner product
// with E equals the direct particle gather summed with weight q*b. Keep
// the two extensive currents separate until the endpoint mean is known.
// The caller holds pushLock when multiple threads can update a corner.
void ScatterParallelForce(const double* position,const double* b,double wq,double midpoint) {
  Index lo{};
  Vec f{};
  for (int d=0;d<3;++d) {
    lo[d]=std::floor(position[d]/h);
    f[d]=position[d]/h-lo[d];
  }
  for (int z=0;z<2;++z) for (int y=0;y<2;++y) for (int x=0;x<2;++x) {
    const double cic=(x ? f[0] : 1-f[0])*(y ? f[1] : 1-f[1])*(z ? f[2] : 1-f[2]);
    double* row=workGrid.data()+workColumns*CellID({lo[0]+x,lo[1]+y,lo[2]+z});
    for (int d=0;d<3;++d) {
      const double impulseDensity=wq*b[d]*cic;
      row[d]+=impulseDensity;
      row[3+d]+=impulseDensity*midpoint;
    }
  }
}

void WriteWorkGrid() {
  // Slots 0..5 contain all particle contributions. The remaining slots
  // come only from the physical owner. File layout is fixed-width native
  // binary64 [step][z][y][x][13]; verify rank, byte order and record count
  // in the reader. A partial step ends before this call.
  MPI_Reduce(PIC::ThisThread==0 ? MPI_IN_PLACE : workGrid.data(),workGrid.data(),
      workGrid.size(),MPI_DOUBLE,MPI_SUM,0,MPI_GLOBAL_COMMUNICATOR);
  if (PIC::ThisThread==0)
    Check(std::fwrite(workGrid.data(),sizeof(double),workGrid.size(),workStream)==workGrid.size() &&
          std::fflush(workStream)==0,"SW-1: incomplete work grid write");
  std::fill(workGrid.begin(),workGrid.end(),0.);
}

// Compare two independently compiled production paths without hashing particle
// record padding, addresses, halo copies or unused GC slots. Include every
// owned cell, its integer E and B, and the represented species, position,
// velocity and statistical weight of every marker on that rank. An exact
// history match also checks intermediate states before any cancellation in
// a volume average. The check uses identical layout and list ordering.
void WriteOrbitDigest() {
  std::uint64_t hash=14695981039346656037ULL;
  long long counts[2]{};
  std::uint64_t fieldHash=0,unorderedHash=0;
  long double moments[6]{}; // sum w, w*(v.b-U.b), w*(v.b-U.b)^2 for each species
  auto mix=[&](std::uint64_t value) {
    for (int b=0;b<8;++b) { hash^=(value>>(8*b))&255; hash*=1099511628211ULL; }
  };
  auto sample=[&](double value) {
    Check(std::isfinite(value),"SW-1: nonfinite orbit digest");
    std::uint64_t bits; std::memcpy(&bits,&value,sizeof bits); mix(bits);
  };
  ForOwnedCells([&](Block* node,int i,int j,int k,const Index& x) {
    mix(CellID(x));
    const auto savedHash=hash;
    hash=14695981039346656037ULL;
    mix(CellID(x));
    const auto* e=Corner(node,i,j,k)+FS::CurrentEOffset/sizeof(double);
    const auto* b=Centre(node,i,j,k)+FS::CurrentBOffset/sizeof(double);
    for (int d=0;d<3;++d) { sample(e[d]); sample(b[d]); }
    fieldHash+=hash; hash=savedHash;
    for (int d=0;d<3;++d) { sample(e[d]); sample(b[d]); }
    const int cell=i+blockCells[0]*(j+blockCells[1]*k);
    for (long ptr=node->block->FirstCellParticleTable[cell];ptr!=-1;ptr=PB::GetNext(ptr)) {
      auto* data=PB::GetParticleDataPointer(ptr);
      const int spec=PB::GetI(data);
      const auto* position=PB::GetX(data); const auto* velocity=PB::GetV(data);
      const int s=spec==species[0] ? 0 : 1;
      ++counts[s];
      const double w=node->block->GetLocalParticleWeight(spec)*PB::GetIndividualStatWeightCorrection(data);
      Vec positionCopy{position[0],position[1],position[2]};
      const Vec v{velocity[0],velocity[1],velocity[2]};
      const long double dv=OrbitParallel(v,positionCopy.data(),node)-Dot(flow,axis);
      moments[3*s]+=w; moments[3*s+1]+=w*dv; moments[3*s+2]+=w*dv*dv;
      // Sum per-marker hashes modulo 2^64. Also retain the stricter traversal
      // hash to distinguish list ordering from a difference in physical bits.
      const auto prior=hash; hash=14695981039346656037ULL; mix(CellID(x)); mix(spec);
      sample(PB::GetIndividualStatWeightCorrection(data));
      for (int d=0;d<3;++d) { sample(position[d]); sample(velocity[d]); }
      unorderedHash+=hash; hash=prior; mix(spec);
      sample(PB::GetIndividualStatWeightCorrection(data));
      for (int d=0;d<3;++d) { sample(position[d]); sample(velocity[d]); }
    }
  });
  std::printf("SW1_ORBIT_COMPONENTS %d %d %016llx %016llx\n",step,PIC::ThisThread,
              static_cast<unsigned long long>(fieldHash),static_cast<unsigned long long>(unorderedHash));
  MPI_Allreduce(MPI_IN_PLACE,moments,6,MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  if (!PIC::ThisThread) {
    std::printf("SW1_ORBIT_VARIANCE %d",step);
    for (int s=0;s<2;++s) {
      const auto* m=moments+3*s;
      const long double mean=m[1]/m[0],variance=m[2]/m[0]-mean*mean;
      std::printf(" %.17Le",variance);
    }
    std::putchar('\n');
  }
  std::printf("SW1_ORBIT_DIGEST %d %d %lld %lld %016llx\n",step,PIC::ThisThread,
              counts[0],counts[1],static_cast<unsigned long long>(hash));
}
