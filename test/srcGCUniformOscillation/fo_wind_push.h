// Source-cell force attribution for the AS_WIND_PUSH_1 periodic host fixture.
// This observer sees the exact velocities and gathered E,B used by Lapenta2017.
// Integer velocities are grouped by the INCOMING half-position for the whole
// impulse. The existing cell observer independently groups the same final
// velocities by their post-exchange positions. No marker tag is required.
#pragma once
namespace PushEnergy {
inline bool enabled=false;
inline FILE* file=nullptr;
struct Cohort {
  CellEnergy::Moments before,after;
  long double impulse[2][3]{},work[2][2]{};
};
constexpr int Width=22, Columns=2*Width+1;
inline std::vector<std::array<Cohort,2>> cohorts;
inline std::vector<double> grid;
inline double maxImpulseError=0;

inline Vec Project(const double* v) {
  return {axis[0]*v[0]+axis[2]*v[2],v[1],axis[0]*v[2]-axis[2]*v[0]};
}

inline void Observe(long ptr,int spec,const double* x,const double* v0,const double* v1,
                    const double* e,const double* b,double qdtOverM,const Block* node) {
  const int s=spec==species[0] ? 0 : 1;
  Check(spec==species[s],"push energy: unexpected species");
  const double w=node->block->GetLocalParticleWeight(spec)*
      PB::GetIndividualStatWeightCorrection(PB::GetParticleDataPointer(ptr));
  const long double mass=static_cast<long double>(w)*FS::Units::ParticleChargeMass(spec).mCode;
  const Vec mid{0.5*(v0[0]+v1[0]),0.5*(v0[1]+v1[1]),0.5*(v0[2]+v1[2])};
  const Vec midAxes=Project(mid.data());
  const Vec electric=Project(e);
  const Vec cross=Cross(mid,Vec{b[0],b[1],b[2]});
  const Vec magnetic=Project(cross.data());
  const Index source{int(std::floor(x[0]/h)),int(std::floor(x[1]/h)),int(std::floor(x[2]/h))};
  // Include the finite-marker weights. Magnetic work sums to zero for an
  // entire particle, but its parallel, transverse and centered parts need
  // not vanish. The independent endpoint identity catches sign/unit errors.
  std::lock_guard<std::mutex> lock(pushLock);
  auto& c=cohorts[CellID(source)][s];
  c.before.Add(mass,Vec{v0[0],v0[1],v0[2]});
  c.after.Add(mass,Vec{v1[0],v1[1],v1[2]});
  for (int d=0;d<3;++d) {
    const double err=std::abs((v1[d]-v0[d])-qdtOverM*(e[d]+cross[d])) /
                     std::max(vt[s],std::sqrt(Dot(flow,flow)));
    Check(std::isfinite(err),"push energy: nonfinite force impulse");
    maxImpulseError=std::max(maxImpulseError,err);
    for (int f=0;f<2;++f) {
      const long double dp=mass*qdtOverM*(f==0 ? electric[d] : magnetic[d]);
      c.impulse[f][d]+=dp;
      c.work[f][d==0 ? 0 : 1]+=midAxes[d]*dp;
    }
  }
}

inline void Start() {
  cohorts.resize(CellCount());
  grid.resize(Columns*CellCount());
  Obs::ObserveFullOrbitForce=Observe;
  if (!PIC::ThisThread) {
    file=std::fopen("sw1-push-energy.bin","wbx");
    const std::uint32_t header[]{0x01020304,3,Columns,unsigned(cells[0]),unsigned(cells[1]),
                                 unsigned(cells[2]),unsigned(steps)};
    Check(file && std::fwrite(header,sizeof(header),1,file)==1,"cannot create push energy file");
  }
}

inline void Finish() {
  ForOwnedCells([](Block*,int,int,int,const Index& x) {
    const int id=CellID(x);
    double* row=grid.data()+Columns*id;
    row[Columns-1]=1;
    for (int s=0;s<2;++s) {
      auto& c=cohorts[id][s];
      double* out=row+s*Width;
      c.before.Store(out); // count, mass, three means and two centered sums
      for (int d=0;d<3;++d) out[7+d]=c.after.mean[d];
      for (int j=0;j<2;++j) out[10+j]=c.after.centered[j];
      for (int f=0;f<2;++f) {
        for (int d=0;d<3;++d) out[12+5*f+d]=c.impulse[f][d];
        for (int j=0;j<2;++j) out[15+5*f+j]=c.work[f][j];
      }
      c=Cohort{};
    }
  });
  MPI_Reduce(PIC::ThisThread ? grid.data() : MPI_IN_PLACE,grid.data(),int(grid.size()),
             MPI_DOUBLE,MPI_SUM,0,MPI_GLOBAL_COMMUNICATOR);
  double globalError=0;
  MPI_Allreduce(&maxImpulseError,&globalError,1,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  Check(globalError<=1e-12,"push energy: observed E and magnetic impulses do not reproduce the velocity step");
  if (!PIC::ThisThread) {
    std::printf("SW1_PUSH_IMPULSE %d %.17g\n",step,globalError);
    const std::uint32_t index=step;
    Check(std::fwrite(&index,sizeof(index),1,file)==1 &&
          std::fwrite(grid.data(),sizeof(double),grid.size(),file)==grid.size() && std::fflush(file)==0,
          "SW-1: incomplete force record");
  }
  std::fill(grid.begin(),grid.end(),0.);
  maxImpulseError=0;
}
}
