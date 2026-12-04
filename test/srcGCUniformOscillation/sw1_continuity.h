// Optional periodic SW-1 continuity witness, in Gaussian NORM units. Included
// inside ApplicationScreen. Use a second file so existing 13-column work
// traces can be replayed without translating the original evidence.
#pragma once
namespace Continuity {
// The species currents are the actual push midpoint velocities scattered to
// corners. Keep the independently assembled raw Jhat+M Etheta and curl(M)
// alongside them. The postprocessor applies F^T once to obtain the current
// visible to Maxwell in the periodic filtered arm.
enum Column { RhoElectron=0,RhoIon=1,ElectronCurrent=2,IonCurrent=5,
  Magnetization=8,Assembled=11,Unknown=14,Residual=17,IntegerE=20,
  DepositedCharge=23,Columns=24 };
inline std::vector<double> grid;
inline FILE* stream=nullptr;

double* Row(const Index& x) { return grid.data()+Columns*CellID(x); }
void Start() {
  grid.resize(Columns*CellCount());
  if (!PIC::ThisThread) {
    stream=std::fopen("sw1-continuity.bin","wbx");
    const std::uint32_t header[]{0x01020304,1,Columns};
    Check(stream && std::fwrite(header,sizeof(header),1,stream)==1,"SW-1: cannot create continuity grid");
  }
}

void Scatter(const double* x,int s,double qWeight,const double* velocity) {
  // rho lives on centres, whereas velocity current lives on corners. Points
  // outside the nominal index interval arise at the seam and wrap to their
  // physical owner before MPI summation. qWeight carries the particle weight;
  // divide by the physical cell volume for the densities in Maxwell's law.
  Vec f{}; Index low{};
  const double offset=velocity ? 0 : .5;
  for (int d=0;d<3;++d) {
    const double u=x[d]/h-offset;
    low[d]=int(std::floor(u)); f[d]=u-low[d];
  }
  for (int k=0;k<2;++k) for (int j=0;j<2;++j) for (int i=0;i<2;++i) {
    const double density=(i?f[0]:1-f[0])*(j?f[1]:1-f[1])*(k?f[2]:1-f[2])*qWeight/(h*h*h);
    double* row=Row({low[0]+i,low[1]+j,low[2]+k});
    if (velocity) for (int d=0;d<3;++d) row[ElectronCurrent+3*s+d]+=density*velocity[d];
    else row[RhoElectron+s]+=density;
  }
}

void FinishFrame() {
  MPI_Reduce(!PIC::ThisThread ? MPI_IN_PLACE:grid.data(),grid.data(),grid.size(),
             MPI_DOUBLE,MPI_SUM,0,MPI_GLOBAL_COMMUNICATOR);
  if (!PIC::ThisThread)
    Check(std::fwrite(grid.data(),sizeof(double),grid.size(),stream)==grid.size() && !std::fflush(stream),
          "SW-1: incomplete continuity frame");
  std::fill(grid.begin(),grid.end(),0.);
}
}
