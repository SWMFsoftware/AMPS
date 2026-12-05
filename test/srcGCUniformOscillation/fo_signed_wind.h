// Included inside ApplicationScreen after its mesh, unit and gather adapters.
// This fixture changes only the initial conditions and observers. The Maxwell
// solve, particle shapes, implicit mass, movers and MPI exchanges are native.
namespace SignedWind {
inline bool enabled=false;
inline int level=0;                  // signed numerator, a = level / 8192
inline double kh=0, chargeUnit=0;    // radians per cell, Gaussian q_i n0
inline std::vector<Complex> cornerPhase;
inline std::array<long double,12> speciesCurrent{};
inline std::array<long double,6> explicitIncrement{};

inline void Configure() {
  // Use a single axial mode with lambda=4h: the measured short-wave band
  // starts here, and the staggering and face averaging have exact symbols.
  // Zero is an actual launched control with identical spatial quadrature.
  Check(periodicScreen && cells==Index{32,32,16} && modes==std::vector<Index>{{8,0,0}} &&
        markersPerCell==64 && counterStride==8192 && amplitude==0 &&
        level>=-2 && level<=2, "signed wind: unsupported launch or quadrature");
  kh=2*pi*modes.front()[0]/cells[0];
  chargeUnit=n0*FS::Units::ParticleChargeMass(species[1]).qCode;
  cornerPhase.resize(cells[0]+1);
  for (int g=0;g<=cells[0];++g) cornerPhase[g]=std::polar(1.,-kh*(g%cells[0]));
}

inline double Weight(int cell,int speciesSign) {
  return 1.+speciesSign*(level/16384.)*std::cos(kh*(cell+0.5));
}

inline double ChargeAmplitude() {
  // A particle at offset 1/8,3/8,5/8,7/8 shares centre charge between
  // the host centre and a neighbour. Averaging the four axial samples
  // gives (1/8,3/4,1/8). Corner CIC instead gives (1/2,1/2).
  return chargeUnit*(level/8192.)*(0.75+0.25*std::cos(kh));
}

inline double Electric(int corner) {
  // At launch E_x[g+1]-E_x[g]=4*pi*h*rho_c[g+1/2]. The sine lives at
  // integer corners, the cosine at centres, and 2*sin(kh/2)/h is the
  // exact difference symbol. Both E slots share the same initial-value
  // state. The first solve overwrites E_theta; no forcing is reapplied.
  return 4*pi*h*ChargeAmplitude()*std::sin(kh*corner)/(2*std::sin(kh/2));
}

inline double Subcell(int particle,int axisIndex) {
  return (0.5+((particle>>(2*axisIndex))&3))/4.;
}

inline Complex CornerCIC(double x) {
  // The transpose CIC scatter at k, evaluated at the push position
  // X^(n+1/2). All transverse weights sum to one on this axial mode.
  const double u=x/h;
  const int left=static_cast<int>(std::floor(u));
  const int g=Wrap(left,cells[0]);
  return cornerPhase[g]+(u-left)*(cornerPhase[g+1]-cornerPhase[g]);
}

inline void SamplePush(int s,double x,double qWeight,const double* mid) {
  const Complex p=CornerCIC(x)*(qWeight/(h*h*h));
  std::lock_guard<std::mutex> lock(pushLock);
  for (int d=0;d<3;++d) {
    speciesCurrent[6*s+2*d]+=p.real()*mid[d];
    speciesCurrent[6*s+2*d+1]+=p.imag()*mid[d];
  }
}

inline void SampleSource(const double* f,int g) {
  // APP_MODE already contains the midpoint particle-law current Jhat+M E.
  // Add the explicit difference once to obtain the actual Maxwell source.
  // Both estimators use exactly the same mass action. A separate Ampere
  // check compares the longitudinal source with the stored E increment.
  const char* base=reinterpret_cast<const char*>(f);
  for (int d=0;d<3;++d) {
    const double dj=FS::ComovingCurrent::Explicit(base,d)-f[FS::JxOffsetIndex+d];
    explicitIncrement[2*d]+=dj*cornerPhase[g].real();
    explicitIncrement[2*d+1]+=dj*cornerPhase[g].imag();
  }
}

inline void Report() {
  // Step zero also checks the actual sampled phase-space state. Ignore
  // the intended weight change in the pairing digest, but verify *every*
  // weight against its signed prescription. Unsigned summation of per-
  // marker hashes does not depend on MPI rank or particle list order.
  unsigned long long signature=0;
  std::array<double,3> worst{};
  std::array<long double,6> modesNow{};
  ForOwnedCells([&](Block* node,int i,int j,int k,const Index& x) {
    const auto* c=Centre(node,i,j,k);
    const auto* e=Corner(node,i,j,k)+FS::CurrentEOffset/sizeof(double);
    const Complex corner=cornerPhase[x[0]],centre=corner*std::polar(1.,-kh/2);
    const double rho=c[FS::netChargeNewIndex];
    modesNow[0]+=rho*centre.real(); modesNow[1]+=rho*centre.imag();
    modesNow[2]+=(e[0]-electric[0])*corner.real();
    modesNow[3]+=(e[0]-electric[0])*corner.imag();
    if (step!=0) return;
    worst[0]=std::max(worst[0],std::abs(rho-ChargeAmplitude()*std::cos(kh*(x[0]+0.5))));
    for (int d=0;d<3;++d)
      worst[1]=std::max(worst[1],std::abs(e[d]-electric[d]-(d==0 ? Electric(x[0]) : 0.)));
    const int cell=i+blockCells[0]*(j+blockCells[1]*k);
    for (long id=node->block->FirstCellParticleTable[cell];id!=-1;id=PB::GetNext(id)) {
      auto* data=PB::GetParticleDataPointer(id);
      const int s=PB::GetI(data);
      const double w=PB::GetIndividualStatWeightCorrection(data);
      worst[2]=std::max(worst[2],std::abs(w-Weight(x[0],s==species[1] ? 1 : -1)));
      const auto* pos=PB::GetX(data);
      const auto* vel=PB::GetV(data);
      unsigned long long hash=14695981039346656037ULL ^ static_cast<unsigned>(s);
      for (int d=0;d<3;++d) {
        std::uint64_t bits; std::memcpy(&bits,&pos[d],sizeof bits);
        hash=(hash^bits)*1099511628211ULL;
        std::memcpy(&bits,&vel[d],sizeof bits); hash=(hash^bits)*1099511628211ULL;
      }
      signature+=hash;
      const double q=FS::Units::ParticleChargeMass(s).qCode*w*node->block->GetLocalParticleWeight(s)/(h*h*h);
      const Complex p=CornerCIC(pos[0]);
      modesNow[4]+=q*p.real(); modesNow[5]+=q*p.imag();
    }
  });
  if (step==0) {
    MPI_Allreduce(MPI_IN_PLACE,&signature,1,MPI_UNSIGNED_LONG_LONG,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    MPI_Allreduce(MPI_IN_PLACE,worst.data(),3,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
    if (!PIC::ThisThread) std::printf("SW1_SIGNED_LAUNCH %d %016llx %.17g %.17g %.17g\n",
        level,signature,worst[0],worst[1],worst[2]);
    Check(worst[0]<=1e-12*chargeUnit && worst[1]<=1e-12*b0 && worst[2]<=1e-12,
          "signed wind: actual initial charge, field or marker weight differs from prescribed launch");
  }
  MPI_Allreduce(MPI_IN_PLACE,modesNow.data(),6,MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(MPI_IN_PLACE,speciesCurrent.data(),12,MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(MPI_IN_PLACE,explicitIncrement.data(),6,MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  if (!PIC::ThisThread) {
    std::printf("SW1_SIGNED_MODE %d",step);
    for (auto v:modesNow) std::printf(" %.17Le",v/CellCount());
    for (auto v:speciesCurrent) std::printf(" %.17Le",v/CellCount());
    for (auto v:explicitIncrement) std::printf(" %.17Le",v/CellCount());
    std::putchar('\n');
  }
  speciesCurrent.fill(0); explicitIncrement.fill(0);
}
} // namespace SignedWind
