// Optional GCV-10 thermal development load. This header is included
// inside GCV05. Each variate is keyed by the physical cell, sub-lattice
// site, species and seed, independent of block traversal or MPI rank.
#ifndef AMPS_GCV10_THERMAL_LOAD_H
#define AMPS_GCV10_THERMAL_LOAD_H

namespace EnergyThermal {

double Uniform(std::uint64_t key) {
  // SplitMix64 finalizer and the midpoints of the 52-bit uniform bins.
  // Both 0 and 1 are excluded before taking logs.
  key=(key^(key>>30))*UINT64_C(0xbf58476d1ce4e5b9);
  key=(key^(key>>27))*UINT64_C(0x94d049bb133111eb);
  key^=key>>31;
  return (static_cast<double>(key>>12)+0.5)*0x1p-52;
}

void Load(std::uint64_t seed,std::uint64_t marker,bool electron,double temperature,double mass,
    double absB,const double *b,double *velocity,double &vpar,double &mu,double &normal) {
  const auto uniform=[&](int index) {
    return Uniform(seed+UINT64_C(0x9e3779b97f4a7c15)*(4*marker+index+1));
  };
  const double scale=std::sqrt(temperature/mass);
  const double r0=scale*std::sqrt(-2*std::log(uniform(0)));
  const double angle0=2*Pi*uniform(1);
  if (electron) {
    // v_parallel~N(0,T/m), B*mu/T~Exp(1) independently. The two
    // gyro-phase-averaged perpendicular degrees of freedom have the
    // Maxwellian radial energy law. E=0 initially, so V=vpar b.
    vpar=r0*std::cos(angle0);
    mu=-temperature*std::log(uniform(2))/absB;
    normal=std::sqrt(2.0*mu*absB/mass);
    for (int d=0;d<3;++d) velocity[d]=vpar*b[d];
  }
  else {
    // Three independent zero-mean full-orbit velocity components.
    velocity[0]=r0*std::cos(angle0);
    velocity[1]=r0*std::sin(angle0);
    velocity[2]=scale*std::sqrt(-2*std::log(uniform(2)))*std::cos(2*Pi*uniform(3));
  }
}
}

#endif
