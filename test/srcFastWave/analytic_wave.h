#pragma once

#include <array>
#include <cerrno>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdlib>

namespace FastWaveAnalytic {
namespace E=PIC::FieldSolver::Electromagnetic::ECSIM;
namespace PB=PIC::ParticleBuffer;
using Shape=std::array<double,3>;
using Phasor=std::complex<double>;
inline constexpr double pi=3.14159265358979323846, k=2*pi/32., fourPi=4*pi;
inline constexpr std::array<int,3> blockCells{16,4,2};
inline constexpr Shape periods{32.,8.,4.};
inline bool active=false,suppressLongitudinal=false;
inline int blocks=2,perPeriod=128,steps=8,sitesPerAxis=2;
inline double amplitude=2.5e-5,h=1.,omega=0.,period=0.,dt=0.,guide=0.,density=0.;
inline double solveTolerance=4.5e-13;
inline long labelOffset=-1;
inline std::array<std::array<Phasor,2>,2> velocity;
inline Phasor ex{};
inline double ey=0.,bz=0.;

inline void Require(bool ok,const char* reason) {
  if (!ok) exit(__LINE__,__FILE__,reason);
}

inline int Integer(const char* input,int lo,int hi) {
  char* end=nullptr;
  errno=0;
  const long value=std::strtol(input,&end,10);
  Require(end!=input && *end=='\0' && errno==0 && value>=lo && value<=hi,
      "analytic wave: invalid integer argument");
  return static_cast<int>(value);
}

inline void Parse(char** argv) {
  blocks=Integer(argv[3],2,8);
  perPeriod=Integer(argv[4],128,512);
  steps=Integer(argv[6],1,4*perPeriod);
  sitesPerAxis=Integer(argv[7],2,4);
  const int sign=Integer(argv[5],-2,2);
  const int tighter=Integer(argv[8],0,1);
  suppressLongitudinal=Integer(argv[9],0,1);
  Require((blocks==2 || blocks==4 || blocks==8) &&
          (perPeriod==128 || perPeriod==256 || perPeriod==512) &&
          (sitesPerAxis==2 || sitesPerAxis==4),
          "analytic wave: unsupported test lattice or timestep");
  Require(_BLOCK_CELLS_X_==16 && _BLOCK_CELLS_Y_==4 && _BLOCK_CELLS_Z_==2 &&
      _PIC_BC__PERIODIC_MODE_==_PIC_BC__PERIODIC_MODE_ON_ &&
      _PIC_FIELD_SOLVER_INPUT_UNIT_==_PIC_FIELD_SOLVER_INPUT_UNIT_NORM_ &&
      _PIC_FIELD_SOLVER_B_MODE_==_PIC_FIELD_SOLVER_B_CENTER_BASED_ &&
      _SIMULATION_PARTICLE_WEIGHT_MODE_==_SPECIES_DEPENDENT_GLOBAL_PARTICLE_WEIGHT_,
      "analytic wave: configure the cold periodic scalar deck");
  active=true;
  h=2./blocks;
  amplitude=sign*1.25e-5;
  solveTolerance=tighter ? 4.5e-14 : 4.5e-13;
  PB::RequestDataStorage(labelOffset,sizeof(std::uint64_t),alignof(std::uint64_t));
}

inline void ConfigurePhysics() {
  const auto ion=E::Units::ParticleChargeMass(0), electron=E::Units::ParticleChargeMass(1);
  // Match cyclotron and plasma frequencies in AMPS's actual NORM units.
  // A mass of one in the reference equations is the electron's turned-up
  // mass, not one AMU. E and B share the resulting magnetic-field scale.
  Require(PIC::nTotalSpecies==2 && E::LightSpeed==1. && E::theta==.5 &&
          E::corrCoeff==0. && !E::DoDivECorrection &&
          std::string_view(PIC::Mover::EffectiveECSIMFullOrbitMover())=="Lapenta2017",
          "analytic wave: unsupported ECSIM configuration");
  const double a[]={ion.qCode/ion.mCode,electron.qCode/electron.mCode};
  guide=-2./a[1];
  density=6.25*electron.mCode/(fourPi*electron.qCode*electron.qCode);
  const double gyro[]={a[0]*guide,a[1]*guide};
  const double wp2[]={fourPi*density*ion.qCode*a[0],fourPi*density*electron.qCode*a[1]};
  Require(std::abs(gyro[0]-.08)<1e-13 && std::abs(wp2[0]-.25)<1e-13,
          "analytic wave: wrong species mass or charge");
  const auto dielectric=[&](double w) {
    double R=1.,L=1.;
    for (int s=0;s<2;++s) {
      R-=wp2[s]/(w*(w+gyro[s]));
      L-=wp2[s]/(w*(w-gyro[s]));
    }
    return std::array<double,2>{R,L};
  };
  const auto dispersion=[&](double w) {
    const auto [R,L]=dielectric(w);
    return w*w*R*L-k*k*(R+L)/2.;
  };
  // Low-frequency perpendicular extraordinary branch, below |Omega_i|.
  // Bisection on the declared bracket avoids the dielectric poles.
  double lo=.01,hi=.06;
  Require(dispersion(lo)*dispersion(hi)<0.,"analytic wave: root is outside the declared bracket");
  const bool leftPositive=dispersion(lo)>0.;
  for (int i=0;i<55;++i) {
    const double mid=(lo+hi)/2.;
    if ((dispersion(mid)>0.)==leftPositive) lo=mid;
    else hi=mid;
  }
  omega=(lo+hi)/2.;
  period=2*pi/omega;
  dt=period/perPeriod;
  const auto [R,L]=dielectric(omega);
  const Phasor minusIw{0.,-omega};
  bz=guide*amplitude;
  ey=bz*omega/k;
  ex=Phasor(0.,(R-L)/(R+L))*ey;
  for (int s=0;s<2;++s) {
    // (-i omega u_x - Omega u_y, Omega u_x - i omega u_y) = q E/m.
    const double determinant=gyro[s]*gyro[s]-omega*omega;
    velocity[s]={(minusIw*a[s]*ex+gyro[s]*a[s]*ey)/determinant,
                 (-gyro[s]*a[s]*ex+minusIw*a[s]*ey)/determinant};
  }
}
inline double Sinc(double x) {return x==0. ? 1. : std::sin(x)/x;}
inline Phasor Phase(double x,double time=0.) {return std::polar(1.,k*x-omega*time);}
inline Shape Electric(double x,double average=1.) {
  return {suppressLongitudinal ? 0. : average*std::real(ex*Phase(x)),
          average*std::real(ey*Phase(x)),0.};
}
inline Shape Magnetic(double x,double time=0.,double average=1.) {
  return {0.,0.,guide+average*std::real(bz*Phase(x,time))};
}

using Node=cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>;
inline bool Physical(const Node* node) {
  if (node->Thread!=PIC::ThisThread || !node->block || node->IsGhostNodeFlag) return false;
  for (int d=0;d<3;++d)
    if (node->xmin[d]<0. || node->xmax[d]>periods[d]) return false;
  return true;
}
inline void SetFields() {
  int owners=0;
  for (unsigned b=0;b<PIC::DomainBlockDecomposition::nLocalBlocks;++b) {
    auto* node=PIC::DomainBlockDecomposition::BlockTable[b];
    if (!Physical(node)) continue;
    ++owners;
    for (int d=0;d<3;++d)
      Require(node->xmax[d]-node->xmin[d]==h*blockCells[d],"analytic wave: wrong physical block spacing");
    for (int l=0;l<=blockCells[2];++l) for (int j=0;j<=blockCells[1];++j)
      for (int i=0;i<=blockCells[0];++i) {
        auto* corner=node->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,l));
        auto* data=corner->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset;
        const auto e=Electric(node->xmin[0]+i*h);
        std::copy(e.begin(),e.end(),reinterpret_cast<double*>(data+E::CurrentEOffset));
        // Scratch until the first solve produces E^(1/2).
        std::copy(e.begin(),e.end(),reinterpret_cast<double*>(data+E::OffsetE_HalfTimeStep));
        if (i==blockCells[0] || j==blockCells[1] || l==blockCells[2]) continue;
        auto* centre=node->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,l));
        data=centre->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset;
        const auto now=Magnetic(node->xmin[0]+(i+.5)*h), previous=Magnetic(node->xmin[0]+(i+.5)*h,-dt);
        std::copy(now.begin(),now.end(),reinterpret_cast<double*>(data+E::CurrentBOffset));
        std::copy(previous.begin(),previous.end(),reinterpret_cast<double*>(data+E::PrevBOffset));
      }
  }
  MPI_Allreduce(MPI_IN_PLACE,&owners,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  Require(owners==blocks*blocks*blocks,"analytic wave: wrong physical owner count");
}

inline double Site(int index) {
  // Two Gauss points on the cell, or two on each half-cell, each equally
  // weighted. Unlike quarter sites, these integrate the transverse
  // quadratic field basis (1/6, 2/3, 1/6).
  if (sitesPerAxis==2) return .5+(2*index-1)*std::sqrt(3.)/6.;
  return .25+.5*(index/2)+(2*(index%2)-1)*std::sqrt(3.)/12.;
}
inline int SiteCount() {return sitesPerAxis*sitesPerAxis*sitesPerAxis;}
inline void Load() {
  for (unsigned b=0;b<PIC::DomainBlockDecomposition::nLocalBlocks;++b) {
    auto* node=PIC::DomainBlockDecomposition::BlockTable[b];
    if (!Physical(node)) continue;
    for (int l=0;l<blockCells[2];++l) for (int j=0;j<blockCells[1];++j)
      for (int i=0;i<blockCells[0];++i) {
        const int cell[]={int(node->xmin[0]/h)+i,int(node->xmin[1]/h)+j,int(node->xmin[2]/h)+l};
        const auto linear=(std::uint64_t(cell[0])*int(8/h)+cell[1])*int(4/h)+cell[2];
        for (int s=0;s<2;++s) for (int site=0;site<SiteCount();++site) {
          Shape x{},v{};
          int lattice=site;
          for (int d=0;d<3;++d) {
            x[d]=(cell[d]+Site(lattice%sitesPerAxis))*h;
            lattice/=sitesPerAxis;
          }
          const auto phase=Phase(x[0]), phaseHalf=Phase(x[0],dt/2);
          for (int d=0;d<2;++d) {
            // Displace each species separately. xi = i u/omega and
            // -ik xi_x = k u_x/omega produce the required net charge.
            v[d]=std::real(velocity[s][d]*phase);
            x[d]+=std::real(Phasor(0.,1./omega)*velocity[s][d]*phaseHalf);
          }
          for (int d=0;d<3;++d)
            Require(x[d]>=node->xmin[d] && x[d]<node->xmax[d],
                "analytic wave: launch exceeded available Gauss-site margin");
          const auto p=PB::InitiateParticle(x.data(),v.data(),nullptr,&s,nullptr,
              _PIC_INIT_PARTICLE_MODE__ADD2LIST_,node);
          const std::uint64_t label=linear*SiteCount()+site;
          std::memcpy(PB::GetParticleDataPointer(p)+labelOffset,&label,sizeof(label));
        }
      }
  }
}
} // namespace FastWaveAnalytic
