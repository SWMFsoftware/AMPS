#pragma once

#include <algorithm>
#include <array>
#include <cerrno>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <string_view>
#include <vector>

namespace FastWaveAnalytic {
namespace E=PIC::FieldSolver::Electromagnetic::ECSIM;
namespace PB=PIC::ParticleBuffer;
using Shape=std::array<double,3>;
using Phasor=std::complex<double>;
inline constexpr double pi=3.14159265358979323846, k=2*pi/32., fourPi=4*pi;
inline constexpr std::array<int,3> blockCells{_BLOCK_CELLS_X_,_BLOCK_CELLS_Y_,_BLOCK_CELLS_Z_};
inline Shape periods{32.,8.,4.};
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

// The mixed fixture is separate from the uniform nightly command. The
// physical rectangle stays fixed when the number of base blocks doubles.
inline bool amr=false, refined=false, packet=false, vacuum=false, coarseImage=false, reverse=false;
inline int solveBudget=240;
inline bool compactPacket=false;
// compact-interface: the compact slab fixture with the packet centred on
// the coarse-to-fine face x=64, for a short (nightly) window that already
// carries the full wave across the 2:1 interface.
inline bool interfaceLaunch=false;
inline double packetCentre=-128.;
inline int packetCentreMode=32,packetEnvelopePower=20;
// x positions (solver length units) of the three packet probes; y and z
// stay at 3/8 of the transverse periods. Used only for packet geometries.
inline Shape probePlanes{};
inline std::FILE* diagnostics=nullptr;
inline Shape patchLo{},patchHi{};
struct Mode {
  double k,omega,bz,ey;
  Phasor ex;
  std::array<std::array<Phasor,2>,2> velocity;
};
inline std::vector<Mode> modes;

inline void ParseAMR(int argc,char** argv) {
  const std::string_view geometry=argv[3], mesh=argv[4];
  Require(geometry=="box" || geometry=="box-reverse" || geometry=="slab" || geometry=="vacuum" ||
          geometry=="compact-slab" || geometry=="compact-vacuum" || geometry=="compact-interface",
          "AMR wave: expected box, box-reverse, slab, vacuum, compact-slab, compact-vacuum or compact-interface");
  Require(mesh=="mixed" || mesh=="coarse" || mesh=="fine" || mesh=="bad-image" || mesh=="mixed-fine",
          "AMR wave: invalid mesh choice");
  reverse=geometry=="box-reverse";
  interfaceLaunch=geometry=="compact-interface";
  compactPacket=geometry=="compact-slab" || geometry=="compact-vacuum" || interfaceLaunch;
  packet=geometry=="slab" || geometry=="vacuum" || compactPacket;
  vacuum=geometry=="vacuum" || geometry=="compact-vacuum";
  coarseImage=mesh=="bad-image";
  refined=mesh=="mixed" || coarseImage || mesh=="mixed-fine";
  blocks=(mesh=="fine" || mesh=="mixed-fine") ? 8 : 4;
  h=4./blocks;
  Require((compactPacket && blockCells==std::array<int,3>{64,2,2}) ||
      (!compactPacket && blockCells[0]==(packet ? 256 : 16) &&
       ((blockCells[1]==4 && blockCells[2]==2) ||
        (packet && blockCells[1]==2 && blockCells[2]==1))),
      "AMR wave: wrong compile-time block dimensions");
  for (int d=0;d<3;++d) periods[d]=4.*blockCells[d];
  patchLo=packet ? Shape{256.,0.,0.} : Shape{16.,4.,2.};
  patchHi=packet ? Shape{512.,periods[1],periods[2]} : Shape{48.,12.,6.};
  if (compactPacket) {
    // Quarter-period slab. A launch at -L/8 keeps the wrapped entrance
    // return apart from the exit return. Retain the original 32-unit
    // carrier and cold plasma, with a wider fractional bandwidth.
    patchLo={64.,0.,0.};
    patchHi={128.,periods[1],periods[2]};
    packetCentre=-32.;
    packetCentreMode=8;
    packetEnvelopePower=8;
  }
  // Default probes at 1/8, 3/8 and 3/4 of the axial period (32, 96, 192
  // in the compact box). The interface launch moves the cos^8 envelope
  // peak onto x=64, so its field there is 1 instead of 4.6e-4 of the
  // peak, and reads the coarse node x=63 and the fine nodes x=65 and 68.
  // Each probe has equal-size cells on both sides, so every method's
  // point readout is unambiguous; all three are whole-edge left faces.
  probePlanes={.125*periods[0],.375*periods[0],.75*periods[0]};
  if (interfaceLaunch) {
    Require(blockCells==std::array<int,3>{64,2,2},"AMR wave: compact-interface needs the compact deck");
    packetCentre=64.;
    probePlanes={63.,65.,68.};
  }
  perPeriod=Integer(argv[5],32,512);
  Require(perPeriod==128 || perPeriod==256 || perPeriod==512 ||
          (compactPacket && (perPeriod==32 || perPeriod==64)),
          "AMR wave: invalid timestep divisor");
  amplitude=Integer(argv[6],-2,2)*1.25e-5;
  steps=Integer(argv[7],1,200000);
  if (argc==9) solveBudget=Integer(argv[8],1,2000);
  active=amr=true;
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
  const auto makeMode=[&](double waveNumber,double magneticAmplitude) {
    Mode mode{waveNumber,waveNumber,guide*magneticAmplitude,guide*magneticAmplitude,{},{}};
    if (vacuum) return mode;
    const auto dispersion=[&](double w) {
      const auto [R,L]=dielectric(w);
      return w*w*R*L-waveNumber*waveNumber*(R+L)/2.;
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
    mode.omega=(lo+hi)/2.;
    const auto [R,L]=dielectric(mode.omega);
    const Phasor minusIw{0.,-mode.omega};
    mode.ey=mode.bz*mode.omega/waveNumber;
    mode.ex=Phasor(0.,(R-L)/(R+L))*mode.ey;
    for (int s=0;s<2;++s) {
      // (-i omega u_x - Omega u_y, Omega u_x - i omega u_y) = q E/m.
      const double determinant=gyro[s]*gyro[s]-mode.omega*mode.omega;
      mode.velocity[s]={(minusIw*a[s]*mode.ex+gyro[s]*a[s]*mode.ey)/determinant,
                       (-gyro[s]*a[s]*mode.ex+minusIw*a[s]*mode.ey)/determinant};
    }
    return mode;
  };
  const auto carrier=makeMode(reverse ? -k : k,amplitude);
  omega=carrier.omega;
  velocity=carrier.velocity;
  ex=carrier.ex;
  ey=carrier.ey;
  bz=carrier.bz;
  period=2*pi/omega;
  dt=period/perPeriod;
  if (!packet) modes.push_back(carrier);
  else {
    // Binomial envelope on the periodic line. Solve the cold branch at
    // each wavenumber before computing its polarisation and displacement.
    double weight=std::ldexp(1.,-packetEnvelopePower);
    for (int j=0;j<=packetEnvelopePower;++j) {
      const int mode=packetCentreMode-packetEnvelopePower/2+j;
      modes.push_back(makeMode(2*pi*mode/periods[0],amplitude*weight));
      weight*=double(packetEnvelopePower-j)/(j+1);
    }
  }
}
inline double Sinc(double x) {return x==0. ? 1. : std::sin(x)/x;}
inline Phasor Phase(double x,double time=0.) {return std::polar(1.,k*x-omega*time);}
inline Phasor Phase(const Mode& m,double x,double time=0.) {
  return std::polar(1.,m.k*(x-(packet ? packetCentre : 0.))-m.omega*time);
}
inline Shape Electric(double x,double average=1.) {
  return {suppressLongitudinal ? 0. : average*std::real(ex*Phase(x)),
          average*std::real(ey*Phase(x)),0.};
}
inline Shape Magnetic(double x,double time=0.,double average=1.) {
  return {0.,0.,guide+average*std::real(bz*Phase(x,time))};
}
// The half span is nonzero only where the DOF integrates along x.
// Integrate each mode analytically before summing, including the guide.
inline Shape ElectricAMR(double x,double halfSpan=0.) {
  Shape value{};
  for (const auto& m:modes) {
    const auto ph=Sinc(m.k*halfSpan)*Phase(m,x);
    value[0]+=std::real(m.ex*ph);
    value[1]+=m.ey*ph.real();
  }
  return value;
}
inline Shape MagneticAMR(double x,double time=0.,double halfSpan=0.) {
  double value=0.;
  for (const auto& m:modes) value+=m.bz*Sinc(m.k*halfSpan)*Phase(m,x,time).real();
  return {0.,0.,guide+value};
}

inline double VectorPotentialAMR(double x) {
  // A_y = B_z,amp sin(k(x-x0))/k. The periodic potential yields the
  // zero-mean wave only. Add the harmonic guide flux separately.
  double value=0.;
  for (const auto& m:modes) value+=m.bz/m.k*Phase(m,x).imag();
  return value;
}

using Node=cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>;
inline bool Physical(const Node* node) {
  if (node->Thread!=PIC::ThisThread || !node->block || node->IsGhostNodeFlag) return false;
  for (int d=0;d<3;++d)
    if (node->xmin[d]<0. || node->xmax[d]>periods[d]) return false;
  return true;
}
inline bool InPatch(const Shape& x) {
  for (int d=0;d<3;++d) if (x[d]<patchLo[d] || x[d]>=patchHi[d]) return false;
  return refined;
}

inline void RefinePatch() {
  if (!refined) return;
  // Build the same 2:1 tree in every periodic copy before allocating
  // cell data. Pairing later verifies extents and levels before copying.
  bool dropped=false;
  for (int i=0;i<blocks;++i) for (int j=0;j<blocks;++j) for (int k=0;k<blocks;++k) {
    const int base[]{i,j,k};
    Shape centre{};
    for (int d=0;d<3;++d) centre[d]=(base[d]+.5)*periods[d]/blocks;
    if (!InPatch(centre)) continue;
    for (unsigned image=0;image<8;++image) {
      if (coarseImage && image==7 && !dropped) {
        dropped=true;
        continue;
      }
      auto x=centre;
      for (int d=0;d<3;++d) if (image&(1u<<d))
        x[d]+=x[d]<periods[d]/2 ? periods[d] : -periods[d];
      auto* leaf=PIC::Mesh::mesh->findTreeNode(x.data());
      Require(leaf && leaf->xmax[0]-leaf->xmin[0]==h*blockCells[0] &&
              PIC::Mesh::mesh->splitTreeNode(leaf),"AMR wave: failed to refine a periodic image");
    }
  }
  PIC::Mesh::mesh->CreateBottomBranchNodeList(PIC::Mesh::mesh->rootTree);
}
inline double CellWidth(const Node* node) {
  const double width=(node->xmax[0]-node->xmin[0])/blockCells[0];
  for (int d=1;d<3;++d)
    Require(node->xmax[d]-node->xmin[d]==width*blockCells[d],"analytic wave: non-cubic cells");
  return width;
}
inline void SetFields() {
  int owners=0;
  for (unsigned b=0;b<PIC::DomainBlockDecomposition::nLocalBlocks;++b) {
    auto* node=PIC::DomainBlockDecomposition::BlockTable[b];
    if (!Physical(node)) continue;
    ++owners;
    const double width=CellWidth(node);
    Require(width==h || (refined && width==h/2),"analytic wave: wrong physical block spacing");
    for (int l=0;l<=blockCells[2];++l) for (int j=0;j<=blockCells[1];++j)
      for (int i=0;i<=blockCells[0];++i) {
        auto* corner=node->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,l));
        auto* data=corner->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset;
        const double x=node->xmin[0]+i*width;
        const auto e=amr ? ElectricAMR(x) : Electric(x);
        std::copy(e.begin(),e.end(),reinterpret_cast<double*>(data+E::CurrentEOffset));
        // Scratch until the first solve produces E^(1/2).
        std::copy(e.begin(),e.end(),reinterpret_cast<double*>(data+E::OffsetE_HalfTimeStep));
        if (i==blockCells[0] || j==blockCells[1] || l==blockCells[2]) continue;
        auto* centre=node->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,l));
        data=centre->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset;
        const double xc=node->xmin[0]+(i+.5)*width;
        const auto now=amr ? MagneticAMR(xc) : Magnetic(xc);
        const auto previous=amr ? MagneticAMR(xc,-dt) : Magnetic(xc,-dt);
        std::copy(now.begin(),now.end(),reinterpret_cast<double*>(data+E::CurrentBOffset));
        std::copy(previous.begin(),previous.end(),reinterpret_cast<double*>(data+E::PrevBOffset));
      }
  }
  MPI_Allreduce(MPI_IN_PLACE,&owners,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  Require(refined || owners==blocks*blocks*blocks,"analytic wave: wrong physical owner count");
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
  if (vacuum) return;
  // Project the stored x^(1/2)-X and v^0 on the common equilibrium
  // carrier phase. Score these weighted complex moments with a separate
  // predictor. In particular, the sine quadrature detects the wrong
  // half-step displacement even when the net charge appears plausible.
  std::array<long double,16> startup{};
  for (unsigned b=0;b<PIC::DomainBlockDecomposition::nLocalBlocks;++b) {
    auto* node=PIC::DomainBlockDecomposition::BlockTable[b];
    if (!Physical(node)) continue;
    const double width=CellWidth(node);
    for (int l=0;l<blockCells[2];++l) for (int j=0;j<blockCells[1];++j)
      for (int i=0;i<blockCells[0];++i) {
        const int cell[]={int(node->xmin[0]/width)+i,int(node->xmin[1]/width)+j,int(node->xmin[2]/width)+l};
        const auto linear=(std::uint64_t(cell[0])*int(8/h)+cell[1])*int(4/h)+cell[2];
        for (int s=0;s<2;++s) for (int site=0;site<SiteCount();++site) {
          Shape x{},v{};
          int lattice=site;
          for (int d=0;d<3;++d) {
            x[d]=(cell[d]+Site(lattice%sitesPerAxis))*width;
            lattice/=sitesPerAxis;
          }
          const Shape reference=x;
          const double labelX=reference[0];
          if (amr) {
            // The equilibrium quadrature weight belongs to the label's
            // leaf, independently of where the displaced marker travels.
            for (const auto& m:modes) {
              const auto phase=Phase(m,labelX), phaseHalf=Phase(m,labelX,dt/2);
              for (int d=0;d<2;++d) {
                v[d]+=std::real(m.velocity[s][d]*phase);
                x[d]+=std::real(Phasor(0.,1./m.omega)*m.velocity[s][d]*phaseHalf);
              }
            }
          } else {
            const auto phase=Phase(labelX), phaseHalf=Phase(labelX,dt/2);
            for (int d=0;d<2;++d) {
              // xi = i u/omega and -ik xi_x = k u_x/omega give the net charge.
              v[d]=std::real(velocity[s][d]*phase);
              x[d]+=std::real(Phasor(0.,1./omega)*velocity[s][d]*phaseHalf);
            }
          }
          for (int d=0;d<3;++d)
            Require(x[d]>=node->xmin[d] && x[d]<node->xmax[d],
                "analytic wave: launch exceeded available Gauss-site margin");
          const double ratio=width/h;
          double correction=ratio*ratio*ratio;
          const auto p=PB::InitiateParticle(x.data(),v.data(),amr ? &correction : nullptr,&s,nullptr,
              _PIC_INIT_PARTICLE_MODE__ADD2LIST_,node);
          std::uint64_t cellLabel=linear;
          if (amr) {
            const auto lowerX=std::uint64_t(2*width*cell[0]/h);
            const auto lowerY=std::uint64_t(2*width*cell[1]/h);
            const auto lowerZ=std::uint64_t(2*width*cell[2]/h);
            cellLabel=(lowerX*int(2*periods[1]/h)+lowerY)*int(2*periods[2]/h)+lowerZ;
          }
          const std::uint64_t label=cellLabel*SiteCount()+site;
          std::memcpy(PB::GetParticleDataPointer(p)+labelOffset,&label,sizeof(label));
          if (amr) {
            const auto phase=std::polar(static_cast<long double>(width*width*width/SiteCount()),
                                        -static_cast<long double>(k)*labelX);
            const auto* storedX=PB::GetX(p);
            Shape storedV{};
            PB::GetV(storedV.data(),p);
            for (int d=0;d<2;++d) {
              const auto vMoment=static_cast<long double>(storedV[d])*phase;
              const auto xMoment=static_cast<long double>(storedX[d]-reference[d])*phase;
              startup[8*s+2*d]+=vMoment.real();
              startup[8*s+2*d+1]+=vMoment.imag();
              startup[8*s+4+2*d]+=xMoment.real();
              startup[8*s+5+2*d]+=xMoment.imag();
            }
          }
        }
      }
  }
  if (amr) {
    MPI_Allreduce(MPI_IN_PLACE,startup.data(),startup.size(),MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    if (!PIC::ThisThread) {
      std::fprintf(diagnostics,"FW_AMR_START [");
      for (std::size_t i=0;i<startup.size();++i)
        std::fprintf(diagnostics,"%s%.21Lg",i ? "," : "",startup[i]);
      std::fputs("]\n",diagnostics);
    }
  }
}
} // namespace FastWaveAnalytic
