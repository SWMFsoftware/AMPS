#pragma once

// Included below the shared periodic-screen mesh and field adapters.
namespace ApplicationScreen {

// This stage supplies a real Fourier mode to the production Faraday update.
// The finite-difference symbol is used only to prescribe a closed-form
// E_theta for the midpoint problem. The update itself reads the usual ECSIM
// corner field level, writes the usual centre buffers and exchanges its halos.
int RunSW1PrescribedInduction(const char* induced) {
  Check(std::string(induced)=="baseline" && !closure && amplitude==0 && flow[0]>0,
      "SW1 induction requires a moving, unseeded AS_PERIODIC_1 packet");
  const double deltaB=1e-3*b0, c=FS::LightSpeed;
  const Complex I(0,1);
  for (std::size_t bin=0;bin<modes.size();++bin) {
    const auto& mode=modes[bin];
    Vec k{},derivative{};
    for (int d=0;d<3;++d) k[d]=2*pi*mode[d]/(h*cells[d]);
    for (int d=0;d<3;++d)
      derivative[d]=2*std::sin(k[d]*h/2)*std::cos(k[(d+1)%3]*h/2)*std::cos(k[(d+2)%3]*h/2)/h;
    const auto kHat=Unit(k), dHat=Unit(derivative);
    const auto common=Cross(kHat,dHat);
    // Use k x D on the oblique mode so both the continuous and discrete
    // magnetic divergences vanish. Axial registers use z polarization.
    const auto direction=Dot(common,common)>1e-24 ? Unit(common) : Vec{0,0,1};
    Check(std::abs(Dot(direction,dHat))<1e-12,"SW1 induction has no transverse seed");
    const auto motional=Cross(flow,direction);
    const double idealNorm=deltaB*std::sqrt(Dot(motional,motional))/c;
    Check(idealNorm>0,"SW1 induction seed has no motional E");
    const double rigidRate=Dot(k,flow), gridRate=Dot(derivative,flow);
    const double a=k[0]*h/2, b=k[1]*h/2, z=k[2]*h/2;
    const auto sinc=[](double x){return x==0 ? 1.0 : std::sin(x)/x;};
    const double candidates[]={1.0,std::cos(a)*std::cos(b)*std::cos(z),sinc(a)*sinc(b)*sinc(z)};
    for (int model=0;model<3;++model) {
      const double g=candidates[model];
      // B1 = B0 - i c Δt D x E_theta. With E_theta =
      // -(g/c) U x ((B0+B1)/2), this yields midpoint amplification
      // (1-i ξ)/(1+i ξ), ξ = (g Δt/2) D·U. The rigid observer input
      // advances instead with exp(-i k·U Δt).
      const Complex amplification=(1.0-I*(g*dt*gridRate/2))/(1.0+I*(g*dt*gridRate/2));
      const Complex eFactor=-g*deltaB/c*(1.0+amplification)/2.0;
      const Vec backgroundB={b0*axis[0],b0*axis[1],b0*axis[2]};
      for (unsigned n=0;n<PIC::DomainBlockDecomposition::nLocalBlocks;++n) {
        auto* node=PIC::DomainBlockDecomposition::BlockTable[n];
        if (!node->block) continue;
        const auto origin=BlockOrigin(node);
        for (int l=-ghostCells[2];l<=blockCells[2]+ghostCells[2];++l)
          for (int j=-ghostCells[1];j<=blockCells[1]+ghostCells[1];++j)
            for (int i=-ghostCells[0];i<=blockCells[0]+ghostCells[0];++i) {
              const Index x{Wrap(origin[0]+i,cells[0]),Wrap(origin[1]+j,cells[1]),Wrap(origin[2]+l,cells[2])};
              if (node->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,l))) {
                auto* e=Corner(node,i,j,l);
                const auto phased=std::exp(I*Phase(mode,x));
                for (int d=0;d<3;++d) {
                  e[FS::CurrentEOffset/sizeof(double)+d]=electric[d]-deltaB/c*motional[d]*phased.real();
                  e[FS::OffsetE_HalfTimeStep/sizeof(double)+d]=electric[d]+motional[d]*(eFactor*phased).real();
                }
              }
              if (i<blockCells[0]+ghostCells[0] && j<blockCells[1]+ghostCells[1] && l<blockCells[2]+ghostCells[2] &&
                  node->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,l))) {
                auto* row=Centre(node,i,j,l);
                const double angle=Phase(mode,x,0.5);
                for (int d=0;d<3;++d) {
                  row[FS::CurrentBOffset/sizeof(double)+d]=backgroundB[d]+deltaB*direction[d]*std::cos(angle);
                  row[FS::PrevBOffset/sizeof(double)+d]=backgroundB[d]+deltaB*direction[d]*std::cos(angle+rigidRate*dt);
                }
              }
            }
      }
      FS::UpdateB();
      std::array<long double,24> local{},total{};
      std::array<double,2> localMax{},maximum{};
      ForOwnedCells([&](Block* node,int i,int j,int jz,const Index& x) {
        const double phase=Phase(mode,x,0.5);
        const auto* row=Centre(node,i,j,jz);
        const auto* old=row+FS::PrevBOffset/sizeof(double);
        const auto* now=row+FS::CurrentBOffset/sizeof(double);
        AddMode(local.data(),old,backgroundB,phase);
        AddMode(local.data()+6,now,backgroundB,phase);
        double div=0;
        for (int d=0;d<3;++d) {
          const int a=(d+1)%3, b=(d+2)%3;
          for (int p=0;p<2;++p) for (int q=0;q<2;++q) {
            Index upper{i,j,jz};
            upper[a]-=p; upper[b]-=q;
            auto lower=upper; --lower[d];
            div+=Centre(node,upper[0],upper[1],upper[2])[FS::CurrentBOffset/sizeof(double)+d]
                -Centre(node,lower[0],lower[1],lower[2])[FS::CurrentBOffset/sizeof(double)+d];
          }
          const double expected=backgroundB[d]+deltaB*direction[d]*(amplification*std::exp(I*phase)).real();
          localMax[0]=std::max(localMax[0],std::abs(now[d]-expected)/deltaB);
        }
        localMax[1]=std::max(localMax[1],std::abs(div)/(4*deltaB));
        if (model!=0) return;
        // Use the same centre-linear B stencil as Lapenta2017 and the
        // production GC B/∇B path. The corner interpolation is shared.
        // For a marker drifting with U, R=I_E E + U x I_B B/c.
        // Compare both E^n/B^n and the mover's E_theta/B^n staggering.
        // Sample four positions along each cell diagonal. The axial modes
        // depend on x alone. For oblique modes this is a diagnostic over
        // those positions, without a volume-quadrature interpretation.
        for (double offset:{0.125,0.375,0.625,0.875}) {
          double pos[3]{h*(x[0]+offset),h*(x[1]+offset),h*(x[2]+offset)};
          Vec ionB{},electronB{},e0{},etheta{};
          PIC::InterpolationRoutines::CellCentered::cStencil stencil;
          PIC::InterpolationRoutines::CellCentered::Linear::InitStencil(pos,node,stencil);
          for (int l=0;l<stencil.Length;++l) {
            const auto* value=reinterpret_cast<const double*>(stencil.cell[l]->GetAssociatedDataBufferPointer()+
                PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset+FS::PrevBOffset);
            for (int d=0;d<3;++d) ionB[d]+=stencil.Weight[l]*value[d];
          }
          double grad[3][3]{};
          FS::GetGCMagneticFieldAndGradient(electronB.data(),grad,pos,node,FS::PrevBOffset);
          FS::GetGCElectricField(e0.data(),pos,node,FS::CurrentEOffset);
          FS::GetGCElectricField(etheta.data(),pos,node,FS::OffsetE_HalfTimeStep);
          const auto y=Cross(flow,ionB), g=Cross(flow,electronB);
          const double phase=Dot(k,{pos[0],pos[1],pos[2]});
          const Vec projection=Unit(motional);
          for (int which=0;which<4;++which) {
            const auto& e=which%2==0 ? e0 : etheta;
            const auto& uy=which<2 ? y : g;
            Vec residual;
            for (int d=0;d<3;++d) residual[d]=(e[d]+uy[d]/c)/idealNorm;
            auto* log=local.data()+12+3*which;
            const double signedResidual=Dot(residual,projection);
            log[0]+=std::cos(phase)*signedResidual;
            log[1]-=std::sin(phase)*signedResidual;
            log[2]+=Dot(residual,residual);
          }
        }
      });
      MPI_Allreduce(local.data(),total.data(),total.size(),MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
      MPI_Allreduce(localMax.data(),maximum.data(),maximum.size(),MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
      if (PIC::ThisThread==0) {
        Complex combined{};
        for (int d=0;d<3;++d) combined+=direction[d]*Complex(total[6+2*d],total[7+2*d]);
        combined/=deltaB*CellCount()/2;
        std::printf("SW1_INDUCTION %zu %d %.17g %.17g %.17g %.17g %.17g %.17g\n",bin,model,
            rigidRate*dt,std::arg(combined),std::abs(combined),maximum[0],maximum[1],std::arg(amplification));
        if (model==0) for (int which=0;which<4;++which) {
          const auto* log=total.data()+12+3*which;
          const double n=4.0*CellCount();
          std::printf("SW1_GATHER %zu %d %.17g %.17g %.17g\n",bin,which,
              double(log[0]/n),double(log[1]/n),std::sqrt(double(log[2]/n)));
        }
      }
      Check(maximum[0]<1e-11 && maximum[1]<1e-11,"SW1 induction disagreement with periodic discrete symbol");
    }
  }
  MPI_Finalize();
  return EXIT_SUCCESS;
}
}
