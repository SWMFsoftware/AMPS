// Linked from the scalar full-orbit AMR fixture. The spatial operator lives
// under ECSIM and takes the physical leaf catalogue from the AMPS mesh.
namespace LinkedNodalCrossing {
namespace Fixture=LinkedCochainCrossing;
namespace C=LinkedCochainAMR;
namespace V=C::LinkedVacuum;
namespace P=LinkedCochainParticleWork;
namespace N=PIC::FieldSolver::Electromagnetic::ECSIM::CompositeNodal;
using C::Require;
using C::Values;
using C::Dot;

Values Multiply(const Values& a,const Values& b) {
  Values value(a.size());
  for(std::size_t i=0;i<a.size();++i) value[i]=a[i]*b[i];
  return value;
}

Values Current(const N::Operator& op,const Fixture::Markers& markers,
               const std::array<N::Row,Fixture::markerCount>& shape,
               const Values* electric) {
  // With delta = dt/2 and T v = (delta q/m) v x B_old,
  // A=(I-T)^-1 and the deposited dual current is sum H^T q W A(v+delta q E/m).
  // A non-null electric probe evaluates K times the probe only.
  Values out(op.volume.size());
  for(std::size_t p=0;p<markers.size();++p) {
    const auto& m=markers[p];
    if(m.ptr<0) continue;
    const double a=.5*Fixture::dt*m.q/m.m;
    auto velocity=m.old;
    if(electric) {
      velocity=N::Operator::Gather(shape[p],*electric);
      for(auto& v:velocity) v*=a;
    }
    auto rotation=m.b;
    for(auto& v:rotation) v*=a;
    N::Operator::Scatter(shape[p],P::Rotate(velocity,rotation),m.q*m.w,out);
  }
  V::OwnerMass::Sum(out);
  return out;
}

void CheckGeometry(const N::Operator& op,const std::vector<N::Leaf>& cells) {
  for(auto v:op.volume) Require(v>0. && std::isfinite(v),"nodal: invalid nodal volume");
  Values probe(op.volume.size()), b(3*cells.size());
  constexpr P::Vector start{1.,2.,3.};
  for(std::size_t l=0;l<cells.size();++l) for(int d=0;d<3;++d)
    b[3*l+d]=start[d];
  const auto projected=op.MagneticNodes(b);
  for(std::size_t i=0;i<projected.size();++i)
    Require(projected[i]==start[i%3],"nodal: nonconstant projection of a constant B");
  if (periodicCrossing) {
    std::array<double,3> summed{};
    for (std::size_t i=0;i<op.volume.size();++i) summed[i%3]+=op.volume[i];
    Require(summed==P::Vector{4096.,4096.,4096.},"nodal: periodic volume sums include a missing or duplicated leaf");
    if (cells.size()==4544) {
      Require(op.nodes.size()==4412 && *std::min_element(op.volume.begin(),op.volume.end())==.125,
              "nodal: periodic mixed trace or volume mismatch");
    }
    // Qualify the optional affine magnetic reconstruction independently
    // of the time advance. The baseline force still uses the volume
    // projection above. At a periodic seam the linear moment lives on
    // a translated chart. A periodic sinusoid has a single global value
    // and its interpolation error is bounded by the Taylor remainder.
    const auto affine=op.AffineMagneticProjection(cells,Fixture::FieldKeys());
    double largestWeightSum=0., maxMomentError=0., maxTaylorRatio=0.;
    const P::Vector wave{2*std::acos(-1.)/64.,4*std::acos(-1.)/64.,6*std::acos(-1.)/64.};
    for (std::size_t i=0;i<affine.size();++i) {
      double weights=0., absolute=0., value=0., bound=0., phase=0.;
      P::Vector first{};
      for (int d=0;d<3;++d) phase+=wave[d]*op.nodes[i][d];
      for (const auto& [leaf,w]:affine[i]) {
        double dPhase=0.;
        for (int d=0;d<3;++d) {
          double dx=cells[leaf].lower[d]+.5*cells[leaf].width-op.nodes[i][d];
          dx-=64*std::floor(dx/64.+.5);
          first[d]+=w*dx;
          dPhase+=wave[d]*dx;
        }
        weights+=w;
        absolute+=std::abs(w);
        value+=w*std::sin(phase+dPhase);
        bound+=.5*std::abs(w)*dPhase*dPhase;
      }
      maxMomentError=std::max(maxMomentError,std::abs(weights-1.));
      for (double x:first) maxMomentError=std::max(maxMomentError,std::abs(x));
      maxTaylorRatio=std::max(maxTaylorRatio,std::abs(value-std::sin(phase))/(bound+2e-13));
      largestWeightSum=std::max(largestWeightSum,absolute);
    }
    if (!PIC::ThisThread)
      std::printf("FO_AMR_NODAL_AFFINE moment_error=%.17g max_l1=%.17g sine_bound_fraction=%.17g\n",
                  maxMomentError,largestWeightSum,maxTaylorRatio);
    Require(maxMomentError<=2e-13 && maxTaylorRatio<=1.,"nodal: affine magnetic reconstruction failed");
    // An affine field across the entire box has a jump at the periodic
    // seam. Its bounded polynomial test remains below. Periodic tests
    // use a harmonic field and an independent wrapped row assembly.
    return;
  }
  for(std::size_t i=0;i<op.nodes.size();++i) {
    const auto point=op.nodes[i];
    probe[3*i]=point[1]*C::tick;
    probe[3*i+1]=2*point[2]*C::tick;
    probe[3*i+2]=3*point[0]*C::tick;
  }
  const auto curl=op.Curl(probe);
  constexpr P::Vector expected{-2.,-3.,-1.};
  for(std::size_t l=0;l<cells.size();++l) {
    P::Vector x{};
    for(int d=0;d<3;++d) x[d]=(cells[l].lower[d]+cells[l].width*(.25+.125*d))*C::tick;
    const auto gather=op.Gather(op.Shape(l,cells[l],x),probe);
    const P::Vector field{x[1],2*x[2],3*x[0]};
    for(int d=0;d<3;++d)
      Require(std::abs(gather[d]-field[d])<=5e-14 && std::abs(curl[3*l+d]-expected[d])<=5e-14,
              "nodal: affine CIC or curl failed at a block face");
  }
}

void CheckThreeLevelHierarchy(bool invalidWidth) {
  // Exercise the library constructor using a catalogue from allocated,
  // MPI-owned AMPS leaves after mesh reload. Every rank sees the same
  // sorted physical catalogue. The negative control supplies a coarsest
  // width of two ticks for a catalogue containing four-tick cells. This
  // reaches the library guard after a valid mesh setup on every rank.
  const auto leaves=C::GetLeaves(false,true);
  std::array<std::size_t,3> counts{};
  std::vector<N::Leaf> cells;
  for (const auto& leaf:leaves) {
    cells.push_back({leaf.lower,leaf.width});
    ++counts[leaf.width==4 ? 0 : leaf.width==2 ? 1 : 2];
  }
  // The physical cube has volume 16^3. Remove the 8^3 refined cube
  // from the unit cells, then the 4^3 inner cube from the half-width
  // cells. The expected counts are 16^3 - 8^3, (8^3 - 4^3)/(1/2)^3
  // and 4^3/(1/4)^3. They test both refinement transitions before any
  // field quantity is compared across MPI layouts.
  Require(counts==std::array<std::size_t,3>{3584,3584,4096},"nodal: wrong three-level leaf counts");
  try {
    const N::Operator op(cells,C::tick,invalidWidth ? 2 : 4,Fixture::FieldKeys());
    Require(!invalidWidth,"nodal: accepted an inconsistent declared width");
    // CheckGeometry exercises the constant magnetic projection and the
    // field interpolation on the topology's coordinate chart. Sum
    // just one Cartesian component of the lumped master volumes, since
    // all three represent the same physical volume. The resulting
    // receipt covers geometry and assembly before any time advance.
    CheckGeometry(op,cells);
    double volume=0.;
    for (std::size_t i=0;i<op.volume.size();i+=3) volume+=op.volume[i];
    Require(volume==4096.,"nodal: wrong three-level electric volume");
    if (!PIC::ThisThread)
      std::printf("FO_NODAL_HIERARCHY ranks=%d periodic=%d leaves=%zu masters=%zu volume=%.17g\n",
                   PIC::nTotalThreads,periodicCrossing,cells.size(),op.nodes.size(),volume);
  } catch (const N::UnsupportedNodalHierarchy& error) {
    Fail(error.what());
  }
}

double Kinetic(const Fixture::Markers& markers) {
  double energy=0.;
  for(const auto& m:markers) if(m.ptr>=0) energy+=.5*m.m*m.w*P::Inner(m.old,m.old);
  MPI_Allreduce(MPI_IN_PLACE,&energy,1,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  return energy;
}

void Run(bool mixed,bool fine) {
  const auto settings=Fixture::ReadSettings(mixed);
  const bool vacuum=settings.loading=="vacuum";
  Require(settings.fault=="none" || (vacuum && settings.fault=="cap") ||
          (periodicCrossing && !vacuum && settings.fault=="drop-wrap"),
          "nodal: unsupported fault option");
  const auto leaves=C::GetLeaves();
  Require(C::CoveredExactly(leaves,mixed,fine),"nodal: wrong physical tree");
  std::vector<N::Leaf> cells;
  for(const auto& leaf:leaves) cells.push_back({leaf.lower,leaf.width});
  const N::Operator op(cells,C::tick,4,Fixture::FieldKeys());
  CheckGeometry(op,cells);
  const auto bGather=Fixture::Option("AMPS_NODAL_B_GATHER","volume");
  Require(bGather=="volume" || bGather=="affine",
          "nodal: unknown magnetic gather");
  const auto affine=bGather=="affine" ? op.AffineMagneticProjection(cells,Fixture::FieldKeys())
                                      : std::vector<N::Row>{};
  if ((periodicCrossing || !affine.empty()) && !PIC::ThisThread)
    std::printf("FO_AMR_NODAL_B_GATHER method=%.*s\n",int(bGather.size()),bGather.data());
  Fixture::InitializeParticles(settings);
  const auto initial=Fixture::Option("AMPS_NODAL_VACUUM_INITIAL","pulse");
  Require(initial=="pulse" || (vacuum && initial=="zero"),
          "nodal: invalid vacuum initial condition");
  constexpr double driverTarget=9e-15, certificateTarget=1e-14;
  const double dt=Fixture::dt, half=.5*dt;
  Values e(op.volume.size()), b(3*cells.size());
  Values rootVolume(e.size()), invRootVolume(e.size()), identity(e.size(),1.);
  if(vacuum) for(std::size_t i=0;i<e.size();++i) {
    rootVolume[i]=std::sqrt(op.volume[i]);
    invRootVolume[i]=1./rootVolume[i];
  }
  if(vacuum && initial=="pulse") {
    for(std::size_t i=0;i<op.nodes.size();++i) {
      const auto& p=op.nodes[i];
      if (periodicCrossing) {
        const double k=2*std::acos(-1.)/64.;
        e[3*i+1]=std::sin(k*(2*p[0]+p[1]+p[2]))/16.;
      } else e[3*i+1]=(p[0]*(32-p[0]))*(p[2]*(32-p[2]))/1048576.;
    }
  }
  FILE* data=nullptr;
  if(!PIC::ThisThread) {
    data=std::fopen("nodal.f64","wbx");
    Require(data,"nodal: cannot open solver receipt");
    // Version 2 adds the vacuum launch and stopping settings to the
    // header and volume-weighted convergence diagnostics to each step.
    // The per-step midpoint and the previous endpoint give the independent
    // scorer the operands of the Schur equation in physical NORM units.
    const double info[]={vacuum ? 2. : 1.,double(e.size()),double(b.size()),double(settings.steps),dt};
    V::Write(data,info,5);
    if(vacuum) {
      const double options[]={initial=="zero" ? 1. : 0.,driverTarget,certificateTarget};
      V::Write(data,options,3);
    }
    V::Write(data,e.data(),e.size());
    V::Write(data,b.data(),b.size());
    FILE* mesh=std::fopen("nodal-geometry.tsv","wx");
    Require(mesh,"nodal: cannot open geometry receipt");
    for(const auto& l:leaves)
      std::fprintf(mesh,"%d %d %d %d %d\n",l.lower[0],l.lower[1],l.lower[2],l.width,l.owner);
    Require(!std::fclose(mesh),"nodal: cannot close geometry receipt");
  }
  double energyScale=0.;
  const auto energy=[&](const Values& electric,const Values& magnetic) {
    return (Dot(electric,Multiply(op.volume,electric))+op.MagneticEnergyNorm(magnetic))/(2*Fixture::fourPi);
  };
  for(int step=0;step<settings.steps;++step) {
    auto markers=Fixture::ReadMarkers(leaves,vacuum);
    const double initialKinetic=Kinetic(markers);
    if(step==0) energyScale=energy(e,b)+initialKinetic;
    // Both the linear rotation and the subsequent push consume this
    // old field. Keep the magnetic choice fixed throughout the solve,
    // including every action of the particle response.
    Values nodalB;
    if (affine.empty()) nodalB=op.MagneticNodes(b);
    else {
      nodalB.resize(op.volume.size());
      for (std::size_t i=0;i<affine.size();++i)
        for (const auto& [leaf,weight]:affine[i])
          for (int d=0;d<3;++d) nodalB[3*i+d]+=weight*b[3*leaf+d];
    }
    std::array<N::Row,Fixture::markerCount> shape;
    for(std::size_t p=0;p<markers.size();++p) {
      auto& m=markers[p];
      if(m.ptr<0) continue;
      shape[p]=op.Shape(m.leaf,cells[m.leaf],m.x);
      m.b=op.Gather(shape[p],nodalB);
      m.b[0]+=.5;
    }
    const auto j0=Current(op,markers,shape,nullptr);
    auto rhs=V::Axpy(Multiply(e,op.volume),half,op.CurlTranspose(b));
    rhs=V::Axpy(std::move(rhs),-Fixture::fourPi*half,j0);
    const auto apply=[&](const Values& x) {
      // Eliminate B_mid = B^n - delta C P E_mid from Ampere's equation:
      // (D + delta^2 (C P)^T V_B (C P) + 4 pi delta K) e_mid = rhs.
      // D and V_B are the electric nodal and magnetic leaf volumes.
      // The opposite curl signs and volume-weighted transpose give
      // cancellation of electric and magnetic work in vacuum. The
      // loaded current contributes its separate marker work.
      auto y=V::Axpy(Multiply(x,op.volume),half*half,op.CurlTranspose(op.Curl(x)));
      if(!vacuum) y=V::Axpy(std::move(y),Fixture::fourPi*half,Current(op,markers,shape,&x));
      return y;
    };
    const auto solution=[&]() {
      if(!vacuum) return Fixture::Solve(apply,rhs,e,op.volume,60,settings.budget,1e-14);
      // S=D_E^(-1/2). Solve (S A S)y=S f with midpoint m=S y.
      // The Krylov residual is therefore the volume-weighted physical
      // residual, with no additional right preconditioning. Reconstruct
      // S(f-A m) from the recovered midpoint at each convergence check,
      // including the final check before the field update or push.
      const auto scaledApply=[&](const Values& y) {
        return Multiply(invRootVolume,apply(Multiply(invRootVolume,y)));
      };
      const auto residual=[&](const Values& y) {
        return Multiply(invRootVolume,C::Diff(rhs,apply(Multiply(invRootVolume,y))));
      };
      const auto scaledRhs=Multiply(invRootVolume,rhs);
      auto guess=Multiply(rootVolume,e);
      // The vacuum Schur matrix is positive definite. Its unique
      // solution for exactly zero forcing is zero, even if the supplied
      // previous electric field would otherwise give a nonzero guess.
      if(Fixture::Norm(scaledRhs)==0.) std::fill(guess.begin(),guess.end(),0.);
      auto result=Fixture::Solve(scaledApply,scaledRhs,guess,identity,60,settings.budget,
                                 driverTarget,residual);
      auto midpoint=Multiply(invRootVolume,result.midpoint);
      if(data && step==0) {
        // A nonzero probe exercises the scaled action even in the zero-RHS
        // control. Save the actual vectors used at each solver interface.
        Values probe(e.size());
        for(std::size_t i=0;i<probe.size();++i) probe[i]=(int(i%11)-5)/16.;
        const auto action=scaledApply(probe);
        FILE* audit=std::fopen("nodal-scaling.f64","wbx");
        Require(audit,"nodal: cannot open scaling receipt");
        for(const auto* values:{&action,&scaledRhs,static_cast<const Values*>(&guess),
                                static_cast<const Values*>(&result.midpoint)})
          V::Write(audit,values->data(),values->size());
        Require(!std::fclose(audit),"nodal: cannot close scaling receipt");
      }
      result.midpoint=std::move(midpoint);
      return result;
    }();
    const auto& mid=solution.midpoint;
    const auto current=V::Axpy(j0,1.,Current(op,markers,shape,&mid));
    auto nextB=V::Axpy(b,-dt,op.Curl(mid));
    auto nextE=V::Axpy(C::Diff(mid,e),1.,mid);
    for(std::size_t p=0;p<markers.size();++p)
      if(markers[p].ptr>=0) markers[p].e=op.Gather(shape[p],mid);
    Fixture::PushSampled(markers,settings.fault=="drop-wrap");
    const auto after=Fixture::ReadMarkers(leaves,vacuum);
    const double particleWork=Kinetic(after)-initialKinetic;
    const double exchange=dt*Dot(mid,current);
    const double fieldWork=energy(nextE,nextB)-energy(e,b);
    const auto residual=C::Diff(apply(mid),rhs);
    const double residualWork=2*Dot(mid,residual)/Fixture::fourPi;
    // The full Maxwell endpoint equation has twice the Schur residual
    // because the centered step advances through 2*delta. Keep this work
    // in the energy ledger so that algebraic error and energy exchange
    // can be checked independently.
    const double bound=2e-11*energyScale+std::abs(residualWork);
    Require(std::abs(particleWork-exchange)<=bound && std::abs(fieldWork+exchange)<=bound,
            "nodal: particle/field work mismatch");
    if(data) {
      const double scalars[]={double(step),solution.residual,double(solution.iterations),
                             particleWork,fieldWork,exchange,residualWork};
      V::Write(data,scalars,7);
      if(vacuum) {
        // Store both weighted norms and the physical unweighted norm.
        // The latter is diagnostic and has the units of the original
        // integrated Ampere equation. A row exists only after convergence.
        const double norms[]={Fixture::Norm(Multiply(invRootVolume,residual)),
                              Fixture::Norm(Multiply(invRootVolume,rhs)),
                              Fixture::Norm(residual),double(solution.restarts)};
        V::Write(data,norms,4);
      }
      for(const auto* a:{&mid,&current,static_cast<const Values*>(&nextE),static_cast<const Values*>(&nextB)})
        V::Write(data,a->data(),a->size());
    }
    Fixture::WriteMarkers(data,markers);
    Fixture::WriteMarkers(data,after);
    if(!PIC::ThisThread) std::printf("FO_AMR_NODAL_STEP step=%d residual=%.17g work=%.17g\n",
                                    step,solution.residual,particleWork+fieldWork);
    e=std::move(nextE);
    b=std::move(nextB);
  }
  if(data) Require(!std::fclose(data),"nodal: cannot close field receipt");
}
} // namespace LinkedNodalCrossing
