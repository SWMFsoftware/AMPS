// Included once inside BoundedCompositeNodal::Advance. This small adapter
// is deliberately separate from the independently testable numerical
// reference in population_response.h. It reads the live owner lists, the
// current linearization and the mover samples after the OpenMP join.
// No sample or particle data escape by pointer.
  Audit::ClockCheck responseClock;
  Values responseOldB;
  Audit::CommittedClock committedResponseClock;
  Values preparationPerturbation;
  struct ResponseProbes {
    std::array<Values,Audit::probeCount> electric,curl;
    std::array<std::vector<Audit::Real>,Audit::probeCount> curlGross;
  };
  std::optional<ResponseProbes> responseProbes;

  void SaveResponseInputs(const Values& nodalB) {
    const auto step=report.step+1;
    const bool detailed=Audit::Active(step);
    const bool committed=AMRPolicies::WindExperimentEnabled();
    if(!detailed && !committed) return;
    try {
      if(detailed) responseClock.Prepare(Audit::ObservationStep(step));
      if(committed) committedResponseClock.Prepare(step,AMRPolicies::PopulationGeneration());
      // The ordinary projected array is scratch. The interface table is
      // retained by magneticGather until the next preparation. Deep-copy
      // only this rank's already available B array, including the guide.
      // An owned calculation has valid entries only on touched masters.
      responseOldB=nodalB;
    } catch(const std::exception& ex) {Check(false,ex.what());}
  }

  void RequireCommittedResponseForSolve() {
    if(!AMRPolicies::WindExperimentEnabled()) return;
    try {
      committedResponseClock.Solve(report.step+1,AMRPolicies::PopulationGeneration());
    } catch(const std::exception& ex) {Check(false,ex.what());}
  }

  void AuditResponse(const Values& current, bool preparation=false) {
    const auto physical=report.step+1;
    if(!preparation && !Audit::Active(physical)) return;
    // The committed experiment retains the physical push number. Only
    // the detailed offline tape uses an origin at the first saved state.
    const auto step=preparation ? physical : Audit::ObservationStep(physical);
    try {
      if(!preparation) responseClock.Solve(step);
      // J0 is the field-independent deposit. At preparation compare it
      // with a zero electric perturbation, retaining the prescribed lift.
      // The detailed observer continues to compare J0 + K E_mid at solve.
      if(preparation) preparationPerturbation.resize(e.size(),0.);
      const auto& perturbation=preparation ? preparationPerturbation : mid;
      // All probes and the vacuum curl of each probe are fixed by the
      // guarded topology. Cache them locally without exchanging fields.
      if(!responseProbes) {
        auto& probes=responseProbes.emplace();
        probes.electric=Audit::Probes(mesh.nodes,free,wallTick);
        if(rows) for(unsigned l=0;l<Audit::probeCount;++l) {
          const auto& probe=probes.electric[l];
          probes.curl[l]=mesh.CurlTranspose(mesh.Curl(probe));
          probes.curlGross[l]=Audit::CurlGross(mesh,leaves.size(),probe);
        }
      }
      const auto& tests=responseProbes->electric;
      const auto& nodes=mesh.nodes;
      const Values* flow=comoving ? &comoving->velocity : nullptr;
      const std::size_t species=nTotalSpecies;
      const Audit::Triple lift{settings.electric[0],settings.electric[1],settings.electric[2]};
      const int rank=PIC::ThisThread;
      Audit::Error sampleError,sourceCheck,driftCheck;
      std::array<Audit::Error,Audit::probeCount> plasma{},assembled{};
      std::size_t markers=0,overrides=0;
      std::vector<Audit::Corners> chargeBySpecies(species);
      std::vector<Audit::Real> speciesCharge(species);
      const auto n=e.size();
      Values expected(n,0.),gross(n,0.);
      const bool verifyDrift=preparation && comoving;
      Values momentExpected,momentGross;
      if(verifyDrift) {
        momentExpected.resize(4*nodes.size());
        momentGross.resize(4*nodes.size());
      }
      std::array<Values,Audit::probeCount> kMaster{},kGross{};
      if(rows) for(unsigned l=0;l<Audit::probeCount;++l) {
        kMaster[l].resize(n);
        kGross[l].resize(n);
      }

      std::ofstream currents,vertices,trace,masters,receipt;
      if(!preparation) Audit::Open(currents,"current",rank,step,
                  "step\tleaf\tspecies\tcorner\tjx\tjy\tjz\tgx\tgy\tgz");
      if(!preparation) Audit::Open(vertices,"vertices",rank,step,
                  "step\tleaf\tcorner\toverride\tbx\tby\tbz\tux\tuy\tuz\temx\temy\temz\tdex\tdey\tdez");
      std::vector<char> touched;
      if(!preparation && step==1) {
        Audit::Open(trace,"trace",rank,step,"leaf\ti\tj\tk\twidth\tcorner\tmaster\tfactor");
        Audit::Open(masters,"nodes",rank,step,"master\ti\tj\tk");
        touched.resize(nodes.size());
      }

      for(const auto& cell:owned) {
        const auto id=cell.leaf;
        const auto& leaf=leaves[id];
        const auto& p=mesh.CornerTrace(id);
        Audit::Chart chart{};
        for(unsigned c=0;c<8;++c) {
          const auto* local=magneticGather.InterfaceField(id,c);
          overrides+=(local!=nullptr);
          auto& vertex=chart[c];
          vertex=Audit::Project(p[c],responseOldB,flow,perturbation,tests,local);
          if(!preparation) {
            vertices<<step<<'\t'<<id<<'\t'<<c<<'\t'<<(local!=nullptr);
            for(const auto& field:{vertex.b,vertex.drift,vertex.motional,vertex.mid})
              Audit::Write(vertices,field);
            vertices<<'\n';
          }
          if(!preparation && step==1) for(const auto& [node,factor]:p[c]) {
            trace<<id;
            for(auto x:leaf.lower) trace<<'\t'<<x;
            trace<<'\t'<<leaf.width<<'\t'<<c<<'\t'<<node<<'\t'<<factor<<'\n';
            if(!touched[node]) {
              touched[node]=1;
              masters<<node;
              for(auto x:nodes[node]) masters<<'\t'<<x;
              masters<<'\n';
            }
          }
        }
        std::fill(chargeBySpecies.begin(),chargeBySpecies.end(),Audit::Corners{});
        Audit::Actions actions{};
        std::array<std::array<Audit::Real,4>,8> moments{},grossMoments{};
        // Reread the final owner record, not a cached moment or a saved
        // launch weight. A reused slot must refer to this sample, at its
        // true post-exchange position, in the current generation.
        for(long slot=cell.block->block->FirstCellParticleTable[cell.bin];slot!=-1;slot=PB::GetNext(slot)) {
          const auto& sample=samples.at(sampleById.at(slot));
          const int s=PB::GetI(slot);
          Vec x{},velocity{};
          PB::GetX(x.data(),slot);
          PB::GetV(velocity.data(),slot);
          Audit::Require(sample.position==x && s>=0 && std::size_t(s)<species,
                         "population response: stale particle position or species");
          const auto units=Units::ParticleChargeMass(s);
          const double base=cell.block->block->GetLocalParticleWeight(s);
          const double correction=PB::GetIndividualStatWeightCorrection(slot);
          const Audit::Real qw=Audit::Real(units.qGaussian)*base*correction;
          const Audit::Real a=Audit::Real(half)*units.qGaussian/units.mGaussian;
          Audit::Triple xi{},v{};
          for(unsigned d=0;d<3;++d) {
            xi[d]=((Audit::Real(x[d])-origin[d])/tick-leaf.lower[d])/leaf.width;
            v[d]=velocity[d];
          }
          const auto shape=Audit::Weights(xi);
          const auto check=Audit::Accumulate(chart,shape,v,lift,qw,a,
                                             chargeBySpecies[s],actions);
          if(verifyDrift) for(unsigned c=0;c<8;++c) {
            // Use the direct post-commit CIC shape, before projecting to
            // masters. The mass and momentum in the production drift can
            // be stale even if the affine source and mover share that drift.
            const Audit::Real mass=Audit::Real(units.mGaussian)*base*correction*shape[c];
            const std::array<Audit::Real,4> contribution{mass,mass*v[0],mass*v[1],mass*v[2]};
            for(unsigned d=0;d<4;++d) {
              moments[c][d]+=contribution[d];
              grossMoments[c][d]+=std::abs(contribution[d]);
            }
          }
          sampleError.Vector(sample.b,check.b,check.bGross);
          if(!preparation) sampleError.Vector(sample.midpointE,check.electric,check.electricGross);
          sampleError.Vector(sample.drift,check.drift,check.driftGross);
          sampleError.Vector(sample.motional,check.motional,check.motionalGross);
          speciesCharge[s]+=qw;
          ++markers;
        }
        if(verifyDrift) for(unsigned c=0;c<8;++c)
          for(const auto& [node,w]:p[c]) for(unsigned d=0;d<4;++d) {
            momentExpected[4*node+d]+=double(w*moments[c][d]);
            momentGross[4*node+d]+=double(std::abs(w)*grossMoments[c][d]);
          }

        // First compare the plasma part before folding corners. This gate
        // cannot be masked by a large vacuum mass in the native operator.
        // For native, separately check the actual *assembled* operator on
        // the same three free-space vectors below.
        for(unsigned l=0;l<Audit::probeCount;++l) {
          const auto actual=CellResponse(cell,tests[l]);
          for(unsigned c=0;c<8;++c) {
            const auto& ref=actions[c];
            plasma[l].Vector(actual[c],ref.value[l],ref.gross[l]);
            if(rows) for(const auto& [node,w]:p[c]) for(int d=0;d<3;++d) {
              kMaster[l][3*node+d]+=double(w*ref.value[l][d]);
              kGross[l][3*node+d]+=double(w*ref.gross[l]);
            }
          }
        }
        for(std::size_t s=0;s<species;++s) for(unsigned c=0;c<8;++c) {
          const auto& moment=chargeBySpecies[s][c];
          if(!preparation) {
            currents<<step<<'\t'<<id<<'\t'<<s<<'\t'<<c;
            Audit::Write(currents,moment.lab);
            Audit::Write(currents,moment.gap);
            currents<<'\n';
          }
          // Apply the hanging-node transpose to the integrated source.
          // The charge observer reads the separate, unconstrained lab
          // moments and subtracts no drift from physical transport.
          for(const auto& [node,w]:p[c]) for(int d=0;d<3;++d) {
            expected[3*node+d]+=double(w*(moment.lab[d]-moment.gap[d]));
            gross[3*node+d]+=double(w*moment.gross);
          }
        }
      }
      Audit::Require(markers==samples.size() && markers==sampleById.size(),
                     "population response: incomplete sample coverage");
      if(!preparation && step==1) {
        Audit::Close(trace);
        Audit::Close(masters);
      }
      if(!preparation) {
        Audit::Close(vertices);
        Audit::Close(currents);
      }

      // Match the solver ownership convention. The owner field layout
      // sends partials only to the designated row owners. It never gathers
      // the complete particle or field state to score the response.
      auto fold=[&](Values& v,int width=3) {
        if(ownedDrift) ownedLayout->fold.Apply(v.data(),width,ownedLayout->comm);
        else if(orderedSum) orderedSum->Sum(v.data(),width);
        else Sum(v);
      };
      fold(expected);
      fold(gross);
      for(std::size_t j=0;j<n;++j)
        if(!ownedDrift || ownedLayout->masterOwner[j/3]==rank)
          sourceCheck.Compare(current[j],expected[j],gross[j]);
      if(verifyDrift) {
        fold(momentExpected,4);
        fold(momentGross,4);
        for(std::size_t node=0;node<nodes.size();++node)
          if(!ownedDrift || ownedLayout->masterOwner[node]==rank)
            for(unsigned d=0;d<4;++d)
              driftCheck.Compare(comoving->moment[node][d],momentExpected[4*node+d],momentGross[4*node+d]);
      }

      // For native rows the measured action is D^-1/2 A D^-1/2, on
      // D^1/2 u. Recompute the vacuum part from L and L^T V_B here.
      // Test only the free owned rows, including the characteristic
      // impedance gamma. A preparation probe evaluates the stored rows
      // before GMRES and leaves the solver action counter unchanged.
      // The detailed observer occurs after solveActions was saved.
      if(rows) for(unsigned l=0;l<Audit::probeCount;++l) {
        fold(kMaster[l]);
        fold(kGross[l]);
        const auto& probe=tests[l];
        const auto& curl=responseProbes->curl[l];
        const auto& curlGross=responseProbes->curlGross[l];
        const auto actual=rows->Multiply(rows->Restrict(probe,1),!preparation);
        for(std::size_t j=0;j<actual.size();++j) {
          const auto node=std::size_t(rows->OwnedRows()[j/3]);
          const auto i=3*node+j%3;
          const Audit::Real mass=mesh.volume[i]*probe[i];
          const Audit::Real magnetic=half*half*curl[i];
          const Audit::Real wall=radiation ? half*radiation->Diagonal()[i]*probe[i] : 0.;
          const auto full=mass+magnetic+wall+fourPi*half*kMaster[l][i];
          const auto scale=std::abs(mass)+half*half*curlGross[i]+std::abs(wall)+fourPi*half*kGross[l][i];
          assembled[l].Compare(Audit::Real(actual[j])*rows->SqrtVolume()[node],full,scale);
        }
      }
      // Flush the measured errors before rejecting a step. No acceptance
      // decision changes the field or reaches a subsequent particle push
      // with an incomplete receipt. Nonparticipating ranks still write.
      if(preparation) {
        Audit::Open(receipt,"next_response",rank,step,
          "step\tgeneration\trank\tsolver\tmarkers\tgather\tsource\tconstant\taffine\talternating"
          "\tcsr_constant\tcsr_affine\tcsr_alternating\tdrift_moments");
        receipt<<step<<'\t'<<committedResponseClock.generation<<'\t'<<rank<<'\t'<<(rows ? "native" : "nodal")
               <<'\t'<<markers;
      } else {
        Audit::Open(receipt,"response",rank,step,
          "step\tstate\trank\tsolver\tdt\tleaves\tmarkers\toverrides\tgather\tsource\tconstant\taffine\talternating"
          "\tcsr_constant\tcsr_affine\tcsr_alternating\tresidual\tfield_work\tsource_work\tEx_lift\tEy_lift\tEz_lift\tq_by_species");
        receipt<<step<<'\t'<<step-1<<'\t'<<rank<<'\t'<<(rows ? "native" : "nodal")
               <<'\t'<<dt<<'\t'<<owned.size()<<'\t'<<markers<<'\t'<<overrides;
      }
      receipt<<'\t'<<sampleError.worst<<'\t'<<sourceCheck.worst;
      bool pass=sampleError.Pass() && sourceCheck.Pass() && driftCheck.Pass();
      for(const auto& check:plasma) {receipt<<'\t'<<check.worst; pass=pass && check.Pass();}
      for(const auto& check:assembled) {
        if(rows) receipt<<'\t'<<check.worst;
        else receipt<<"\tNA";
        pass=pass && check.Pass();
      }
      if(preparation) receipt<<'\t'<<driftCheck.worst;
      if(!preparation) {
        receipt<<'\t'<<relative<<'\t'<<fieldDefect<<'\t'<<sourceError;
        Audit::Write(receipt,lift);
        for(std::size_t s=0;s<species;++s) receipt<<(s ? ',' : '\t')<<speciesCharge[s];
      }
      receipt<<'\n';
      Audit::Close(receipt);
      int bad=pass ? 0 : 1;
      MPI_Allreduce(MPI_IN_PLACE,&bad,1,MPI_INT,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
      Check(!bad,"ECSIM_POPULATION_RESPONSE_MISMATCH");
    } catch(const std::exception& ex) {Check(false,ex.what());}
  }
