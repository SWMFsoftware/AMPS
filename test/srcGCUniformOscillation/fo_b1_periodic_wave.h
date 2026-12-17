#pragma once

// This fixture is included after the compact B1 adapters. It uses the
// ordinary periodic AMPS mesh and particle mover with a research-only
// enriched field stage on the physical torus.
namespace FullOrbitB1Pulse {
namespace PeriodicWave {

constexpr int period=4;
constexpr int mixedSide=8;
constexpr double coarseSpacing=2.;
constexpr int pushes=4;
constexpr double spacing=1.;
constexpr double timestep=1./8.;
constexpr double guide=1./8.;
constexpr double density=1./32.;
constexpr double carrier=1.e-6;
constexpr Vec harmonic{5./16.,-7./32.,11./64.};
inline double amplitude=0.;
inline bool oblique=false;
inline bool omitImage=false;

inline Vec Seed(const Vec& centred) {
  // On this uniform torus the leaf-average derivative symbol has
  // equal x and y components for (1,1,0), and only an x component for
  // (1,0,0). The selected nodal polarizations are perpendicular to
  // those symbols. The independent oracle also advances the three
  // uniform electric coefficients, which couple to plasma current.
  const double x=centred[0]+period*spacing/2.;
  const double y=centred[1]+period*spacing/2.;
  const double phase=2.*pi*(x+(oblique ? y : 0.))/(period*spacing);
  const double wave=std::cos(phase);
  const Vec polarization=oblique ? Vec{-1.,1.,.25} : Vec{0.,1.,.25};
  return {amplitude*(harmonic[0]+wave*polarization[0]),
          amplitude*(harmonic[1]+wave*polarization[1]),
          amplitude*(harmonic[2]+wave*polarization[2])};
}

inline Vec MixedSeed(const Vec& centred) {
  // Start with the oblique (2,1,1) transverse continuum carrier.
  // At a hanging trace its Q1 nodal samples need not have zero leaf
  // divergence. The enriched startup projects sqrt(nodal volume) * E,
  // minimizing the change in the lumped nodal volume norm.
  const double phase=2.*pi*(2.*centred[0]+centred[1]+centred[2]+2.*mixedSide)/mixedSide;
  const double e=amplitude*std::cos(phase)/3.;
  return {e,-e,-e};
}

inline void RefineMixedPatch() {
  // Each selected coarse block must split in every periodic copy.
  // The patch is one coarse block, [0,4)^3, with one image per upper
  // padded coordinate and all eight combinations. Refine before
  // distributing or allocating blocks. The runtime image pairing then
  // checks the complete child extents, rather than trusting a centre.
  for(unsigned image=0;image<8;++image) {
    if(omitImage && image==7) continue;
    Vec centre{};
    for(int d=0;d<3;++d) centre[d]=2.+(image>>d&1)*mixedSide;
    auto* leaf=PIC::Mesh::mesh->findTreeNode(centre.data());
    Check(leaf && leaf->xmax[0]-leaf->xmin[0]==coarseSpacing*blockCells[0] &&
          PIC::Mesh::mesh->splitTreeNode(leaf),"B1 torus cannot refine the periodic copy");
  }
  PIC::Mesh::mesh->CreateBottomBranchNodeList(PIC::Mesh::mesh->rootTree);
}

inline int Run(int argc,char** argv) {
  PIC::InitMPI();
  Check(argc==3,"usage: --fo-b1-periodic axial|oblique|mixed|mixed-omit-image -2|-1|1|2");
  const std::string mode=argv[1];
  const int index=std::stoi(argv[2]);
  const bool mixed=mode=="mixed" || mode=="mixed-omit-image";
  const int side=mixed ? mixedSide : period;
  const int leaves=mixed ? 120 : period*period*period;
  Check(periodicScreen && blockCells==Index{2,2,2} &&
        (mixed || mode=="axial" || mode=="oblique") && (std::abs(index)==1 || std::abs(index)==2),
        "B1 torus requires the periodic two-cell-block pilot deck");
  if(mixed) {
    Check(_AMR_MESH_TYPE_==_AMR_MESH_TYPE__NON_UNIFORM_,"B1 torus mixed requires the AMR pilot deck");
    omitImage=mode=="mixed-omit-image";
    BeforeScreenOwnership=RefineMixedPatch;
  }
  oblique=mode=="oblique";
  amplitude=index*carrier/2.;
  PB::RequestDataStorage(loadedIdOffset,sizeof(std::uint64_t),alignof(std::uint64_t));
  FullOrbitSparse::Initialize("rest",{period,period,period},mixed ? coarseSpacing : spacing,timestep,
      FullOrbitSparse::DiagnosticDomain::Periodic,
      +[](){b0=guide;axis={0.,0.,1.};flow={};electric={};SetFields();},
      1.,period/blockCells[0],FullOrbitSparse::PhysicalPartitionWeight);
  if(mixed) {
    int fineImages=0;
    for(int pair=0;pair<Periodic::BlockPairTableLength;++pair) {
      const auto* image=Periodic::BlockPairTable[pair].GhostBlock;
      fineImages+=image->xmax[0]-image->xmin[0]==2.;
    }
    Check(Periodic::BlockPairTableLength==105 && fineImages==56,
          "B1 torus mixed image census");
    if(!PIC::ThisThread)
      std::printf("P3_WK_TORUS_IMAGES physical_blocks=15 images=105 fine_images=56\n");
  }
  for(int a=0;a<2;++a) {
    const double mass=a==0 ? 1./16. : 1.;
    PIC::MolecularData::SetMass(mass/PIC::Units::Factors.Si2NoM,species[a]);
    Check(std::abs(FS::Units::ParticleChargeMass(species[a]).mGaussian/mass-1.)<=1.e-15,
          "B1 torus mass conversion");
  }
  FS::corrCoeff=0.;
  FS::setParticle_BC=nullptr;
  PIC::Mover::RequireECSIMFullOrbitMover();

  // Integrate every quadratic product of the local vector shapes and
  // scalar gradients with two Gauss points per coordinate. Identical
  // electron and ion positions and represented numbers give zero
  // initial deposited charge. Periodic images have no independent
  // material and receive their particle lists only from the mover.
  const double gauss[2]{.5-.5/std::sqrt(3.),.5+.5/std::sqrt(3.)};
  long long markers=0;
  ForOwnedCells([&](Block* block,int i,int j,int k,const Index&){
    const Index bin{i,j,k};
    const double width=(block->xmax[0]-block->xmin[0])/blockCells[0];
    Vec lower{};
    Index key{};
    for(int d=0;d<3;++d) {
      if(block->xmin[d]<0. || block->xmax[d]>side) return;
      lower[d]=block->xmin[d]+width*bin[d];
      key[d]=std::lround(lower[d]);
    }
    const auto leaf=std::uint64_t(key[0]+side*(key[1]+side*key[2]));
    for(int q=0;q<8;++q) {
      Vec x{},v{};
      for(int d=0;d<3;++d) x[d]=lower[d]+width*gauss[q>>d&1];
      for(int a=0;a<2;++a) {
        int spec=species[a];
        double weight=density*width*width*width/(8.*block->block->GetLocalParticleWeight(spec));
        const auto slot=PB::InitiateParticle(x.data(),v.data(),&weight,&spec,nullptr,
                                             _PIC_INIT_PARTICLE_MODE__ADD2LIST_,block);
        TagLoaded(slot,1+16*leaf+2*q+a);
        ++markers;
      }
    }
  });
  MPI_Allreduce(MPI_IN_PLACE,&markers,1,MPI_LONG_LONG,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  Check(markers==16*leaves,"B1 torus loading census");
  Boundary::EnablePeriodicLoadedField({Vec{},Vec{0.,0.,guide},Vec{},Boundary::Current::Laboratory,false},
                                       {period,"laboratory","none",loadedIdOffset,mixed ? MixedSeed : Seed});
  for(int push=1;push<=pushes;++push) {
    PIC::TimeStep();
    Check(Boundary::LastStep().step==static_cast<unsigned long long>(push) &&
          Boundary::LastStep().pushed==markers,"B1 torus lost physical markers");
  }
  if(!PIC::ThisThread)
    std::printf("P3_WK_TORUS mode=%s ranks=%d period=%d amplitude=%.17g markers=%lld\n",
                mode.c_str(),PIC::nTotalThreads,side,amplitude,markers);
  MPI_Finalize();
  return 0;
}

}
}
