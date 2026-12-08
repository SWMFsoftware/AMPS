#pragma once
#include "ecsim/gc_center_halo.h"
#include <iomanip>
#include <unordered_map>

// Prescribed first-deposit witness for Appendix A. Both species are full
// orbit. The data at launch are v^n, X^(n+1/2), and uniform B^n. We evaluate
// the deposited current at the prescribed E^n = -U cross B^n/c; SetFields
// initializes both E buffers to this value. The optional --first-solve control
// subsequently compares the RHS actually received by GMRES on the first
// production field step. The time-integrated reference trajectory and
// the scoring of the two modulation signs live in the independent evaluator.
// This is a first-deposit test in the computational (laboratory) frame.
// A moving rigid co-drift in the prescribed fields has constant velocity
// (E + U cross B/c = 0). The imposed signed density perturbation has zero
// spatial mean, but uniform E does not satisfy Gauss's law locally for it.
// A self-consistent long trajectory, the direct-centre charge continuity
// defect and energy closure each require their own fields and time levels.
namespace FullOrbitSparse {
using namespace ApplicationScreen;
namespace Current=FS::ComovingCurrent;
using Bulk=std::array<double,4>;
inline std::unordered_map<const char*,Bulk> prepared;
// The observer records physical owner rows only. Rank-local pointers associate
// the transient preparation record with the live corner; on disk each row is
// identified by its periodic integer coordinate, independent of partition.
void Observe(const char* corner,const double* u,double support) {
  Check(prepared.emplace(corner,Bulk{u[0],u[1],u[2],support}).second,
        "sparse-current: duplicate physical corner");
}

// The default four-rank Morton partition owns entire x-lines on this mesh.
// Give each of the four physical blocks in the lower z slab a dominant
// partition weight. The normal AMPS load balancer now assigns the two sides
// of the dry x plane to different ranks. This is only a decomposition cost,
// independent of particle weights, charge, mass, and the selected estimator.
double SparsePartitionWeight(Block* block) {
  const double x=(block->xmin[0]+block->xmax[0])/2;
  const double y=(block->xmin[1]+block->xmax[1])/2;
  const double z=(block->xmin[2]+block->xmax[2])/2;
  return x>0 && x<cells[0]*h && y>0 && y<cells[1]*h && z>0 && z<cells[2]*h/2 ? 128. : 1.;
}

// For a many-rank full-box pilot give both halves of the physical domain
// the same cost. Each physical leaf contributes implicit matrix rows plus
// particles. Periodic images reserve storage and communication, but do
// not own rows or sample particles. The 128:1 operational cost was checked
// by replaying the proposed G=32 partition without field allocations.
double PhysicalPartitionWeight(Block* block) {
  for (int d=0;d<3;++d)
    if (block->xmin[d]<0. || block->xmax[d]>cells[d]*h) return 1.;
  return 128.;
}

// Reverse the weighted z slab for a real load-balancing event on the
// same lattice. Only the computational load changes. Particle weights,
// centre keys, fields and the physical timestep retain their meanings.
double RepartitionWeight(Block* block) {
  const double z=(block->xmin[2]+block->xmax[2])/2;
  return z>cells[2]*h/2 && z<cells[2]*h ? PhysicalPartitionWeight(block) : 1.;
}

// Shared manufactured NORM mesh and particle units for the sparse-current
// and integrator/grad-div checks. Guard tests deliberately vary corrCoeff.
enum class DiagnosticDomain { Periodic, PinnedFace, PinnedFaceAndSphere };
void Initialize(const std::string& frame,Index mesh={32,32,16},double spacing=1,double timeStep=.25,
                DiagnosticDomain domain=DiagnosticDomain::Periodic,FS::fSetIC initialFields=SetFields,
                double initialWeight=1./16,int uniformPeriodicBlocks=0,
                double (*partitionWeight)(Block*)=SparsePartitionWeight) {
  ConfigureCurrentEstimator();
  PIC::Init_BeforeParser();
  cells=mesh; h=spacing; dt=timeStep; b0=0.125; axis={0,0,1};
  // NORM units give c=1. For B=B0 e_z and U=U e_x the force-free
  // transverse field has positive y component, E_y=U B0. At rest all
  // components of E and both cold species' velocities start at zero.
  flow={frame=="moving" ? 0.0625 : 0,0,0};
  electric={0,flow[0]*b0,0};
  double lo[3]{},hi[]={cells[0]*h,cells[1]*h,cells[2]*h};
  Check(periodicScreen==(domain==DiagnosticDomain::Periodic),"full-orbit fixture: compiled topology mismatch");
  if (domain==DiagnosticDomain::PinnedFaceAndSphere) RegisterScreenSphere();
  BuildScreenMesh(lo,hi,partitionWeight,uniformPeriodicBlocks);
  Check(PIC::nTotalSpecies==2,"sparse-current: expected exactly two charged species");
  for (int s=0;s<PIC::nTotalSpecies;++s) species[PIC::MolecularData::GetElectricCharge(s)<0 ? 0 : 1]=s;
  Check(species[0]>=0 && species[1]>=0,"sparse-current: invalid species pair");
  const auto& factors=PIC::Units::Factors;
  // Particle species setters take SI storage values. Read mass and charge
  // back through the solver's conversion so that q/m (which determines
  // the gyro-rotation), q (represented current) and m (bulk drift) are
  // all checked in the actual units used by deposition.
  for (int a=0;a<2;++a) {
    const double q=a==0 ? -1. : 1.,m=a==0 ? 1. : 25.;
    PIC::MolecularData::SetElectricCharge(q/factors.Si2NoQ,species[a]);
    PIC::MolecularData::SetMass(m/factors.Si2NoM,species[a]);
    const auto particle=FS::Units::ParticleChargeMass(species[a]);
    const double tol=4*std::numeric_limits<double>::epsilon(); // 8 unit roundoffs
    Check(std::abs(particle.qGaussian/q-1)<=tol && std::abs(particle.mGaussian/m-1)<=tol &&
          std::abs((particle.qGaussian/particle.mGaussian)/(q/m)-1)<=tol,
          "sparse-current: normalized species conversion mismatch");
  }
  PIC::Mover::Init();
  PIC::ParticleWeightTimeStep::LocalTimeStep=TimeStep;
  PIC::ParticleWeightTimeStep::initTimeStep();
  if (periodicScreen) Periodic::InitBlockPairTable();
  else {
    // The charge-differential observer uses the same field-through-body mesh
    // and pinned outer faces as the native bounded application screen.
    PIC::FieldSolver::Electromagnetic::DomainBC.SetAll(PIC::Mesh::BCTypeDirichlet);
    PIC::FieldSolver::Electromagnetic::DomainBC.RecomputeBCType();
  }
  // The setter takes the minimum over requests. Set the intended weight on
  // its first call so field initialization and subsequent deposits agree.
  for (int s:species) {
    PIC::ParticleWeightTimeStep::SetGlobalParticleWeight(s,initialWeight);
#if _SIMULATION_PARTICLE_WEIGHT_MODE_ == _SPECIES_DEPENDENT_LOCAL_PARTICLE_WEIGHT_
    // All species use the same physical step in these uniform fixtures.
    // In local-weight builds SetGlobalParticleWeight only updates the global
    // minimum. Initialize the actual owner/halo block values used by the
    // mover and deposition before computing any marker's weight correction
    // w_individual = requested represented population / w_block.
    PIC::ParticleWeightTimeStep::AdjustParticleWeight_ConstantWeightOverTimeStep(s,initialWeight/dt);
#endif
  }
  PIC::DomainBlockDecomposition::UpdateBlockTable();
  if (periodicScreen) PIC::BC::ExternalBoundary::UpdateData();
  FS::theta=0.5; FS::DoDivECorrection=false;
  FS::SetIC=initialFields;
  FS::Init_IC();
  Check(FS::dtTotal==dt && PIC::ParticleWeightTimeStep::GlobalTimeStep[0]==dt &&
        FS::LightSpeed==1,"full-orbit fixture: timestep or units mismatch");
}

// Shared by the prescribed-current probe and coupled two-push ledger. The
// transverse modulation is defined only on the full-support work control.
void LoadMarkers(const std::string& shape,int level,int waveAxis=0) {
  Check(waveAxis==0 || (waveAxis==1 && shape=="full"),"unsupported sparse-current modulation");
  // Cells 15 and 16 have zero weight, leaving precisely corner plane 16
  // empty in the taper. Remove the weighted mean of the sinusoid so that
  // periodic Gauss compatibility is not obscured by a net-charge source.
  std::array<double,32> taper{},wave{};
  double weightedWave=0,total=0;
  for (int i=0;i<32;++i) {
    int distance=std::min(std::abs(i-15),std::abs(i-16));
    taper[i]=shape=="taper" ? std::min(1.,distance/4.) : 1.;
    wave[i]=std::cos(2*pi*(i+0.5)/32);
    weightedWave+=taper[i]*wave[i]; total+=taper[i];
  }
  const double epsilon=level/128.;
  // For species s, w_s(i)=w0 T_i [1 + sign_s epsilon (f_i-fbar_T)]
  // with sign_e=-1, sign_i=+1 and fbar_T=sum_i(T_i f_i)/sum_i T_i.
  // Thus n_i+n_e is fixed across signs, while the local represented charge
  // reverses with epsilon. At epsilon=0 the physical charge current of
  // the equal-velocity streams cancels even on the occupied taper edges.
  int localCells=0;
  ForOwnedCells([&](Block* node,int i,int j,int k,const Index& cell) {
    for (int d=0;d<3;++d)
      Check((node->xmax[d]-node->xmin[d])/blockCells[d]==1.,
            "sparse-current: physical block cell width differs from fixture");
    const auto* center=node->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
    Check(center && center->Measure==1.,"sparse-current: measured cell volume differs from fixture");
    ++localCells;
    const int x=cell[0];
    // The isolated missing corner needs its eight incident cells empty.
    // The wider hole has an entire plane outside the five-pass filter's
    // seven-cell reach; F(chi)=0 there exercises the laboratory fallback.
    if (!taper[x] || (shape=="wide" && x>=15 && x<=30) ||
        (shape=="node" && (x==15 || x==16) && (cell[1]==15 || cell[1]==16) &&
         (cell[2]==7 || cell[2]==8))) return;
    double position[]={x+0.5,cell[1]+0.5,cell[2]+0.5};
    auto v=flow;
    // Velocity shear keeps the two species co-located and neutral. Across
    // each periodic interface the smooth bulk velocity differs from the raw
    // marker velocity. Species-dependent gyro-rotation makes the peculiar
    // current nonzero, so a bypass of the corrected source is measurable.
    if (shape=="shear" && x>=16) v[0]*=0.5;
    for (int a=0;a<2;++a) {
      double correction=taper[x]*(1+(a==0 ? -epsilon : epsilon)*(wave[cell[waveAxis]]-weightedWave/total));
      PB::InitiateParticle(position,v.data(),&correction,&species[a],nullptr,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,node);
    }
  });
  int physicalCells=0;
  MPI_Allreduce(&localCells,&physicalCells,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  Check(physicalCells==CellCount(),"sparse-current: wrong number of physical cells");
  if (!PIC::ThisThread) std::printf("FO_SPARSE_MESH_V1 %d 1 1 1 1 %ld\n",physicalCells,
      long(PIC::Mesh::mesh->nMeshModificationCounter));

}

void WriteRepartitionState(int phase,const std::vector<double>& rhs) {
  std::ofstream out("repartition-"+std::to_string(phase)+"-rank-"+
                    std::to_string(PIC::ThisThread)+".tsv");
  Check(out.good(),"sparse-current: cannot open repartition receipt");
  // Keep staggered field source and marker records keyed to the
  // physical lattice, not by pointer or position in rank-local lists.
  out<<std::setprecision(17)
     <<"H "<<PIC::ThisThread<<' '<<PIC::Mesh::mesh->nMeshModificationCounter
     <<' '<<Current::HaloBuildCount()<<' '<<FS::dtTotal<<'\n';
  ForOwnedCells([&](Block* node,int i,int j,int k,const Index& x) {
    if (i==0 && j==0 && k==0) out<<"B "<<x[0]<<' '<<x[1]<<' '<<x[2]<<'\n';
    const auto& bulk=prepared.at(reinterpret_cast<const char*>(Corner(node,i,j,k)));
    out<<"C "<<x[0]<<' '<<x[1]<<' '<<x[2];
    for (double value:bulk) out<<' '<<value;
    for (int d=0;d<3;++d) out<<' '<<rhs.at(3*CellID(x)+d);
    out<<'\n';
    // The mover stores positions on this fixture's half-cell grid.
    // Before any push there is at most one marker of each species
    // at that position. Species plus physical cell is its unique key.
    for (long p=node->block->FirstCellParticleTable[i+blockCells[0]*(j+blockCells[1]*k)];
         p!=-1;p=PB::GetNext(p)) {
      double position[3],velocity[3];
      auto* data=PB::GetParticleDataPointer(p);
      const int spec=PB::GetI(data);
      PB::GetX(position,p);
      PB::GetV(velocity,p);
      out<<"P "<<x[0]<<' '<<x[1]<<' '<<x[2]<<' '<<spec<<' '
         <<PB::GetIndividualStatWeightCorrection(data)<<' '
         <<node->block->GetLocalParticleWeight(spec);
      for (double value:position) out<<' '<<value;
      for (double value:velocity) out<<' '<<value;
      out<<'\n';
    }
  });
  out.close();
  Check(out.good(),"sparse-current: could not write repartition receipt");
}

int Run(int argc,char** argv) {
  PIC::InitMPI();
  const bool firstSolve=argc>=6 && std::string(argv[5])=="--first-solve";
  const bool localMeshChange=argc==7 && std::string(argv[6])=="--rank-local-mesh-change";
  const bool staleHalo=argc==7 && std::string(argv[6])=="--stale-halo-after-repartition";
  const bool repartition=staleHalo || (argc==7 && std::string(argv[6])=="--repartition");
  Check(argc==5 || (firstSolve && (argc==6 || localMeshChange || repartition)),
        "usage: amps --fo-charge-advection full|taper|wide|node|shear moving|rest -2|-1|0|1|2 [--first-solve [--rank-local-mesh-change|--repartition|--stale-halo-after-repartition]]");
  const std::string shape=argv[2],frame=argv[3],level=argv[4];
  Check(shape=="full" || shape=="taper" || shape=="wide" || shape=="node" || shape=="shear","sparse-current: unknown shape");
  Check(frame=="moving" || frame=="rest","sparse-current: unknown frame");
  Check(level=="-2" || level=="-1" || level=="0" || level=="1" || level=="2","sparse-current: unknown amplitude");
  Check((shape=="full" || shape=="taper") || level=="0","sparse-current: hole controls require zero charge modulation");
  Check(periodicScreen && blockCells==Index{16,16,8} &&
      (_PIC_ECSIM_MODE_==_PIC_ECSIM_MODE_NEW_ || _PIC_ECSIM_MODE_==_PIC_ECSIM_MODE_LEGACY_) &&
      _SIMULATION_TIME_STEP_MODE_==_SINGLE_GLOBAL_TIME_STEP_ &&
      _PIC_FIELD_SOLVER_B_MODE_==_PIC_FIELD_SOLVER_B_CENTER_BASED_ && _PIC_COUPLER_MODE_==_PIC_COUPLER_MODE__OFF_ &&
      _PIC_PARTICLE_MOVER__RELATIVITY_MODE_==_PIC_MODE_OFF_,"sparse-current: incompatible build");
  Initialize(frame);
  Check(FS::corrCoeff==0,"sparse-current: expected zero grad-div blend");
  if (repartition)
    Check(PIC::nTotalThreads==4 && Current::Selection()==Current::Mode::SupportNormalized &&
          shape=="taper" && frame=="moving" && level=="1","sparse-current: invalid repartition control");

  LoadMarkers(shape,std::stoi(level));

  // The normal first field step deposits the full consistent matrix before
  // preparing the explicit current. BuildMatrix also initializes the native
  // mass-column indexing. Use the same routines and the same explicit RHS
  // accessor as the field solver. All trial E columns are spatially uniform.
  FS::UpdateJMassMatrix();
  FS::BuildMatrix();
  Current::Prepare(Observe);
  // AMPS solves A x = b for x=E_conv (E_theta-E_n), with E_conv=1 here.
  // Jhat is the explicit rotated current at v^n, X^(n+1/2); M is the
  // consistent corner-to-corner response to the implicit electric field.
  // Uniform E_n and B_n have zero curl and curl-curl in this periodic box;
  // hence b_g = -4*pi*dt*theta [Jhat_prepared + M E_n]_g.  Inverting
  // this scalar factor recovers the assembled current at the prescribed
  // E_n. A diagnostic that calls Current::Explicit directly could miss
  // an erroneous laboratory-only RHS dispatch on either stencil path.
  auto assembleRhs=[]() {
    if (_PIC_ECSIM_MODE_==_PIC_ECSIM_MODE_NEW_) FS::Solver->UpdateRhs(FS::UpdateRhs);
    else FS::Solver->UpdateRhs(FS::UpdateRhs_Legacy_Wrapper);
  };
  assembleRhs();
  const double beta=4*Pi*FS::dtTotal*FS::theta;
  std::vector<double> rhs(3*CellCount(),std::numeric_limits<double>::quiet_NaN());
  auto captureRhs=[&]() {
    std::fill(rhs.begin(),rhs.end(),std::numeric_limits<double>::quiet_NaN());
    for (int n=0;n<FS::Solver->MatrixRowTableLength;++n) {
      const auto* row=FS::Solver->MatrixRowTable[n];
      const int key=3*CellID(RowIndex(row))+row->iVar;
      Check(std::isnan(rhs.at(key)) && std::isfinite(row->Rhs),"sparse-current: invalid Maxwell row");
      rhs[key]=row->Rhs;
    }
  };
  captureRhs();
  if (repartition) {
    WriteRepartitionState(0,rhs);
    // In the negative arm retain the original plan only long enough to
    // ask its generation guard about the new mesh. The guard must stop
    // before exposing any retired block address or entering exchange.
    std::unique_ptr<FS::CenterMagnetizationHalo> oldHalo;
    if (staleHalo) oldHalo=std::make_unique<FS::CenterMagnetizationHalo>();
    PIC::Mesh::mesh->SetParallelLoadMeasure(RepartitionWeight);
    PIC::Mesh::mesh->CreateNewParallelDistributionLists(_PIC_DYNAMIC_BALANCE_SEND_RECV_MESH_NODE_EXCHANGE_TAG_);
    PIC::DomainBlockDecomposition::UpdateBlockTable();
    if (oldHalo) {
      std::printf("FO_P4_STALE_AFTER_REPARTITION rank=%d\n",PIC::ThisThread);
      std::fflush(stdout);
      oldHalo->PhysicalBlocks();
      Check(false,"sparse-current: stale halo accepted a new generation");
    }
    // Re-publish the periodic fields after physical ownership has moved.
    // Rebuild the current from the migrated particle lists, without
    // advancing them, and observe only new owner pointers.
    PIC::BC::ExternalBoundary::UpdateData();
    FS::UpdateJMassMatrix();
    FS::BuildMatrix();
    prepared.clear();
    Current::Prepare(Observe);
    Check(Current::HaloBuildCount()==2,"sparse-current: expected one new halo after repartition");
    assembleRhs();
    captureRhs();
    WriteRepartitionState(1,rhs);
  }
  if (localMeshChange) {
    // Invalidate only rank zero's local cache key with the fixed geometry,
    // particles and old fields intact. The four ranks must all build the
    // new owner/replica schedules. A rank-local branch in Prepare mismatches
    // collectives; the external scorer imposes a wall-clock timeout. A no-op
    // rebuild could retain identical values, so verify the constructor count
    // as well as every component of the reassembled Maxwell RHS.
    Check(PIC::nTotalThreads==4 && Current::Selection()==Current::Mode::Advective &&
          shape=="shear" && frame=="moving" && level=="0","sparse-current: invalid halo rebuild control");
    const auto initial=Current::HaloBuildCount();
    if (!PIC::ThisThread) ++PIC::Mesh::mesh->nMeshModificationCounter;
    // A new halo requires an up-to-date local owner table. Refresh the
    // unchanged block lists through AMPS's normal service before rebuilding
    // the halo. The service also rebuilds registered field matrices, so mark
    // every table stale to ensure that all ranks enter those collectives.
    // Only rank zero's mesh generation (the actual halo cache key) changed.
    PIC::DomainBlockDecomposition::LastMeshModificationID=PIC::Mesh::mesh->nMeshModificationCounter-1;
    PIC::DomainBlockDecomposition::UpdateBlockTable();
    Check(PIC::DomainBlockDecomposition::LastMeshModificationID==PIC::Mesh::mesh->nMeshModificationCounter,
          "sparse-current: block ownership table did not match the local generation");
    if (!PIC::ThisThread) {
      // The external timeout covers the collective cache operation. Building
      // the physical mesh and running GMRES have separate wall-clock costs.
      std::printf("FO_SPARSE_HALO_BEGIN_V1\n");
      std::fflush(stdout);
    }
    Current::Prepare();
    Check(initial==1 && Current::HaloBuildCount()==initial+1,"sparse-current: a peer skipped the halo rebuild");
    assembleRhs();
    for (int n=0;n<FS::Solver->MatrixRowTableLength;++n) {
      const auto* row=FS::Solver->MatrixRowTable[n];
      Check(row->Rhs==rhs.at(3*CellID(RowIndex(row))+row->iVar),"sparse-current: halo rebuild changed the source");
    }
    if (!PIC::ThisThread) {
      std::printf("FO_SPARSE_HALO_V1 4 1 2 identical-rhs\n");
      std::fflush(stdout);
    }
  }
  std::ofstream file("charge-rank-"+std::to_string(PIC::ThisThread)+".tsv");
  // Store all vector components in solver units at every physical corner:
  // low signed x-current near the taper can otherwise hide a transverse
  // leak. The independent scorer checks ownership before taking moments.
  Check(file.good(),"sparse-current: cannot open output");
  file<<std::setprecision(17);
  file<<"# x y z ux uy uz support jx jy jz\n";
  ForOwnedCells([&](Block* node,int i,int j,int k,const Index& x) {
    const auto* e=Corner(node,i,j,k);
    const auto* base=reinterpret_cast<const char*>(e);
    file<<x[0]<<' '<<x[1]<<' '<<x[2];
    if (Current::Enabled()) for (double v:prepared.at(base)) file<<' '<<v;
    else file<<" nan nan nan nan"; // no velocity estimator on the laboratory arm
    for (int d=0;d<3;++d) {
      Check(e[FS::CurrentEOffset/sizeof(double)+d]==electric[d] &&
            e[FS::OffsetE_HalfTimeStep/sizeof(double)+d]==electric[d],"sparse-current: wrong trial field");
      const double assembled=rhs.at(3*CellID(x)+d);
      Check(std::isfinite(assembled),"sparse-current: no Maxwell RHS for this owned corner");
      file<<' '<<-assembled/beta;
    }
    file<<'\n';
  });
  file.close();
  Check(file.good(),"sparse-current: output write failed");
  if (!PIC::ThisThread) {
    std::printf("FO_SPARSE_RHS_V1 %s from-matrix-rows\n",_PIC_ECSIM_MODE_==_PIC_ECSIM_MODE_NEW_ ? "NEW" : "LEGACY");
    std::printf("FO_SPARSE_V1 %s %s %s %s %d %.17g %.17g %.17g %.17g %.17g\n",
      Current::Name(Current::Selection()),shape.c_str(),frame.c_str(),level.c_str(),PIC::nTotalThreads,FS::dtTotal,
      FS::Units::ParticleChargeMass(species[0]).qGaussian,FS::Units::ParticleChargeMass(species[0]).mGaussian,
      FS::Units::ParticleChargeMass(species[1]).qGaussian,FS::Units::ParticleChargeMass(species[1]).mGaussian);
  }
  if (firstSolve) {
    // TimeStep re-enters the production preparation and assembly. After
    // the solve, compare b by physical row key to catch a silent change of
    // explicit source, sign, mass-column contribution or assembly path.
    // The self-consistent returned E_theta can differ from the prescribed
    // old E. This check concerns the increment RHS consumed by the solver.
    FS::TimeStep();
    auto* system=FS::Solver;
    Check(FS::LinearSolverReport.nSolves==1 && system->SubdomainPartialRHS,
          "sparse-current: first field solve did not return a stored right-hand side");
    for (int n=0;n<system->MatrixRowTableLength;++n) {
      const auto* row=system->MatrixRowTable[n];
      const double prior=rhs.at(3*CellID(RowIndex(row))+row->iVar);
      Check(system->SubdomainPartialRHS[n]==prior,"sparse-current: actual solve used a different prescribed RHS");
    }
    if (!PIC::ThisThread) std::printf("FO_SPARSE_SOLVE_V1 %s matched\n",_PIC_ECSIM_MODE_==_PIC_ECSIM_MODE_NEW_ ? "NEW" : "LEGACY");
  }
  MPI_Finalize();
  return 0;
}
}
