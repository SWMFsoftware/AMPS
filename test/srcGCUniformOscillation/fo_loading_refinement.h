#pragma once

// Cold continuum loading for the full-orbit refinement card. The physical
// Fourier wavelength, density knots, initial velocities, observation planes
// and two time intervals are independent of h and dt. Only this test driver
// uses the small transverse period; the AMPS solve and mover remain 3-D.
#include "fo_edge_attribution.h"
#include <sys/resource.h>

namespace FullOrbitRefinement {
using namespace ApplicationScreen;
namespace Ledger=FullOrbitLedger;
namespace Current=FS::ComovingCurrent;

// A byte-sized cache index would silently map cell 511 to cell 255.
// Probe the actual trilinear row at the midpoint of eight *interior*
// centres, including the last axial cell. On these dyadic meshes the
// independent tensor-product weights are exactly (1/2)^3 and every
// neighbour belongs to the same block. Repeat the query to exercise the
// cached row as well as the first construction. This reads only topology.
void CheckLongBlockInterpolation() {
  if (blockCells[0]<256) return;
  int checked=0;
  ForOwnedCells([&](Block* node,int i,int j,int k,const Index&) {
    if (checked || i || j || k) return;
    Vec x{node->xmin[0]+(blockCells[0]-1)*h,node->xmin[1]+h,node->xmin[2]+h};
    for (int replay=0;replay<2;++replay) {
      PIC::InterpolationRoutines::cRowStencil row;
      PIC::InterpolationRoutines::CellCentered::Linear::InitStencil(x.data(),node,row);
      unsigned covered=0;
      Check(row.Length==8,"refinement: expected eight interior interpolation cells");
      for(int n=0;n<row.Length;++n) {
        const auto& e=row.Element[n];
        const int a=e.i-(blockCells[0]-2);
        Check(e.node==node && a>=0 && a<=1 && e.j>=0 && e.j<=1 && e.k>=0 && e.k<=1
              && e.Weight==.125,"refinement: cached interpolation index or weight changed");
        covered|=1u<<(a+2*e.j+4*e.k);
      }
      Check(covered==255,"refinement: missing canonical interpolation cell");
    }
    ++checked;
  });
  MPI_Allreduce(MPI_IN_PLACE,&checked,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  Check(checked>0,"refinement: long-block interpolation check did not run");
  if (!PIC::ThisThread) std::printf("FO_REFINE_CACHE_V1 %d %d\n",blockCells[0]-1,checked);
}

int Load(bool taper,int sign,int quadrature,bool balancedPartition) {
  std::array<double,32> t{},wave{};
  double weight=0,average=0;
  for (int i=0;i<32;++i) {
    t[i]=taper ? std::min(1.,std::min(std::abs(i-15),std::abs(i-16))/4.) : 1.;
    wave[i]=std::cos(2*pi*(i+.5)/32);
    weight+=t[i]; average+=wave[i]*t[i];
  }
  average/=weight;
  // One transverse marker represents area h². Each axial quadrature point
  // represents dx_q=1/quadrature in physical units, including on the fine
  // mesh. The individual correction interpolates the complete species
  // density. Interpolating the modulation and taper separately would
  // introduce a spurious quadratic density between the original knots.
  const double base=h*h/(16*quadrature);
  for (int s:species) PIC::ParticleWeightTimeStep::SetGlobalParticleWeight(s,base);
  const int perCell=std::lround(quadrature*h);
  std::vector<int> owners(CellCount());
  double total[2]{};
  ForOwnedCells([&](Block* block,int i,int j,int k,const Index& cell) {
    for(int a=0;a<3;++a) Check((block->xmax[a]-block->xmin[a])/blockCells[a]==h,"refinement: unexpected cell width");
    Check(block->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k))->Measure==h*h*h,"refinement: wrong cell volume");
    owners[CellID(cell)]=PIC::ThisThread+1;
    for (int l=0;l<perCell;++l) {
      const double x0=h*cell[0]+(l+.5)/quadrature;
      const int left=int(std::floor(x0-.5));
      const double f=x0-.5-left;
      const int a=Wrap(left,32),b=Wrap(left+1,32);
      for(int s=0;s<2;++s) {
        const double eps=(s ? 1. : -1.)*sign/64.;
        const double n0=t[a]*(1+eps*(wave[a]-average)),n1=t[b]*(1+eps*(wave[b]-average));
        double correction=(1-f)*n0+f*n1;
        if (!correction) continue;
        // AMPS stores the position at t=dt/2 and the velocity at t=0.
        // This launch fixes the physical x0 as dt changes. In an accelerating
        // field the omitted initial half-drift acceleration is O(dt²).
        Vec x{x0+flow[0]*dt/2,(cell[1]+.5)*h,(cell[2]+.5)*h};
        Check(int(x[0]/h)==cell[0],"refinement: staggered launch crossed allocation cell");
        PB::InitiateParticle(x.data(),flow.data(),&correction,&species[s],nullptr,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,block);
        total[s]+=base*correction;
      }
    }
  });
  MPI_Allreduce(MPI_IN_PLACE,total,2,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  const double expected=weight*cells[1]*cells[2]*h*h/16;
  for (double n:total) Check(std::abs(n-expected)<1e-10*expected,"refinement: initial species number");
  MPI_Allreduce(MPI_IN_PLACE,owners.data(),CellCount(),MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  int count=0,cross=0;
  ForOwnedCells([&](Block*,int,int,int,const Index& c) {
    ++count;
    Check(owners[CellID(c)]==PIC::ThisThread+1,"refinement: duplicate cell ownership");
    if (balancedPartition) {
      // This partition distributes the entire box. Require a rank seam
      // between physical cells without pinning it to the legacy dry plane.
      for (int d=0;d<3;++d) if (c[d]>0) {
        auto adjacent=c;
        --adjacent[d];
        if (owners[CellID(c)]!=owners[CellID(adjacent)]) ++cross;
      }
    }
    else if (c[0]==int(16/h) && owners[CellID(c)]!=owners[CellID({c[0]-1,c[1],c[2]})]) ++cross;
  });
  const int localBlocks=count/(blockCells[0]*blockCells[1]*blockCells[2]);
  MPI_Allreduce(MPI_IN_PLACE,&count,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(MPI_IN_PLACE,&cross,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  Check(count==CellCount() && (PIC::nTotalThreads==1 || cross>0),"refinement: incomplete mesh or missing rank seam");
  if (!PIC::ThisThread) std::printf("FO_REFINE_LOAD %d %d %.17g %.17g %.17g\n",count,cross,total[0],total[1],expected);
  return localBlocks;
}

// AMPS allocates leaf blocks on the physical owner and where it needs
// replicas. Count the actual allocations, including periodic images, on
// this process. MatrixRowTableLength counts linear-system unknowns instead.
int AllocatedLeaves(Block* node) {
  if (!node) return 0;
  if (node->lastBranchFlag()==_BOTTOM_BRANCH_TREE_) return node->block ? 1 : 0;
  int leaves=0;
  for (auto* child:node->downNode) leaves+=AllocatedLeaves(child);
  return leaves;
}

std::vector<double> Magnetic() {
  std::vector<double> data(3*CellCount());
  ForOwnedCells([&](Block* block,int i,int j,int k,const Index& c) {
    const auto* b=Centre(block,i,j,k)+FS::CurrentBOffset/sizeof(double);
    std::copy_n(b,3,data.begin()+3*CellID(c));
  });
  MPI_Allreduce(MPI_IN_PLACE,data.data(),data.size(),MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  return data;
}

// At theta=1/2, b-Ax=r and x=E_theta-E_old in NORM. Hence the current
// actually used by the field equation satisfies
//   4*pi J = curl_h[(B_old+B_new)/2] - (x+r)/(theta*dt)
// up to Faraday/field storage roundoff. The staggered centre-to-corner curl
// differentiates two face planes, each the mean of four incident centres.
// This independent witness uses returned x and measured r on all MPI rows,
// and samples field values on owners (including periodic neighbour planes).
double CurlAt(const std::vector<double>& b,Index c,int component) {
  auto derivative=[&](int axis,int vectorAxis) {
    long double sum=0;
    for(int z=0;z<=1;++z) for(int y=0;y<=1;++y) for(int x=0;x<=1;++x) {
      const Index offset{x,y,z},p{c[0]-x,c[1]-y,c[2]-z};
      sum+=(offset[axis] ? -1.L : 1.L)*b[3*CellID(p)+vectorAxis];
    }
    return sum/(4*h);
  };
  const int u=(component+1)%3,v=(component+2)%3;
  return derivative(u,v)-derivative(v,u);
}

int Run(int argc,char** argv) {
  PIC::InitMPI();
  const char* usage="usage: --fo-loading-refinement full|taper rest|moving +/-1 gridFactor timeFactor quadrature [--edge-attribution|--transverse-tile] [--blocks-per-axis 4|8] [--balanced-partition] [-i solver.in]";
  Check(argc>=8,usage);
  bool audit=false,tile=false;
  bool balancedPartition=false;
  int blocksPerAxis=2;
  std::string solverFile;
  for (int i=8;i<argc;++i) {
    const std::string option=argv[i];
    if (option=="--edge-attribution" && !audit && !tile) audit=true;
    else if (option=="--transverse-tile" && !tile && !audit) tile=true;
    else if (option=="--balanced-partition" && !balancedPartition) balancedPartition=true;
    else if (option=="--blocks-per-axis" && blocksPerAxis==2 && i+1<argc) {
      const std::string count=argv[++i];
      Check(count=="4" || count=="8",usage);
      blocksPerAxis=count=="4" ? 4 : 8;
    }
    else if ((option=="-i" || option=="-input") && solverFile.empty() &&
             i+1<argc && argv[i+1][0] && argv[i+1][0]!='-') solverFile=argv[++i];
    else Check(false,usage);
  }
  // Keep the original fixture's refinement allowance unless its runtime
  // input supplies another value. The per-call cap inherits the build deck.
  FS::LinearSolverSettings.MaxRestarts=3;
  if (!solverFile.empty()) FS::SolverConfig::ConfigureLinearSolverFromFile(solverFile);
  const std::string shape=argv[2],frame=argv[3];
  const int sign=std::stoi(argv[4]),grid=std::stoi(argv[5]),time=std::stoi(argv[6]),q=std::stoi(argv[7]);
  // In a cold axial launch every transverse cell carries a translated copy
  // of the same sheets. Eight periodic cells retain all native 3-D stencils
  // while reducing memory. Report this physical extent explicitly: agreement
  // with the full box is checked in the scorer at a shared resolution.
  const int transverse=tile ? 8 : 8*grid;
  Check((shape=="full" || shape=="taper") && (frame=="rest" || frame=="moving") && std::abs(sign)==1 &&
        (grid==1 || grid==2 || grid==4 || grid==8 || grid==16 || grid==32) &&
        (time==1 || time==2 || time==4 || time==8) && (q==16 || q==32 || q==64 || q==128) && q>=grid &&
        periodicScreen && (blocksPerAxis==2 || (!tile && !audit)) &&
        (!balancedPartition || blocksPerAxis>2) &&
        blockCells==Index{32*grid/blocksPerAxis,transverse/blocksPerAxis,transverse/blocksPerAxis} &&
        transverse/blocksPerAxis>=4,"refinement: unsupported fixture/deck");
  // Smaller uniform leaves change rank ownership and replica storage only.
  // Build the same physical box at the same h. Load() independently checks
  // every physical cell width, volume and owner before the field solve.
  FullOrbitSparse::Initialize(frame,{32*grid,transverse,transverse},1./grid,.25/time,
      FullOrbitSparse::DiagnosticDomain::Periodic,SetFields,1./16,blocksPerAxis==2 ? 0 : blocksPerAxis,
      balancedPartition ? FullOrbitSparse::PhysicalPartitionWeight : FullOrbitSparse::SparsePartitionWeight);
  CheckLongBlockInterpolation();
  Check(FS::theta==.5 && FS::corrCoeff==0 && !FS::DoDivECorrection && FS::E_conv==1 && FS::B_conv==1 &&
        _PIC_ECSIM_MODE_==_PIC_ECSIM_MODE_NEW_ &&
        (Current::Selection()==Current::Mode::Laboratory || Current::Selection()==Current::Mode::Advective ||
         Current::Selection()==Current::Mode::Solenoidal),
        "refinement: wrong field configuration");
  FS::LinearSolverSettings.Tol=5e-13;
  const int ownedBlocks=Load(shape=="taper",sign,q,balancedPartition);
  const int expectedBlocks=blocksPerAxis*blocksPerAxis*blocksPerAxis;
  int totalBlocks=0;
  MPI_Allreduce(&ownedBlocks,&totalBlocks,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  Check(totalBlocks==expectedBlocks,"refinement: unexpected physical leaf count");
  if (!PIC::ThisThread && balancedPartition) std::printf("FO_REFINE_PARTITION_V1 128 1\n");
  Ledger::SetLaunch(0,false);
  if (!PIC::ThisThread) std::printf("FO_REFINE_V1 %s %s %s %d %d %d %d %d %.17g %.17g\n",
      Current::Name(Current::Selection()),shape.c_str(),frame.c_str(),sign,grid,time,q,PIC::nTotalThreads,h,dt);
  FullOrbitEdge::Observer observer;
  // The full 81-tap solver stores three allocated rows per corner. Their
  // sizeof gives a strict lower bound on matrix memory, before fields,
  // particles, periodic replicas, communication or preconditioning.
  if (!PIC::ThisThread) std::printf("FO_REFINE_GEOMETRY_V1 %s %d %d %d %zu\n",
      tile ? "tile" : "full",cells[0],cells[1],cells[2],sizeof(*FS::Solver->MatrixRowTable[0]));
  auto oldB=Magnetic();
  std::vector<double> integral(3*CellCount(),0);
  for(int step=1;step<=2*time;++step) {
    if (audit) observer.Begin();
    PIC::TimeStep();
    if (step==1) {
      // Each physical cell contributes its lower corner and three electric
      // components. Periodic copies contribute zero independent rows.
      const int localRows=FS::Solver->MatrixRowTableLength;
      int rows=0;
      MPI_Allreduce(&localRows,&rows,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
      Check(rows==3*CellCount(),"refinement: matrix allocates rows outside physical owners");
    }
    auto next=Magnetic();
    if (audit) observer.AfterPush(step,oldB,next);
    for(std::size_t i=0;i<next.size();++i) oldB[i]=.5*(oldB[i]+next[i]);
    long double norm[2]{};
    Ledger::VisitReturnedRows(step,[&](const Index& c,int d,double x,double rhs,double r,double err) {
      const long double upper=std::abs(static_cast<long double>(r))+err;
      norm[0]+=upper*upper; norm[1]+=static_cast<long double>(rhs)*rhs;
      if (!audit && c[0]%grid) return;
      const double current=(CurlAt(oldB,c,d)-(x+r)/(.5*dt))/(4*Pi);
      if (audit) observer.Observe(c,d,current,x,r,err);
      if (c[0]%grid==0) integral[3*CellID(c)+d]+=current/time;
    });
    if (audit) observer.Finish(step);
    oldB.swap(next);
    MPI_Allreduce(MPI_IN_PLACE,norm,2,MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    const long double bound=std::sqrt(norm[0])*(1+12*CellCount()*std::numeric_limits<long double>::epsilon());
    Check(bound<=(norm[1]>0 ? 1e-12L*std::sqrt(norm[1]) : 0.L),"refinement: returned solve misses independent certificate");
    if (!PIC::ThisThread) std::printf("FO_REFINE_SOLVE %d %.17Le %.17Le\n",step,bound,std::sqrt(norm[1]));
    if (step%time==0) {
      auto* out=Ledger::Open("quarter",step/time);
      ForOwnedCells([&](Block*,int,int,int,const Index& c) {
        if (c[0]%grid) return;
        const int from=3*CellID(c);
        Ledger::Write(out,std::array<double,6>{double(c[0]/grid),double(c[1]),double(c[2]),
            integral[from],integral[from+1],integral[from+2]});
      });
      Check(std::fclose(out)==0,"refinement: current write failed");
      std::fill(integral.begin(),integral.end(),0);
    }
  }
  // Report the process high-water mark after the field solve and diagnostics
  // have run, rather than extrapolating their transient allocations from
  // the number of physical cells. Linux getrusage reports RSS in KiB.
  struct rusage usageRecord{};
  Check(getrusage(RUSAGE_SELF,&usageRecord)==0,"refinement: could not obtain process memory");
  std::printf("FO_REFINE_LAYOUT_V1 %d %d %d %d %d %ld\n",PIC::ThisThread,blocksPerAxis,ownedBlocks,
      AllocatedLeaves(PIC::Mesh::mesh->rootTree),
      FS::Solver->MatrixRowTableLength,usageRecord.ru_maxrss);
  MPI_Finalize();
  return 0;
}
}
