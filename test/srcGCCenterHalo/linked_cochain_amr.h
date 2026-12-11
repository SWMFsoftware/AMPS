// Included by the centre-halo test driver after its AMPS mesh helpers.
// This audit allocates its own cochains. Native ECSIM still stores E at
// corners and B at centres, with its existing adaptive-mesh guard.
namespace LinkedCochainAMR {
constexpr double tolerance=2e-13;
std::vector<Leaf> GetLeaves(bool fieldThroughBody=false,bool allowQuarter=false) {
  // Exchange only the small geometry catalogue. The fixture exercises the
  // real AMPS partition. The replicated degree table lets the checks compare
  // physical keys across process counts without a production halo contract.
  // The nested nodal fixture opts in to h = 1/4 as well as h = 1 and
  // h = 1/2. With tick = 1/4 these widths are exactly 4, 2 and 1 ticks.
  // Each record carries the physical origin, width and owning MPI rank.
  // Only owned leaves enter the catalogue, so covered parents, periodic
  // images and ghost copies contribute no extra volume.
  std::vector<int> local;
  for(unsigned n=0;n<PIC::DomainBlockDecomposition::nLocalBlocks;++n) {
    Block* block=PIC::DomainBlockDecomposition::BlockTable[n];
    if(block->Thread!=PIC::ThisThread || !block->block || block->IsGhostNodeFlag) continue;
    Require(Physical(block) && block->lastBranchFlag()==_BOTTOM_BRANCH_TREE_,"cochain AMR: invalid physical leaf block");
    const double h=(block->xmax[0]-block->xmin[0])/block_side;
    Require(h==.5 || h==1. || (allowQuarter && h==.25),"cochain AMR: incorrect dyadic leaf width");
    const int width=int(h/tick);
    Index origin{};
    for(int d=0;d<3;++d) {
      origin[d]=int(block->xmin[d]/tick);
      Require(origin[d]*tick==block->xmin[d] && block->xmax[d]-block->xmin[d]==block_side*h,
              "cochain AMR: inconsistent block bounds");
    }
    for(int i=0;i<block_side;++i) for(int j=0;j<block_side;++j) for(int k=0;k<block_side;++k) {
      // For a field-through-body Maxwell solve the field volume is the
      // entire Cartesian cell. The particle-accessible Measure may be cut
      // by the sphere. Never overwrite it with the Maxwell volume.
      if(!fieldThroughBody)
        Require(Cell(block,i,j,k)->Measure==h*h*h,"cochain AMR: inconsistent owned volume");
      local.insert(local.end(),{origin[0]+i*width,origin[1]+j*width,origin[2]+k*width,width,PIC::ThisThread});
    }
  }
  const int n=int(local.size());
  std::vector<int> counts(PIC::nTotalThreads),starts(PIC::nTotalThreads);
  MPI_Allgather(&n,1,MPI_INT,counts.data(),1,MPI_INT,MPI_GLOBAL_COMMUNICATOR);
  for(int r=1;r<PIC::nTotalThreads;++r) starts[r]=starts[r-1]+counts[r-1];
  std::vector<int> all(starts.back()+counts.back());
  MPI_Allgatherv(local.data(),n,MPI_INT,all.data(),counts.data(),starts.data(),MPI_INT,MPI_GLOBAL_COMMUNICATOR);
  Require(all.size()%5==0,"cochain AMR: corrupt MPI leaf catalogue");
  std::vector<Leaf> leaves;
  for(size_t i=0;i<all.size();i+=5)
    leaves.push_back({{all[i],all[i+1],all[i+2]},all[i+3],all[i+4],{}});
  std::sort(leaves.begin(),leaves.end(),[](const Leaf& a,const Leaf& b){return a.lower<b.lower;});
  return leaves;
}

bool CoveredExactly(const std::vector<Leaf>& leaves,bool refined,bool fineBox=false) {
  if (periodicCrossing) {
    // Verify a disjoint cover on the finest physical lattice. Image
    // leaves are checked separately by AMPS's periodic block-pair table.
    constexpr int n=32;
    std::array<int,n*n*n> seen{};
    int nFine=0;
    for (const auto& leaf:leaves) {
      if (leaf.width!=2 && leaf.width!=4) return false;
      const bool inPatch=std::all_of(leaf.lower.begin(),leaf.lower.end(),
                                    [](int x){return x>=16 && x<32;});
      if ((leaf.width==2)!=(fineBox || (refined && inPatch))) return false;
      nFine+=leaf.width==2;
      for (int x:leaf.lower)
        if (x<0 || x%leaf.width || x+leaf.width>64) return false;
      const auto& p=leaf.lower;
      const int h=leaf.width/2;
      for (int i=0;i<h;++i) for (int j=0;j<h;++j) for (int k=0;k<h;++k)
        ++seen[(p[0]/2+i)+n*(p[1]/2+j+n*(p[2]/2+k))];
    }
    return nFine==(fineBox ? n*n*n : refined ? 512 : 0)
        && std::all_of(seen.begin(),seen.end(),[](int copies){return copies==1;});
  }
  constexpr int n=2*side;
  std::array<int,n*n*n> seen{};
  int coarse=0,fine=0;
  for(const Leaf& leaf:leaves) {
    const int h=leaf.width/2;
    if(h!=1 && h!=2) return false;
    if(h==1) ++fine; else ++coarse;
    for(int d=0;d<3;++d)
      if(leaf.lower[d]<0 || leaf.lower[d]%leaf.width || leaf.lower[d]+leaf.width>4*side)
        return false;
    if((h==1)!=(fineBox || (refined && *std::max_element(leaf.lower.begin(),leaf.lower.end())<16)))
      return false;
    const auto& lo=leaf.lower;
    for(int i=0;i<h;++i) for(int j=0;j<h;++j) for(int k=0;k<h;++k)
      ++seen[(lo[0]/2+i)+n*(lo[1]/2+j+n*(lo[2]/2+k))];
  }
  return coarse==(fineBox ? 0 : refined ? 448 : 512) && fine==(fineBox ? 4096 : refined ? 512 : 0)
      && std::all_of(seen.begin(),seen.end(),[](int n){return n==1;});
}

double Max(const Values& a) {
  double result=0.;
  for(double v:a) result=std::max(result,std::abs(v));
  return result;
}

Values InvertElectricMetric(const Complex& mesh,const Values& rhs,int& iterations) {
  // Unpreconditioned CG is adequate for the small diagnostic metric.
  // P contains an identity row for each independent degree. Positive
  // leaf Gram matrices therefore make P^T M_leaf P strictly positive.
  Values result(rhs.size()),r=rhs,p=r;
  const double target=4e-15*std::sqrt(Dot(rhs,rhs));
  double rr=Dot(r,r);
  for(iterations=0;iterations<1000 && std::sqrt(rr)>target;++iterations) {
    const Values work=mesh.Metric(1,p);
    const double positive=Dot(p,work);
    Require(std::isfinite(positive) && positive>0.,"cochain AMR: electric metric lost positivity");
    const double alpha=rr/positive;
    for(size_t i=0;i<r.size();++i) {
      result[i]+=alpha*p[i];
      r[i]-=alpha*work[i];
    }
    const double next=Dot(r,r),beta=next/rr;
    for(size_t i=0;i<p.size();++i) p[i]=r[i]+beta*p[i];
    rr=next;
  }
  const double trueError=Max(Diff(mesh.Metric(1,result),rhs));
  Require(iterations<1000 && trueError<=tolerance*Max(rhs),"cochain AMR: inaccurate electric metric inversion");
  return result;
}

Values Input(const DegreeMap& map) {
  // Dyadic and asymmetric. The formula depends on keys, not ownership
  // or registration order, and exposes roundoff in the metric alone.
  Values result;
  for(const Entity& key:map.keys) {
    const auto& x=key.lower;
    const int value=(29*x[0]+13*x[1]+17*x[2]+23*int(key.axes)+19*key.step
                     +3*x[0]*x[1]+5*x[1]*x[2]+7*x[0]*x[2])%127;
    result.push_back((value-63)/32.);
  }
  return result;
}

Values Affine(int k,const DegreeMap& map) {
  Values output;
  for(const Entity& key:map.keys) {
    const double h=key.step*tick;
    std::array<double,3> x{};
    for(int d=0;d<3;++d) x[d]=key.lower[d]*tick+((key.axes&(1u<<d)) ? h/2 : 0.);
    const std::array<double,3> e{2*x[2]+3*x[1],7*x[0]+5*x[2],11*x[0]+13*x[1]};
    constexpr std::array<double,3> curl{8.,-9.,4.};
    for(int d=0;d<3;++d) {
      if(k==1 && key.axes==(1u<<d)) output.push_back(e[d]*h);
      if(k==2 && !(key.axes&(1u<<d))) output.push_back(curl[d]*h*h*(d==1 ? -1 : 1));
    }
  }
  return output;
}

std::array<double,2> AffineCrosswalk(const Complex& mesh,const Values& E,const Values& CE) {
  // For the manufactured affine E, trilinear native-corner interpolation
  // is exact. Its sub-edge line integrals use the midpoint. Across each
  // native leaf face the four same-oriented sub-face fluxes add. For this
  // constant curl, the mean of the opposing face fluxes divided by area
  // equals the native centre curl from opposing four-corner differences.
  // This bridge is specific to the affine field and its constant curl.
  std::array<double,2> worst{};
  for(size_t l=0;l<mesh.leaves.size();++l) {
    const auto& leaf=mesh.leaves[l];
    if(leaf.owner!=PIC::ThisThread) continue;
    double e[2][2][2][3]{};
    for(int i=0;i<2;++i) for(int j=0;j<2;++j) for(int k=0;k<2;++k) {
      const double x=tick*(leaf.lower[0]+i*leaf.width),y=tick*(leaf.lower[1]+j*leaf.width),
                   z=tick*(leaf.lower[2]+k*leaf.width);
      e[i][j][k][0]=2*z+3*y;
      e[i][j][k][1]=7*x+5*z;
      e[i][j][k][2]=11*x+13*y;
    }
    for(size_t n=0;n<leaf.keys[1].size();++n) {
      const auto& key=leaf.keys[1][n];
      int c=0;
      while(!(key.axes&(1u<<c))) ++c;
      std::array<double,3> a{};
      for(int d=0;d<3;++d)
        a[d]=(key.lower[d]-leaf.lower[d]+(d==c ? key.step/2. : 0.))/leaf.width;
      double interpolated=0.;
      for(int i=0;i<2;++i) for(int j=0;j<2;++j) for(int k=0;k<2;++k)
        interpolated+=(i ? a[0] : 1-a[0])*(j ? a[1] : 1-a[1])*(k ? a[2] : 1-a[2])*e[i][j][k][c];
      const double recorded=Complex::RowValue(mesh.local[1][l][n],E);
      worst[0]=std::max(worst[0],std::abs(recorded-interpolated*key.step*tick));
    }
    double diff[3][3]{},face[3]{};
    const double h=leaf.width*tick;
    for(int i=0;i<2;++i) for(int j=0;j<2;++j) for(int k=0;k<2;++k)
      for(int c=0;c<3;++c) {
        diff[0][c]+=(i ? 1 : -1)*e[i][j][k][c]/(4*h);
        diff[1][c]+=(j ? 1 : -1)*e[i][j][k][c]/(4*h);
        diff[2][c]+=(k ? 1 : -1)*e[i][j][k][c]/(4*h);
      }
    for(size_t n=0;n<leaf.keys[2].size();++n) {
      const auto& key=leaf.keys[2][n];
      int normal=0;
      while(key.axes&(1u<<normal)) ++normal;
      const int layer=key.lower[normal]-leaf.lower[normal];
      if(layer==0 || layer==leaf.width)
        face[normal]+=(normal==1 ? -1 : 1)*Complex::RowValue(mesh.local[2][l][n],CE)/(2*h*h);
    }
    for(int normal=0;normal<3;++normal) {
      const int i=(normal+1)%3,j=(normal+2)%3;
      worst[1]=std::max(worst[1],std::abs(face[normal]-(diff[i][j]-diff[j][i])));
    }
  }
  MPI_Allreduce(MPI_IN_PLACE,worst.data(),worst.size(),MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  return worst;
}

#include "linked_cochain_vacuum.h"

void Run(bool refined,bool vacuum=false) {
  auto leaves=GetLeaves();
  Require(CoveredExactly(leaves,refined),"cochain AMR: owner gap, overlap or wrong fixed hierarchy");
  auto duplicate=leaves;
  duplicate.push_back(leaves.front());
  Require(!CoveredExactly(duplicate,refined),"cochain AMR: duplicate-owner fault escaped");
  Complex mesh(std::move(leaves));
  double diagram[3]{mesh.Diagram(0),mesh.Diagram(1),mesh.Diagram(2)};
  const double curlGrad=mesh.Square(0),divCurl=mesh.Square(1);
  Require(diagram[0]==0. && diagram[1]==0. && diagram[2]==0. && curlGrad==0. && divCurl==0.,
          "cochain AMR: noncommuting exact incidence");

  const Values E=Input(mesh.degrees[1]),B=Input(mesh.degrees[2]);
  const Values CE=mesh.Apply(1,E),M1E=mesh.Metric(1,E),M2B=mesh.Metric(2,B);
  const Values rhs=mesh.Transpose(1,M2B);
  int iterations=0;
  const Values ampere=InvertElectricMetric(mesh,rhs,iterations);
  const Values M1A=mesh.Metric(1,ampere);
  const Values weak=mesh.Transpose(0,M1A);
  const Values affineEdge=Affine(1,mesh.degrees[1]),affineCurl=mesh.Apply(1,affineEdge);
  const double affine=Max(Diff(affineCurl,Affine(2,mesh.degrees[2])));
  const auto crosswalk=AffineCrosswalk(mesh,affineEdge,affineCurl);
  const double magnetic=Max(mesh.Apply(2,CE));
  const double electric=Max(weak)/std::max(1.,Max(M1A));
  const double firstWork=Dot(E,M1A),secondWork=Dot(CE,M2B);
  const double work=std::abs(firstWork-secondWork)/std::max(1.,std::abs(firstWork)+std::abs(secondWork));
  Require(affine<=tolerance && crosswalk[0]<=tolerance && crosswalk[1]<=tolerance &&
          magnetic<=tolerance && electric<=tolerance && work<=tolerance,
          "cochain AMR: manufactured action, divergence or field work failed");

  double weightFault=0.,transposeFault=0.;
  if(refined) {
    auto& edge=mesh.degrees[1].trace;
    const auto hanging=std::find_if(edge.begin(),edge.end(),
        [](const auto& item){return !(item.second==Row{{item.first,1.}});});
    Require(hanging!=edge.end() && mesh.hanging[2]>0,"cochain AMR: fixed refined trace was absent");
    hanging->second.begin()->second*=.5;
    weightFault=std::max(mesh.Diagram(0),mesh.Diagram(1));
    hanging->second.begin()->second*=2.;
    transposeFault=Max(Diff(mesh.Metric(1,E,true),M1E));
    Require(weightFault>tolerance && transposeFault>tolerance,"cochain AMR: planted interface fault escaped");
  }

  if(PIC::ThisThread==0) {
  auto* out=std::fopen("linked-cochain.tsv","wx");
  Require(out!=nullptr,"cochain AMR: cannot open canonical receipt");
  std::fprintf(out,"meta\t%d\t%d\t%zu\t%d\n",PIC::nTotalThreads,int(refined),mesh.leaves.size(),iterations);
  for(const Leaf& leaf:mesh.leaves)
    std::fprintf(out,"leaf\t%d\t%d\t%d\t%d\t%d\n",leaf.lower[0],leaf.lower[1],leaf.lower[2],leaf.width,leaf.owner);
  for(int k=0;k<4;++k) {
    std::fprintf(out,"trace\t%d\t%zu\t%d\t%d\n",k,mesh.degrees[k].keys.size(),mesh.hanging[k],mesh.sharedRanks[k]);
    for(size_t i=0;i<mesh.degrees[k].keys.size();++i) {
      const Entity& key=mesh.degrees[k].keys[i];
      std::fprintf(out,"dof\t%d\t%u\t%d\t%d\t%d\t%d\t%d",k,key.axes,key.lower[0],key.lower[1],key.lower[2],key.step,
          mesh.degrees[k].representativeOwner[i]);
      if(k==1) std::fprintf(out,"\t%.17g\t%.17g\t%.17g\t%.17g",E[i],M1E[i],rhs[i],ampere[i]);
      if(k==2) std::fprintf(out,"\t%.17g\t%.17g\t%.17g",B[i],M2B[i],CE[i]);
      std::fputc('\n',out);
    }
  }
  std::fprintf(out,"checks\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\n",
      diagram[0],diagram[1],diagram[2],curlGrad,divCurl,affine,magnetic,electric,work,weightFault,transposeFault);
  std::fprintf(out,"crosswalk\t%.17g\t%.17g\n",crosswalk[0],crosswalk[1]);
  Require(std::fclose(out)==0,"cochain AMR: incomplete canonical receipt");
  std::printf("FO_AMR_LINKED_V1 ranks=%d refined=%d leaves=%zu edge=%zu face=%zu cg=%d magnetic=%.17g electric=%.17g work=%.17g\n",
      PIC::nTotalThreads,int(refined),mesh.leaves.size(),E.size(),B.size(),iterations,magnetic,electric,work);
  }
  if(vacuum) AdvanceVacuum(mesh);
}
} // namespace LinkedCochainAMR
