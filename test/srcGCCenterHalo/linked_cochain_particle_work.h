// This file is included in the centre-halo fixture after linked_cochain_amr.h.
// The prescribed markers use the live AMPS owners and the candidate cochain
// fields. The diagnostic owns its storage and never updates production fields.
namespace LinkedCochainParticleWork {

namespace Cochain=LinkedCochainAMR;
using Cochain::Require;
using Cochain::Values;
using Vector=std::array<double,3>;
constexpr double dt=1./8;
constexpr double lightSpeed=1.;  // Gaussian NORM
constexpr int nMarkers=16;

constexpr std::array<Vector,nMarkers> positions{{
    {3.875,2.125,2.375},{4.125,2.125,2.375},
    {2.125,3.875,1.375},{2.125,4.125,1.375},
    {1.375,2.125,3.875},{1.375,2.125,4.125},
    {3.875,3.875,2.125},{4.125,4.125,2.125},
    {3.875,2.125,3.875},{4.125,2.125,4.125},
    {2.125,3.875,3.875},{2.125,4.125,4.125},
    {3.875,3.875,3.875},{4.125,4.125,4.125},
    {1.625,1.375,1.875},{6.125,5.375,3.125}
}};

double Inner(const Vector& a,const Vector& b) {
  return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}

Vector Cross(const Vector& a,const Vector& b) {
  return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}

Vector Rotate(const Vector& source,const Vector& t) {
  // Solve (I - (v -> v × t)) u = source. The skew magnetic part changes
  // direction and supplies zero kinetic work, for either charge sign.
  const Vector cross=Cross(source,t);
  const double along=Inner(source,t),norm=1.+Inner(t,t);
  Vector u{};
  for(int d=0;d<3;++d) u[d]=(source[d]+cross[d]+t[d]*along)/norm;
  return u;
}

struct BasisValue {
  int component;
  bool master;
  double shape;
};

std::vector<BasisValue> VectorBasis(const Cochain::Complex& mesh,size_t l,int k,
                                   const Vector& position,bool flipY) {
  const Cochain::Leaf& leaf=mesh.leaves[l];
  const double h=leaf.width*Cochain::tick;
  Vector point{};
  for(int d=0;d<3;++d) point[d]=(position[d]-leaf.lower[d]*Cochain::tick)/h;
  std::vector<BasisValue> result;
  for(const Cochain::Entity& entity:leaf.keys[k]) {
    // The basis has a unit moment on its own half interval in each
    // oriented direction and a unit point value at its own node in the
    // transverse direction. Convert a line integral to E with h^-1 and
    // a face flux to B with h^-2. For ascending face axes the normal
    // component is (-1)^normal, including a negative xz orientation.
    int component=0;
    while(bool(entity.axes&(1u<<component))!=(k==1)) ++component;
    double value=(k==1 ? 1./h : 1./(h*h));
    if(k==2 && component==1 && !flipY) value=-value;
    const Index local=Cochain::LocalBasisIndex(leaf,entity);
    for(int d=0;d<3;++d) {
      if(entity.axes&(1u<<d)) value*=local[d] ? 4*point[d]-1 : 3-4*point[d];
      else value*=Cochain::Nodal(point[d])[local[d]];
    }
    result.push_back({component,mesh.degrees[k].index.count(entity)!=0,value});
  }
  return result;
}

Vector Gather(const std::vector<BasisValue>& basis,const std::vector<Cochain::SparseRow>& trace,
              const Values& values,bool dropHanging=false) {
  Vector result{};
  for(size_t i=0;i<basis.size();++i) {
    const auto& b=basis[i];
    if(dropHanging && !b.master) continue;
    result[b.component]+=b.shape*Cochain::Complex::RowValue(trace[i],values);
  }
  return result;
}

void Scatter(const std::vector<BasisValue>& basis,const std::vector<Cochain::SparseRow>& trace,
             const Vector& value,double charge,Values& result,bool dropHanging=false) {
  // S^T forms the dual current on this leaf. The P^T sum sends every
  // constrained contribution to its masters, possibly on another rank.
  // No volume factor belongs here. The Maxwell equation's metric inverse
  // converts the final dual into physical field degrees.
  for(size_t i=0;i<basis.size();++i) {
    const auto& b=basis[i];
    if(dropHanging && !b.master) continue;
    const double local=charge*b.shape*value[b.component];
    for(const auto& [key,amount]:trace[i]) result[key]+=amount*local;
  }
}

void Run(bool refined) {
  auto leaves=Cochain::GetLeaves();
  Require(Cochain::CoveredExactly(leaves,refined),"particle work: wrong physical AMPS topology");
  const Cochain::Complex mesh(std::move(leaves));
  const auto& eMap=mesh.degrees[1];
  Values electric=Cochain::Input(eMap),second=Cochain::Affine(1,eMap);
  Values magnetic=Cochain::Input(mesh.degrees[2]);
  for(double& x:electric) x/=64.;
  for(double& x:second) x/=256.;
  for(double& x:magnetic) x/=64.;
  const size_t n=electric.size();
  // Apart from the correct current and two response actions, retain five
  // independent faulty results so the reference can identify the missing
  // half of a transfer rather than only its aggregate magnitude.
  enum {Current,Mass1,Mass2,MassNoInput,MassNoOutput,CurrentNoOutput,NoWeight,nColumns};
  std::array<Values,nColumns> arrays;
  for(auto& v:arrays) v.resize(n);
  constexpr int nValues=26;
  std::array<double,nMarkers*nValues> records{};
  std::array<int,nMarkers> seen{};
  std::array<int,4> counts{};
  double worstMarker=0.;
  double totalWork=0.,kineticChange=0.,quadraticReference=0.,flipDifference=0.;

  for(int id=0;id<nMarkers;++id) {
    auto position=positions[id];
    const auto selected=std::find_if(mesh.leaves.begin(),mesh.leaves.end(),[&](const Cochain::Leaf& leaf){
      for(int d=0;d<3;++d)
        if(position[d]<leaf.lower[d]*Cochain::tick ||
           position[d]>=(leaf.lower[d]+leaf.width)*Cochain::tick) return false;
      return true;
    });
    Require(selected!=mesh.leaves.end(),"particle work: prescribed marker has no physical cell");
    auto* block=PIC::Mesh::mesh->findTreeNode(position.data());
    Require(block && block->Thread==selected->owner && !block->IsGhostNodeFlag,
            "particle work: leaf disagrees with the live AMPS marker owner");
    if(selected->owner!=PIC::ThisThread) continue;
    Require(block->block!=nullptr,"particle work: local marker owner did not allocate its block");
    ++seen[id];
    ++counts[selected->width==2 ? 0 : 1];
    const size_t l=selected-mesh.leaves.begin();
    const double q=id%2 ? 1. : -1.,m=id%2 ? 25. : 1.,weight=(3+id%5)/4.;
    const Vector old{(id%7-3)/64.,((3*id+1)%7-3)/64.,((5*id+2)%7-3)/64.};
    const auto eBasis=VectorBasis(mesh,l,1,position,false);
    const auto bBasis=VectorBasis(mesh,l,2,position,false);
    const auto& eTrace=mesh.local[1][l];
    const auto& bTrace=mesh.local[2][l];
    const Vector e=Gather(eBasis,eTrace,electric),e2=Gather(eBasis,eTrace,second);
    const Vector b=Gather(bBasis,bTrace,magnetic);
    const double a=dt*q/(2*m);
    Vector rhs{},t{};
    for(int d=0;d<3;++d) {
      rhs[d]=old[d]+a*e[d];
      t[d]=(a/lightSpeed)*b[d];
    }
    const Vector midpoint=Rotate(rhs,t);
    Vector end{};
    for(int d=0;d<3;++d) end[d]=2*midpoint[d]-old[d];
    const double work=dt*q*weight*Inner(midpoint,e);
    const double kinetic=m*weight*(Inner(end,end)-Inner(old,old))/2;
    double solveError=0.;
    const Vector rotation=Cross(midpoint,t);
    for(int d=0;d<3;++d)
      solveError=std::max(solveError,std::abs(midpoint[d]-rhs[d]-rotation[d]));
    worstMarker=std::max({worstMarker,std::abs(kinetic-work),solveError});
    totalWork+=work;
    kineticChange+=kinetic;
    const Vector rotated1=Rotate(e,t),rotated2=Rotate(e2,t);
    quadraticReference+=q*weight*a*Inner(rotated1,rotated1);
    Scatter(eBasis,eTrace,midpoint,q*weight,arrays[Current]);
    Scatter(eBasis,eTrace,rotated1,q*weight*a,arrays[Mass1]);
    Scatter(eBasis,eTrace,rotated2,q*weight*a,arrays[Mass2]);
    Scatter(eBasis,eTrace,Rotate(Gather(eBasis,eTrace,electric,true),t),q*weight*a,arrays[MassNoInput]);
    Scatter(eBasis,eTrace,rotated1,q*weight*a,arrays[MassNoOutput],true);
    Scatter(eBasis,eTrace,midpoint,q*weight,arrays[CurrentNoOutput],true);
    Scatter(eBasis,eTrace,midpoint,q,arrays[NoWeight]);
    const Vector flip=Gather(VectorBasis(mesh,l,2,position,true),bTrace,magnetic);
    flipDifference=std::max(flipDifference,std::abs(flip[1]-b[1]));
    std::set<int> remote;
    for(size_t j=0;j<eBasis.size();++j) {
      if(eBasis[j].master || eBasis[j].shape*midpoint[eBasis[j].component]==0.) continue;
      for(const auto& [key,w]:eTrace[j])
        if(w!=0. && eMap.representativeOwner[key]!=PIC::ThisThread) remote.insert(key);
    }
    counts[2]+=!remote.empty();
    counts[3]+=remote.size();
    auto out=records.begin()+nValues*id;
    const std::array<double,6> metadata{double(id),double(selected->owner),selected->width*Cochain::tick,q,m,weight};
    out=std::copy(metadata.begin(),metadata.end(),out);
    for(const auto& values:{position,old,e,e2,b,midpoint})
      out=std::copy(values.begin(),values.end(),out);
    *out++=work;
    *out++=kinetic;
    Require(out==records.begin()+nValues*(id+1),"particle work: incomplete owner record");
  }
  MPI_Allreduce(MPI_IN_PLACE,seen.data(),seen.size(),MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  Require(std::all_of(seen.begin(),seen.end(),[](int x){return x==1;}),
          "particle work: prescribed marker ownership must be unique");
  MPI_Allreduce(MPI_IN_PLACE,counts.data(),counts.size(),MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(MPI_IN_PLACE,records.data(),records.size(),MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  double localMax[]{worstMarker,flipDifference};
  MPI_Allreduce(MPI_IN_PLACE,localMax,2,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  double sums[]{totalWork,kineticChange,quadraticReference};
  MPI_Allreduce(MPI_IN_PLACE,sums,3,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  for(auto& v:arrays) MPI_Allreduce(MPI_IN_PLACE,v.data(),int(v.size()),MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  Require((refined ? counts[0]>0 && counts[1]>0 : counts[0]==0) &&
          (!refined || PIC::nTotalThreads==1 || counts[3]>0),
          "particle work: missing measured level or nonlocal constrained scatter");
  int cg=0;
  const Values density=Cochain::InvertElectricMetric(mesh,arrays[Current],cg);
  const Values rebuilt=mesh.Metric(1,density);
  const double dualWork=dt*Cochain::Dot(electric,arrays[Current]);
  const double metricWork=dt*Cochain::Dot(electric,rebuilt);
  const double quadratic=Cochain::Dot(electric,arrays[Mass1]);
  const double faults[]{
      localMax[1],Cochain::Max(Cochain::Diff(arrays[MassNoInput],arrays[Mass1])),
      Cochain::Max(Cochain::Diff(arrays[MassNoOutput],arrays[Mass1])),
      Cochain::Max(Cochain::Diff(arrays[CurrentNoOutput],arrays[Current])),
      Cochain::Max(Cochain::Diff(arrays[NoWeight],arrays[Current]))};
  const double errors[]{localMax[0],std::abs(sums[0]-dualWork),std::abs(sums[1]-dualWork),
      std::abs(metricWork-dualWork),Cochain::Max(Cochain::Diff(rebuilt,arrays[Current])),
      std::abs(quadratic-sums[2])};
  Require(quadratic>0. && *std::max_element(errors,errors+6)<=Cochain::tolerance,
          "particle work: energy-work or electric-response check failed");
  Require(faults[0]>1e-6 && faults[4]>1e-6,"particle work: orientation or weight fault unresolved");
  for(int i=1;i<=3;++i)
    Require(refined ? faults[i]>1e-6 : faults[i]==0.,"particle work: unresolved/misapplied transfer fault");

  if(PIC::ThisThread!=0) return;
  FILE* out=std::fopen("linked-particle-work.tsv","wx");
  Require(out!=nullptr,"particle work: cannot open physical receipt");
  std::fprintf(out,"meta\t%d\t%d\t%zu\t%zu\t%zu\t%d\n",PIC::nTotalThreads,int(refined),
               mesh.leaves.size(),n,magnetic.size(),cg);
  for(const auto& leaf:mesh.leaves)
    std::fprintf(out,"leaf\t%d\t%d\t%d\t%d\t%d\n",leaf.lower[0],leaf.lower[1],leaf.lower[2],leaf.width,leaf.owner);
  for(int id=0;id<nMarkers;++id) {
    std::fprintf(out,"marker");
    for(int i=0;i<nValues;++i) std::fprintf(out,"\t%.17g",records[nValues*id+i]);
    std::fputc('\n',out);
  }
  for(size_t i=0;i<n;++i) {
    const auto& key=eMap.keys[i];
    std::fprintf(out,"edge\t%u\t%d\t%d\t%d\t%d\t%d\t%.17g\t%.17g",key.axes,key.lower[0],
                 key.lower[1],key.lower[2],key.step,eMap.representativeOwner[i],electric[i],second[i]);
    for(const auto& v:arrays) std::fprintf(out,"\t%.17g",v[i]);
    std::fprintf(out,"\t%.17g\n",density[i]);
  }
  std::fprintf(out,"coverage\t%d\t%d\t%d\t%d\n",counts[0],counts[1],counts[2],counts[3]);
  std::fprintf(out,"errors");
  for(double x:errors) std::fprintf(out,"\t%.17g",x);
  std::fprintf(out,"\nfaults");
  for(double x:faults) std::fprintf(out,"\t%.17g",x);
  std::fprintf(out,"\nwork\t%.17g\t%.17g\t%.17g\t%.17g\n",dualWork,metricWork,quadratic,sums[2]);
  Require(std::fclose(out)==0,"particle work: incomplete receipt");
  std::printf("FO_AMR_PARTICLE_WORK_V1 ranks=%d refined=%d markers=%d remote_markers=%d remote_targets=%d\n",
              PIC::nTotalThreads,int(refined),nMarkers,counts[2],counts[3]);
}
} // namespace LinkedCochainParticleWork
