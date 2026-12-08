// Included by the centre-halo test driver after its AMPS mesh helpers.
// This audit allocates its own cochains. Native ECSIM still stores E at
// corners and B at centres, with its existing adaptive-mesh guard.
namespace LinkedCochainAMR {
constexpr double tolerance=2e-13;
constexpr double tick=.25;

struct Entity {
  unsigned axes;
  Index lower;
  int step;
  bool operator==(const Entity& b) const {
    return axes==b.axes && lower==b.lower && step==b.step;
  }
  bool operator<(const Entity& b) const {
    return std::tie(axes,lower,step)<std::tie(b.axes,b.lower,b.step);
  }
};

struct Leaf {
  Index lower;
  int width;
  int owner;
  std::array<std::vector<Entity>,4> keys;
};

using Row=std::map<Entity,double>;
using Values=std::vector<double>;
using SparseRow=std::vector<std::pair<int,double>>;

void Require(bool ok,const char* message) {
  if(!ok) Fail(message);
}

int Degree(unsigned axes) {
  return bool(axes&1)+bool(axes&2)+bool(axes&4);
}

std::array<std::vector<Entity>,4> Elements(const Index& lower,int width) {
  std::array<std::vector<Entity>,4> keys;
  const int step=width/2;
  for(unsigned axes=0;axes<8;++axes) {
    for(int i=0;i<3-int(bool(axes&1));++i)
      for(int j=0;j<3-int(bool(axes&2));++j)
        for(int k=0;k<3-int(bool(axes&4));++k) {
          keys[Degree(axes)].push_back({axes,{lower[0]+i*step,lower[1]+j*step,lower[2]+k*step},axes ? step : 0});
        }
  }
  return keys;
}

std::vector<Leaf> GetLeaves() {
  // Exchange only the small geometry catalogue. The fixture exercises the
  // real AMPS partition. The replicated degree table lets the checks compare
  // physical keys across process counts without a production halo contract.
  std::vector<int> local;
  for(unsigned n=0;n<PIC::DomainBlockDecomposition::nLocalBlocks;++n) {
    Block* block=PIC::DomainBlockDecomposition::BlockTable[n];
    if(block->Thread!=PIC::ThisThread || !block->block || block->IsGhostNodeFlag) continue;
    Require(Physical(block) && block->lastBranchFlag()==_BOTTOM_BRANCH_TREE_,"cochain AMR: invalid physical leaf block");
    const double h=(block->xmax[0]-block->xmin[0])/block_side;
    Require(h==.5 || h==1.,"cochain AMR: incorrect dyadic leaf width");
    const int width=int(h/tick);
    Index origin{};
    for(int d=0;d<3;++d) {
      origin[d]=int(block->xmin[d]/tick);
      Require(origin[d]*tick==block->xmin[d] && block->xmax[d]-block->xmin[d]==block_side*h,
              "cochain AMR: inconsistent block bounds");
    }
    for(int i=0;i<block_side;++i) for(int j=0;j<block_side;++j) for(int k=0;k<block_side;++k) {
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

bool CoveredExactly(const std::vector<Leaf>& leaves,bool refined) {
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
    if((h==1)!=(refined && *std::max_element(leaf.lower.begin(),leaf.lower.end())<16))
      return false;
    const auto& lo=leaf.lower;
    for(int i=0;i<h;++i) for(int j=0;j<h;++j) for(int k=0;k<h;++k)
      ++seen[(lo[0]/2+i)+n*(lo[1]/2+j+n*(lo[2]/2+k))];
  }
  return coarse==(refined ? 448 : 512) && fine==(refined ? 512 : 0)
      && std::all_of(seen.begin(),seen.end(),[](int n){return n==1;});
}

bool CoarseTouches(const Entity& key,const Leaf& leaf) {
  bool trace=false;
  for(int d=0;d<3;++d) {
    const int lo=leaf.lower[d],hi=lo+leaf.width,p=key.lower[d];
    const bool tangent=key.axes&(1u<<d);
    if(p<lo || p+(tangent ? key.step : 0)>hi) return false;
    trace|=!tangent && (p==lo || p==hi);
  }
  return trace;
}

std::array<double,3> Nodal(double t) {
  return {2*(t-.5)*(t-1),4*t*(1-t),2*t*(t-.5)};
}

Row Restrict(const Entity& key,const Leaf& leaf) {
  // The quadratic nodal polynomials have nodes at 0, 1/2 and 1.
  // The two linear integral basis functions have primitives 3t-2t²
  // and 2t²-t. Multiplying their oriented interval integrals by the
  // transverse point weights gives the actual tensor restriction.
  std::array<std::array<double,3>,3> factor;
  for(int d=0;d<3;++d) {
    const double a=double(key.lower[d]-leaf.lower[d])/leaf.width,b=a+double(key.step)/leaf.width;
    factor[d]=key.axes&(1u<<d) ?
        std::array<double,3>{(b-a)*(3-2*(a+b)),(b-a)*(2*(a+b)-1),0.} : Nodal(a);
  }
  Row rule;
  for(const Entity& source:leaf.keys[Degree(key.axes)]) {
    if(source.axes!=key.axes) continue;
    double value=1.;
    for(int d=0;d<3;++d) value*=factor[d][2*(source.lower[d]-leaf.lower[d])/leaf.width];
    if(value!=0.) rule.emplace(source,value);
  }
  return rule;
}

void Add(Row& row,const Entity& key,double value) {
  if(value==0.) return;
  const auto [entry,inserted]=row.try_emplace(key,value);
  if(!inserted && (entry->second+=value)==0.) row.erase(entry);
}

template<class Entry>
void Boundary(const Entity& key,Entry entry) {
  // Ascending coordinate orientation fixes the low and high signs:
  // d integral = sum_j (-1)^j [upper_trace_j - lower_trace_j].
  double sign=1.;
  for(int d=0;d<3;++d) {
    if(!(key.axes&(1u<<d))) continue;
    const unsigned boundaryAxes=key.axes^(1u<<d);
    Entity face{boundaryAxes,key.lower,boundaryAxes ? key.step : 0};
    entry(face,-sign);
    face.lower[d]+=key.step;
    entry(face,sign);
    sign=-sign;
  }
}

void Accumulate(Row& row,const Row& source,double weight) {
  for(const auto& item:source) Add(row,item.first,weight*item.second);
}

double MaxEntry(const Row& row) {
  double norm=0;
  for(const auto& item:row) norm=std::max(norm,std::abs(item.second));
  return norm;
}

struct DegreeMap {
  std::map<Entity,Row> trace;
  std::map<Entity,int> index;
  std::vector<Entity> keys;
  std::vector<int> representativeOwner;
};

double TensorMassEntry(unsigned axes,const Index& i,const Index& j,double scale) {
  // Exact integrals of products of the nodal quadratic and the
  // unit-half-interval integral bases on the unit reference leaf.
  constexpr double q[3][3]={{4./30,2./30,-1./30},{2./30,16./30,2./30},{-1./30,2./30,4./30}};
  constexpr double w[2][2]={{7./3,-1./3},{-1./3,7./3}};
  for(int d=0;d<3;++d)
    scale*=axes&(1u<<d) ? w[i[d]][j[d]] : q[i[d]][j[d]];
  return scale;
}

Index LocalBasisIndex(const Leaf& leaf,const Entity& entity) {
  Index index{};
  for(int d=0;d<3;++d) index[d]=2*(entity.lower[d]-leaf.lower[d])/leaf.width;
  return index;
}

struct Complex {
  std::vector<Leaf> leaves;
  std::array<DegreeMap,4> degrees;
  std::array<std::map<Entity,Row>,3> derivative;
  std::array<std::vector<SparseRow>,3> global;
  std::array<std::vector<std::vector<SparseRow>>,4> local;
  std::array<int,4> hanging{},sharedRanks{};

  explicit Complex(std::vector<Leaf> input):leaves(std::move(input)) {
    for(Leaf& leaf:leaves) leaf.keys=Elements(leaf.lower,leaf.width);
    for(int k=0;k<4;++k) {
      DegreeMap& map=degrees[k];
      std::map<Entity,std::set<int>> sharers;
      std::map<Entity,int> firstOwner;
      for(const Leaf& leaf:leaves) for(const Entity& key:leaf.keys[k]) {
        sharers[key].insert(leaf.owner);
        firstOwner.try_emplace(key,leaf.owner);
        if(map.trace.count(key)) continue;
        Row rule;
        if(leaf.width==2) for(const Leaf& parent:leaves) {
          if(parent.width!=4 || !CoarseTouches(key,parent)) continue;
          Row candidate=Restrict(key,parent);
          Require(rule.empty() || candidate==rule,"cochain AMR: disagreeing coarse trace restrictions");
          rule=std::move(candidate);
        }
        if(rule.empty()) rule.emplace(key,1.);
        map.trace.emplace(key,std::move(rule));
      }
      for(const auto& item:map.trace) {
        const auto& [key,rule]=item;
        if(rule==Row{{key,1.}}) {
          map.index.emplace(key,int(map.keys.size()));
          map.keys.push_back(key);
          map.representativeOwner.push_back(firstOwner.at(key));
          sharedRanks[k]+=sharers.at(key).size()>1;
        } else ++hanging[k];
      }
      for(const Leaf& leaf:leaves) {
        std::vector<SparseRow> rows;
        for(const Entity& key:leaf.keys[k]) {
          SparseRow row;
          for(const auto& [x,v]:map.trace.at(key)) row.emplace_back(map.index.at(x),v);
          rows.push_back(std::move(row));
        }
        local[k].push_back(std::move(rows));
      }
    }
    for(int k=0;k<3;++k) for(const Entity& key:degrees[k+1].keys) {
      Row row;
      Boundary(key,[&](const Entity& b,double s){Accumulate(row,degrees[k].trace.at(b),s);});
      SparseRow coefficients;
      for(const auto& [x,v]:row) coefficients.emplace_back(degrees[k].index.at(x),v);
      global[k].push_back(std::move(coefficients));
      derivative[k].emplace(key,std::move(row));
    }
  }

  double Diagram(int k) const {
    double worst=0.;
    for(const Leaf& leaf:leaves) for(const Entity& key:leaf.keys[k+1]) {
      Row difference;
      Boundary(key,[&](const Entity& b,double s){Accumulate(difference,degrees[k].trace.at(b),s);});
      for(const auto& [master,s]:degrees[k+1].trace.at(key))
        Accumulate(difference,derivative[k].at(master),-s);
      worst=std::max(worst,MaxEntry(difference));
    }
    return worst;
  }

  double Square(int k) const {
    double worst=0.;
    for(const auto& [entity,row]:derivative[k+1]) {
      Row composition;
      for(const auto& [master,s]:row) Accumulate(composition,derivative[k].at(master),s);
      worst=std::max(worst,MaxEntry(composition));
    }
    return worst;
  }

  static double RowValue(const SparseRow& row,const Values& source) {
    double value=0.;
    for(const auto& [i,w]:row) value+=w*source[i];
    return value;
  }

  Values Apply(int k,const Values& source) const {
    Values result;
    for(const auto& row:global[k]) result.push_back(RowValue(row,source));
    return result;
  }

  Values Transpose(int k,const Values& source) const {
    Values result(degrees[k].keys.size());
    for(size_t r=0;r<source.size();++r)
      for(const auto& [i,w]:global[k][r]) result[i]+=w*source[r];
    return result;
  }

  Values Metric(int k,const Values& source,bool dropHangingScatter=false) const {
    // For a vector in H(curl) or H(div), scaling of the basis is h^-k.
    // Hence the leaf metric is h^(3-2k) times a rational tensor Gram.
    // Only the real owner applies that leaf's P^T M_leaf P contribution.
    // Replicated values are used in this small test; MPI_Allreduce forms
    // the common result without importing ghost cells into the metric.
    Values result(degrees[k].keys.size());
    for(size_t l=0;l<leaves.size();++l) {
      const Leaf& leaf=leaves[l];
      if(leaf.owner!=PIC::ThisThread) continue;
      const double h=leaf.width*tick,scale=k==1 ? h : 1./h;
      const auto& keys=leaf.keys[k];
      const auto& trace=local[k][l];
      Values at(keys.size());
      std::vector<Index> localIndex;
      for(size_t i=0;i<keys.size();++i) {
        at[i]=RowValue(trace[i],source);
        localIndex.push_back(LocalBasisIndex(leaf,keys[i]));
      }
      for(size_t i=0;i<keys.size();++i) {
        if(dropHangingScatter && !degrees[k].index.count(keys[i])) continue;
        double v=0.;
        const unsigned axes=keys[i].axes;
        for(size_t j=0;j<keys.size();++j) if(keys[j].axes==axes) {
          const double m=TensorMassEntry(axes,localIndex[i],localIndex[j],scale);
          v+=m*at[j];
        }
        for(const auto& [key,p]:trace[i]) result[key]+=p*v;
      }
    }
    MPI_Allreduce(MPI_IN_PLACE,result.data(),result.size(),MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    return result;
  }
};

double Dot(const Values& a,const Values& b) {
  long double result=0.;
  for(size_t i=0;i<a.size();++i) result+=static_cast<long double>(a[i])*b[i];
  return double(result);
}

double Max(const Values& a) {
  double result=0.;
  for(double v:a) result=std::max(result,std::abs(v));
  return result;
}

Values Diff(Values a,const Values& b) {
  for(size_t i=0;i<a.size();++i) a[i]-=b[i];
  return a;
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
