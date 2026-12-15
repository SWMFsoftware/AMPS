#pragma once

// Linked, body-free B1 compatibility fixture. Include this after PIC/MPI
// declarations only in the opt-in AMPS_B1_PRESCRIBED_PULSE build. The
// field coefficients below are a new space and have no representation in
// the legacy corner E buffers. Nothing in this fixture gathers a live
// particle or publishes an enriched gradient as a trilinear vector.
#include <fstream>
#include <iomanip>
#include <numeric>
#include <vector>

namespace B1Pulse {
namespace N=CompositeNodal;
using D=Eigen::VectorXd;
using S=Eigen::SparseMatrix<double>;
using Triplet=Eigen::Triplet<double>;
using Vec=N::Vector;

class Advance {
  const N::Operator& mesh_;
  const std::vector<N::Leaf>& leaves_;
  std::vector<std::size_t> owned_;
  std::vector<int> scalar_;
  std::vector<double> root_;
  int nv_=0, nd_=0, rank_=0, ranks_=0;
  double tick_, dt_, half_;
  Vec origin_, background_;
  bool native_;
  std::string fault_;
  S localBasis_, localCurl_, allH_, h_, assembled_;
  Eigen::SimplicialLDLT<S> constraintFactor_;
  Eigen::SparseLU<S> multiplier_;
  D e_, b_, impulse_, charge_, diagonal_;
  unsigned step_=0;
  std::ofstream history_;
  static constexpr double fourPi=4.*3.141592653589793238462643383279502884;
  static constexpr std::array<double,2> gauss_{.21132486540518711775,.78867513459481288225};

  static void Require(bool condition,const char* what) {
    if(!condition) throw std::runtime_error(what);
  }

  void Sum(D& values) const {
    MPI_Allreduce(MPI_IN_PLACE,values.data(),int(values.size()),MPI_DOUBLE,MPI_SUM,
                  MPI_GLOBAL_COMMUNICATOR);
  }

  Vec Lower(std::size_t l) const {
    Vec lo=origin_;
    for(int d=0;d<3;++d) lo[d]+=tick_*leaves_[l].lower[d];
    return lo;
  }

  static void Shape(const Vec& u,double width,std::array<double,8>& w,
                    std::array<Vec,8>& g) {
    // One physical derivative contributes 1/h. The vector part is Q1
    // and the scalar gradient can jump normally across a leaf face.
    for(unsigned c=0;c<8;++c) {
      Vec v{};
      for(int d=0;d<3;++d) v[d]=(c>>d&1) ? u[d] : 1.-u[d];
      w[c]=v[0]*v[1]*v[2];
      for(int d=0;d<3;++d)
        g[c][d]=((c>>d&1) ? 1. : -1.)*v[(d+1)%3]*v[(d+2)%3]/width;
    }
  }

  template<class Emit>
  void Sample(std::size_t l,const Vec& u,double scale,Emit emit) const {
    // The same constrained scalar trace acts on both test and trial.
    // Scale only the vector coefficients by sqrt of the lumped mass.
    std::array<double,8> w{};
    std::array<Vec,8> g{};
    Shape(u,leaves_[l].width*tick_,w,g);
    for(int c=0;c<8;++c) {
      const auto& trace=mesh_.CornerTrace(l)[c];
      for(const auto& [node,p]:trace) {
        if(scalar_[node]<0) continue;
        const int j=scalar_[node];
        for(int d=0;d<3;++d) {
          emit(d,3*j+d,scale*w[c]*p/root_[j]);
          emit(d,nv_+j,scale*g[c][d]*p);
        }
      }
    }
  }

  D Project(const D& x) const {
    return x-h_.transpose()*constraintFactor_.solve(h_*x);
  }

  D Mass(const D& x) const {
    Eigen::Index split=nv_;
    D answer(nd_);
    if(fault_=="cross") {
      // Deliberate fault: use two separate Galerkin masses. The
      // independent oracle keeps the two mixed blocks in the work.
      answer.head(split)=localBasis_.leftCols(split).transpose()*
                         (localBasis_.leftCols(split)*x.head(split));
      answer.tail(nd_-split)=localBasis_.rightCols(nd_-split).transpose()*
                              (localBasis_.rightCols(nd_-split)*x.tail(nd_-split));
    } else answer=localBasis_.transpose()*(localBasis_*x);
    Sum(answer);
    return answer;
  }

  D Curl(const D& x) const {
    D y=D::Zero(b_.size());
    const D mine=localCurl_*x;
    for(std::size_t i=0;i<owned_.size();++i) y.segment<3>(3*owned_[i])=mine.segment<3>(3*i);
    Sum(y);
    return y;
  }

  D Transpose(const D& full) const {
    D local(3*owned_.size());
    for(std::size_t i=0;i<owned_.size();++i) local.segment<3>(3*i)=full.segment<3>(3*owned_[i]);
    D out=localCurl_.transpose()*local;
    Sum(out);
    return out;
  }

  // Factor the assembled system only on rank zero. The input contributions
  // come from all real leaf owners. The root solve is strictly the compact
  // multiplier reference for the native dispatch test. Production-scale
  // distributed sparse factorization needs its own implementation.
  void BuildMultiplier() {
    S mass=localBasis_.transpose()*localBasis_;
    if(fault_=="cross") {
      for(int j=0;j<mass.outerSize();++j)
        for(S::InnerIterator i(mass,j);i;++i)
          if((i.row()<nv_)!=(i.col()<nv_)) i.valueRef()=0.;
      mass.prune(0.);
    }
    S part=mass+half_*half_*(localCurl_.transpose()*localCurl_);
    struct Entry {int row,col; double value;};
    std::vector<Entry> send;
    send.reserve(part.nonZeros());
    for(int j=0;j<part.outerSize();++j)
      for(S::InnerIterator i(part,j);i;++i) send.push_back({int(i.row()),j,i.value()});
    const int bytes=int(send.size()*sizeof(Entry));
    std::vector<int> counts(ranks_),offsets(ranks_);
    MPI_Gather(&bytes,1,MPI_INT,counts.data(),1,MPI_INT,0,MPI_GLOBAL_COMMUNICATOR);
    std::vector<Entry> received;
    if(rank_==0) {
      std::partial_sum(counts.begin(),counts.end()-1,offsets.begin()+1);
      received.resize((offsets.back()+counts.back())/sizeof(Entry));
    }
    MPI_Gatherv(send.data(),bytes,MPI_BYTE,received.data(),counts.data(),offsets.data(),
                MPI_BYTE,0,MPI_GLOBAL_COMMUNICATOR);
    if(rank_==0) {
      std::vector<Triplet> entries;
      entries.reserve(received.size()+2*h_.nonZeros());
      for(const auto& t:received) entries.emplace_back(t.row,t.col,t.value);
      for(int j=0;j<h_.outerSize();++j) for(S::InnerIterator i(h_,j);i;++i) {
        entries.emplace_back(nd_+i.row(),j,i.value());
        entries.emplace_back(j,nd_+i.row(),i.value());
      }
      assembled_.resize(nd_+h_.rows(),nd_+h_.rows());
      assembled_.setFromTriplets(entries.begin(),entries.end());
      multiplier_.compute(assembled_);
      Require(multiplier_.info()==Eigen::Success,"B1 saddle factor");
    }
  }

  D Solve(const D& rhs,int& columns) const {
    if(native_) {
      D result(nd_);
      if(rank_==0) {
        D extended=D::Zero(assembled_.rows());
        extended.head(nd_)=rhs;
        D answer=multiplier_.solve(extended);
        Require(multiplier_.info()==Eigen::Success && answer.allFinite(),"B1 saddle solve");
        result=answer.head(nd_);
      }
      MPI_Bcast(result.data(),nd_,MPI_DOUBLE,0,MPI_GLOBAL_COMMUNICATOR);
      return result;
    }
    // Use the identical SPD extension tested in the sparse study:
    // A_p = P A P + (I-P). A purely singular projected action can
    // accumulate inadmissible roundoff in the residual on the edge
    // source and stall. Unit action on the excluded directions removes
    // that numerical null space. The final field is still projected.
    const auto action=[&](const D& r) -> D {
      const D physical=Project(r);
      return Project(Mass(physical)+half_*half_*Transpose(Curl(physical)))+r-physical;
    };
    const auto precondition=[&](const D& r) -> D {
      const D physical=Project(r);
      return Project(physical.cwiseQuotient(diagonal_))+r-physical;
    };
    const D load=Project(rhs);
    D r=load,x=D::Zero(nd_),z=precondition(r),p=z;
    double inner=r.dot(z);
    const double target=1.e-13*load.norm();
    while(r.norm()>target && columns<1024) {
      const D ap=action(p);
      const double denominator=p.dot(ap);
      Require(denominator>0. && inner>0.,"B1 projected CG not positive");
      const double alpha=inner/denominator;
      x+=alpha*p;
      r-=alpha*ap;
      ++columns;
      // Recompute periodically and before accepting any recursive
      // residual. A restarted direction builds on the current field.
      const bool refresh=columns%96==0 || r.norm()<=target;
      if(refresh) {
        r=load-action(x);
        if(r.norm()<=target) break;
      }
      z=precondition(r);
      const double next=r.dot(z);
      p=refresh ? z : (z+(next/inner)*p).eval();
      inner=next;
    }
    Require(columns<1024,"B1 projected CG exhausted");
    return Project(x);
  }

  void BuildSpace(int wall) {
    // Nodes on the wall have no perturbation vector or scalar
    // coefficients. Prescribed scalar values still contribute to the
    // separately evaluated affine wall lift and full charge ledger.
    scalar_.assign(mesh_.nodes.size(),-1);
    for(std::size_t i=0;i<mesh_.nodes.size();++i) {
      const auto& key=mesh_.nodes[i];
      if(std::all_of(key.begin(),key.end(),[wall](int x){return x>0 && x<wall;})) {
        scalar_[i]=int(root_.size());
        root_.push_back(std::sqrt(mesh_.volume[3*i]));
      }
    }
    nv_=3*int(root_.size());
    nd_=4*int(root_.size());
    std::vector<Triplet> shape,curl,divergence;
    int cell=0,row=0;
    for(std::size_t l=0;l<leaves_.size();++l) {
      const auto& leaf=leaves_[l];
      if(std::all_of(leaf.lower.begin(),leaf.lower.end(),[&](int x){return x>0 && x+leaf.width<wall;})) {
        for(unsigned c=0;c<8;++c)
          for(const auto& [node,w]:mesh_.CornerTrace(l)[c]) if(scalar_[node]>=0) {
            const int j=scalar_[node];
            for(int d=0;d<3;++d)
              divergence.emplace_back(row,3*j+d,w*(c>>d&1 ? 1. : -1.)/(4*tick_*leaf.width*root_[j]));
          }
        ++row;
      }
    }
    allH_.resize(row,nd_);
    allH_.setFromTriplets(divergence.begin(),divergence.end());
    // Pivot the transpose so pivot indices select independent cell rows.
    // Audit constraints against the full matrix, including dependent rows.
    Eigen::SparseQR<S,Eigen::COLAMDOrdering<int>> qr;
    qr.setPivotThreshold(1.e-12);
    S ht=allH_.transpose();
    qr.compute(ht);
    Require(qr.info()==Eigen::Success && qr.rank()>0,"B1 rank revealing QR");
    S transformed=ht*qr.colsPermutation();
    h_=transformed.leftCols(qr.rank()).transpose();
    S gram=h_*h_.transpose();
    constraintFactor_.compute(gram);
    Require(constraintFactor_.info()==Eigen::Success,"B1 constraint Gram factor");
    for(auto l:owned_) {
      const double scale=std::sqrt(mesh_.CellVolume(l)/8.);
      int q=0;
      for(double x:gauss_) for(double y:gauss_) for(double z:gauss_) {
        Sample(l,{x,y,z},scale,[&](int d,int col,double w){
          shape.emplace_back(24*cell+3*q+d,col,w);
        });
        ++q;
      }
      for(int d=0;d<3;++d)
        for(const auto& [i,w]:mesh_.CurlRows(l)[d]) if(scalar_[i/3]>=0) {
          const int j=scalar_[i/3];
          curl.emplace_back(3*cell+d,3*j+i%3,w*std::sqrt(mesh_.CellVolume(l))/root_[j]);
        }
      ++cell;
    }
    localBasis_.resize(24*owned_.size(),nd_);
    localBasis_.setFromTriplets(shape.begin(),shape.end());
    localCurl_.resize(3*owned_.size(),nd_);
    localCurl_.setFromTriplets(curl.begin(),curl.end());
    diagonal_=D::Zero(nd_);
    for(int j=0;j<nd_;++j) {
      diagonal_[j]=localBasis_.col(j).squaredNorm()+half_*half_*localCurl_.col(j).squaredNorm();
    }
    Sum(diagonal_);
    e_=D::Zero(nd_);
    b_=D::Zero(3*leaves_.size());
  }

  std::size_t Find(const Vec& x) const {
    for(std::size_t l=0;l<leaves_.size();++l) {
      const auto lo=Lower(l);
      bool inside=true;
      for(int d=0;d<3;++d) inside&=x[d]>=lo[d] && x[d]<=lo[d]+tick_*leaves_[l].width;
      if(inside) return l;
    }
    throw std::runtime_error("B1 pulse leaves physical chart");
  }

  void Deposit(const Vec& start,const Vec& finish,double sign) {
    // Integrate the prescribed path at three Gauss points between every
    // crossed cell plane. The interior gradient trace is at most
    // quadratic in the path parameter and its adjoint deposits exactly
    // the difference of endpoint hat charges. Each segment belongs to
    // its containing leaf owner. Particle displacement is never called.
    constexpr std::array<double,3> gp{.11270166537925831148,.5,.88729833462074168852};
    constexpr std::array<double,3> gw{5./18,4./9,5./18};
    std::vector<double> cuts{0.,1.};
    Vec dx{};
    for(int d=0;d<3;++d) {
      dx[d]=finish[d]-start[d];
      if(dx[d]==0.) continue;
      for(std::size_t l=0;l<leaves_.size();++l) {
        for(int s:{0,1}) {
          const double t=(Lower(l)[d]+s*tick_*leaves_[l].width-start[d])/dx[d];
          if(t>0. && t<1.) cuts.push_back(t);
        }
      }
    }
    std::sort(cuts.begin(),cuts.end());
    cuts.erase(std::unique(cuts.begin(),cuts.end()),cuts.end());
    const auto point=[&](double t) {return Vec{start[0]+t*dx[0],start[1]+t*dx[1],start[2]+t*dx[2]};};
    impulse_=D::Zero(nd_);
    int segments=0,hangingFault=0;
    for(std::size_t i=1;i<cuts.size();++i) {
      const auto l=Find(point(.5*(cuts[i-1]+cuts[i])));
      if(std::find(owned_.begin(),owned_.end(),l)==owned_.end()) continue;
      ++segments;
      const auto lo=Lower(l);
      for(int q=0;q<3;++q) {
        const double length=cuts[i]-cuts[i-1], width=tick_*leaves_[l].width;
        auto u=point(cuts[i-1]+length*gp[q]);
        for(int d=0;d<3;++d) u[d]=(u[d]-lo[d])/width;
        Sample(l,u,sign*fourPi*length*gw[q],[&](int d,int j,double w){impulse_[j]+=dx[d]*w;});
        if(fault_=="hanging") {
          std::array<double,8> w{};
          std::array<Vec,8> g{};
          Shape(u,width,w,g);
          for(int c=0;c<8;++c) {
            const auto& p=mesh_.CornerTrace(l)[c];
            if(p.size()<2) continue;
            for(const auto& [node,value]:p) if(scalar_[node]>=0) {
              const double dw=dx[0]*g[c][0]+dx[1]*g[c][1]+dx[2]*g[c][2];
              if(dw==0.) continue;
              impulse_[nv_+scalar_[node]]-=sign*fourPi*length*gw[q]*value*dw;
              ++hangingFault;
              break;
            }
          }
        }
      }
    }
    MPI_Allreduce(MPI_IN_PLACE,&segments,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    MPI_Allreduce(MPI_IN_PLACE,&hangingFault,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    Require(segments==int(cuts.size())-1,"B1 deposited path lost segments");
    Require(fault_!="hanging" || hangingFault>0,"B1 hanging fault made no change");
    Sum(impulse_);
    charge_=D::Zero(mesh_.nodes.size());
    for(int end=0;end<2;++end) {
      const auto x=end ? finish : start;
      const auto l=Find(x);
      const auto lo=Lower(l);
      Vec u{};
      for(int d=0;d<3;++d) u[d]=(x[d]-lo[d])/(tick_*leaves_[l].width);
      std::array<double,8> w{};
      std::array<Vec,8> g{};
      Shape(u,tick_*leaves_[l].width,w,g);
      for(int c=0;c<8;++c)
        for(auto [node,p]:mesh_.CornerTrace(l)[c]) charge_[node]+=sign*(end ? 1. : -1.)*p*w[c];
    }
    Require(std::abs(charge_.sum())<=1.e-13,"B1 lost wall charge in inventory");
    if(fault_=="impulse") impulse_.setZero();
  }

  void Export(int count) {
    // The independent Python oracle uses a centred [-16,16] box, with
    // integer units 16/N. Store the actual production trace and ordering.
    std::ofstream out("b1-chart.tsv");
    out<<std::setprecision(17);
    const double factor=count/16.;
    for(std::size_t j=0;j<mesh_.nodes.size();++j) {
      out<<"N";
      for(int d=0;d<3;++d) out<<' '<<(origin_[d]+mesh_.nodes[j][d]*tick_-16.)*factor;
      out<<' '<<mesh_.volume[3*j]<<'\n';
    }
    for(std::size_t l=0;l<leaves_.size();++l) {
      out<<"L";
      const auto lo=Lower(l);
      for(int d=0;d<3;++d) out<<' '<<(lo[d]-16.)*factor;
      out<<' '<<tick_*leaves_[l].width*factor<<'\n';
    }
    for(std::size_t l=0;l<leaves_.size();++l) {
      for(int c=0;c<8;++c)
        for(auto [j,w]:mesh_.CornerTrace(l)[c]) out<<"P "<<8*l+c<<' '<<j<<' '<<w<<'\n';
      for(int d=0;d<3;++d)
        for(auto [j,w]:mesh_.CurlRows(l)[d]) if(w!=0.) out<<"C "<<3*l+d<<' '<<j<<' '<<w<<'\n';
    }
    out.close();
    Require(bool(out),"B1 unable to write actual geometry");
  }

public:
  Advance(const N::Operator& mesh,const std::vector<N::Leaf>& leaves,
          std::vector<std::size_t> owned,double tick,int wall,Vec origin,
          Vec background,double dt,bool native,const PulseSpecification& spec)
    :mesh_(mesh),leaves_(leaves),owned_(std::move(owned)),tick_(tick),dt_(dt),half_(dt/2),
     origin_(origin),background_(background),native_(native),fault_(spec.fault) {
    MPI_Comm_rank(MPI_GLOBAL_COMMUNICATOR,&rank_);
    MPI_Comm_size(MPI_GLOBAL_COMMUNICATOR,&ranks_);
    BuildSpace(wall);
    if(native_) BuildMultiplier();
    Deposit(spec.start,spec.finish,spec.sign);
    if(rank_==0) {
      Export(spec.coarseCount);
      history_.open("b1-history.tsv");
      history_<<std::setprecision(17);
      history_<<"META "<<(native_?"native":"composite")<<' '<<ranks_<<' '<<dt_
              <<' '<<nv_<<' '<<h_.rows()<<' '<<spec.sign<<' '<<fault_<<'\n';
      history_<<"PATH";
      for(double x:spec.start) history_<<' '<<x-16.;
      for(double x:spec.finish) history_<<' '<<x-16.;
      history_<<'\n';
      Record("Q",charge_);
      Record("I",impulse_);
      // The lift is an affine scalar potential on all wall masters,
      // including the normal coordinate. It is static and curl free,
      // and the evolution below carries only the perturbation fields.
      D trace(mesh_.nodes.size());
      for(std::size_t j=0;j<mesh_.nodes.size();++j) {
        trace[j]=0.;
        for(int d=0;d<3;++d)
          trace[j]-=background_[d]*(origin_[d]+tick_*mesh_.nodes[j][d]-16.);
      }
      if(fault_=="lift") trace.setZero();
      Record("LIFT",trace);
    }
  }

  void Record(const char* name,const D& data) {
    history_<<name;
    for(Eigen::Index i=0;i<data.size();++i) history_<<' '<<data[i];
    history_<<'\n';
  }

  void Step() {
    Require(step_<9,"B1 pulse window exceeded");
    D j=D::Zero(nd_);
    if(step_==0) j=impulse_;
    const D rhs=Mass(e_)+half_*Transpose(b_)-.5*j;
    int columns=0;
    const D midpoint=Solve(rhs,columns);
    const D action=Mass(midpoint)+half_*half_*Transpose(Curl(midpoint));
    const double residual=Project(action-rhs).norm()/std::max(Project(rhs).norm(),1.e-300);
    Require(std::isfinite(residual) && residual<=1.e-11,"B1 true projected residual");
    e_=2.*midpoint-e_;
    b_-=dt_*Curl(midpoint);
    ++step_;
    if(rank_==0) {
      history_<<"STEP "<<step_<<' '<<columns<<' '<<residual<<'\n';
      Record("E",e_);
      Record("B",b_);
      history_.flush();
      Require(bool(history_),"B1 unable to publish enriched fields");
    }
  }
};
}
