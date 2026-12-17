#pragma once

// Linked, body-free B1 compatibility fixture. Include this after PIC/MPI
// declarations only in the opt-in AMPS_B1_PRESCRIBED_PULSE build. The
// field coefficients below are a new space and have no representation in
// the legacy corner E buffers. The loaded card evaluates the gradient on
// the owning leaf and gives that sample to the ordinary Lapenta mover.
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <numeric>
#include <sstream>
#include <vector>

namespace B1Pulse {
namespace N=CompositeNodal;
using D=Eigen::VectorXd;
using S=Eigen::SparseMatrix<double>;
using Triplet=Eigen::Triplet<double>;
using Vec=N::Vector;

// A marker belongs to exactly one real leaf at the launch epoch. Its
// represented charge includes the current AMR block weight. Magnetic
// field and drift use the old epoch, and the electric lift is constant.
struct Marker {
  long slot;
  std::size_t leaf;
  double charge,mass,representedCharge;
  Vec position,velocity,magnetic,shift;
  std::uint64_t id=0;
  Vec electric{},pushedVelocity{};
  bool sampled=false,pushed=false;
};

struct ChargeSample {
  std::uint64_t id;
  std::size_t leaf;
  double charge;
  Vec position;
};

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
  Eigen::SparseLU<S> pivotedConstraint_;
  bool pivotedProjection_=false;
  Eigen::SparseLU<S> multiplier_;
  D e_, b_, impulse_, charge_, diagonal_,massDiagonal_;
  unsigned step_=0;
  std::ofstream history_;
  std::ofstream ownership_,ledger_;
  std::vector<Marker> markers_;
  std::unordered_map<long,std::size_t> markerBySlot_;
  AMPS::GMRES::Workspace workspace_;
  Vec guide_{};
  D midpoint_,usedCurrent_,laboratoryCurrent_;
  D oldCharge_,oldDelta_,omission_;
  const bool inventory_=false;
  double chartHalf_=16.;
  bool windScale_=false;
  S wallBasis_;
  // Optional vacuum sphere fixture. A prescribed marker is advanced on
  // the registered clock, independent of the electric field being tested.
  // Once absorbed its position and charge remain at the first contact.
  struct PrescribedMarker {
    double charge;
    Vec launch,velocity,shift,current;
    bool retained=false;
    double contactTime=0.;
  };
  bool sphere_=false;
  unsigned sphereFlight_=0;
  unsigned sphereQuietSteps_=8;
  std::string sphereSource_;
  std::vector<PrescribedMarker> prescribed_;
  D sphereWall_,sphereLift_;
  bool spherePreserveScalar_=false;
  Eigen::SimplicialLDLT<S> sphereScalarFactor_;
  D sphereQuietLoad_;
  std::string sphereCheckpoint_;
  unsigned sphereSaveStep_=0;
  int columns_=0;
  double residual_=0.;
  static constexpr double fourPi=4.*3.141592653589793238462643383279502884;
  static constexpr std::array<double,2> gauss_{.21132486540518711775,.78867513459481288225};

  static void Require(bool condition,const char* what) {
    if(!condition) throw std::runtime_error(what);
  }

  double CenteredCoordinate(double x,int axis) const {
    return x-origin_[axis]-chartHalf_;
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

  D ConstraintMultiplier(const D& x) const {
    const D constraint=h_*x;
    if(pivotedProjection_) return pivotedConstraint_.solve(constraint);
    return constraintFactor_.solve(constraint);
  }

  D Project(const D& x) const {
    return x-h_.transpose()*ConstraintMultiplier(x);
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
  void BuildMultiplier(const S* response=nullptr) {
    S mass=localBasis_.transpose()*localBasis_;
    if(fault_=="cross") {
      for(int j=0;j<mass.outerSize();++j)
        for(S::InnerIterator i(mass,j);i;++i)
          if((i.row()<nv_)!=(i.col()<nv_)) i.valueRef()=0.;
      mass.prune(0.);
    }
    S part=mass+half_*half_*(localCurl_.transpose()*localCurl_);
    if(response) part+=fourPi*half_*(*response);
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
      if(!windScale_) {
        multiplier_.compute(assembled_);
        Require(multiplier_.info()==Eigen::Success,"B1 saddle factor");
      }
    }
  }

  D Solve(const D& rhs,int& columns) {
    if(native_) {
      D result(nd_);
      if(rank_==0) {
        D extended=D::Zero(assembled_.rows());
        extended.head(nd_)=rhs;
        D answer;
        if(windScale_) {
          // The exact constraint elimination P = I-H^T(HH^T)^-1 H
          // keeps the Arnoldi basis in the physical electric space.
          // Apply A using the assembled native electric rows, including
          // the full particle response. The unit action on the excluded
          // space prevents small projection errors from creating null
          // directions inside GMRES. Refresh diag(A) from this step's
          // particle response and project its inverse on both sides.
          // The constraint Gram is fixed for the life of the mesh.
          using AMPS::GMRES::Vector;
          const S electric=assembled_.topLeftCorner(nd_,nd_);
          const D diagonal=electric.diagonal();
          Require((diagonal.array()>0.).all(),"B1 nonpositive electric diagonal");
          const auto projected=[&](const D& x) -> D {
            const D free=Project(x);
            return Project(electric*free)+x-free;
          };
          const auto apply=[&](const Vector& in,Vector& out) {
            Eigen::Map<D>(out.data(),nd_)=projected(Eigen::Map<const D>(in.data(),nd_));
          };
          const auto precondition=[&](const Vector& in,Vector& out) {
            const Eigen::Map<const D> r(in.data(),nd_);
            const D free=Project(r);
            Eigen::Map<D>(out.data(),nd_)=Project(free.cwiseQuotient(diagonal))+r-free;
          };
          const D load=Project(rhs);
          Vector x(nd_,0.),r(nd_);
          workspace_.Prepare(nd_,60,false);
          const double target=2.e-13*load.norm();
          for(int call=0;call<5;++call) {
            const D defect=load-projected(Eigen::Map<const D>(x.data(),nd_));
            if(defect.norm()<=target) break;
            Eigen::Map<D>(r.data(),nd_)=defect;
            const auto cycle=AMPS::GMRES::SolveCycle(r,x,60,.5*target,{},false,workspace_,
                                       apply,precondition,[](double*,int){},defect.norm());
            Require(cycle.stop!=AMPS::GMRES::Stop::NonFinite,"B1 saddle GMRES nonfinite");
            columns+=cycle.columns;
          }
          // Recover the multiplier from the electric residual normal to
          // the constraint. Reapply the original assembled saddle rows
          // with both returned blocks before accepting the physical step.
          answer.resize(extended.size());
          answer.head(nd_)=Project(Eigen::Map<const D>(x.data(),nd_));
          answer.tail(h_.rows())=ConstraintMultiplier(rhs-electric*answer.head(nd_));
          const double residual=(extended-assembled_*answer).norm();
          std::printf("B1_NATIVE_PROJECTED columns=%d residual=%.17g scale=%.17g\n",
                      columns,residual,extended.norm());
          Require(answer.allFinite() &&
                  residual<=1.e-11*extended.norm(),
                  "B1 saddle true residual at column cap");
        } else {
          answer=multiplier_.solve(extended);
          Require(multiplier_.info()==Eigen::Success && answer.allFinite(),"B1 saddle solve");
        }
        result=answer.head(nd_);
      }
      if(windScale_) MPI_Bcast(&columns,1,MPI_INT,0,MPI_GLOBAL_COMMUNICATOR);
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

  void BuildSpace(int wall,bool periodic=false) {
    chartHalf_=tick_*wall/2.;
    // Nodes on the wall have no perturbation vector or scalar
    // coefficients. Prescribed scalar values still contribute to the
    // separately evaluated affine wall lift and full charge ledger.
    scalar_.assign(mesh_.nodes.size(),-1);
    for(std::size_t i=0;i<mesh_.nodes.size();++i) {
      const auto& key=mesh_.nodes[i];
      if(periodic || std::all_of(key.begin(),key.end(),[wall](int x){return x>0 && x<wall;})) {
        scalar_[i]=int(root_.size());
        root_.push_back(std::sqrt(mesh_.volume[3*i]));
      }
    }
    nv_=3*int(root_.size());
    nd_=4*int(root_.size());
    std::vector<Triplet> shape,curl,divergence,wallShape;
    int cell=0,row=0;
    for(std::size_t l=0;l<leaves_.size();++l) {
      const auto& leaf=leaves_[l];
      if(periodic || std::all_of(leaf.lower.begin(),leaf.lower.end(),[&](int x){return x>0 && x+leaf.width<wall;})) {
        for(unsigned c=0;c<8;++c)
          for(const auto& [node,w]:mesh_.CornerTrace(l)[c]) if(scalar_[node]>=0) {
            const int j=scalar_[node];
            for(int d=0;d<3;++d)
              divergence.emplace_back(row,3*j+d,w*(c>>d&1 ? 1. : -1.)/(4*tick_*leaf.width*root_[j]));
          }
        ++row;
      }
    }
    if(periodic) {
      // A constant scalar potential has zero physical gradient on the
      // torus. Remove that null direction using integral(phi) / volume
      // = 0. The Q1 lumped volumes integrate each scalar hat exactly.
      // This row is disjoint from the vector divergence rows, so it
      // preserves all three physical uniform electric harmonics.
      const double volume=std::pow(tick_*wall,3);
      for(std::size_t n=0;n<root_.size();++n)
        divergence.emplace_back(row,nv_+n,mesh_.volume[3*n]/volume);
      ++row;
    }
    allH_.resize(row,nd_);
    allH_.setFromTriplets(divergence.begin(),divergence.end());
    S ht=allH_.transpose();
    bool selected=false;
    if(windScale_) {
      // Many full wind charts already have independent divergence rows.
      // Try the physical Gram before searching for a smaller basis.
      h_=allH_;
      S gram=h_*ht;
      constraintFactor_.compute(gram);
      selected=constraintFactor_.info()==Eigen::Success &&
               constraintFactor_.vectorD().allFinite() &&
               (constraintFactor_.vectorD().array()>0.).all();
      if(selected && rank_==0)
        std::printf("B1_ROW_SELECTION rows=%d independent=%d omitted=0 certified=1 min_pivot=%.17g\n",
                    row,row,constraintFactor_.vectorD().minCoeff());
      if(!selected) {
        // Pivoting can recover a numerically usable full Gram when an
        // unpivoted LDLT meets a small or negative pivot. Certify the
        // synthesis and reapplication of the projector before using it.
        pivotedConstraint_.compute(gram);
        pivotedProjection_=pivotedConstraint_.info()==Eigen::Success;
        for(int wave=1;pivotedProjection_ && wave<=3;++wave) {
          D probe(nd_);
          for(int j=0;j<nd_;++j) probe[j]=std::sin((j+1.)*.137*wave);
          const D projected=Project(probe);
          pivotedProjection_=projected.allFinite() &&
              (h_*projected).norm()<=1.e-11*(h_*probe).norm() &&
              (Project(projected)-projected).norm()<=1.e-11*probe.norm();
        }
        selected=pivotedProjection_;
        if(rank_==0)
          std::printf("B1_PIVOTED_PROJECTION rows=%d certified=%d\n",row,int(selected));
      }
    }
    if(windScale_ && !selected) {
      // Use shifted sparse LDLT only to propose independent rows. The
      // shift is never applied to the physical projection. Refactor
      // the original Gram and verify each omitted row against its span.
      // This avoids the fill of a sparse QR on the entire wind chart
      // when the much smaller Gram gives a certified selection.
      S candidateGram=allH_*ht;
      const double scale=candidateGram.diagonal().maxCoeff();
      for(int i=0;i<row;++i) candidateGram.coeffRef(i,i)+=2.e-14*scale;
      const Eigen::SimplicialLDLT<S> selector(candidateGram);
      if(selector.info()==Eigen::Success && selector.vectorD().allFinite()) {
        const auto& permutation=selector.permutationP();
        const D pivots=selector.vectorD();
        std::vector<Triplet> retained;
        std::vector<int> omitted;
        int n=0;
        for(int j=0;j<row;++j) {
          const int pivot=permutation.size() ? permutation.indices()[j] : j;
          if(pivots[pivot]<=1.e-9*scale) {
            omitted.push_back(j);
            continue;
          }
          for(S::InnerIterator entry(ht,j);entry;++entry)
            retained.emplace_back(n,entry.row(),entry.value());
          ++n;
        }
        if(n>0) {
          h_.resize(n,nd_);
          h_.setFromTriplets(retained.begin(),retained.end());
          const S originalGram=h_*h_.transpose();
          constraintFactor_.compute(originalGram);
          selected=constraintFactor_.info()==Eigen::Success &&
                   (constraintFactor_.vectorD().array()>0.).all();
          for(int j:omitted) {
            if(!selected) break;
            const D original=ht.col(j);
            const D remainder=Project(original);
            selected=remainder.norm()<=1.e-11*original.norm();
          }
          if(rank_==0) std::printf("B1_ROW_SELECTION rows=%d independent=%d omitted=%zu certified=%d\n",
                                  row,n,omitted.size(),int(selected));
        }
      }
    }
    if(!selected) {
      // Pivot the transpose so pivot indices select independent cell
      // rows. The compact path retains its original numerical selection.
      Eigen::SparseQR<S,Eigen::COLAMDOrdering<int>> qr;
      qr.setPivotThreshold(1.e-12);
      qr.compute(ht);
      Require(qr.info()==Eigen::Success && qr.rank()>0,"B1 rank revealing QR");
      S transformed=ht*qr.colsPermutation();
      h_=transformed.leftCols(qr.rank()).transpose();
    }
    S gram=h_*h_.transpose();
    if(!pivotedProjection_) {
      constraintFactor_.compute(gram);
      Require(constraintFactor_.info()==Eigen::Success,"B1 constraint Gram factor");
    }
    for(auto l:owned_) {
      const double scale=std::sqrt(mesh_.CellVolume(l)/8.);
      int q=0;
      for(double x:gauss_) for(double y:gauss_) for(double z:gauss_) {
        Sample(l,{x,y,z},scale,[&](int d,int col,double w){
          shape.emplace_back(24*cell+3*q+d,col,w);
        });
        if(inventory_ || sphere_) {
          std::array<double,8> w{};
          std::array<Vec,8> g{};
          Shape({x,y,z},tick_*leaves_[l].width,w,g);
          for(int c=0;c<8;++c)
            for(const auto& [node,trace]:mesh_.CornerTrace(l)[c]) if(scalar_[node]<0)
              for(int d=0;d<3;++d)
                wallShape.emplace_back(24*cell+3*q+d,node,g[c][d]*trace*scale);
        }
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
    if(inventory_ || sphere_) {
      wallBasis_.resize(localBasis_.rows(),mesh_.nodes.size());
      wallBasis_.setFromTriplets(wallShape.begin(),wallShape.end());
    }
    localCurl_.resize(3*owned_.size(),nd_);
    localCurl_.setFromTriplets(curl.begin(),curl.end());
    diagonal_=D::Zero(nd_);
    massDiagonal_=D::Zero(nd_);
    for(int j=0;j<nd_;++j) {
      diagonal_[j]=localBasis_.col(j).squaredNorm()+half_*half_*localCurl_.col(j).squaredNorm();
      massDiagonal_[j]=localBasis_.col(j).squaredNorm();
    }
    Sum(diagonal_);
    Sum(massDiagonal_);
    e_=D::Zero(nd_);
    b_=D::Zero(3*leaves_.size());
    if(periodic) {
      D probe=D::Zero(nd_);
      probe.tail(nd_-nv_).setOnes();
      Require((localBasis_*probe).norm()<=1.e-12*probe.norm(),
              "B1 torus constant potential has a physical gradient");
      // The Euclidean projector removes the normal of the integral
      // constraint, which is the volume vector on a mixed mesh. The
      // constant potential itself is the gradient kernel. These
      // directions coincide only when all nodal volumes are equal.
      for(std::size_t n=0;n<root_.size();++n) probe[nv_+n]=mesh_.volume[3*n];
      Require(Project(probe).norm()<=1.e-12*probe.norm(),"B1 torus scalar gauge normal");
      for(int d=0;d<3;++d) {
        probe.setZero();
        for(std::size_t n=0;n<root_.size();++n) probe[3*n+d]=root_[n];
        Require((Project(probe)-probe).norm()<=1.e-12*probe.norm() &&
                Curl(probe).norm()<=1.e-12*probe.norm(),"B1 torus constant electric harmonic");
      }
      if(rank_==0)
        std::printf("B1_TORUS_GAUGE masters=%zu constraints=%lld constant_harmonics=3\n",
                    root_.size(),static_cast<long long>(h_.rows()));
    }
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

  D PathImpulse(const Vec& start,const Vec& finish,double sign,
                const Vec* transported=nullptr) {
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
    D impulse=D::Zero(nd_);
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
        Sample(l,u,sign*fourPi*length*gw[q],[&](int d,int j,double w){
          impulse[j]+=(transported ? (*transported)[d] : dx[d])*w;
        });
        if(fault_=="hanging") {
          std::array<double,8> w{};
          std::array<Vec,8> g{};
          Shape(u,width,w,g);
          for(int c=0;c<8;++c) {
            const auto& p=mesh_.CornerTrace(l)[c];
            if(p.size()<2) continue;
            for(const auto& [node,value]:p) if(scalar_[node]>=0) {
              const auto& travel=transported ? *transported : dx;
              const double dw=travel[0]*g[c][0]+travel[1]*g[c][1]+travel[2]*g[c][2];
              if(dw==0.) continue;
              impulse[nv_+scalar_[node]]-=sign*fourPi*length*gw[q]*value*dw;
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
    Require(fault_!="hanging" || sphere_ || hangingFault>0,"B1 hanging fault made no change");
    Sum(impulse);
    return impulse;
  }

  void Scatter(D& charge,const Vec& x,double amount,bool local=false) const {
    const auto l=Find(x);
    if(local && std::find(owned_.begin(),owned_.end(),l)==owned_.end()) return;
    const auto lo=Lower(l);
    Vec u{};
    for(int d=0;d<3;++d) u[d]=(x[d]-lo[d])/(tick_*leaves_[l].width);
    std::array<double,8> w{};
    std::array<Vec,8> g{};
    Shape(u,tick_*leaves_[l].width,w,g);
    for(int c=0;c<8;++c)
      for(auto [node,p]:mesh_.CornerTrace(l)[c]) charge[node]+=amount*p*w[c];
  }

  void Deposit(const Vec& start,const Vec& finish,double sign) {
    impulse_=PathImpulse(start,finish,sign);
    charge_=D::Zero(mesh_.nodes.size());
    Scatter(charge_,start,-sign);
    Scatter(charge_,finish,sign);
    Require(std::abs(charge_.sum())<=1.e-13,"B1 lost wall charge in inventory");
    if(fault_=="impulse") impulse_.setZero();
  }

  void InitializeSphere(const char* filename) {
    // The shell deck carries independent quadrature points and a fixed
    // scalar Dirichlet trace. It contains no interior electric solution.
    std::ifstream input(filename);
    std::string mode;
    int count=0;
    input>>mode>>count;
    Require(bool(input) && count>0,"B1 invalid prescribed sphere input");
    D charge=D::Zero(mesh_.nodes.size());
    sphereWall_=charge;
    if(mode=="shell") {
      for(int i=0;i<count;++i) {
        Vec point{}; double q=0.;
        input>>point[0]>>point[1]>>point[2]>>q;
        Require(bool(input),"B1 incomplete shell quadrature");
        Scatter(charge,point,q,true);
      }
      int walls=0;
      input>>walls;
      std::vector<bool> seen(mesh_.nodes.size());
      std::map<N::Point,std::size_t> byPosition;
      for(std::size_t i=0;i<mesh_.nodes.size();++i) byPosition.emplace(mesh_.nodes[i],i);
      for(int i=0;i<walls;++i) {
        N::Point key{};
        double potential=0.;
        input>>key[0]>>key[1]>>key[2]>>potential;
        // Compact input coordinates are physical NORM integers. Resolve
        // them on the actual chart before consulting any local index.
        for(int d=0;d<3;++d) key[d]=static_cast<int>((key[d]-origin_[d])/tick_);
        const auto at=byPosition.find(key);
        Require(bool(input) && at!=byPosition.end() && scalar_[at->second]<0 &&
                !seen[at->second],"B1 invalid shell wall trace");
        const auto node=at->second;
        seen[node]=true;
        sphereWall_[node]=-potential;
      }
      Require(walls==charge.size()-nd_+nv_,"B1 incomplete shell wall trace");
    } else {
      Require(mode=="delivery","B1 unknown prescribed sphere mode");
      input>>sphereFlight_>>sphereSource_;
      Require(sphereFlight_>0 && sphereFlight_<=16 &&
              (sphereSource_=="lab" || sphereSource_=="relative" || sphereSource_=="split"),
              "B1 invalid prescribed contact clock or source");
      for(int i=0;i<count;++i) {
        PrescribedMarker marker{};
        input>>marker.charge;
        for(auto* value:{&marker.launch,&marker.velocity,&marker.shift})
          for(double& x:*value) input>>x;
        Require(bool(input),"B1 incomplete prescribed contact");
        marker.current=marker.launch;
        Scatter(charge,marker.launch,marker.charge,true);
        prescribed_.push_back(marker);
      }
    }
    Sum(charge);
    charge_=charge;
    // Solve the scalar Poisson problem for the initial source. Stored
    // scalar coefficients are -phi because the test functions are +grad(w).
    // The wall gradient contributes to the RHS but is time independent.
    // Assemble on all leaves only here, for the compact verifier.
    const auto gradient=localBasis_.rightCols(nd_-nv_);
    const D wallSamples=wallBasis_*sphereWall_;
    sphereLift_=localBasis_.transpose()*wallSamples;
    Sum(sphereLift_);
    std::vector<Triplet> entries;
    for(std::size_t l=0;l<leaves_.size();++l) {
      const double scale=std::sqrt(mesh_.CellVolume(l)/8.);
      for(double x:gauss_) for(double y:gauss_) for(double z:gauss_) {
        std::array<std::vector<std::pair<int,double>>,3> row;
        Sample(l,{x,y,z},scale,[&](int d,int j,double value){
          if(j>=nv_) row[d].emplace_back(j-nv_,value);
        });
        for(const auto& component:row)
          for(const auto& [i,v]:component)
            for(const auto& [j,w]:component) entries.emplace_back(i,j,v*w);
      }
    }
    S stiffness(gradient.cols(),gradient.cols());
    stiffness.setFromTriplets(entries.begin(),entries.end());
    D rhs=-sphereLift_.tail(gradient.cols());
    for(Eigen::Index i=0;i<charge.size();++i) if(scalar_[i]>=0)
      rhs[scalar_[i]]-=fourPi*charge[i];
    sphereScalarFactor_.compute(stiffness);
    Require(sphereScalarFactor_.info()==Eigen::Success && (sphereScalarFactor_.vectorD().array()>0.).all(),
            "B1 sphere scalar stiffness rank");
    e_.tail(gradient.cols())=sphereScalarFactor_.solve(rhs);
    Require(e_.allFinite(),"B1 sphere nonfinite initial field");
  }

  D SphereImpulse() {
    D current=D::Zero(nd_);
    D live=D::Zero(mesh_.nodes.size()),body=live;
    const Vec centre{origin_[0]+chartHalf_,origin_[1]+chartHalf_,origin_[2]+chartHalf_};
    for(std::size_t id=0;id<prescribed_.size();++id) {
      auto& p=prescribed_[id];
      if(!p.retained && step_<sphereFlight_) {
        Vec finish{},relative{},contact{};
        for(int d=0;d<3;++d) finish[d]=p.launch[d]+(step_+1)*dt_*p.velocity[d];
        double fraction=1.;
        const auto kind=PIC::SphereContact::FirstContact(p.current.data(),finish.data(),
            centre.data(),4.,contact.data(),fraction);
        Require(kind==PIC::SphereContact::Kind::Entry || kind==PIC::SphereContact::Kind::None,
                "B1 unresolved first inward sphere contact");
        p.retained=kind==PIC::SphereContact::Kind::Entry;
        auto end=p.retained ? contact : finish;
        if(p.retained && fault_=="overshoot") end=finish;
        const double duration=dt_*(p.retained && fault_!="overshoot" ? fraction : 1.);
        for(int d=0;d<3;++d)
          relative[d]=end[d]-p.current[d]-(fault_=="reverse-shift" ? -1. : 1.)*duration*p.shift[d];
        if(!p.retained || fault_!="missing-terminal") {
          if(sphereSource_=="lab") current+=PathImpulse(p.current,end,p.charge);
          else {
            D used=PathImpulse(p.current,end,p.charge,&relative);
            if(sphereSource_=="split")
              used.tail(nd_-nv_)=PathImpulse(p.current,end,p.charge).tail(nd_-nv_);
            current+=used;
          }
        }
        p.current=p.retained ? contact : finish;
        if(p.retained) {
          p.contactTime=(step_+fraction)*dt_;
          if(rank_==0)
            history_<<"HIT "<<id<<' '<<p.contactTime<<' '<<contact[0]<<' '
                    <<contact[1]<<' '<<contact[2]<<' '<<p.charge<<'\n';
        }
      } else if(p.retained && step_>=sphereFlight_ && fault_=="stationary-current") {
        Vec fictitious=p.current;
        fictitious[0]+=dt_/4.;
        current+=PathImpulse(p.current,fictitious,p.charge);
      }
      Scatter(p.retained ? body : live,p.current,
              p.retained && fault_=="replay-charge" ? 2.*p.charge : p.charge,true);
    }
    Sum(live);
    Sum(body);
    if(spherePreserveScalar_ && step_>=sphereFlight_ && sphereQuietLoad_.size()==0) {
      sphereQuietLoad_=-sphereLift_.tail(nd_-nv_);
      for(Eigen::Index i=0;i<live.size();++i)
        if(scalar_[i]>=0) sphereQuietLoad_[scalar_[i]]-=fourPi*(live[i]+body[i]);
    }
    if(rank_==0) {
      Record("LIVE",live);
      Record("BODY",body);
      Record("I",current);
    }
    return current;
  }

  static std::uint64_t CheckpointChecksum(const std::string& bytes) {
    std::uint64_t hash=14695981039346656037ULL;
    for(unsigned char value:bytes) hash=(hash^value)*1099511628211ULL;
    return hash;
  }

  std::uint64_t CheckpointIdentity() const {
    // The compact chart is ordered by physical nodes and leaves on every
    // rank. Bind that ordering and the hanging-node traces to the stored
    // coefficient representation. Local owners and factor permutations
    // are rebuilt on the current MPI layout.
    std::ostringstream out;
    out<<std::setprecision(17)<<native_<<' '<<dt_<<' '<<tick_<<' '
       <<sphereFlight_<<' '<<sphereQuietSteps_<<' '<<spherePreserveScalar_<<' '
       <<sphereSource_<<' '<<nv_<<' '<<nd_<<'\n';
    for(double value:origin_) out<<value<<' ';
    out<<'\n';
    for(std::size_t i=0;i<mesh_.nodes.size();++i) {
      for(int place:mesh_.nodes[i]) out<<place<<' ';
      out<<scalar_[i]<<'\n';
    }
    for(std::size_t i=0;i<leaves_.size();++i) {
      for(int place:leaves_[i].lower) out<<place<<' ';
      out<<leaves_[i].width<<'\n';
      for(const auto& row:mesh_.CornerTrace(i)) {
        for(const auto& [node,weight]:row) out<<node<<' '<<weight<<' ';
        out<<'\n';
      }
    }
    for(const auto& p:prescribed_) {
      out<<p.charge<<' ';
      for(const auto& data:{p.launch,p.velocity,p.shift})
        for(double value:data) out<<value<<' ';
      out<<'\n';
    }
    return CheckpointChecksum(out.str());
  }

  void SaveSphereCheckpoint() const {
    // The prescribed fixture has one logical magnetic epoch. Write both
    // field coefficient vectors, the absolute step, and the endpoint and
    // contact status of each immutable marker. A quiet scalar RHS is
    // derived from these endpoints after resume.
    std::ostringstream payload;
    payload<<std::setprecision(17)<<CheckpointIdentity()<<' '<<step_<<' '
           <<e_.size()<<' '<<b_.size()<<' '<<prescribed_.size()<<'\n';
    for(const D* values:{&e_,&b_}) {
      for(Eigen::Index i=0;i<values->size();++i) payload<<(*values)[i]<<' ';
      payload<<'\n';
    }
    for(std::size_t i=0;i<prescribed_.size();++i) {
      const auto& p=prescribed_[i];
      payload<<i<<' '<<p.retained<<' '<<p.contactTime;
      for(double value:p.current) payload<<' '<<value;
      payload<<'\n';
    }
    const std::string bytes=payload.str();
    const std::string temporary=sphereCheckpoint_+".tmp";
    std::ofstream out(temporary,std::ios::binary);
    out<<"B1SphereCheckpoint 1 "<<bytes.size()<<' '<<CheckpointChecksum(bytes)<<'\n'<<bytes;
    out.close();
    Require(bool(out) && std::rename(temporary.c_str(),sphereCheckpoint_.c_str())==0,
            "B1 sphere checkpoint publication failed");
  }

  void LoadSphereCheckpoint(unsigned expectedStep) {
    std::ifstream in(sphereCheckpoint_,std::ios::binary);
    std::string magic,header;
    unsigned version=0;
    std::size_t size=0;
    std::uint64_t checksum=0;
    std::getline(in,header);
    std::istringstream metadata(header);
    metadata>>magic>>version>>size>>checksum;
    const std::size_t bound=512+32*(e_.size()+b_.size())+256*prescribed_.size();
    Require(bool(in) && bool(metadata) && magic=="B1SphereCheckpoint" && version==1 &&
            size>0 && size<=bound,"B1 invalid sphere checkpoint header");
    std::string bytes(size,'\0');
    in.read(bytes.data(),bytes.size());
    Require(bool(in) && in.peek()==std::char_traits<char>::eof() &&
            CheckpointChecksum(bytes)==checksum,"B1 sphere checkpoint checksum mismatch");
    std::istringstream state(bytes);
    std::uint64_t identity=0;
    unsigned restored=0;
    Eigen::Index electric=0,magnetic=0;
    std::size_t markers=0;
    state>>identity>>restored>>electric>>magnetic>>markers;
    Require(bool(state) && identity==CheckpointIdentity() && restored==expectedStep &&
            restored<=sphereFlight_+sphereQuietSteps_ && electric==e_.size() &&
            magnetic==b_.size() && markers==prescribed_.size(),
            "B1 incompatible sphere checkpoint identity or epoch");
    for(D* values:{&e_,&b_}) {
      for(Eigen::Index i=0;i<values->size();++i) state>>(*values)[i];
      Require(bool(state) && values->allFinite(),"B1 nonfinite sphere checkpoint fields");
    }
    for(std::size_t i=0;i<markers;++i) {
      auto& p=prescribed_[i];
      std::size_t key=0;
      state>>key>>p.retained>>p.contactTime;
      for(double& value:p.current) state>>value;
      Require(bool(state) && key==i && std::isfinite(p.contactTime) &&
              (p.retained ? p.contactTime>=0. && p.contactTime<=std::min(restored,sphereFlight_)*dt_
                          : p.contactTime==0.) &&
              std::all_of(p.current.begin(),p.current.end(),[](double x){return std::isfinite(x);}),
              "B1 invalid sphere checkpoint contact state");
    }
    Require((state>>std::ws).eof(),"B1 sphere checkpoint has trailing state");
    step_=restored;
  }

  void Export(int count) {
    // The independent Python oracle uses a centred [-16,16] box, with
    // integer units 16/N. Store the actual production trace and ordering.
    std::ofstream out("b1-chart.tsv");
    out<<std::setprecision(17);
    const double factor=count/chartHalf_;
    for(std::size_t j=0;j<mesh_.nodes.size();++j) {
      out<<"N";
      for(int d=0;d<3;++d) out<<' '<<(mesh_.nodes[j][d]*tick_-chartHalf_)*factor;
      out<<' '<<mesh_.volume[3*j]<<'\n';
    }
    for(std::size_t l=0;l<leaves_.size();++l) {
      out<<"L";
      const auto lo=Lower(l);
      for(int d=0;d<3;++d) out<<' '<<CenteredCoordinate(lo[d],d)*factor;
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
          Vec background,Vec guide,double dt,bool native,const LoadedSpecification& spec,
          bool periodic=false)
    :mesh_(mesh),leaves_(leaves),owned_(std::move(owned)),tick_(tick),dt_(dt),half_(dt/2),
     origin_(origin),background_(background),native_(native),fault_(spec.fault),guide_(guide),
     inventory_(spec.particleIdOffset>=0),windScale_(spec.coarseCount>8) {
    MPI_Comm_rank(MPI_GLOBAL_COMMUNICATOR,&rank_);
    MPI_Comm_size(MPI_GLOBAL_COMMUNICATOR,&ranks_);
    BuildSpace(wall,periodic);
    if(spec.initialElectric) {
      // Independent vector coefficients are sqrt(lumped volume) times
      // physical field samples. The grounded vector trace removes all
      // three wall components. The compact field then starts in ker(H);
      // the independent cavity oracle reconstructs the same projection
      // from physical flux constraints rather than using e_ as its seed.
      D physical=D::Zero(nd_);
      for(std::size_t i=0;i<mesh_.nodes.size();++i) if(scalar_[i]>=0) {
        Vec centred{};
        for(int d=0;d<3;++d)
          centred[d]=CenteredCoordinate(origin_[d]+tick_*mesh_.nodes[i][d],d);
        const auto seed=spec.initialElectric(centred);
        const int j=scalar_[i];
        for(int d=0;d<3;++d) physical[3*j+d]=root_[j]*seed[d];
      }
      e_=Project(physical);
      Require(e_.allFinite() && e_.norm()>0.,"B1 cavity initial field");
    }
    if(inventory_) {
      ownership_.open("b1-sources-"+std::to_string(rank_)+".tsv");
      ownership_<<std::setprecision(17)<<"META "<<ranks_<<' '<<dt_
                <<" 0.5 duplicate-initial\n";
      Require(bool(ownership_),"B1 cannot open owner charge audit");
    }
    if(rank_==0) {
      Export(spec.coarseCount);
      history_.open("b1-loaded.tsv");
      history_<<std::setprecision(17);
      history_<<"META "<<(native_?"native":"composite")<<' '<<ranks_<<' '<<dt_
              <<' '<<nv_<<' '<<h_.rows()<<' '<<spec.source<<'\n';
      history_<<"LIFT "<<background_[0]<<' '<<background_[1]<<' '<<background_[2]<<'\n';
      history_<<"GUIDE "<<guide_[0]<<' '<<guide_[1]<<' '<<guide_[2]<<'\n';
      Record("E0",e_);
      Record("B0",b_);
      if(inventory_) {
        ledger_.open("b1-ledger.tsv");
        ledger_<<std::setprecision(17)<<"META "<<ranks_<<' '<<dt_<<" 0.5 duplicate-initial\n";
        ledger_<<"CHART "<<2.*chartHalf_<<' '<<spec.coarseCount<<'\n';
      }
    }
  }

  Values CenteredMagnetic() const {
    // The curl acts on the magnetic perturbation in sqrt(volume)
    // coordinates. The mover needs the physical old perturbation before
    // its ordinary volume-to-master gather adds the uniform guide.
    Values result(b_.data(),b_.data()+b_.size());
    for(std::size_t l=0;l<leaves_.size();++l)
      for(int d=0;d<3;++d) result[3*l+d]/=std::sqrt(mesh_.CellVolume(l));
    return result;
  }

  int Columns() const {return columns_;}
  double TrueResidual() const {return residual_;}
  void CellMean(std::size_t leaf,Vec& electric,Vec& magnetic) const {
    // Mid-cell evaluation gives the exact integral mean of each
    // trilinear vector basis and each bilinear scalar derivative.
    // The B cochain here is the current volume-scaled leaf mean.
    electric=background_;
    Sample(leaf,{.5,.5,.5},1.,[&](int d,int column,double weight) {
      electric[d]+=weight*e_[column];
    });
    const double rootVolume=std::sqrt(mesh_.CellVolume(leaf));
    for(int d=0;d<3;++d) magnetic[d]=guide_[d]+b_[3*leaf+d]/rootVolume;
  }
  long long Pushed() const {
    long long count=static_cast<long long>(markers_.size());
    MPI_Allreduce(MPI_IN_PLACE,&count,1,MPI_LONG_LONG_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    return count;
  }

  D ChargeInventory(const std::vector<ChargeSample>& list,const char* label,unsigned push) {
    D values=D::Zero(mesh_.nodes.size());
    for(const auto& sample:list) {
      const auto lower=Lower(sample.leaf);
      const double width=leaves_[sample.leaf].width*tick_;
      Vec fractions{};
      ownership_<<label<<' '<<push<<' '<<sample.id<<' '<<sample.leaf<<' '<<sample.charge;
      for(int d=0;d<3;++d) {
        fractions[d]=(sample.position[d]-lower[d])/width;
        ownership_<<' '<<CenteredCoordinate(sample.position[d],d);
      }
      ownership_<<'\n';
      std::array<double,8> w{};
      std::array<Vec,8> g{};
      Shape(fractions,width,w,g);
      for(int corner=0;corner<8;++corner)
        for(const auto& [node,trace]:mesh_.CornerTrace(sample.leaf)[corner])
          values[node]+=sample.charge*w[corner]*trace;
    }
    ownership_.flush();
    Require(bool(ownership_),"B1 cannot write owner charge audit");
    Sum(values);
    return values;
  }

  D FreeCharge(const D& all) const {
    D result(nd_-nv_);
    for(std::size_t j=0;j<scalar_.size();++j)
      if(scalar_[j]>=0) result[scalar_[j]]=all[j];
    return result;
  }

  void FinishCharge(const std::vector<ChargeSample>& list) {
    // The completed owner list includes physical motion, escape and
    // delivered inflow. With correction off, pre and post charge agree.
    // The symmetric charge clock averages consecutive half-position
    // deposits. The missing earlier deposit at startup is duplicated.
    const D next=ChargeInventory(list,"END",step_);
    const D delta=next-oldCharge_;
    const D jg=usedCurrent_.tail(nd_-nv_),labg=laboratoryCurrent_.tail(nd_-nv_);
    omission_+=dt_*(labg-jg);
    const D chargeAverage=.5*(oldCharge_+next);
    const D mass=Mass(e_);
    const D raw=-mass.tail(nd_-nv_)/fourPi-FreeCharge(chargeAverage);
    const D defect=FreeCharge(.5*(delta+oldDelta_))-dt_*jg;

    // For a wall hat the constant lift has a nonzero electric action.
    // Use the same physical quadrature as the full field Gram, retain
    // all constrained traces, and subtract signed averaged wall charge.
    // The resulting weak reservoir reaction is distinct from flux.
    D samples=localBasis_*e_;
    for(std::size_t j=0;j<owned_.size();++j) {
      const double w=std::sqrt(mesh_.CellVolume(owned_[j])/8.);
      for(int q=0;q<8;++q) for(int d=0;d<3;++d) samples[24*j+3*q+d]+=w*background_[d];
    }
    D reaction=-(wallBasis_.transpose()*samples)/fourPi;
    Sum(reaction);
    for(std::size_t j=0;j<scalar_.size();++j)
      if(scalar_[j]<0) reaction[j]-=chargeAverage[j];
    if(rank_==0) {
      const auto row=[&](const char* label,const D& value) {
        ledger_<<label;
        for(Eigen::Index j=0;j<value.size();++j) ledger_<<' '<<value[j];
        ledger_<<'\n';
      };
      ledger_<<"STEP "<<step_<<'\n';
      row("QFREE",FreeCharge(next));
      row("O",omission_);
      row("R",raw);
      row("T",raw+omission_);
      row("DELTA",FreeCharge(delta));
      row("JG",jg);
      row("JLABG",labg);
      row("REACT",reaction);
      row("DEFECT",defect);
      ledger_.flush();
      Require(bool(ledger_),"B1 unable to publish completed charge ledger");
    }
    oldCharge_=next;
    oldDelta_=delta;
  }

  void RecordArrival(bool delivered,std::uint64_t id,double signedCharge,
                     const Vec& face,const Vec& endpoint,const Vec& velocity,double age) {
    Require(inventory_ && step_>0,"B1 arrival outside the completed source window");
    ownership_<<(delivered?"INLET":"RIM")<<' '<<step_<<' '<<id<<' '<<signedCharge;
    for(int d=0;d<3;++d) ownership_<<' '<<CenteredCoordinate(face[d],d);
    for(int d=0;d<3;++d) ownership_<<' '<<CenteredCoordinate(endpoint[d],d);
    for(double v:velocity) ownership_<<' '<<v;
    ownership_<<' '<<age<<'\n';
  }

  void StepLoaded(std::vector<Marker> markers,bool laboratoryGradient) {
    // For each marker the linear response is Q*a*Psi^T R Psi, where R
    // solves v_bar=v_in+a(E+v_bar x B_old). Reuse the same sparse gather
    // for the transpose deposit and the physical midpoint sample. In
    // particular the scalar column is the one-sided gradient, including
    // its hanging-node derivatives and the vector/gradient cross terms.
    markers_=std::move(markers);
    if(inventory_) {
      std::vector<ChargeSample> launch;
      launch.reserve(markers_.size());
      for(const auto& p:markers_) launch.push_back({p.id,p.leaf,p.representedCharge,p.position});
      const D actual=ChargeInventory(launch,"START",step_+1);
      if(step_==0) {
        oldCharge_=actual;
        oldDelta_=D::Zero(actual.size());
        omission_=D::Zero(nd_-nv_);
      } else Require((actual-oldCharge_).norm()<=1.e-12*(actual.norm()+oldCharge_.norm()+1.),
                     "B1 next launch differs from completed owner charge");
    }
    markerBySlot_.clear();
    std::vector<Triplet> samples;
    Eigen::Index row=0;
    for(const auto& marker:markers_) {
      Require(markerBySlot_.emplace(marker.slot,row/3).second,"B1 duplicate marker slot");
      const auto lo=Lower(marker.leaf);
      const double width=leaves_[marker.leaf].width*tick_;
      Vec fractional{};
      for(int d=0;d<3;++d) {
        fractional[d]=(marker.position[d]-lo[d])/width;
        Require(fractional[d]>=0. && fractional[d]<=1.,"B1 marker outside owner leaf");
      }
      Sample(marker.leaf,fractional,1.,[&](int d,int j,double w) {
        if(fault_=="gradient" && j>=nv_) return;
        samples.emplace_back(row+d,j,w);
      });
      row+=3;
    }
    S gather(row,nd_);
    gather.setFromTriplets(samples.begin(),samples.end());
    // The native compact path explicitly assembles the rotated response.
    // The composite path keeps the gather and the block-diagonal particle
    // rotations, so its action can independently check that assembly.
    std::vector<Triplet> blocks;
    D lab(row),shift(row);
    row=0;
    for(const auto& marker:markers_) {
      const auto a=half_*marker.charge/marker.mass;
      Vec t=marker.magnetic,v=marker.velocity;
      for(int d=0;d<3;++d) {
        t[d]*=a;
        v[d]+=a*background_[d];
      }
      const auto affine=P::Rotate(v,t);
      for(int d=0;d<3;++d) {
        lab[row+d]=marker.representedCharge*affine[d];
        shift[row+d]=marker.representedCharge*marker.shift[d];
        Vec unit{};
        unit[d]=a*marker.representedCharge;
        const auto rotated=P::Rotate(unit,t);
        for(int i=0;i<3;++i) blocks.emplace_back(row+i,row+d,rotated[i]);
      }
      row+=3;
    }
    S rotation(row,row);
    rotation.setFromTriplets(blocks.begin(),blocks.end());
    D source=gather.transpose()*(lab-shift);
    if(laboratoryGradient) source.tail(nd_-nv_)=(gather.transpose()*lab).tail(nd_-nv_);
    Sum(source);
    const D rhs=Mass(e_)+half_*Transpose(b_)-fourPi*half_*source;
    const auto response=[&](const D& x) -> D {
      D answer=gather.transpose()*(rotation*(gather*x));
      Sum(answer);
      return answer;
    };
    const auto action=[&](const D& x) -> D {
      return Mass(x)+half_*half_*Transpose(Curl(x))+fourPi*half_*response(x);
    };
    columns_=0;
    if(native_) {
      const S part=gather.transpose()*rotation*gather;
      BuildMultiplier(&part);
      midpoint_=Solve(rhs,columns_);
    } else {
      const auto projected=[&](const D& x) -> D {
        const D free=Project(x);
        return Project(action(free))+x-free;
      };
      D responseDiagonal(nd_);
      const S rotatedGather=rotation*gather;
      for(int j=0;j<nd_;++j) responseDiagonal[j]=gather.col(j).dot(rotatedGather.col(j));
      Sum(responseDiagonal);
      const D preDiagonal=diagonal_+fourPi*half_*responseDiagonal;
      using AMPS::GMRES::Vector;
      const auto apply=[&](const Vector& in,Vector& out) {
        Eigen::Map<D>(out.data(),nd_)=projected(Eigen::Map<const D>(in.data(),nd_));
      };
      const auto precondition=[&](const Vector& in,Vector& out) {
        const Eigen::Map<const D> x(in.data(),nd_);
        const D free=Project(x);
        Eigen::Map<D>(out.data(),nd_)=Project(free.cwiseQuotient(preDiagonal))+x-free;
      };
      const D load=Project(rhs);
      const double target=1.e-13*load.norm();
      Vector x(nd_,0.),r(nd_);
      workspace_.Prepare(nd_,60,false);
      for(int call=0;call<5;++call) {
        const D defect=load-projected(Eigen::Map<const D>(x.data(),nd_));
        if(defect.norm()<=target) break;
        Eigen::Map<D>(r.data(),nd_)=defect;
        const auto cycle=AMPS::GMRES::SolveCycle(r,x,60,.5*target,{},false,workspace_,
                                   apply,precondition,[](double*,int){},defect.norm());
        Require(cycle.stop!=AMPS::GMRES::Stop::NonFinite,"B1 loaded GMRES nonfinite");
        columns_+=cycle.columns;
      }
      midpoint_=Project(Eigen::Map<const D>(x.data(),nd_));
    }
    const D scaledProject=Project(action(midpoint_)-rhs).cwiseQuotient(massDiagonal_.cwiseSqrt());
    const double scale=Project(rhs).cwiseQuotient(massDiagonal_.cwiseSqrt()).norm();
    residual_=scale>0. ? scaledProject.norm()/scale : scaledProject.norm();
    Require(midpoint_.allFinite() && residual_<=1.e-11,"B1 loaded true projected residual");
    // Independent-row reduction is only a numerical device for the solve.
    // Verify the original divergence rows including the discarded ones.
    const D constraint=allH_*midpoint_;
    D gross=D::Zero(allH_.rows());
    for(int j=0;j<allH_.outerSize();++j)
      for(S::InnerIterator entry(allH_,j);entry;++entry)
        gross[entry.row()]+=std::abs(entry.value()*midpoint_[j]);
    Require(constraint.norm()<=1.e-11*gross.norm(),"B1 loaded original divergence rows");
    const D field=gather*midpoint_;
    usedCurrent_=source+response(midpoint_);
    laboratoryCurrent_=gather.transpose()*lab;
    Sum(laboratoryCurrent_);
    laboratoryCurrent_+=response(midpoint_);
    for(std::size_t i=0;i<markers_.size();++i)
      for(int d=0;d<3;++d) markers_[i].electric[d]=background_[d]+field[3*i+d];
    e_=2.*midpoint_-e_;
    b_-=dt_*Curl(midpoint_);
    ++step_;
  }

  void GatherLoaded(long slot,const double* x,double* electric,double* magnetic) {
    auto& record=markers_.at(markerBySlot_.at(slot));
    Require(!record.sampled && std::equal(record.position.begin(),record.position.end(),x),
            "B1 loaded sample at a stale launch position");
    record.sampled=true;
    std::copy(record.electric.begin(),record.electric.end(),electric);
    std::copy(record.magnetic.begin(),record.magnetic.end(),magnetic);
  }

  void ObserveLoaded(long slot,const double* velocity) {
    auto& record=markers_.at(markerBySlot_.at(slot));
    Require(record.sampled && !record.pushed,"B1 duplicate or unsampled push");
    record.pushed=true;
    std::copy_n(velocity,3,record.pushedVelocity.begin());
  }

  void FinishLoaded() {
    // Record the real mover's velocity before exchange can reuse the
    // buffer slot. The encoded ID is unique within this push. It is not
    // an identity across pushes. All ranks participate even if empty.
    std::ostringstream local;
    local<<std::setprecision(17);
    for(const auto& record:markers_) {
      Require(record.sampled && record.pushed,"B1 particle missing from the mover");
      const auto id=inventory_ ? record.id : (static_cast<std::uint64_t>(rank_)<<40)+record.slot;
      local<<"P "<<id<<' '<<record.leaf<<' '<<record.charge<<' '<<record.mass
           <<' '<<record.representedCharge;
      for(int d=0;d<3;++d) local<<' '<<CenteredCoordinate(record.position[d],d);
      for(const auto* v:{&record.velocity,&record.magnetic,&record.shift,&record.electric,&record.pushedVelocity})
        for(double component:*v) local<<' '<<component;
      local<<'\n';
    }
    const auto payload=local.str();
    const int size=static_cast<int>(payload.size());
    std::vector<int> sizes(ranks_),offsets(ranks_);
    MPI_Gather(&size,1,MPI_INT,sizes.data(),1,MPI_INT,0,MPI_GLOBAL_COMMUNICATOR);
    std::vector<char> received;
    if(rank_==0) {
      std::partial_sum(sizes.begin(),sizes.end()-1,offsets.begin()+1);
      received.resize(offsets.back()+sizes.back());
    }
    MPI_Gatherv(payload.data(),size,MPI_CHAR,received.data(),sizes.data(),offsets.data(),
                MPI_CHAR,0,MPI_GLOBAL_COMMUNICATOR);
    if(rank_==0) {
      history_<<"STEP "<<step_<<' '<<columns_<<' '<<residual_<<'\n';
      Record("MID",midpoint_);
      Record("E",e_);
      Record("B",b_);
      Record("J",usedCurrent_);
      Record("JLAB",laboratoryCurrent_);
      if(!received.empty()) history_.write(received.data(),received.size());
      history_.flush();
      Require(bool(history_),"B1 unable to publish loaded receipt");
    }
  }

  Advance(const N::Operator& mesh,const std::vector<N::Leaf>& leaves,
          std::vector<std::size_t> owned,double tick,int wall,Vec origin,
          Vec background,double dt,bool native,const PulseSpecification& spec)
    :mesh_(mesh),leaves_(leaves),owned_(std::move(owned)),tick_(tick),dt_(dt),half_(dt/2),
     origin_(origin),background_(background),native_(native),fault_(spec.fault),
     sphere_(spec.sphereInput!=nullptr),sphereQuietSteps_(spec.sphereQuietSteps),
     spherePreserveScalar_(spec.spherePreserveScalar),
     sphereCheckpoint_(spec.sphereCheckpoint ? spec.sphereCheckpoint : ""),
     sphereSaveStep_(spec.sphereSaveStep) {
    MPI_Comm_rank(MPI_GLOBAL_COMMUNICATOR,&rank_);
    MPI_Comm_size(MPI_GLOBAL_COMMUNICATOR,&ranks_);
    BuildSpace(wall);
    if(native_) BuildMultiplier();
    if(sphere_) InitializeSphere(spec.sphereInput);
    else Deposit(spec.start,spec.finish,spec.sign);
    Require(!spherePreserveScalar_ || (sphere_ && !prescribed_.empty() &&
            sphereSource_=="lab" && fault_=="none"),
            "B1 scalar preservation requires an unmodified laboratory delivery");
    Require(sphereCheckpoint_.empty() || (sphere_ && !prescribed_.empty() &&
            sphereSource_=="lab" && fault_=="none"),
            "B1 checkpoint requires an unmodified laboratory delivery");
    if(spec.sphereResumeStep) LoadSphereCheckpoint(spec.sphereResumeStep);
    if(rank_==0) {
      Export(spec.coarseCount);
      history_.open("b1-history.tsv");
      history_<<std::setprecision(17);
      history_<<"META "<<(native_?"native":"composite")<<' '<<ranks_<<' '<<dt_
              <<' '<<nv_<<' '<<h_.rows()<<' '<<spec.sign<<' '<<fault_<<'\n';
      if(sphere_) {
        Record("Q0",charge_);
        Record("E0",e_);
        Record("WALL",sphereWall_);
        if(step_) history_<<"RESUME "<<step_<<'\n';
        return;
      }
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
    Require(step_<(sphere_ ? sphereFlight_+sphereQuietSteps_ : 9),"B1 pulse window exceeded");
    D j=D::Zero(nd_);
    if(sphere_ && !prescribed_.empty()) j=SphereImpulse();
    else if(!sphere_ && step_==0) j=impulse_;
    // A static scalar wall lift has zero curl. Its electric mass action
    // cancels from the two Ampère endpoints, including on pulse steps.
    // Only the homogeneous coefficients take part in the midpoint solve.
    const D rhs=Mass(e_)+half_*Transpose(b_)-.5*j;
    int columns=0;
    D midpoint=Solve(rhs,columns);
    D endpoint=2.*midpoint-e_;
    if(spherePreserveScalar_ && step_>=sphereFlight_) {
      // In the quiet cavity the scalar rows of C^T vanish and the
      // charge is stationary. Solve K_gg p = -4*pi*q - M_gu u - lift_g
      // at the new endpoint instead of carrying the previous solve's
      // scalar residual into the next step. The scalar gradient has
      // zero discrete curl so the Faraday update uses the same u.
      Require(j.isZero(0.) && sphereQuietLoad_.size()==nd_-nv_,
              "B1 scalar preservation requires a source-free hold");
      D vectorOnly=endpoint;
      vectorOnly.tail(nd_-nv_).setZero();
      endpoint.tail(nd_-nv_)=sphereScalarFactor_.solve(
          sphereQuietLoad_-Mass(vectorOnly).tail(nd_-nv_));
      Require(endpoint.allFinite(),"B1 scalar reconstruction nonfinite");
      // Check the original midpoint equations on the field we publish.
      midpoint.tail(nd_-nv_)=.5*(e_.tail(nd_-nv_)+endpoint.tail(nd_-nv_));
    }
    const D action=Mass(midpoint)+half_*half_*Transpose(Curl(midpoint));
    const double residual=Project(action-rhs).norm()/std::max(Project(rhs).norm(),1.e-300);
    Require(std::isfinite(residual) && residual<=1.e-11,"B1 true projected residual");
    e_=std::move(endpoint);
    b_-=dt_*Curl(midpoint);
    ++step_;
    if(rank_==0) {
      history_<<"STEP "<<step_<<' '<<columns<<' '<<residual<<'\n';
      Record("E",e_);
      Record("B",b_);
      history_.flush();
      Require(bool(history_),"B1 unable to publish enriched fields");
      if(step_==sphereSaveStep_) SaveSphereCheckpoint();
    }
  }
};
}
