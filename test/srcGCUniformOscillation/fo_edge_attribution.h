#pragma once

// Read-only observer for the fixed periodic NORM refinement fixture. All
// arrays use physical corners (x fastest); periodic images are folded by
// CellID. The experiment needs the *actual* midpoint particle current on
// each nonlinear history. Replaying the laboratory solve on its own history
// cannot supply the laboratory part of the advective solve.
namespace FullOrbitEdge {
using namespace ApplicationScreen;
namespace Current=FS::ComovingCurrent;

class Observer {
  // Per corner: three half-velocity deposits, the sum of absolute input
  // magnitudes (before CIC weighting or species cancellation), and the
  // number of incident contributions. These last two bound roundoff.
  static constexpr int fields=5;
  std::vector<double> scatter,correction;
  std::vector<int> seen;
  FILE* edge=nullptr;
  double magneticScale=0;
  // maxima of closure error/bound, absolute error, omitted/reversed
  // correction error/bound, then maximum enclosure in current units.
  std::array<double,5> maxima{};

  void AddHalf(bool outgoing) {
    ForOwnedCells([&](Block* block,int i,int j,int k,const Index&) {
      const int cell=i+blockCells[0]*(j+blockCells[1]*k);
      for (long id=block->block->FirstCellParticleTable[cell];id!=-1;id=PB::GetNext(id)) {
        auto* data=PB::GetParticleDataPointer(id);
        const int s=PB::GetI(data);
        const double w=block->block->GetLocalParticleWeight(s)*PB::GetIndividualStatWeightCorrection(data);
        const double density=.5*FS::Units::ParticleChargeMass(s).qGaussian*w/(h*h*h);
        Vec x,v,f;
        PB::GetX(x.data(),data);
        PB::GetV(v.data(),data);
        Index lo;
        for (int d=0;d<3;++d) {
          // X_new = X_old + dt*v_new (modulo box length), whereas the
          // native mass response uses W_g(X_old) for both halves of vbar.
          // Recovering X_old on the outgoing list also handles migration.
          // Linearity of the scatter avoids matching marker IDs across MPI.
          const double u=(x[d]-(outgoing ? dt*v[d] : 0.))/h;
          lo[d]=int(std::floor(u));
          f[d]=u-lo[d];
        }
        const double magnitude=std::abs(density)*std::sqrt(Dot(v,v));
        for (int z=0;z<2;++z) for (int y=0;y<2;++y) for (int a=0;a<2;++a) {
          const double shape=(a ? f[0] : 1-f[0])*(y ? f[1] : 1-f[1])*(z ? f[2] : 1-f[2]);
          double* row=&scatter[fields*CellID({lo[0]+a,lo[1]+y,lo[2]+z})];
          for (int d=0;d<3;++d) row[d]+=shape*density*v[d];
          row[3]+=magnitude;
          ++row[4];
        }
      }
    });
  }
public:
  void Begin() {
    scatter.assign(fields*CellCount(),0.);
    AddHalf(false);
  }

  void AfterPush(int step,const std::vector<double>& oldB,const std::vector<double>& newB) {
    AddHalf(true);
    MPI_Allreduce(MPI_IN_PLACE,scatter.data(),scatter.size(),MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    correction.resize(3*CellCount());
    seen.assign(correction.size(),0);
    maxima.fill(0.);
    magneticScale=0;
    for (std::size_t i=0;i<oldB.size();++i)
      magneticScale=std::max({magneticScale,std::abs(oldB[i]),std::abs(newB[i])});
    // A returned matrix row can belong to a different rank than its lower
    // corner. Publish only this diagnostic copy of the owner's signed delta.
    std::fill(correction.begin(),correction.end(),0.);
    ForOwnedCells([&](Block* b,int i,int j,int k,const Index& c) {
      Current::LastOwnerCorrection(reinterpret_cast<const char*>(Corner(b,i,j,k)),&correction[3*CellID(c)]);
    });
    MPI_Allreduce(MPI_IN_PLACE,correction.data(),correction.size(),MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    edge=FullOrbitLedger::Open("edge",step);
  }

  void Observe(const Index& c,int d,double actual,double x,double r,double residualError) {
    const int id=CellID(c),key=3*id+d;
    ++seen[key];
    const double* deposit=&scatter[fields*id];
    const double native=deposit[d],delta=correction[key];
    // Absolute forward-error budget. A CIC weight is a product of three
    // unit-bounded factors, with |dW/d(x/h)| <= 1. Reversing the periodic
    // drift can lose O(u*L/h) in each coordinate. Bound these errors from
    // unsigned, unweighted charge-speed inputs. Use counts for accumulation
    // and MPI reductions. Two four-point faces enter each derivative and
    // two derivatives the curl. Bound the field operations from pre-
    // cancellation magnitudes, including the uniform background field.
    const double u=std::numeric_limits<double>::epsilon()/2;
    const double ops=64+deposit[4]+PIC::nTotalThreads+8*(cells[0]+cells[1]+cells[2]);
    const double gamma=ops*u/(1-ops*u);
    const double beta=4*Pi*.5*dt;
    const double bound=gamma*deposit[3]+64*u*(magneticScale/(Pi*h)+
        (std::abs(x)+std::abs(r))/beta+std::abs(delta))+residualError/beta;
    const double error=std::abs(actual-native-delta);
    Check(std::isfinite(actual) && std::isfinite(native) && std::isfinite(delta) &&
        std::isfinite(bound) && bound>0,"edge attribution: invalid current or enclosure");
    maxima[0]=std::max(maxima[0],error/bound);
    maxima[1]=std::max(maxima[1],error);
    maxima[2]=std::max(maxima[2],std::abs(actual-native)/bound);
    maxima[3]=std::max(maxima[3],std::abs(actual-native+delta)/bound);
    maxima[4]=std::max(maxima[4],bound);
    if (c[0]==int(15/h) || c[0]==int(17/h))
      FullOrbitLedger::Write(edge,std::array<double,9>{c[0]*h,double(c[1]),double(c[2]),double(d),
          actual,native,delta,bound,error});
  }

  void Finish(int step) {
    Check(std::fclose(edge)==0,"edge attribution: incomplete step output");
    MPI_Allreduce(MPI_IN_PLACE,seen.data(),seen.size(),MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    Check(std::all_of(seen.begin(),seen.end(),[](int n){return n==1;}),"edge attribution: missing or duplicate solve row");
    MPI_Allreduce(MPI_IN_PLACE,maxima.data(),maxima.size(),MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
    if (!PIC::ThisThread) std::printf("FO_EDGE_V1 %d %d %.17g %.17g %.17g %.17g %.17g\n",step,
        int(seen.size()),maxima[0],maxima[1],maxima[2],maxima[3],maxima[4]);
  }
};
}
