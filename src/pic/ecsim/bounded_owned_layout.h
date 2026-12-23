#pragma once

// Internal to the bounded composite-nodal advance: included by
// bounded_composite_nodal.cpp inside its anonymous namespace, after
// composite_nodal_drift.h (it uses MixedVelocity, Check and the N, Vec and
// Values aliases defined there).
//
// Stage 3 of partitioning the bounded field work
// (test_output/srcMoonPlasma/stage3_20261222/STAGE3_DESIGN.md, version 3).
// Built with field_sums = owner. The layout names, for each rank r, the
// entries it owns and the ghost entries its own cells and rows read; it
// plans the point-to-point exchanges that replace the full-vector gathers
// and sums; and it provides the owner-blocked scalar sums that
// field_sums = owner uses in the advance (step 3.1). With
// field_partition = owned, the comoving drift runs on the owned sets
// (DeriveDrift, step 3.2), bitwise equal to field_partition = distributed.
//
// Sets on rank r (design section 4). Indices are global; every list is
// ascending and free of duplicates.
//   L  owned leaves: the AMPS block owner (the advance's leaf owner map).
//   M  owned masters: the ElectricRows rule (the owner of the first leaf,
//      in catalogue order, whose corner trace has the master with a nonzero
//      weight). Every master has exactly one owner.
//   F  owned free scalars: positions k in the advance's free list whose
//      master is in M (the native solve's rows, in the same order).
//   T  masters in the corner traces of L, zero weights included (0*NaN is
//      NaN, so a zero-weight read must still be held). T contains M.
//   G  ghost masters, T minus M.
//   H  ghost leaves: leaves not in L whose corner trace meets T (the nodal
//      magnetic projection on T reads them; the curl-transpose on M reads a
//      subset), plus the donors of the interface samples of L.
//   R  masters whose raw drift ratio the rank's halo boxes read (the
//      stage-2 drift partition's list).
//   C  coarse chart nodes that FromCoarse reads while the fine halo box is
//      filtered, outside the rank's own coarse box.
//   O  chart nodes behind the drift outputs on T, outside the rank's own
//      box of that chart. Unified chart index: coarse node n is n, fine
//      node n is (number of coarse nodes)+n.
//
// Primitives (design section 5). Routes are fixed at setup; each message
// carries width doubles per item, in the ascending item order of its link.
//   P1 master halo   owners copy M entries to the readers of G (midpoint)
//                    and of R (raw drift ratio).
//   P2 ordered fold  every rank sends its local sums on T minus M to the
//                    owners. An owner copies the first contributor's value
//                    and adds the others in ascending source rank, its own
//                    among them: the per-master arithmetic of
//                    BoundedFieldStorage::OrderedSum::Sum. Contributors
//                    come from the sets, not from the values, so zeros are
//                    never skipped. The result is left on M only.
//   P3 leaf halo     leaf owners copy curl values to the holders of H.
//   P5 chart halo    the owners of the drift boxes copy filtered chart
//                    nodes to the readers of C and O. Only own-box nodes
//                    are valid after a halo-box filter, so only they are
//                    ever sent.
//   S  owner sums    each rank adds its owned entries of a scalar sum in
//                    ascending index, in long double, with the code's own
//                    term expression; one MPI_Allgather of the partials
//                    (as bytes: no conversion); every rank adds the P
//                    partials in rank order from +0. The caller rounds to
//                    double exactly where the code rounds today.
//
// Units: none are changed. Field values are the advance's Gaussian NORM
// code units; sums carry the units of their terms.
//
// Failure behaviour: every inconsistency found at setup (a route to a
// non-owner, a missing contributor, a coverage gap, a self-test mismatch)
// is reduced over all ranks and stops the run with a named
// ECSIM_OWNED_* message. Setup and every primitive are collective over the
// communicator given to the constructor.

namespace OwnedField {

using Items=std::vector<std::size_t>;

// Message tags of the stage-3 primitives, distinct from 171-174
// (native_amr_operator.h) and 27411 (BoundedFieldStorage::OrderedSum).
constexpr int foldTag=27421,midTag=27422,ratioTag=27423,curlTag=27424,
              coarseTag=27425,outputTag=27426;

inline void CheckAll(bool ok,const char* message,MPI_Comm comm) {
  int bad=!ok;
  MPI_Allreduce(MPI_IN_PLACE,&bad,1,MPI_INT,MPI_MAX,comm);
  Check(!bad,message);
}

// Setup only. out[p] is what this rank sends to rank p (out[rank] must be
// empty); the result holds what every rank sent to this one. Collective.
inline std::vector<Items> ExchangeLists(const std::vector<Items>& out,MPI_Comm comm) {
  int rank=0,size=1;
  MPI_Comm_rank(comm,&rank);
  MPI_Comm_size(comm,&size);
  std::vector<int> sendCounts(size),receiveCounts(size),sendOffsets(size+1),receiveOffsets(size+1);
  for(int p=0;p<size;++p) sendCounts[p]=static_cast<int>(out[p].size());
  MPI_Alltoall(sendCounts.data(),1,MPI_INT,receiveCounts.data(),1,MPI_INT,comm);
  long long sent=0,received=0;
  for(int p=0;p<size;++p) {
    sent+=sendCounts[p];
    received+=receiveCounts[p];
    Check(sent<=std::numeric_limits<int>::max() && received<=std::numeric_limits<int>::max(),
          "ECSIM_OWNED_LIST_OVERFLOW");
    sendOffsets[p+1]=static_cast<int>(sent);
    receiveOffsets[p+1]=static_cast<int>(received);
  }
  std::vector<unsigned long long> outgoing(sent),incoming(received);
  for(int p=0;p<size;++p) std::copy(out[p].begin(),out[p].end(),outgoing.begin()+sendOffsets[p]);
  MPI_Alltoallv(outgoing.data(),sendCounts.data(),sendOffsets.data(),MPI_UNSIGNED_LONG_LONG,
                incoming.data(),receiveCounts.data(),receiveOffsets.data(),MPI_UNSIGNED_LONG_LONG,comm);
  std::vector<Items> in(size);
  for(int p=0;p<size;++p)
    in[p].assign(incoming.begin()+receiveOffsets[p],incoming.begin()+receiveOffsets[p+1]);
  return in;
}

// Fixed point-to-point routes. sends[k].items are the items this rank
// packs for sends[k].peer; receives[k].items those it gets from
// receives[k].peer. Links are in ascending peer order.
struct Routes {
  struct Link {int peer; Items items;};
  std::vector<Link> sends,receives;
  int tag=0;
  mutable std::vector<std::vector<double>> sendBuffers,receiveBuffers;
  mutable std::vector<MPI_Request> requests;

  // Post, pack (pack(item) returns width doubles), wait. The received
  // values stay in receiveBuffers, in link item order.
  template<class Pack>
  void Transfer(int width,const Pack& pack,MPI_Comm comm) const {
    sendBuffers.resize(sends.size());
    receiveBuffers.resize(receives.size());
    requests.clear();
    for(std::size_t k=0;k<receives.size();++k) {
      auto& buffer=receiveBuffers[k];
      buffer.resize(width*receives[k].items.size());
      requests.emplace_back();
      MPI_Irecv(buffer.data(),static_cast<int>(buffer.size()),MPI_DOUBLE,receives[k].peer,tag,comm,
                &requests.back());
    }
    for(std::size_t k=0;k<sends.size();++k) {
      auto& buffer=sendBuffers[k];
      buffer.resize(width*sends[k].items.size());
      std::size_t n=0;
      for(auto item:sends[k].items) {
        const double* value=pack(item);
        for(int d=0;d<width;++d) buffer[n++]=value[d];
      }
      requests.emplace_back();
      MPI_Isend(buffer.data(),static_cast<int>(buffer.size()),MPI_DOUBLE,sends[k].peer,tag,comm,
                &requests.back());
    }
    MPI_Waitall(static_cast<int>(requests.size()),requests.data(),MPI_STATUSES_IGNORE);
  }

  // Transfer, then unpack(item,values) for every received item.
  template<class Pack,class Unpack>
  void Exchange(int width,const Pack& pack,const Unpack& unpack,MPI_Comm comm) const {
    Transfer(width,pack,comm);
    for(std::size_t k=0;k<receives.size();++k)
      for(std::size_t n=0;n<receives[k].items.size();++n)
        unpack(receives[k].items[n],receiveBuffers[k].data()+width*n);
  }

  static long long Count(const std::vector<Link>& links) {
    long long n=0;
    for(const auto& link:links) n+=static_cast<long long>(link.items.size());
    return n;
  }
};

// Halo routes from the readers' needs: need[p] lists the items this rank
// reads from their owner p. ownerOf(item) must name that owner; both the
// readers' and the owners' views are checked. Collective.
template<class OwnerOf>
Routes FromNeeds(std::vector<Items> need,const OwnerOf& ownerOf,int tag,MPI_Comm comm,const char* name) {
  int rank=0,size=1;
  MPI_Comm_rank(comm,&rank);
  MPI_Comm_size(comm,&size);
  bool ok=need[rank].empty();
  auto requested=ExchangeLists(need,comm);
  Routes routes;
  routes.tag=tag;
  for(int p=0;p<size;++p) {
    for(auto item:need[p]) ok=ok && ownerOf(item)==p;
    for(auto item:requested[p]) ok=ok && ownerOf(item)==rank;
    if(!need[p].empty()) routes.receives.push_back({p,std::move(need[p])});
    if(!requested[p].empty()) routes.sends.push_back({p,std::move(requested[p])});
  }
  if(!ok) std::fprintf(stderr,"ECSIM_OWNED_ROUTE_OWNER rank=%d route=%s\n",rank,name);
  CheckAll(ok,"ECSIM_OWNED_ROUTE_OWNER",comm);
  return routes;
}

// P2: the ordered fold of a master vector onto the owners (see above).
struct Fold {
  Routes routes;
  Items owned;                                  // M, ascending
  struct Source {int link; std::size_t slot;};  // link -1: own vector, slot = master
  std::vector<std::size_t> first;               // CSR over owned, ascending source rank
  std::vector<Source> sources;

  void Build(const Items& touched,const Items& ownedMasters,const std::vector<int>& masterOwner,MPI_Comm comm) {
    int rank=0,size=1;
    MPI_Comm_rank(comm,&rank);
    MPI_Comm_size(comm,&size);
    owned=ownedMasters;
    bool ok=std::includes(touched.begin(),touched.end(),owned.begin(),owned.end());
    std::vector<Items> out(size);
    for(auto i:touched) if(masterOwner[i]!=rank) out[masterOwner[i]].push_back(i);
    auto in=ExchangeLists(out,comm);
    routes.tag=foldTag;
    std::vector<int> linkOf(size,-2);
    for(int p=0;p<size;++p) {
      if(!out[p].empty()) routes.sends.push_back({p,out[p]});
      for(auto i:in[p]) ok=ok && masterOwner[i]==rank;
      if(!in[p].empty()) {
        linkOf[p]=static_cast<int>(routes.receives.size());
        routes.receives.push_back({p,in[p]});
      }
    }
    CheckAll(ok,"ECSIM_OWNED_FOLD_OWNER",comm);
    const auto slotOf=[&](std::size_t master) {
      return static_cast<std::size_t>(std::lower_bound(owned.begin(),owned.end(),master)-owned.begin());
    };
    first.assign(owned.size()+1,0);
    for(std::size_t k=0;k<owned.size();++k) ++first[k+1];
    for(const auto& link:routes.receives) for(auto i:link.items) ++first[slotOf(i)+1];
    for(std::size_t k=0;k<owned.size();++k) first[k+1]+=first[k];
    sources.resize(first.back());
    std::vector<std::size_t> next(first.begin(),first.end()-1);
    for(int p=0;p<size;++p) {
      if(p==rank) {
        for(std::size_t k=0;k<owned.size();++k) sources[next[k]++]={-1,owned[k]};
        continue;
      }
      if(linkOf[p]<0) continue;
      const auto& items=routes.receives[linkOf[p]].items;
      for(std::size_t slot=0;slot<items.size();++slot) sources[next[slotOf(items[slot])]++]={linkOf[p],slot};
    }
  }

  // values: width doubles per master (global length). On return the owned
  // masters hold the ordered sums; every other entry is unchanged (ghost
  // entries keep this rank's local partial). Collective. width <= 4.
  void Apply(double* values,int width,MPI_Comm comm) const {
    Check(width>=1 && width<=4,"ECSIM_OWNED_FOLD_WIDTH");
    routes.Transfer(width,[&](std::size_t master){return values+width*master;},comm);
    double total[4];
    for(std::size_t k=0;k<owned.size();++k) {
      for(auto j=first[k];j<first[k+1];++j) {
        const auto& source=sources[j];
        const double* value=source.link<0 ? values+width*source.slot
                                          : routes.receiveBuffers[source.link].data()+width*source.slot;
        for(int d=0;d<width;++d) total[d]=j==first[k] ? value[d] : total[d]+value[d];
      }
      std::copy_n(total,width,values+width*owned[k]);
    }
  }
};

class Layout {
public:
  MPI_Comm comm;
  int rank=0,size=1;
  std::size_t masterCount=0,leafCount=0,freeCount=0;
  std::vector<int> masterOwner,leafOwner;
  Items leaves,masters,touched,ghostMasters,ghostLeaves;  // L M T G H
  Items heldLeaves;                                       // L and H, ascending
  Items freeOwned,masterDofs,leafDofs;                    // owner-sum index lists
  // Drift (only with the partitioned mixed chart).
  const MixedVelocity* mixed=nullptr;
  std::size_t coarseNodes=0;
  Items ratioMasters,coarseNeeds,outputNeeds;             // R C O
  Fold fold;
  Routes midHalo,ratioHalo,curlHalo,coarseRoute,outputRoute;
  mutable std::vector<long double> gathered;
  mutable unsigned long long shadowChecks=0;

  // Inputs are the advance's replicated geometry and owner maps: the
  // operator, the leaf owner of every leaf, the ElectricRows master owners,
  // the free scalar list, the packed curl rows (coverage check), the
  // magnetic plan (interface donors) and the partitioned drift chart (or
  // nullptr). Collective.
  Layout(const N::Operator& mesh,const std::vector<int>& leafOwners,const std::vector<int>& masterOwners,
         const std::vector<std::size_t>& free,const BoundedFieldStorage::CurlRows& curl,
         const BoundedMagnetic::Plan& magnetic,const MixedVelocity* drift,MPI_Comm communicator)
      :comm(communicator),masterCount(mesh.nodes.size()),leafCount(leafOwners.size()),freeCount(free.size()),
       masterOwner(masterOwners),leafOwner(leafOwners) {
    MPI_Comm_rank(comm,&rank);
    MPI_Comm_size(comm,&size);
    CheckAll(masterOwner.size()==masterCount && curl.Rows()==3*leafCount,"ECSIM_OWNED_LAYOUT_SHAPE",comm);
    if(size<2) Check(false,"ECSIM_OWNED_LAYOUT_REQUIRES_TWO_RANKS");
    for(std::size_t l=0;l<leafCount;++l) if(leafOwner[l]==rank) leaves.push_back(l);
    for(std::size_t i=0;i<masterCount;++i) if(masterOwner[i]==rank) masters.push_back(i);
    std::vector<char> inT(masterCount);
    for(auto l:leaves) for(const auto& corner:mesh.CornerTrace(l)) for(const auto& term:corner) inT[term.first]=1;
    for(std::size_t i=0;i<masterCount;++i) if(inT[i]) touched.push_back(i);
    std::set_difference(touched.begin(),touched.end(),masters.begin(),masters.end(),std::back_inserter(ghostMasters));
    // Ghost leaves: traces meeting T, then the interface donors of L.
    std::vector<char> held(leafCount);  // 1 owned, 2 ghost
    for(auto l:leaves) held[l]=1;
    for(std::size_t l=0;l<leafCount;++l) {
      if(held[l]) continue;
      bool meets=false;
      for(const auto& corner:mesh.CornerTrace(l)) {
        for(const auto& term:corner) if(inT[term.first]) {meets=true; break;}
        if(meets) break;
      }
      if(meets) held[l]=2;
    }
    for(auto l:magnetic.InterfaceDonorLeaves(leaves)) if(!held[l]) held[l]=2;
    for(std::size_t l=0;l<leafCount;++l) if(held[l]==2) ghostLeaves.push_back(l);
    for(std::size_t l=0;l<leafCount;++l) if(held[l]) heldLeaves.push_back(l);
    for(std::size_t k=0;k<freeCount;++k) if(masterOwner[free[k]/3]==rank) freeOwned.push_back(k);
    for(auto i:masters) for(int d=0;d<3;++d) masterDofs.push_back(3*i+d);
    for(auto l:leaves) for(int d=0;d<3;++d) leafDofs.push_back(3*l+d);

    // S1 coverage from the stored curl terms (zero coefficients included):
    // the curl rows of owned leaves read the midpoint on T only, and the
    // curl-transpose outputs on M read held leaves only.
    long long uncovered=0;
    curl.EachTerm([&](std::size_t row,std::size_t column,double) {
      const auto leaf=row/3,master=column/3;
      if(held[leaf]==1 && !inT[master]) ++uncovered;
      if(masterOwner[master]==rank && !held[leaf]) ++uncovered;
    });
    CheckAll(uncovered==0,"ECSIM_OWNED_LAYOUT_COVERAGE",comm);

    fold.Build(touched,masters,masterOwner,comm);
    std::vector<Items> need(size);
    for(auto i:ghostMasters) need[masterOwner[i]].push_back(i);
    midHalo=FromNeeds(std::move(need),[&](std::size_t i){return masterOwner[i];},midTag,comm,"mid");
    need.assign(size,Items{});
    for(auto l:ghostLeaves) need[leafOwner[l]].push_back(l);
    curlHalo=FromNeeds(std::move(need),[&](std::size_t l){return leafOwner[l];},curlTag,comm,"curl");
    if(drift && drift->partition) BuildDrift(*drift);
    SelfTest();
  }

  // ---- drift chart helpers -------------------------------------------------
  static std::array<int,3> Node(const MixedVelocity::Grid& grid,std::size_t id) {
    const std::size_t side=grid.side;
    return {static_cast<int>(id%side),static_cast<int>(id/side%side),static_cast<int>(id/(side*side))};
  }
  static bool Inside(const MixedVelocity::Box& box,const std::array<int,3>& x) {
    for(int d=0;d<3;++d) if(x[d]<box.lo[d] || x[d]>=box.hi[d]) return false;
    return true;
  }
  const MixedVelocity::Grid& Chart(int chart) const {return chart ? mixed->fine : mixed->coarse;}
  // The rank whose own box of the chart holds the node (MPI_Dims_create
  // layout of MixedVelocity::EnablePartition).
  int BoxOwner(int chart,std::size_t id) const {
    const auto& part=*mixed->partition;
    const auto& grid=Chart(chart);
    const auto x=Node(grid,id);
    int c[3];
    for(int d=0;d<3;++d) {
      c[d]=0;
      while(c[d]+1<part.dims[d] && MixedVelocity::Split(grid.side,c[d]+1,part.dims[d])<=x[d]) ++c[d];
    }
    return c[0]+part.dims[0]*(c[1]+part.dims[1]*c[2]);
  }
  // Unified chart index -> (chart, node).
  std::pair<int,std::size_t> Unify(std::size_t item) const {
    return item<coarseNodes ? std::pair<int,std::size_t>{0,item} : std::pair<int,std::size_t>{1,item-coarseNodes};
  }

  void BuildDrift(const MixedVelocity& drift) {
    mixed=&drift;
    const auto& part=*drift.partition;
    const auto& coarse=drift.coarse;
    const auto& fine=drift.fine;
    coarseNodes=coarse.value.size();
    ratioMasters=part.masters;
    std::vector<Items> need(size);
    for(auto i:ratioMasters) if(masterOwner[i]!=rank) need[masterOwner[i]].push_back(i);
    ratioHalo=FromNeeds(std::move(need),[&](std::size_t i){return masterOwner[i];},ratioTag,comm,"ratio");
    // C: the coarse nodes FromCoarse reads for out-of-chart fine samples of
    // the fine halo box (MixedVelocity::Update and FromCoarse, index logic
    // only), outside this rank's own coarse box.
    std::vector<char> read(coarseNodes);
    part.chart[1].halo.Each([&](int i,int j,int k) {
      const std::array<int,3> index{i,j,k};
      for(int stride:MixedVelocity::strides) for(int axis=0;axis<3;++axis) for(int shift:{-stride,stride}) {
        auto at=index;
        at[axis]+=shift;
        if(at[axis]>=0 && at[axis]<fine.side) continue;
        N::Point p{};
        for(int d=0;d<3;++d) p[d]=at[d]+fine.first;
        for(unsigned c=0;c<8;++c) {
          N::Point q{};
          double weight=1.;
          for(int d=0;d<3;++d) {
            const int up=(c>>d)&1;
            q[d]=p[d]-(p[d]%2)+2*up;
            const double fraction=.5*(p[d]%2);
            weight*=up ? fraction : 1.-fraction;
          }
          if(weight==0.) continue;
          read[coarse.Key(q)]=1;
        }
      }
    });
    const auto& ownCoarse=part.chart[0].own[rank];
    for(std::size_t id=0;id<coarseNodes;++id)
      if(read[id] && !Inside(ownCoarse,Node(coarse,id))) coarseNeeds.push_back(id);
    need.assign(size,Items{});
    for(auto id:coarseNeeds) need[BoxOwner(0,id)].push_back(id);
    coarseRoute=FromNeeds(std::move(need),[&](std::size_t id){return BoxOwner(0,id);},coarseTag,comm,"coarse");
    // O: the chart node behind each output on T, outside the own box.
    for(auto i:touched) {
      const auto [useFine,slot]=drift.masterOutput[i];
      const int chart=useFine ? 1 : 0;
      if(!Inside(part.chart[chart].own[rank],Node(Chart(chart),slot)))
        outputNeeds.push_back(chart ? coarseNodes+slot : static_cast<std::size_t>(slot));
    }
    std::sort(outputNeeds.begin(),outputNeeds.end());
    outputNeeds.erase(std::unique(outputNeeds.begin(),outputNeeds.end()),outputNeeds.end());
    const auto outputOwner=[&](std::size_t item) {
      const auto [chart,id]=Unify(item);
      return BoxOwner(chart,id);
    };
    need.assign(size,Items{});
    for(auto item:outputNeeds) need[outputOwner(item)].push_back(item);
    outputRoute=FromNeeds(std::move(need),outputOwner,outputTag,comm,"output");
    // The box owner must hold the node in its own box (route sanity).
    bool ok=true;
    for(const auto& link:coarseRoute.sends)
      for(auto id:link.items) ok=ok && Inside(part.chart[0].own[rank],Node(coarse,id));
    for(const auto& link:outputRoute.sends)
      for(auto item:link.items) {
        const auto [chart,id]=Unify(item);
        ok=ok && Inside(part.chart[chart].own[rank],Node(Chart(chart),id));
      }
    CheckAll(ok,"ECSIM_OWNED_CHART_ROUTE",comm);
  }

  double* ChartValue(std::size_t item) const {
    const auto [chart,id]=Unify(item);
    // The chart storage is read through const MixedVelocity; the primitive
    // writes only into the caller's own grids (see the advance).
    return const_cast<double*>(Chart(chart).value[id].data());
  }

  // ---- S: owner-blocked scalar sums ----------------------------------------
  // Partials over this rank's owned entries, ascending, with the term
  // expressions of C::Dot (compatible_field.h) and of
  // Advance::FieldEnergyChange.
  long double FreeDot(const Values& a,const Values& b) const {
    long double result=0.;
    for(auto k:freeOwned) result+=static_cast<long double>(a[k])*b[k];
    return result;
  }
  long double MasterDot(const Values& a,const Values& b) const {
    long double result=0.;
    for(auto i:masterDofs) result+=static_cast<long double>(a[i])*b[i];
    return result;
  }
  long double Energy(const N::Operator& mesh,const Values& en,const Values& e,const Values& bn,const Values& b) const {
    long double change=0;
    for(auto i:masterDofs) change+=static_cast<long double>(en[i]-e[i])*mesh.volume[i]*(en[i]+e[i]);
    for(auto i:leafDofs) change+=static_cast<long double>(bn[i]-b[i])*mesh.CellVolume(i/3)*(bn[i]+b[i]);
    return change;
  }
  // In place: values[j] becomes the sum over ranks, in rank order from +0,
  // of every rank's values[j]. Collective; every rank passes the same count.
  void Combine(long double* values,int count) const {
    BoundedOpenMP::Timer timing(BoundedOpenMP::Phase::ScalarSum);
    static_assert(std::numeric_limits<long double>::digits==64,"x87 extended long double expected");
    gathered.resize(static_cast<std::size_t>(size)*count);
    const int bytes=static_cast<int>(count*sizeof(long double));
    MPI_Allgather(values,bytes,MPI_BYTE,gathered.data(),bytes,MPI_BYTE,comm);
    for(int j=0;j<count;++j) {
      long double total=0.;
      for(int r=0;r<size;++r) total+=gathered[static_cast<std::size_t>(r)*count+j];
      values[j]=total;
    }
  }
  // The 10 value bytes of an x87 long double (the rest is padding).
  static bool SameBits(long double a,long double b) {return std::memcmp(&a,&b,10)==0;}

  // ---- self-tests (S1, S2) ------------------------------------------------
  // S1: integer folds equal MPI_Allreduce, and every route delivers the
  // sender's global item index. Exact, so any routing or coverage error
  // stops the run.
  void SelfTest() const {
    for(int width:{3,4}) {
      Values ordered(width*masterCount),reduced;
      for(auto i:touched) for(int d=0;d<width;++d) ordered[width*i+d]=double((rank+1)*(d+1));
      reduced=ordered;
      fold.Apply(ordered.data(),width,comm);
      Check(reduced.size()<=static_cast<std::size_t>(std::numeric_limits<int>::max()),"ECSIM_OWNED_COUNT");
      MPI_Allreduce(MPI_IN_PLACE,reduced.data(),static_cast<int>(reduced.size()),MPI_DOUBLE,MPI_SUM,comm);
      bool same=true;
      for(auto i:masters) same=same && std::memcmp(&ordered[width*i],&reduced[width*i],width*sizeof(double))==0;
      CheckAll(same,"ECSIM_OWNED_FOLD_SELFTEST",comm);
    }
    // Each owner's entry carries its global index; a reader must see it.
    const auto routeTest=[&](const Routes& routes,std::size_t items,const char* message) {
      Values values(3*items,-1.);
      for(const auto& link:routes.sends)
        for(auto item:link.items) for(int d=0;d<3;++d) values[3*item+d]=4.*double(item)+d;
      bool ok=true;
      routes.Exchange(3,[&](std::size_t item){return values.data()+3*item;},
                      [&](std::size_t item,const double* v) {
                        for(int d=0;d<3;++d) ok=ok && v[d]==4.*double(item)+d;
                      },comm);
      CheckAll(ok,message,comm);
    };
    routeTest(midHalo,masterCount,"ECSIM_OWNED_MID_ROUTE_SELFTEST");
    routeTest(curlHalo,leafCount,"ECSIM_OWNED_CURL_ROUTE_SELFTEST");
    if(mixed) {
      routeTest(ratioHalo,masterCount,"ECSIM_OWNED_RATIO_ROUTE_SELFTEST");
      routeTest(coarseRoute,coarseNodes,"ECSIM_OWNED_COARSE_ROUTE_SELFTEST");
      routeTest(outputRoute,coarseNodes+mixed->fine.value.size(),"ECSIM_OWNED_OUTPUT_ROUTE_SELFTEST");
    }
  }

  // S2: signed zeros. (a) The owned midpoint (the owner's ExpandOwned value
  // plus +0, then P1 to the ghosts) against ExpandOwned followed by the
  // MPI_SUM Allreduce of the stage-2 advance, on every entry of T. (b) P2
  // against OrderedSum::Sum on M. Synthetic values with -0, +0 and
  // sign-mixed non-integers; compared by memcmp.
  void SignedZeroTest(const NativeAMR::ElectricRows& rows,const BoundedFieldStorage::OrderedSum& ordered) const {
    const auto pattern=[](std::size_t index,int salt) {
      switch((index+salt)%5) {
        case 0: return -0.;
        case 1: return 0.;
        case 2: return -1.25*std::ldexp(1.,int(index%23)-11);
        case 3: return 0.1*double(1+index%7);
        default: return -std::sin(double(index)+salt);
      }
    };
    const auto& own=rows.OwnedRows();
    Values local(3*own.size());
    for(std::size_t k=0;k<own.size();++k) for(int d=0;d<3;++d) local[3*k+d]=pattern(3*own[k]+d,0);
    const auto expanded=rows.ExpandOwned(local);
    Values reference=expanded,owned(3*masterCount);
    MPI_Allreduce(MPI_IN_PLACE,reference.data(),static_cast<int>(reference.size()),MPI_DOUBLE,MPI_SUM,comm);
    // Owned masters that are not free stay +0, as the sum leaves them.
    for(auto i:masterDofs) owned[i]=expanded[i]+0.;
    midHalo.Exchange(3,[&](std::size_t i){return owned.data()+3*i;},
                     [&](std::size_t i,const double* v){std::copy_n(v,3,owned.data()+3*i);},comm);
    bool same=true;
    for(auto i:touched) same=same && std::memcmp(&owned[3*i],&reference[3*i],3*sizeof(double))==0;
    CheckAll(same,"ECSIM_OWNED_MIDPOINT_SIGNED_ZERO",comm);
    Values summed(3*masterCount),folded;
    for(auto i:touched) for(int d=0;d<3;++d) summed[3*i+d]=pattern(3*i+d,rank+1);
    folded=summed;
    ordered.Sum(summed.data(),3);
    fold.Apply(folded.data(),3,comm);
    for(auto i:masters) same=same && std::memcmp(&folded[3*i],&summed[3*i],3*sizeof(double))==0;
    CheckAll(same,"ECSIM_OWNED_FOLD_SIGNED_ZERO",comm);
  }

  // ---- witness shadows (stage-2 runs with field_sums = owner) --------------
  // The fold of the pre-sum local vector must equal the stage-2 ordered sum
  // on M, bit for bit.
  void ShadowFold(Values local,const double* summed,int width) const {
    BoundedOpenMP::Timer timing(BoundedOpenMP::Phase::OwnedShadow);
    fold.Apply(local.data(),width,comm);
    bool same=true;
    for(auto i:masters) same=same && std::memcmp(&local[width*i],summed+width*i,width*sizeof(double))==0;
    ++shadowChecks;
    CheckAll(same,"ECSIM_OWNED_SHADOW_FOLD",comm);
  }
  // A halo route against the replicated vector: every received item must
  // equal the reader's own (gathered) copy.
  void ShadowRoute(const Routes& routes,const double* full,int width,const char* message) const {
    BoundedOpenMP::Timer timing(BoundedOpenMP::Phase::OwnedShadow);
    bool same=true;
    routes.Exchange(width,[&](std::size_t item){return full+width*item;},
                    [&](std::size_t item,const double* v) {
                      same=same && std::memcmp(v,full+width*item,width*sizeof(double))==0;
                    },comm);
    ++shadowChecks;
    CheckAll(same,message,comm);
  }
  // P1 of the raw drift ratio, formed by the owners from the summed
  // moments with the expression of BoundedComoving::DerivePartitioned.
  void ShadowRatio(const std::vector<std::array<double,4>>& moment) const {
    BoundedOpenMP::Timer timing(BoundedOpenMP::Phase::OwnedShadow);
    const auto ratio=[&](std::size_t i,double* out) {
      const auto& m=moment[i];
      for(int d=0;d<3;++d) out[d]=m[0]>0. ? m[d+1]/m[0] : 0.;
    };
    Values packed(3*masterCount);
    for(const auto& link:ratioHalo.sends) for(auto i:link.items) ratio(i,packed.data()+3*i);
    bool same=true;
    ratioHalo.Exchange(3,[&](std::size_t i){return packed.data()+3*i;},
                       [&](std::size_t i,const double* v) {
                         double expected[3];
                         ratio(i,expected);
                         same=same && std::memcmp(v,expected,sizeof(expected))==0;
                       },comm);
    ++shadowChecks;
    CheckAll(same,"ECSIM_OWNED_SHADOW_RATIO",comm);
  }
  // P5 after the stage-2 chart gathers: the box owners' nodes must equal
  // the reader's gathered charts.
  void ShadowCharts() const {
    if(!mixed) return;
    BoundedOpenMP::Timer timing(BoundedOpenMP::Phase::OwnedShadow);
    bool same=true;
    const auto compare=[&](std::size_t item,const double* v) {
      same=same && std::memcmp(v,ChartValue(item),3*sizeof(double))==0;
    };
    coarseRoute.Exchange(3,[&](std::size_t id){return ChartValue(id);},compare,comm);
    outputRoute.Exchange(3,[&](std::size_t item){return ChartValue(item);},compare,comm);
    shadowChecks+=2;
    CheckAll(same,"ECSIM_OWNED_SHADOW_CHART",comm);
  }

  // ---- step 3.2: the owned comoving drift (design section 7, item 2) -------
  // field_partition = owned. The advance re-zeroes comoving.moment on T and
  // accumulates the owned cells' shapes as before (entries outside T stay
  // +0). FoldMoments then leaves the ordered totals on M (P2, 4 wide);
  // ghost entries keep this rank's local partials. Collective.
  void FoldMoments(BoundedComoving& comoving) const {
    static_assert(sizeof(std::array<double,4>)==4*sizeof(double));
    fold.Apply(comoving.moment.data()->data(),4,comm);
  }

  // From the folded moments: velocity and motional on T, bitwise the values
  // that field_partition = distributed forms there (DerivePartitioned,
  // ApplyPartitioned, DeriveMotional), with no full-length work:
  //   1. the validity check and the raw ratio m[d+1]/m[0] on M (the same
  //      expression), then the validity flag over all ranks (MPI_MIN);
  //   2. P1 of the raw ratio to R (the masters the halo boxes read);
  //   3. coarse chart: initialize the halo box X from the raw ratio,
  //      SmoothBox; only the own box B is valid afterwards;
  //   4. P5 of C: the coarse nodes the fine filter reads through FromCoarse
  //      outside this rank's own coarse box, from their box owners;
  //   5. fine chart: initialize X from the fine traces of the raw ratio,
  //      SmoothBox;
  //   6. P5 of O: the chart nodes behind the outputs on T outside the own
  //      boxes, from their box owners;
  //   7. velocity on T through masterOutput; motional on T =
  //      -Cross(velocity, nodalB).
  // Entries outside T are not written. empty and maxBulkDeviation are not
  // formed: the witness comparison is their only reader.
  //
  // poison (witness runs only): NaN in every value the step must not read,
  // namely moment on G after the fold, every raw ratio that is neither formed
  // on M nor received, both charts before initialization (value and old, so
  // the stale reads beyond the halo box see NaN), and each chart's halo
  // margin X minus B after its filter, before P5 delivers C and O. A read
  // of any of them reaches a result on T as NaN, which the advance's
  // comparison with the distributed drift catches. Collective.
  //
  // Timing (trace runs): the compute parts under drift_smooth, the
  // exchanges and the validity flag under owned_exchange, never nested.
  void DeriveDrift(BoundedComoving& comoving,const Values& nodalB,bool poison) const {
    Check(mixed && comoving.mixedVelocity.get()==mixed,"ECSIM_OWNED_DRIFT_CHART");
    std::optional<BoundedOpenMP::Timer> timer;
    const auto compute=[&]{timer.reset(); timer.emplace(BoundedOpenMP::Phase::DriftSmooth);};
    const auto exchange=[&]{timer.reset(); timer.emplace(BoundedOpenMP::Phase::OwnedExchange);};
    compute();
    auto& chart=*comoving.mixedVelocity;  // the object behind mixed (non-const)
    const auto& part=*chart.partition;
    auto& moment=comoving.moment;
    auto& velocity=comoving.velocity;
    const double nan=std::numeric_limits<double>::quiet_NaN();
    const Vec nanVec{nan,nan,nan};
    if(poison) {
      for(auto i:ghostMasters) moment[i].fill(nan);
      std::fill(velocity.begin(),velocity.end(),nan);
    }
    // 1. Validity and raw ratio on M.
    int valid=1;
    for(auto i:masters) {
      const auto& m=moment[i];
      if(!(m[0]>=0. && std::isfinite(m[0]))) valid=0;
      for(int d=0;d<3;++d) velocity[3*i+d]=m[0]>0. ? m[d+1]/m[0] : 0.;
    }
    exchange();
    MPI_Allreduce(MPI_IN_PLACE,&valid,1,MPI_INT,MPI_MIN,comm);
    Check(valid,"relative current: invalid bulk mass");
    // 2. P1 of the raw ratio.
    ratioHalo.Exchange(3,[&](std::size_t i){return velocity.data()+3*i;},
                       [&](std::size_t i,const double* v){std::copy_n(v,3,velocity.data()+3*i);},comm);
    compute();
    auto& coarse=chart.coarse;
    auto& fine=chart.fine;
    if(poison) for(auto* grid:{&coarse,&fine}) {
      std::fill(grid->value.begin(),grid->value.end(),nanVec);
      std::fill(grid->old.begin(),grid->old.end(),nanVec);
    }
    const auto poisonMargin=[&](MixedVelocity::Grid& grid,const MixedVelocity::Partition::Chart& box) {
      box.halo.Each([&](int i,int j,int k) {
        if(!Inside(box.own[rank],{i,j,k})) grid.value[grid.Index(i,j,k)]=nanVec;
      });
    };
    // 3. Coarse halo box.
    const auto& coarseBox=part.chart[0];
    coarseBox.halo.Each([&](int i,int j,int k) {
      const int id=coarse.Index(i,j,k);
      std::copy_n(velocity.data()+3*chart.coarseMaster[id],3,coarse.value[id].begin());
    });
    chart.SmoothBox(coarse,false,coarseBox.halo);
    if(poison) poisonMargin(coarse,coarseBox);
    // 4. P5 of C.
    exchange();
    coarseRoute.Exchange(3,[&](std::size_t id){return coarse.value[id].data();},
                         [&](std::size_t id,const double* v){std::copy_n(v,3,coarse.value[id].begin());},comm);
    compute();
    // 5. Fine halo box.
    const auto& fineBox=part.chart[1];
    fineBox.halo.Each([&](int i,int j,int k) {
      const int id=fine.Index(i,j,k);
      fine.value[id]=N::Operator::Gather(chart.fineTrace[id],velocity);
    });
    chart.SmoothBox(fine,true,fineBox.halo);
    if(poison) poisonMargin(fine,fineBox);
    // 6. P5 of O (unified chart index).
    const auto node=[&](std::size_t item) {
      return item<coarseNodes ? coarse.value[item].data() : fine.value[item-coarseNodes].data();
    };
    exchange();
    outputRoute.Exchange(3,node,[&](std::size_t item,const double* v){std::copy_n(v,3,node(item));},comm);
    compute();
    // 7. Outputs on T.
    for(auto i:touched) {
      const auto [useFine,slot]=chart.masterOutput[i];
      const auto& v=(useFine ? fine : coarse).value[slot];
      std::copy_n(v.begin(),3,velocity.data()+3*i);
    }
    for(auto i:touched) {
      Vec u{},b{};
      std::copy_n(velocity.data()+3*i,3,u.begin());
      std::copy_n(nodalB.data()+3*i,3,b.begin());
      const auto cross=P::Cross(u,b);
      for(int d=0;d<3;++d) comoving.motional[3*i+d]=-cross[d];
    }
  }

  // ---- step 3.3: owned field operators (design section 7) ------------------
  // field_partition = owned. Term lists for this rank's outputs only, each
  // output keeping the term order of the stage-2 operator it replaces, so
  // every owned output is bitwise the stage-2 value:
  //   nodalTerms      output k = master touched[k]: the terms of
  //                   Operator::MagneticNodes (and FieldPartition::
  //                   MagneticNodes), weight = leaf volume * trace weight,
  //                   in leaf, corner and trace order. Leaves in L and H.
  //   transposeTerms  output k = scalar masterDofs[k]: the terms of the
  //                   serial CurlRows::Transpose scatter (and of
  //                   FieldPartition::Transpose), weight = curl coefficient *
  //                   leaf volume, in row-major order. Rows of L and H.
  //   pinnedTouched   pinned masters in T (BoundedMagnetic::Plan::Prepare
  //                   zeroes their perturbation).
  //   interface       the interface totals the corners of L read and the
  //                   virtual-centre rows behind them.
  // Built once at setup (BuildOperators) under field_partition = owned.
  struct Term {double weight; std::size_t index;};
  BoundedOpenMP::OrderedIncidence<Term> nodalTerms,transposeTerms;
  Items pinnedTouched;
  BoundedMagnetic::Plan::Subset interface;
  bool operators=false;

  void BuildOperators(const N::Operator& mesh,const BoundedFieldStorage::CurlRows& curl,
                      const BoundedMagnetic::Plan& magnetic) {
    constexpr std::size_t none=std::numeric_limits<std::size_t>::max();
    // Setup-only maps from a global index to this rank's output slot.
    std::vector<std::size_t> slot(masterCount,none);
    for(std::size_t k=0;k<touched.size();++k) slot[touched[k]]=k;
    // Only leaves in L and H have trace terms on T (H is defined so), and
    // ascending leaf order keeps the order of the full projection.
    nodalTerms.Build(touched.size(),[&](const auto& emit) {
      for(auto l:heldLeaves)
        for(const auto& shape:mesh.CornerTrace(l))
          for(const auto& [i,p]:shape) if(slot[i]!=none) emit(slot[i],Term{mesh.CellVolume(l)*p,l});
    });
    slot.assign(3*masterCount,none);
    for(std::size_t k=0;k<masterDofs.size();++k) slot[masterDofs[k]]=k;
    bool covered=true;
    std::vector<char> heldLeaf(leafCount);
    for(auto l:heldLeaves) heldLeaf[l]=1;
    transposeTerms.Build(masterDofs.size(),[&](const auto& emit) {
      curl.EachTerm([&](std::size_t row,std::size_t column,double coefficient) {
        if(slot[column]==none) return;
        covered=covered && heldLeaf[row/3];
        emit(slot[column],Term{coefficient*mesh.CellVolume(row/3),row});
      });
    });
    std::set_intersection(magnetic.Pinned().begin(),magnetic.Pinned().end(),touched.begin(),touched.end(),
                          std::back_inserter(pinnedTouched));
    interface=magnetic.InterfaceSubset(leaves);
    // S1 for the interface: every physical donor of the subset is held.
    for(auto l:magnetic.InterfaceDonorLeaves(leaves)) covered=covered && heldLeaf[l];
    CheckAll(covered,"ECSIM_OWNED_OPERATOR_COVERAGE",comm);
    operators=true;
    const long long values[]{static_cast<long long>(nodalTerms.entries.size()),
        static_cast<long long>(transposeTerms.entries.size()),static_cast<long long>(pinnedTouched.size()),
        static_cast<long long>(interface.rows.size()),static_cast<long long>(interface.totals.size()),
        static_cast<long long>(heldLeaves.size()),
        static_cast<long long>(nodalTerms.Bytes()+transposeTerms.Bytes()+
                               sizeof(std::size_t)*(pinnedTouched.capacity()+interface.rows.capacity()+
                                                    interface.totals.capacity()))};
    const char* names[]{"nodal_terms","transpose_terms","pinned","interface_rows","interface_totals",
                        "held_leaves","bytes"};
    char line[1024];
    int n=std::snprintf(line,sizeof(line),"ECSIM_BOUNDED_OWNED_OPERATORS_V1 ranks=%d",size);
    for(int k=0;k<7;++k) {
      long long maximum=values[k],sum=values[k];
      MPI_Allreduce(MPI_IN_PLACE,&maximum,1,MPI_LONG_LONG,MPI_MAX,comm);
      MPI_Allreduce(MPI_IN_PLACE,&sum,1,MPI_LONG_LONG,MPI_SUM,comm);
      n+=std::snprintf(line+n,sizeof(line)-n," %s_max=%lld %s_mean=%.1f",names[k],maximum,names[k],double(sum)/size);
    }
    if(!rank) std::printf("%s\n",line);
  }

  // Design 7.1: nodal B on T from b on L and H. The per-output expression of
  // FieldPartition::MagneticNodes (sum of (weight*b)/8 from +0, divided by
  // the master volume), then the pinned masters of T to 0 and the uniform
  // background added, as BoundedMagnetic::Plan::Prepare does. Writes T only.
  void NodalB(const N::Operator& mesh,const Values& b,const Vec& background,Values& nodal) const {
    for(std::size_t k=0;k<touched.size();++k) {
      const auto i=touched[k];
      for(int d=0;d<3;++d) {
        double sum=0.;
        for(auto j=nodalTerms.offsets[k];j<nodalTerms.offsets[k+1];++j) {
          const auto& term=nodalTerms.entries[j];
          sum+=term.weight*b[3*term.index+d]/8.;
        }
        nodal[3*i+d]=sum/mesh.volume[3*i+d];
      }
    }
    for(auto i:pinnedTouched) std::fill_n(nodal.data()+3*i,3,0.);
    for(auto i:touched) for(int d=0;d<3;++d) nodal[3*i+d]+=background[d];
  }

  // Design 7.4 and 7.10: L^T V_B x on M from x on L and H, one output
  // scalar at a time (sum of weight*x from +0). out(k,value) receives
  // output k (scalar masterDofs[k]).
  template<class Out>
  void Transpose(const Values& x,const Out& out) const {
    for(std::size_t k=0;k<masterDofs.size();++k) {
      double sum=0.;
      for(auto j=transposeTerms.offsets[k];j<transposeTerms.offsets[k+1];++j) {
        const auto& term=transposeTerms.entries[j];
        sum+=term.weight*x[term.index];
      }
      out(k,sum);
    }
  }

  // Design 7.8: the packed curl rows of L (CurlRows::ApplyRows: each row
  // from +0 in stored order), reading e on T. Writes the rows of L only.
  void Curl(const BoundedFieldStorage::CurlRows& curl,const Values& e,Values& out) const {
    for(auto l:leaves) curl.ApplyRows(e,3*l,3*l+3,out.data()+3*l);
  }

  // P1 of a master vector (M to G) and P3 of a leaf vector (L to H).
  void MidHalo(Values& v) const {
    midHalo.Exchange(3,[&](std::size_t i){return v.data()+3*i;},
                     [&](std::size_t i,const double* x){std::copy_n(x,3,v.data()+3*i);},comm);
  }
  void CurlHalo(Values& v) const {
    curlHalo.Exchange(3,[&](std::size_t l){return v.data()+3*l;},
                      [&](std::size_t l,const double* x){std::copy_n(x,3,v.data()+3*l);},comm);
  }

  // Witness runs of the owned step only (full length): every rank receives
  // a bitwise copy of the owners' entries of a master vector (M of every
  // rank) or a leaf vector (L of every rank), 3 doubles per item, through
  // one MPI_Allgatherv. The item order of each rank's block is recomputed
  // from the replicated owner maps. Collective.
  struct GatherPlan {Items order; std::vector<int> counts,offsets; Values send,receive;};
  mutable GatherPlan masterGather,leafGather;
  void GatherOwned(const Values& v,bool leafVector,Values& full) const {
    auto& plan=leafVector ? leafGather : masterGather;
    const auto& owner=leafVector ? leafOwner : masterOwner;
    const auto& own=leafVector ? leaves : masters;
    const std::size_t count=owner.size();
    if(plan.order.empty()) {
      plan.counts.assign(size,0);
      for(auto r:owner) plan.counts[r]+=3;
      plan.offsets.assign(size+1,0);
      for(int r=0;r<size;++r) plan.offsets[r+1]=plan.offsets[r]+plan.counts[r];
      Check(3*count<=static_cast<std::size_t>(std::numeric_limits<int>::max()),"ECSIM_OWNED_GATHER_COUNT");
      std::vector<std::size_t> next(size);
      for(int r=0;r<size;++r) next[r]=plan.offsets[r]/3;
      plan.order.resize(count);
      for(std::size_t i=0;i<count;++i) plan.order[next[owner[i]]++]=i;
      plan.receive.resize(3*count);
    }
    plan.send.resize(3*own.size());
    for(std::size_t k=0;k<own.size();++k) std::copy_n(v.data()+3*own[k],3,plan.send.data()+3*k);
    MPI_Allgatherv(plan.send.data(),static_cast<int>(plan.send.size()),MPI_DOUBLE,plan.receive.data(),
                   plan.counts.data(),plan.offsets.data(),MPI_DOUBLE,comm);
    full.resize(3*count);
    for(std::size_t k=0;k<count;++k) std::copy_n(plan.receive.data()+3*k,3,full.data()+3*plan.order[k]);
  }

  // ---- receipt and benchmark ---------------------------------------------
  void Receipt() const {
    const auto stats=[&](long long value,long long& maximum,double& mean) {
      long long m=value,s=value;
      MPI_Allreduce(MPI_IN_PLACE,&m,1,MPI_LONG_LONG,MPI_MAX,comm);
      MPI_Allreduce(MPI_IN_PLACE,&s,1,MPI_LONG_LONG,MPI_SUM,comm);
      maximum=m;
      mean=double(s)/size;
    };
    const long long sets[]{static_cast<long long>(leaves.size()),static_cast<long long>(masters.size()),
        static_cast<long long>(freeOwned.size()),static_cast<long long>(touched.size()),
        static_cast<long long>(ghostMasters.size()),static_cast<long long>(ghostLeaves.size()),
        static_cast<long long>(ratioMasters.size()),static_cast<long long>(coarseNeeds.size()),
        static_cast<long long>(outputNeeds.size())};
    const char* names[]{"L","M","F","T","G","H","R","C","O"};
    char line[2048];
    int n=std::snprintf(line,sizeof(line),"ECSIM_BOUNDED_OWNED_LAYOUT_V1 ranks=%d leaves=%zu masters=%zu free=%zu drift=%s",
                        size,leafCount,masterCount,freeCount,mixed ? "mixed" : "none");
    for(int k=0;k<9;++k) {
      long long maximum=0;
      double mean=0.;
      stats(sets[k],maximum,mean);
      n+=std::snprintf(line+n,sizeof(line)-n," %s_max=%lld %s_mean=%.1f",names[k],maximum,names[k],mean);
    }
    if(!rank) std::printf("%s selftest=exact\n",line);
    const auto route=[&](const char* name,const Routes& routes,int width) {
      long long values[4]{static_cast<long long>(routes.sends.size()),static_cast<long long>(routes.receives.size()),
                          Routes::Count(routes.sends),Routes::Count(routes.receives)};
      long long maximum[4];
      double mean[4];
      for(int k=0;k<4;++k) stats(values[k],maximum[k],mean[k]);
      if(!rank)
        std::printf("ECSIM_BOUNDED_OWNED_ROUTE_V1 route=%s width=%d send_links_max=%lld send_links_mean=%.1f "
                    "receive_links_max=%lld receive_links_mean=%.1f sent_items_max=%lld sent_items_mean=%.1f "
                    "received_items_max=%lld received_items_mean=%.1f sent_bytes_max=%lld received_bytes_max=%lld\n",
                    name,width,maximum[0],mean[0],maximum[1],mean[1],maximum[2],mean[2],maximum[3],mean[3],
                    8*width*maximum[2],8*width*maximum[3]);
    };
    route("fold",fold.routes,3);
    route("mid",midHalo,3);
    route("curl",curlHalo,3);
    if(mixed) {
      route("ratio",ratioHalo,3);
      route("coarse",coarseRoute,3);
      route("output",outputRoute,3);
    }
  }

  // Trace mode: each primitive runs `repeats` times on synthetic data over
  // the real routes, after a barrier; the receipt gives the per-call time
  // (per-rank mean) as min, mean and max over ranks, and the number of
  // calls an owned step would make. Moves no state.
  void Benchmark(int repeats=20) const {
    Values masterValues(4*masterCount,1.),leafValues(3*leafCount,1.);
    Values chartValues(mixed ? 3*(coarseNodes+mixed->fine.value.size()) : 0,1.);
    long double scalars[9]{};
    int flag=1;
    struct Primitive {const char* name; int width,callsPerStep; std::function<void()> run;};
    std::vector<Primitive> list{
        {"fold",3,2,[&]{fold.Apply(masterValues.data(),3,comm);}},
        {"fold",4,1,[&]{fold.Apply(masterValues.data(),4,comm);}},
        {"mid",3,1,[&]{midHalo.Exchange(3,[&](std::size_t i){return masterValues.data()+3*i;},
                                       [&](std::size_t i,const double* v){std::copy_n(v,3,masterValues.data()+3*i);},comm);}},
        {"curl",3,1,[&]{curlHalo.Exchange(3,[&](std::size_t l){return leafValues.data()+3*l;},
                                         [&](std::size_t l,const double* v){std::copy_n(v,3,leafValues.data()+3*l);},comm);}},
        {"scalar",1,2,[&]{Combine(scalars,1);}},
        {"scalar",9,1,[&]{Combine(scalars,9);}},
        {"validity",1,1,[&]{MPI_Allreduce(MPI_IN_PLACE,&flag,1,MPI_INT,MPI_MIN,comm);}}};
    if(mixed) {
      list.push_back({"ratio",3,1,[&]{ratioHalo.Exchange(3,[&](std::size_t i){return masterValues.data()+3*i;},
          [&](std::size_t i,const double* v){std::copy_n(v,3,masterValues.data()+3*i);},comm);}});
      list.push_back({"coarse",3,1,[&]{coarseRoute.Exchange(3,[&](std::size_t i){return chartValues.data()+3*i;},
          [&](std::size_t i,const double* v){std::copy_n(v,3,chartValues.data()+3*i);},comm);}});
      list.push_back({"output",3,1,[&]{outputRoute.Exchange(3,[&](std::size_t i){return chartValues.data()+3*i;},
          [&](std::size_t i,const double* v){std::copy_n(v,3,chartValues.data()+3*i);},comm);}});
    }
    for(const auto& primitive:list) {
      primitive.run();  // warm the buffers
      MPI_Barrier(comm);
      const auto begin=std::chrono::steady_clock::now();
      for(int k=0;k<repeats;++k) primitive.run();
      double perCall=std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count()/repeats;
      double minimum=perCall,maximum=perCall,sum=perCall;
      MPI_Allreduce(MPI_IN_PLACE,&minimum,1,MPI_DOUBLE,MPI_MIN,comm);
      MPI_Allreduce(MPI_IN_PLACE,&maximum,1,MPI_DOUBLE,MPI_MAX,comm);
      MPI_Allreduce(MPI_IN_PLACE,&sum,1,MPI_DOUBLE,MPI_SUM,comm);
      if(!rank)
        std::printf("ECSIM_BOUNDED_OWNED_BENCH_V1 primitive=%s width=%d calls_per_step=%d repeats=%d "
                    "per_call_s_min=%.4e per_call_s_mean=%.4e per_call_s_max=%.4e\n",
                    primitive.name,primitive.width,primitive.callsPerStep,repeats,minimum,sum/size,maximum);
    }
  }
};

}  // namespace OwnedField
