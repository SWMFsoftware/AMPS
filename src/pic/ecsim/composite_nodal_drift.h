#pragma once

// Internal to the bounded composite-nodal advance. Coordinates are integer
// ticks on the finest physical lattice. These auxiliary velocity grids do
// not add electric unknowns or alter the constrained Maxwell traces.
struct MixedVelocity {
  using Point=N::Point;
  using Row=N::Row;
  struct Grid {
    int first, spacing, cells, side;
    std::vector<Vec> value, old;
    Grid(int a,int step,int n):first(a),spacing(step),cells(n),side(n+1),
        value(static_cast<std::size_t>(side)*side*side),old(value.size()) {}
    int Index(int i,int j,int k) const {return i+side*(j+side*k);}
    int Key(const Point& p) const {
      return Index((p[0]-first)/spacing,(p[1]-first)/spacing,(p[2]-first)/spacing);
    }
  };

  Grid coarse, fine;
  std::vector<Row> fineTrace;
  std::vector<std::size_t> coarseMaster;
  struct Output {bool fine; int slot;};
  std::vector<Output> masterOutput;
  const Vec exterior;

  struct Patch { int first, cells; };

  static Patch FindPatch(const Catalogue& geometry,int end) {
    // Recover the single centred cube from the physical leaves. The
    // width may stay fixed as the outer box grows. Both its faces must
    // land on coarse nodes so the coarse trace is shared by the charts.
    Point lower{end,end,end},upper{};
    for(const auto& leaf:geometry) {
      if(leaf.width!=1) continue;
      for(int d=0;d<3;++d) {
        lower[d]=std::min(lower[d],leaf.lower[d]);
        upper[d]=std::max(upper[d],leaf.lower[d]+1);
      }
    }
    const int start=lower[0],stop=upper[0];
    // Two fine ticks clear every ghost tap at the outer wall. The
    // constructor checks all leaves against this cube, so a bounding
    // box spanning multiple patches or a hole is still refused.
    Check(start>=2 && stop<=end-2 && stop>start && start%2==0 &&
          stop%2==0 && start+stop==end &&
          lower==Point{start,start,start} && upper==Point{stop,stop,stop},
          "ECSIM_COMPOSITE_NODAL_DRIFT_REQUIRES_CENTRAL_2_TO_1_PATCH");
    return {start,stop-start};
  }

  MixedVelocity(const N::Operator& mesh,const Catalogue& geometry,int end,const Vec& flow)
      :MixedVelocity(mesh,geometry,end,flow,FindPatch(geometry,end)) {}

  MixedVelocity(const N::Operator& mesh,const Catalogue& geometry,int end,const Vec& flow,Patch patch)
      :coarse(0,2,end/2),fine(patch.first,1,patch.cells),fineTrace(fine.value.size()),
       coarseMaster(coarse.value.size(),mesh.nodes.size()),masterOutput(mesh.nodes.size()),exterior(flow) {
    Check(end%4==0 && end>=8,"ECSIM_COMPOSITE_NODAL_DRIFT_PATCH_ALIGNMENT");
    // The filter uses two dense charts and a two-fine-node ghost reach.
    // A different mixed layout can still use the laboratory current.
    for(const auto& leaf:geometry) {
      const bool interior=std::all_of(leaf.lower.begin(),leaf.lower.end(),[&](int x) {
        return x>=fine.first && x<fine.first+fine.cells;
      });
      Check((interior && leaf.width==1) || (!interior && leaf.width==2),
            "ECSIM_COMPOSITE_NODAL_DRIFT_REQUIRES_CENTRAL_2_TO_1_PATCH");
    }
    for(std::size_t i=0;i<mesh.nodes.size();++i) {
      const auto& p=mesh.nodes[i];
      const bool onCoarse=std::all_of(p.begin(),p.end(),[](int x){return x%2==0;});
      if(onCoarse) coarseMaster.at(coarse.Key(p))=i;
      // The interface field trace is coarse-owned, including coincident
      // nodes. Use the fine result only for strictly interior masters.
      const bool inner=std::all_of(p.begin(),p.end(),[&](int x){
        return x>fine.first && x<fine.first+fine.cells;
      });
      Check(inner || onCoarse,"mixed velocity: extra master on the interface");
      masterOutput[i]={inner,inner ? fine.Key(p) : coarse.Key(p)};
    }
    Check(std::none_of(coarseMaster.begin(),coarseMaster.end(),
                       [&](std::size_t i){return i==mesh.nodes.size();}),
          "mixed velocity: base grid is incomplete");
    for(std::size_t l=0;l<geometry.size();++l) {
      if(geometry[l].width!=1) continue;
      for(unsigned c=0;c<8;++c) {
        const auto p=N::Corner(geometry[l],c);
        const auto& row=mesh.CornerTrace(l)[c];
        auto& stored=fineTrace.at(fine.Key(p));
        Check(stored.empty() || stored==row,"mixed velocity: inconsistent fine trace");
        stored=row;
      }
    }
    for(const auto& row:fineTrace) {
      double total=0.;
      for(const auto& term:row) total+=term.second;
      Check(total==1.,"mixed velocity: fine trace does not reproduce constants");
    }
  }

  Vec FromCoarse(const Point& p) const {
    // Trilinear coarse-to-fine ghost extension. Points live on integer
    // fine ticks so the fractional offsets are exactly zero or one half.
    Vec result{};
    for(unsigned c=0;c<8;++c) {
      Point at{};
      double weight=1.;
      for(int d=0;d<3;++d) {
        const int up=(c>>d)&1;
        at[d]=p[d]-(p[d]%2)+2*up;
        const double fraction=.5*(p[d]%2);
        weight*=up ? fraction : 1.-fraction;
      }
      if(weight==0.) continue;
      const auto& v=coarse.value[coarse.Key(at)];
      for(int d=0;d<3;++d) result[d]+=weight*v[d];
    }
    return result;
  }

  // The filter passes, in order. Their sum is the reach of the complete
  // filter along each axis (see Halo).
  static constexpr std::array<int,5> strides{1,2,1,2,1};

  // One node of one pass: grid.value at index from grid.old. Both the
  // whole-chart Smooth and the partitioned SmoothBox call this, so a node
  // gets the same expression and operand order in either path.
  void Update(Grid& grid,bool isFine,int i,int j,int k,int stride,int axis) const {
    const Point index{i,j,k};
    auto sample=[&](int shift){
      auto at=index;
      at[axis]+=shift;
      if(at[axis]>=0 && at[axis]<grid.side) return grid.old[grid.Index(at[0],at[1],at[2])];
      if(!isFine) return exterior;
      // The central patch stays away from the physical outer wall,
      // including the widest two-node fine-grid tap.
      for(int d=0;d<3;++d) at[d]+=grid.first;
      return FromCoarse(at);
    };
    auto lo=sample(-stride),hi=sample(stride);
    if(!isFine && index[axis]==0) lo=hi;
    if(!isFine && index[axis]==grid.cells) hi=lo;
    const int id=grid.Index(i,j,k);
    for(int d=0;d<3;++d) grid.value[id][d]=.5*grid.old[id][d]+.25*(lo[d]+hi[d]);
  }

  void Smooth(Grid& grid,bool isFine) const {
    for(int stride:strides) for(int axis=0;axis<3;++axis) {
      grid.old=grid.value;
      for(int k=0;k<grid.side;++k) for(int j=0;j<grid.side;++j) for(int i=0;i<grid.side;++i)
        Update(grid,isFine,i,j,k,stride,axis);
    }
  }

  // ---- field_partition = distributed -------------------------------------
  // Each rank filters a box of each chart and the boxes are gathered, so the
  // replicated 15 passes over both charts become passes over one box plus a
  // margin. A node's final value depends only on initial values within
  // Halo() nodes along each axis (each pass reads +-stride along its axis).
  // A rank therefore filters its own box widened by Halo() (clipped to the
  // chart): margin nodes may read stale values beyond the widened box, but
  // that error moves inward by one stride per pass along that axis and so
  // never reaches the own box, whose nodes are bitwise those of Smooth.
  // Chart edges keep their exact treatment because the box keeps global
  // indices. The fine chart reads the coarse result through FromCoarse, so
  // the coarse boxes are gathered before the fine pass.
  static constexpr int Halo() {
    int reach=0;
    for(int stride:strides) reach+=stride;
    return reach;
  }

  struct Box {
    std::array<int,3> lo{},hi{};  // node indices, half open
    std::size_t Size() const {
      std::size_t n=1;
      for(int d=0;d<3;++d) n*=static_cast<std::size_t>(std::max(0,hi[d]-lo[d]));
      return n;
    }
    template<class Visit> void Each(const Visit& visit) const {
      if(Size()==0) return;
      for(int k=lo[2];k<hi[2];++k) for(int j=lo[1];j<hi[1];++j) for(int i=lo[0];i<hi[0];++i) visit(i,j,k);
    }
  };

  struct Partition {
    MPI_Comm comm=MPI_COMM_NULL;
    int rank=0,size=1;
    std::array<int,3> dims{1,1,1};  // MPI_Dims_create process grid
    struct Chart {
      std::vector<Box> own;          // every rank's own box
      Box halo;                      // this rank's own box widened by Halo()
      std::vector<int> counts,offsets;  // Allgatherv layout, 3 doubles per node
      std::vector<double> send,packed;
    };
    std::array<Chart,2> chart;       // 0 coarse, 1 fine
    std::vector<std::size_t> masters;  // masters read by this rank's halo boxes
  };
  std::unique_ptr<Partition> partition;

  static int Split(int n,int part,int parts) {
    return static_cast<int>(static_cast<long long>(n)*part/parts);
  }

  // Collective only through MPI_Comm_rank/size. Every rank derives every
  // box from MPI_Dims_create, so the layouts agree without exchange.
  void EnablePartition(MPI_Comm comm) {
    auto p=std::make_unique<Partition>();
    p->comm=comm;
    MPI_Comm_rank(comm,&p->rank);
    MPI_Comm_size(comm,&p->size);
    int dims[3]{0,0,0};
    MPI_Dims_create(p->size,3,dims);
    p->dims={dims[0],dims[1],dims[2]};
    std::vector<char> needed(masterOutput.size());
    for(int g=0;g<2;++g) {
      const Grid& grid=g ? fine : coarse;
      auto& chart=p->chart[g];
      chart.own.resize(p->size);
      chart.counts.resize(p->size);
      chart.offsets.resize(p->size);
      long long total=0;
      for(int r=0;r<p->size;++r) {
        const int coordinate[3]{r%dims[0],(r/dims[0])%dims[1],r/(dims[0]*dims[1])};
        Box box;
        for(int d=0;d<3;++d) {
          box.lo[d]=Split(grid.side,coordinate[d],dims[d]);
          box.hi[d]=Split(grid.side,coordinate[d]+1,dims[d]);
        }
        chart.own[r]=box;
        chart.offsets[r]=static_cast<int>(total);
        chart.counts[r]=static_cast<int>(3*box.Size());
        total+=chart.counts[r];
        Check(total<=std::numeric_limits<int>::max(),"ECSIM_COMPOSITE_NODAL_MPI_COUNT_OVERFLOW");
      }
      Check(total==3*static_cast<long long>(grid.value.size()),"mixed velocity: partition does not tile the chart");
      const auto& own=chart.own[p->rank];
      if(own.Size()>0) for(int d=0;d<3;++d) {
        chart.halo.lo[d]=std::max(0,own.lo[d]-Halo());
        chart.halo.hi[d]=std::min(grid.side,own.hi[d]+Halo());
      }
      chart.send.resize(chart.counts[p->rank]);
      chart.packed.resize(total);
      // Raw drift entries this rank's halo box reads (ApplyPartitioned).
      chart.halo.Each([&](int i,int j,int k) {
        const int id=grid.Index(i,j,k);
        if(g==0) needed[coarseMaster[id]]=1;
        else for(const auto& term:fineTrace[id]) needed[term.first]=1;
      });
    }
    for(std::size_t i=0;i<needed.size();++i) if(needed[i]) p->masters.push_back(i);
    partition=std::move(p);
  }

  void SmoothBox(Grid& grid,bool isFine,const Box& box) const {
    if(box.Size()==0) return;
    const int width=box.hi[0]-box.lo[0];
    for(int stride:strides) for(int axis=0;axis<3;++axis) {
      for(int k=box.lo[2];k<box.hi[2];++k) for(int j=box.lo[1];j<box.hi[1];++j) {
        const auto row=grid.value.begin()+grid.Index(box.lo[0],j,k);
        std::copy(row,row+width,grid.old.begin()+grid.Index(box.lo[0],j,k));
      }
      box.Each([&](int i,int j,int k){Update(grid,isFine,i,j,k,stride,axis);});
    }
  }

  // Replace every node of the chart by the owner's filtered value. The
  // gather moves values only.
  void GatherChart(Grid& grid,Partition::Chart& chart) const {
    std::size_t n=0;
    chart.own[partition->rank].Each([&](int i,int j,int k) {
      for(double value:grid.value[grid.Index(i,j,k)]) chart.send[n++]=value;
    });
    {
      BoundedOpenMP::Timer timing(BoundedOpenMP::Phase::FieldGather);
      MPI_Allgatherv(chart.send.data(),chart.counts[partition->rank],MPI_DOUBLE,chart.packed.data(),
                     chart.counts.data(),chart.offsets.data(),MPI_DOUBLE,partition->comm);
    }
    for(int r=0;r<partition->size;++r) {
      n=chart.offsets[r];
      chart.own[r].Each([&](int i,int j,int k) {
        for(auto& value:grid.value[grid.Index(i,j,k)]) value=chart.packed[n++];
      });
    }
  }

  void Apply(Values& velocity) {
    // The raw drift was formed from total owned particle moments in the
    // constrained nodal space. Seed covered base nodes with the same raw
    // value at coincident fine masters. Reconstruct hanging fine corners
    // before either filter changes that input. Smooth in native level
    // cells, then combine coarse boundary and independent fine interior
    // samples. The usual master trace subsequently supplies a unique U
    // and E_m to each particle on either side of the interface.
    for(std::size_t i=0;i<coarseMaster.size();++i)
      std::copy_n(velocity.data()+3*coarseMaster[i],3,coarse.value[i].begin());
    for(std::size_t i=0;i<fineTrace.size();++i)
      fine.value[i]=N::Operator::Gather(fineTrace[i],velocity);
    Smooth(coarse,false);
    Smooth(fine,true);
    for(std::size_t i=0;i<masterOutput.size();++i) {
      const auto [useFine,slot]=masterOutput[i];
      const auto& v=(useFine ? fine : coarse).value[slot];
      std::copy_n(v.begin(),3,velocity.data()+3*i);
    }
  }

  // Apply with field_partition = distributed. Collective. Reads the raw
  // drift only at partition->masters and returns every master's filtered
  // drift, bitwise equal to Apply.
  void ApplyPartitioned(Values& velocity) {
    auto& coarseChart=partition->chart[0];
    coarseChart.halo.Each([&](int i,int j,int k) {
      const int id=coarse.Index(i,j,k);
      std::copy_n(velocity.data()+3*coarseMaster[id],3,coarse.value[id].begin());
    });
    SmoothBox(coarse,false,coarseChart.halo);
    GatherChart(coarse,coarseChart);
    auto& fineChart=partition->chart[1];
    fineChart.halo.Each([&](int i,int j,int k) {
      const int id=fine.Index(i,j,k);
      fine.value[id]=N::Operator::Gather(fineTrace[id],velocity);
    });
    SmoothBox(fine,true,fineChart.halo);
    GatherChart(fine,fineChart);
    for(std::size_t i=0;i<masterOutput.size();++i) {
      const auto [useFine,slot]=masterOutput[i];
      const auto& v=(useFine ? fine : coarse).value[slot];
      std::copy_n(v.begin(),3,velocity.data()+3*i);
    }
  }
};

struct BoundedComoving {
  const N::Operator& mesh;
  int end;
  // Wall-treatment library: bit d set = axis d is periodic (uniform chart
  // only). The filter then wraps across that axis instead of reading the
  // mirrored inward sample or the exterior drift. Zero = bounded box.
  unsigned periodicAxes=0u;
  std::unique_ptr<MixedVelocity> mixedVelocity;
  std::vector<std::size_t> nodeAt;
  std::vector<std::array<double,4>> moment;
  Values velocity, motional;
  std::size_t empty=0;
  double maxBulkDeviation=0.;
  const Vec exterior;
  // field_sums = ordered: the moment sum in a fixed order (set by the advance).
  const BoundedFieldStorage::OrderedSum* orderedSum=nullptr;

  std::size_t Key(const N::Point& p) const {
    return p[0]+(end+1)*(p[1]+(end+1)*p[2]);
  }

  BoundedComoving(const N::Operator& op,const Catalogue& geometry,int last,bool refined,const Vec& flow,
                  unsigned periodic=0u)
      :mesh(op),end(last),periodicAxes(periodic),
       nodeAt(static_cast<std::size_t>(last+1)*(last+1)*(last+1)),moment(mesh.nodes.size()),
       velocity(mesh.volume.size()),motional(mesh.volume.size()),exterior(flow) {
    if(refined) {
      Check(!periodicAxes,"relative current: periodic axes require the uniform chart");
      mixedVelocity=std::make_unique<MixedVelocity>(op,geometry,last,flow);
      return;
    }
    // A bounded axis has end+1 node planes; a periodic axis end planes, its
    // two faces being one identified plane at 0.
    std::size_t expected=1;
    for(int d=0;d<3;++d) expected*=static_cast<std::size_t>((periodicAxes>>d)&1u ? end : end+1);
    Check(expected==mesh.nodes.size(),"relative current: a complete uniform cube is required");
    std::vector<bool> owned(nodeAt.size());
    for(std::size_t i=0;i<mesh.nodes.size();++i) {
      const auto& x=mesh.nodes[i];
      const auto key=Key(x);
      Check(key<nodeAt.size() && !owned[key],"relative current: duplicate or invalid velocity node");
      nodeAt[key]=i; owned[key]=true;
    }
  }

  void Begin() {std::fill(moment.begin(),moment.end(),std::array<double,4>{});}

  void Add(std::size_t node,double mass,const Vec& v) {
    auto& m=moment[node];
    m[0]+=mass;
    for(int d=0;d<3;++d) m[d+1]+=mass*v[d];
  }

  Vec Read(const Values& old,const N::Point& x,int axis,int shift) const {
    N::Point at=x;
    at[axis]+=shift;
    if((periodicAxes>>axis)&1u) at[axis]=((at[axis]%end)+end)%end;
    else if(at[axis]<0 || at[axis]>end) return exterior;
    Vec value{};
    std::copy_n(old.data()+3*nodeAt[Key(at)],3,value.begin());
    return value;
  }

  // field_partition = distributed: filter the mixed charts by rank boxes
  // (MixedVelocity::ApplyPartitioned). A uniform chart stays replicated.
  // Returns whether the partitioned filter is in use.
  bool EnablePartition(MPI_Comm comm) {
    if(!mixedVelocity) return false;
    mixedVelocity->EnablePartition(comm);
    return true;
  }
  bool Partitioned() const {return mixedVelocity && mixedVelocity->partition;}

  void Finish(const Values& magnetic) {
    SumMoments();
    BoundedOpenMP::Timer timing(BoundedOpenMP::Phase::DriftSmooth);
    Derive(magnetic,Partitioned());
  }

  void SumMoments() {
    // The ratio of the summed raw mass and momentum is formed after
    // exchange. Any common wall-volume factor cancels in the ratio.
    BoundedOpenMP::Timer timing(BoundedOpenMP::Phase::DriftSum);
    static_assert(sizeof(std::array<double,4>)==4*sizeof(double));
    if(orderedSum) orderedSum->Sum(moment.data()->data(),4);
    else MPI_Allreduce(MPI_IN_PLACE,moment.data(),4*int(moment.size()),MPI_DOUBLE,MPI_SUM,
                       MPI_GLOBAL_COMMUNICATOR);
  }

  // From the summed moments: velocity, motional, empty and maxBulkDeviation
  // on every rank. distributed=true needs Partitioned() and is collective;
  // its results are bitwise those of distributed=false.
  void Derive(const Values& magnetic,bool distributed) {
    if(distributed) DerivePartitioned();
    else DeriveVelocity();
    DeriveMotional(magnetic);
  }

  void DerivePartitioned() {
    // Validate and count empty masters over this rank's master range; the
    // integer results are exact global values after the reductions.
    const auto& p=*mixedVelocity->partition;
    const std::size_t first=moment.size()*p.rank/p.size,last=moment.size()*(p.rank+1)/p.size;
    int valid=1;
    long long localEmpty=0;
    for(std::size_t i=first;i<last;++i) {
      const auto& m=moment[i];
      if(!(m[0]>=0. && std::isfinite(m[0]))) valid=0;
      if(m[0]==0.) ++localEmpty;
    }
    MPI_Allreduce(MPI_IN_PLACE,&valid,1,MPI_INT,MPI_MIN,p.comm);
    Check(valid,"relative current: invalid bulk mass");
    MPI_Allreduce(MPI_IN_PLACE,&localEmpty,1,MPI_LONG_LONG,MPI_SUM,p.comm);
    empty=static_cast<std::size_t>(localEmpty);
    // The raw ratio only where this rank's halo boxes read it.
    for(auto i:p.masters) {
      const auto& m=moment[i];
      for(int d=0;d<3;++d) velocity[3*i+d]=m[0]>0. ? m[d+1]/m[0] : 0.;
    }
    mixedVelocity->ApplyPartitioned(velocity);
  }

  void DeriveVelocity() {
    empty=0;
    for(std::size_t i=0;i<moment.size();++i) {
      const auto& m=moment[i];
      Check(m[0]>=0. && std::isfinite(m[0]),"relative current: invalid bulk mass");
      if(m[0]==0.) ++empty;
      for(int d=0;d<3;++d) velocity[3*i+d]=m[0]>0. ? m[d+1]/m[0] : 0.;
    }
    if(mixedVelocity) mixedVelocity->Apply(velocity);
    else for(int stride:{1,2,1,2,1}) {
      for(int axis=0;axis<3;++axis) {
        const auto old=velocity;
        for(std::size_t i=0;i<mesh.nodes.size();++i) {
          const auto& x=mesh.nodes[i];
          auto lo=Read(old,x,axis,-stride),hi=Read(old,x,axis,stride);
          // A valid node on the physical plane uses the inward sample
          // twice. Inside the plane a stride of two can still reach an
          // exterior ghost, which reads the prescribed reservoir drift.
          // A periodic axis has no physical plane: Read has wrapped both samples.
          if(!((periodicAxes>>axis)&1u)) {
            if(x[axis]==0) lo=hi;
            if(x[axis]==end) hi=lo;
          }
          for(int d=0;d<3;++d) velocity[3*i+d]=.5*old[3*i+d]+.25*(lo[d]+hi[d]);
        }
      }
    }
  }

  void DeriveMotional(const Values& magnetic) {
    maxBulkDeviation=0.;
    for(std::size_t i=0;i<mesh.nodes.size();++i) {
      Vec u{},b{};
      std::copy_n(velocity.data()+3*i,3,u.begin());
      std::copy_n(magnetic.data()+3*i,3,b.begin());
      const auto cross=P::Cross(u,b);
      for(int d=0;d<3;++d) {
        motional[3*i+d]=-cross[d];
        maxBulkDeviation=std::max(maxBulkDeviation,std::abs(u[d]-exterior[d]));
      }
    }
  }
};
