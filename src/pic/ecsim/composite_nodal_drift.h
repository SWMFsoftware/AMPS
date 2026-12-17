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

  void Smooth(Grid& grid,bool isFine) const {
    for(int stride:{1,2,1,2,1}) for(int axis=0;axis<3;++axis) {
      grid.old=grid.value;
      for(int k=0;k<grid.side;++k) for(int j=0;j<grid.side;++j) for(int i=0;i<grid.side;++i) {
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
};

struct BoundedComoving {
  const N::Operator& mesh;
  int end;
  std::unique_ptr<MixedVelocity> mixedVelocity;
  std::vector<std::size_t> nodeAt;
  std::vector<std::array<double,4>> moment;
  Values velocity, motional;
  std::size_t empty=0;
  double maxBulkDeviation=0.;
  const Vec exterior;

  std::size_t Key(const N::Point& p) const {
    return p[0]+(end+1)*(p[1]+(end+1)*p[2]);
  }

  BoundedComoving(const N::Operator& op,const Catalogue& geometry,int last,bool refined,const Vec& flow)
      :mesh(op),end(last),nodeAt(mesh.nodes.size()),moment(mesh.nodes.size()),
       velocity(mesh.volume.size()),motional(mesh.volume.size()),exterior(flow) {
    if(refined) {
      mixedVelocity=std::make_unique<MixedVelocity>(op,geometry,last,flow);
      return;
    }
    Check(static_cast<std::size_t>((end+1)*(end+1)*(end+1))==mesh.nodes.size(),
          "relative current: a complete uniform cube is required");
    std::vector<bool> owned(mesh.nodes.size());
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
    if(at[axis]<0 || at[axis]>end) return exterior;
    Vec value{};
    std::copy_n(old.data()+3*nodeAt[Key(at)],3,value.begin());
    return value;
  }

  void Finish(const Values& magnetic) {
    // The ratio of the summed raw mass and momentum is formed after
    // exchange. Any common wall-volume factor cancels in the ratio.
    static_assert(sizeof(std::array<double,4>)==4*sizeof(double));
    MPI_Allreduce(MPI_IN_PLACE,moment.data(),4*int(moment.size()),MPI_DOUBLE,MPI_SUM,
                  MPI_GLOBAL_COMMUNICATOR);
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
          if(x[axis]==0) lo=hi;
          if(x[axis]==end) hi=lo;
          for(int d=0;d<3;++d) velocity[3*i+d]=.5*old[3*i+d]+.25*(lo[d]+hi[d]);
        }
      }
    }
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
