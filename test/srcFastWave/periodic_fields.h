#pragma once

#include "ecsim/ampere_audit.h"
#include "ecsim/compatible_field_gather.h"
#include "ecsim/compatible_field_krylov.h"
#include "ecsim/composite_nodal.h"
#include "ecsim/field_method_input.h"
#include "ecsim/linked_particle_fields.h"
#include "ecsim/linear_solver_input.h"

#include "periodic_vacuum_inverse.h"
#include "nodal_point_preconditioner.h"
#include <fstream>
#include <iomanip>

#include <memory>
#include <unordered_map>

namespace FastWaveFields {
namespace E=PIC::FieldSolver::Electromagnetic::ECSIM;
namespace C=LinkedCochainAMR;
namespace N=E::CompositeNodal;
namespace V=C::LinkedVacuum;
namespace P=LinkedCochainParticleWork;
namespace Particle=PIC::ParticleBuffer;
namespace Periodic=PIC::BC::ExternalBoundary::Periodic;
using C::Index;
using C::Require;
using C::Values;
using P::Vector;
inline constexpr double fourPi=12.56637061435917295385;

// Use a separate runtime file alongside the generated legacy build deck.
// Rank zero broadcasts the resolved method, including input errors, before
// any rank can initialize fields or enter a different collective.
inline bool axialInitialGuess=false;
inline int nodalArm=int(NodalStudy::Arm::Archived);
inline bool dumpNodalState=false;
inline E::FieldMethod Select(const char* path,bool allowSlabPrototype=false) {
  E::FieldMethod method=E::FieldMethod::Native;
  int selection=-1;
  if (!PIC::ThisThread) {
    namespace In=AMPS::Input;
    In::Document input;
    auto status=In::ParseFile(path,&input);
    if (status.ok() && (input.root.blocks.size()!=1 || !input.root.assignments.empty()))
      status=In::ErrorAt(input.root.begin,"expected one ECSIM method block");
    if (status.ok()) {
      // The broader application parser still requires one method key.
      // Only this full 3-D verification fixture accepts a plane-packet
      // warm start. The default is the old 3-D field, as in the baseline.
      auto block=input.root.blocks.front();
      for (const auto key:{"preconditioner","dump_pre_solve"}) {
        const auto* value=block.Find(key);
        if (!value) continue;
        const auto* name=block.Find("method");
        if (!name || name->value!="composite-nodal")
          status=In::ErrorAt(value->where,"nodal study requires method = composite-nodal");
        else if (std::string_view(key)=="preconditioner") {
          try { nodalArm=int(NodalStudy::Parse(value->value)); }
          catch (const std::invalid_argument& ex) { status=In::ErrorAt(value->where,ex.what()); }
        } else if(value->value=="on" || value->value=="off") dumpNodalState=value->value=="on";
        else status=In::ErrorAt(value->where,"dump_pre_solve expects on or off");
        block.assignments.erase(std::remove_if(block.assignments.begin(),block.assignments.end(),
            [&](const auto& entry){return entry.key==key;}),block.assignments.end());
      }
      const auto* setting=block.Find("initial_guess");
      if (setting) {
        const auto* name=block.Find("method");
        if (!allowSlabPrototype || !name || name->value!="whole-edge-reconstructed" ||
            (setting->value!="previous" && setting->value!="axial-predictor"))
          status=In::ErrorAt(setting->where,"invalid whole-edge initial guess");
        else {
          axialInitialGuess=setting->value=="axial-predictor";
          block.assignments.erase(std::remove_if(block.assignments.begin(),block.assignments.end(),
              [](const auto& entry){return entry.key=="initial_guess";}),block.assignments.end());
        }
      }
      if (status.ok()) status=E::ParseFieldMethod(block,method,allowSlabPrototype);
    }
    if (status.ok()) selection=int(method);
    else std::fprintf(stderr,"%s\n",status.message.c_str());
  }
  MPI_Bcast(&nodalArm,1,MPI_INT,0,MPI_GLOBAL_COMMUNICATOR);
  MPI_Bcast(&dumpNodalState,1,MPI_C_BOOL,0,MPI_GLOBAL_COMMUNICATOR);
  MPI_Bcast(&axialInitialGuess,1,MPI_C_BOOL,0,MPI_GLOBAL_COMMUNICATOR);
  MPI_Bcast(&selection,1,MPI_INT,0,MPI_GLOBAL_COMMUNICATOR);
  Require(selection>=0,"fast-wave: invalid field-method input");
  return static_cast<E::FieldMethod>(selection);
}

} // namespace FastWaveFields
#include "reconstructed_slab.h"
namespace FastWaveFields {

struct LocalCell {
  int id;
  cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* leaf;
  int bin;
  double* fieldE;
  double* midpointE;
  double* fieldB;
  double* previousB;
  // Uniform leaves have 8 nodal or 18 cochain basis factors per
  // Cartesian component. Their global indices are the same for every
  // particle in the cell. Marker arrays retain only the local weights.
  std::array<std::array<int,18>,3> indices{};
  std::size_t first=0,end=0;
  std::array<std::vector<C::SparseRow>,3> trace;
};

struct Marker {
  const LocalCell* cell;
  std::array<std::array<double,18>,3> shape{};
  Vector x, v, oldB;
  double q, m, weight;
  int species;
};

} // namespace FastWaveFields
#include "ecsim/reconstructed_step.h"
namespace FastWaveFields {
using ReconstructedStep=E::WholeEdge::ReconstructedStep;
class Advance {
  E::FieldMethod method;
  E::PeriodicFieldKeys keys;
  Index count;
  std::vector<N::Leaf> cells;
  std::map<Index,int> mixedCellIds;
  std::vector<N::Row> affineB;
  std::vector<std::pair<int,Vector>> probes;
  Values mixedDiagonal;
  std::vector<LocalCell> owned;
  std::unique_ptr<N::Operator> nodal;
  std::unique_ptr<C::Complex> cochain;
  std::unique_ptr<V::Operator> metric;
  std::unique_ptr<ReconstructedSlab> slab;
  std::unique_ptr<ReconstructedStep> reconstructed;
  int guessIterations=0;
  Values electric, magnetic, midpoint;
  std::unique_ptr<PeriodicVacuumInverse> vacuumInverse;
  std::unique_ptr<NodalStudy::PointInverse> pointInverse;
  bool timeCurrentReduction=false;
  mutable double currentReductionSeconds=0.;
  std::vector<Marker> samples;
  std::unordered_map<long,std::size_t> byParticle;
  int step=0;
  double dt;
  double h=FastWaveAnalytic::active ? FastWaveAnalytic::h : 1.;
  double tick=h/4.;
  Values guide;
  double waveEnergy=0.,fieldEndpoint=0.,particleEndpoint=0.,residualWork=0.;
  double relativeResidual=0.,rhsNorm=0.,absoluteResidual=0.;
  double oldFieldEnergy=0.;
  double expectedGuideResidual=0.;
  int iterations=0,restarts=0;
  double uniformResponse=0.;
  const unsigned long meshGeneration;
  const int initialBOffset=E::CurrentBOffset;
  double beforePushEnergy=0., electricWork=0.;

  int CellId(const Index& tick) const {
    Index cell{};
    for (int d=0;d<3;++d) cell[d]=(tick[d]-keys.origin[d])/4;
    return (cell[0]*count[1]+cell[1])*count[2]+cell[2];
  }

  Values ElectricMetric(const Values& x) const {
    if (slab) return slab->electricMetric(x);
    if (metric) return metric->electric.Apply(x);
    Values y(x.size());
    for (std::size_t i=0;i<x.size();++i) y[i]=nodal->volume[i]*x[i];
    return y;
  }

  Values Curl(const Values& x) const {
    if (slab) return slab->curl(x);
    return cochain ? cochain->Apply(1,x) : nodal->Curl(x);
  }

  Values Ampere(const Values& x) const {
    if (slab) return slab->ampere(x);
    return cochain ? cochain->Transpose(1,metric->magnetic.Apply(x)) : nodal->CurlTranspose(x);
  }

  Values VacuumAction(const Values& x) const {
    return V::Axpy(ElectricMetric(x),.25*dt*dt,Ampere(Curl(x)));
  }

  static Vector Gather(const std::array<C::SparseRow,3>& shape,const Values& x) {
    Vector result{};
    for (int d=0;d<3;++d) result[d]=C::Complex::RowValue(shape[d],x);
    return result;
  }

  std::array<C::SparseRow,3> ElectricShape(int l,const Vector& x) const {
    std::array<C::SparseRow,3> row;
    if (slab) {
      const auto s=slab->shape(l,x[0]);
      for(int d=0;d<3;++d) for(int j=0;j<4;++j)
        row[d].emplace_back(3*s.ids[j]+d,(d==0 ? s.integral : s.node)[j]);
      return row;
    }
    if (nodal) {
      for (const auto& [key,w]:nodal->Shape(l,cells[l],x))
        for (int d=0;d<3;++d) row[d].emplace_back(3*key+d,w);
    } else {
      const auto basis=P::VectorBasis(*cochain,l,1,x,false);
      for (std::size_t i=0;i<basis.size();++i)
        for (const auto& [key,w]:cochain->local[1][l][i])
          row[basis[i].component].emplace_back(key,basis[i].shape*w);
    }
    return row;
  }

  Vector MagneticGather(int l,const Vector& x,const Values& magneticNodes) const {
    if (slab) {
      const auto s=slab->shape(l,x[0]);
      Vector b{};
      for(int d=0;d<3;++d) for(int j=0;j<4;++j)
        b[d]+=(d==0 ? s.node : s.integral)[j]*magnetic[3*s.ids[j]+d];
      return b;
    }
    if (nodal) return N::Operator::Gather(nodal->Shape(l,cells[l],x),magneticNodes);
    return P::Gather(P::VectorBasis(*cochain,l,2,x,false),cochain->local[2][l],magnetic);
  }

  int ShapeSize() const {return slab ? 4 : cochain ? 18 : 8;}

  Values MagneticNodes(const Values& center) const {
    if (affineB.empty()) return nodal->MagneticNodes(center);
    Values out(nodal->volume.size());
    for (std::size_t i=0;i<affineB.size();++i)
      for (const auto& [l,w]:affineB[i])
        for (int d=0;d<3;++d) out[3*i+d]+=w*center[3*l+d];
    return out;
  }

  int Locate(const Vector& x) const {
    Index lower{};
    for (int width:{2,4}) {
      for (int d=0;d<3;++d) lower[d]=width*int(std::floor(x[d]/(tick*width)));
      const auto i=mixedCellIds.find(lower);
      if (i!=mixedCellIds.end() && cells[i->second].width==width) return i->second;
    }
    Require(false,"AMR wave: observation point has no leaf");
    return -1;
  }

  void EnumerateAMR(std::vector<C::Leaf>& leaves) {
    namespace A=FastWaveAnalytic;
    // Declare the physical tiling independently of the rank allocation.
    // Match it below against the owner cells read from the actual AMPS
    // tree, after the mesh cache was reloaded on every rank.
    const auto add=[&](Index lower,int width) {
      mixedCellIds.emplace(lower,cells.size());
      leaves.push_back({lower,width,-1,{}});
      cells.push_back({lower,width});
    };
    for (int i=0;i<count[0];++i) for (int j=0;j<count[1];++j) for (int k=0;k<count[2];++k) {
      if (A::InPatch({h*(i+.5),h*(j+.5),h*(k+.5)})) {
        for (int a=0;a<2;++a) for (int b=0;b<2;++b) for (int c=0;c<2;++c)
          add({4*i+2*a,4*j+2*b,4*k+2*c},2);
      } else add({4*i,4*j,4*k},4);
    }
  }

  double CochainDivergence(const Values& b) const {
    double worst=0.;
    const auto integrated=cochain->Apply(2,b);
    for (std::size_t i=0;i<integrated.size();++i) {
      const double width=tick*cochain->degrees[3].keys[i].step;
      worst=std::max(worst,std::abs(integrated[i])/(width*width*width));
    }
    return worst;
  }

  void PrepareAMR() {
    namespace A=FastWaveAnalytic;
    if (nodal) {
      affineB=nodal->AffineMagneticProjection(cells,keys);
      constexpr double eps=128*std::numeric_limits<double>::epsilon();
      for (std::size_t i=0;i<affineB.size();++i) {
        double sum=0.,norm=0.;
        Vector moment{};
        for (const auto& [l,w]:affineB[i]) {
          sum+=w;
          norm+=std::abs(w);
          for (int d=0;d<3;++d) {
            double dx=cells[l].lower[d]+.5*cells[l].width-nodal->nodes[i][d];
            dx-=keys.period[d]*std::floor(dx/keys.period[d]+.5);
            moment[d]+=w*dx;
          }
        }
        Require(std::abs(sum-1.)<=eps*norm,"AMR wave: magnetic gather loses constants");
        for (double m:moment)
          Require(std::abs(m)<=4*eps*norm,"AMR wave: magnetic gather loses affine fields");
      }
    }
    mixedDiagonal=slab ? slab->diagonal : metric ? metric->electric.diagonal : nodal->volume;
    // P is the local constraint from master DOFs to leaf DOFs. Reuse
    // fixed-width leaf basis arrays even at a hanging trace. Gather
    // through P and scatter through P^T, preserving the work identity.
    for (auto& cell:owned) {
      if (slab) {
        const auto& ids=slab->line.cells[slab->cellLine[cell.id]].ids;
        for(int d=0;d<3;++d) for(int j:ids) cell.trace[d].push_back({{3*j+d,1.}});
      } else if (nodal) {
        for (unsigned c=0;c<8;++c) {
          const auto point=N::Corner(cells[cell.id],c);
          const Vector x{tick*point[0],tick*point[1],tick*point[2]};
          const auto rows=ElectricShape(cell.id,x);
          for (int d=0;d<3;++d) {
            C::SparseRow row;
            for (const auto& entry:rows[d]) if (entry.second!=0.) row.push_back(entry);
            cell.trace[d].push_back(std::move(row));
          }
        }
      } else {
        const auto& leaf=cochain->leaves[cell.id];
        for (std::size_t i=0;i<leaf.keys[1].size();++i) {
          const unsigned a=leaf.keys[1][i].axes;
          cell.trace[a==1 ? 0 : a==2 ? 1 : 2].push_back(cochain->local[1][cell.id][i]);
        }
      }
      for (const auto& rows:cell.trace)
        Require(rows.size()==std::size_t(ShapeSize()),"AMR wave: invalid local electric trace");
    }
    if (A::packet) {
      // Planes from FastWaveAnalytic::ParseAMR (default 1/8, 3/8, 3/4 of
      // the axial period; compact-interface uses x=63, 65, 68).
      for (double x:A::probePlanes) {
        const Vector p{x,.375*A::periods[1],.375*A::periods[2]};
        probes.emplace_back(Locate(p),p);
      }
    } else {
      // Preserve plane maps. Two points selected by the scorer form
      // the interior and exterior corridors. Offset sample points from
      // interpolation knots at both resolutions.
      for (double x:{15.375,31.375,48.375})
        for (int y=0;y<16;++y) for (int z=0;z<8;++z) {
          const Vector p{x,y+.375,z+.375};
          probes.emplace_back(Locate(p),p);
        }
    }
  }

  void CollectSamples() {
    const auto magneticNodes=nodal ? MagneticNodes(magnetic) : Values{};
    samples.clear();
    byParticle.clear();
    samples.reserve(Particle::GetAllPartNum());
    byParticle.reserve(Particle::GetAllPartNum());
    beforePushEnergy=0.;
    for (auto& cell:owned) {
      cell.first=samples.size();
      for (long p=cell.leaf->block->FirstCellParticleTable[cell.bin];p!=-1;p=Particle::GetNext(p)) {
        auto& marker=samples.emplace_back();
        marker.cell=&cell;
        Particle::GetX(marker.x.data(),p);
        Particle::GetV(marker.v.data(),p);
        if (slab) {
          const auto s=slab->shape(cell.id,marker.x[0]);
          for(int d=0;d<3;++d) std::copy_n((d==0 ? s.integral : s.node).begin(),4,marker.shape[d].begin());
        } else if (nodal && FastWaveAnalytic::amr) {
          const auto& leaf=cells[cell.id];
          Vector relative{};
          for (int d=0;d<3;++d) relative[d]=(marker.x[d]/tick-leaf.lower[d])/leaf.width;
          for (unsigned i=0;i<8;++i)
            for (int d=0;d<3;++d) marker.shape[d][i]=N::CIC(relative,i);
        } else if (nodal) {
          // Derive the CIC sample from the same operator used during
          // setup. Uniform interior particle coordinates keep all eight
          // corner keys, including those whose weight is exactly zero.
          const auto weights=nodal->Shape(cell.id,cells[cell.id],marker.x);
          int j=0;
          for (const auto& [key,w]:weights) {
            Require(cell.indices[0][j]==3*int(key),"fast-wave: nodal particle shape changed indices");
            for (int d=0;d<3;++d) marker.shape[d][j]=w;
            ++j;
          }
        } else {
          const auto basis=P::VectorBasis(*cochain,cell.id,1,marker.x,false);
          std::array<int,3> used{};
          for (const auto& value:basis)
            marker.shape[value.component][used[value.component]++]=value.shape;
        }
        if (method==E::FieldMethod::Native) {
          // Independent trilinear centre gather on the torus. This is
          // deliberately assembled from the saved old B and the particle
          // coordinates, so it tests the native deposit/mover convention.
          Index left{};
          Vector t{};
          for (int d=0;d<3;++d) {
            const double shifted=marker.x[d]/h-.5;
            const double base=std::floor(shifted);
            left[d]=4*int(base);
            t[d]=shifted-base;
          }
          marker.oldB={};
          for (int c=0;c<8;++c) {
            auto at=left;
            double w=1.;
            for (int d=0;d<3;++d) {
              const bool hi=(c>>d)&1;
              if (hi) at[d]+=4;
              w*=hi ? t[d] : 1.-t[d];
            }
            const int id=CellId(keys.Canonical(at));
            for (int d=0;d<3;++d) marker.oldB[d]+=w*magnetic[3*id+d];
          }
        } else marker.oldB=MagneticGather(cell.id,marker.x,magneticNodes);
        const int species=Particle::GetI(p);
        const auto units=E::Units::ParticleChargeMass(species);
        marker.species=species;
        marker.q=units.qCode;
        marker.m=units.mCode;
        marker.weight=PIC::ParticleWeightTimeStep::GlobalParticleWeight[species]*
                      Particle::GetIndividualStatWeightCorrection(Particle::GetParticleDataPointer(p));
        beforePushEnergy+=.5*marker.m*marker.weight*P::Inner(marker.v,marker.v);
        Require(byParticle.emplace(p,samples.size()-1).second,"fast-wave: duplicate physical marker");
      }
      cell.end=samples.size();
    }
  }

  void PreparePointInverse() {
    // The stationary reference uses the tensor for the initial guide and
    // leaf populations on the first step. Every rank owns a disjoint set
    // of physical markers. Sum these moments once, ignoring image blocks.
    const auto arm=static_cast<NodalStudy::Arm>(nodalArm);
    std::vector<NodalStudy::Block> plasma;
    if (arm==NodalStudy::Arm::Scalar || arm==NodalStudy::Arm::Point) {
      const int species=PIC::nTotalSpecies;
      Values population(species*cells.size());
      for(const auto& p:samples) population[species*p.cell->id+p.species]+=p.weight;
      V::OwnerMass::Sum(population);
      plasma.resize(cells.size());
      for(int k=0;k<species;++k) {
        const auto u=E::Units::ParticleChargeMass(k);
        const double half=.5*dt, t=half*u.qCode*FastWaveAnalytic::guide/u.mCode;
        for(std::size_t l=0;l<cells.size();++l) {
          const double strength=fourPi*half*half*population[species*l+k]*u.qCode*u.qCode/u.mCode;
          for(int d=0;d<3;++d) plasma[l][d][d]+=strength*(d==2 ? 1. : 1./(1.+t*t));
        }
      }
    }
    pointInverse=std::make_unique<NodalStudy::PointInverse>(arm,*nodal,cells.size(),.5*dt,plasma);
  }

  void DumpPreSolve(const Values& rhs) const {
    // Captured before GMRES or the particle push. Each rank writes only
    // owned markers; rank zero writes the ordered master/leaf geometry
    // and replicated state. No collective or state mutation enters the
    // physical action. Files are native binary64, versioned, with counts.
    const int ordinal=step+1;
    if (!dumpNodalState || (ordinal!=1 && ordinal!=4)) return;
    const std::string stem="nodal-pc-step"+std::to_string(ordinal);
    const auto write=[](std::ofstream& f,const double* p,std::size_t n) {
      f.write(reinterpret_cast<const char*>(p),sizeof(double)*n);
    };
    std::ofstream markers(stem+"-rank"+std::to_string(PIC::ThisThread)+".f64",std::ios::binary);
    const double header[]={1.,double(ordinal),double(PIC::ThisThread),double(PIC::nTotalThreads),
                           FastWaveAnalytic::amplitude,dt,double(samples.size())};
    write(markers,header,7);
    for(const auto& p:samples) {
      const double row[]={double(p.cell->id),double(p.species),p.q,p.m,p.weight,
                          p.x[0],p.x[1],p.x[2],p.v[0],p.v[1],p.v[2],p.oldB[0],p.oldB[1],p.oldB[2]};
      write(markers,row,14);
    }
    markers.close(); Require(bool(markers),"nodal study: marker dump write failed");
    if(PIC::ThisThread) return;
    std::ofstream state(stem+"-fields.f64",std::ios::binary);
    const double meta[]={1.,double(ordinal),FastWaveAnalytic::amplitude,dt,tick,double(cells.size()),
                         double(nodal->nodes.size()),double(keys.period[0]),double(keys.period[1]),double(keys.period[2]),
                         double(keys.origin[0]),double(keys.origin[1]),double(keys.origin[2]),double(PIC::nTotalThreads)};
    write(state,meta,14);
    for(const auto& l:cells) {
      const double row[]={double(l.lower[0]),double(l.lower[1]),double(l.lower[2]),double(l.width)};
      write(state,row,4);
    }
    for(const auto& n:nodal->nodes) {
      const double row[]={double(n[0]),double(n[1]),double(n[2])}; write(state,row,3);
    }
    for(const Values* v:std::array<const Values*,4>{&nodal->volume,&electric,&magnetic,&rhs}) write(state,v->data(),v->size());
    state.close(); Require(bool(state),"nodal study: field dump write failed");
  }

  Values Current(const Values* trial,int species=-1) const {
    // H maps electric degrees to a marker's Cartesian E. The cell
    // caches the map's common indices for all its markers. Read the
    // trial once per cell and accumulate its dual current locally
    // before scattering to the global coordinates. This is the same
    // pair of transpose operations as per-particle sparse gather and
    // scatter, with contiguous arrays for the inner moment loops.
    Values current(electric.size());
    const int size=ShapeSize();
    for (const auto& cell:owned) {
      std::array<std::array<double,18>,3> local{},field{};
      if (trial)
        for (int d=0;d<3;++d)
          for (int i=0;i<size;++i)
            field[d][i]=FastWaveAnalytic::amr ? C::Complex::RowValue(cell.trace[d][i],*trial)
                                             : (*trial)[cell.indices[d][i]];
      for (std::size_t n=cell.first;n<cell.end;++n) {
        const auto& p=samples[n];
        if (species>=0 && p.species!=species) continue;
        const double a=.5*dt*p.q/p.m;
        Vector b=p.oldB, source=p.v;
        if (trial) {
          source={};
          for (int d=0;d<3;++d) {
            for (int i=0;i<size;++i) source[d]+=p.shape[d][i]*field[d][i];
            source[d]*=a;
          }
        }
        for (auto& value:b) value*=a;
        const auto velocity=P::Rotate(source,b);
        for (int d=0;d<3;++d) {
          const double scale=p.q*p.weight*velocity[d];
          for (int i=0;i<size;++i) local[d][i]+=p.shape[d][i]*scale;
        }
      }
      for (int d=0;d<3;++d)
        for (int i=0;i<size;++i) {
          if (FastWaveAnalytic::amr)
            for (const auto& [key,weight]:cell.trace[d][i]) current[key]+=weight*local[d][i];
          else current[cell.indices[d][i]]+=local[d][i];
        }
    }
    const double start=timeCurrentReduction ? MPI_Wtime() : 0.;
    V::OwnerMass::Sum(current);
    if(timeCurrentReduction) currentReductionSeconds+=MPI_Wtime()-start;
    return current;
  }

  double Energy(const Values& e,const Values& b) const {
    const double b2=slab ? C::Dot(b,slab->magneticMetric(b)) : metric ? C::Dot(b,metric->magnetic.Apply(b)) : nodal->MagneticEnergyNorm(b);
    return (C::Dot(e,ElectricMetric(e))+b2)/(2*fourPi);
  }

public:
  explicit Advance(E::FieldMethod selected)
      :method(selected),dt(PIC::ParticleWeightTimeStep::GetGlobalTimeStep(0)),
       meshGeneration(PIC::Mesh::mesh->nMeshModificationCounter) {
    Require(_PIC_BC__PERIODIC_MODE_==_PIC_BC__PERIODIC_MODE_ON_ &&
            _PIC_FIELD_SOLVER_INPUT_UNIT_==_PIC_FIELD_SOLVER_INPUT_UNIT_NORM_ &&
            _SIMULATION_PARTICLE_WEIGHT_MODE_==_SPECIES_DEPENDENT_GLOBAL_PARTICLE_WEIGHT_ &&
            std::string_view(PIC::Mover::EffectiveECSIMFullOrbitMover())=="Lapenta2017" &&
            E::theta==.5 && E::corrCoeff==0. && !E::DoDivECorrection,
            "fast-wave: candidate requires periodic NORM midpoint full-orbit settings");
    for (int spec=0;spec<PIC::nTotalSpecies;++spec)
      Require(dt>0. && PIC::ParticleWeightTimeStep::GetGlobalTimeStep(spec)==dt,
              "fast-wave: candidate requires one global timestep");
    for (int d=0;d<3;++d) {
      keys.origin[d]=std::lround(Periodic::xminOriginal[d]/tick);
      keys.period[d]=std::lround(Periodic::L[d]/tick);
      Require(keys.origin[d]==Periodic::xminOriginal[d]/tick && keys.period[d]==Periodic::L[d]/tick &&
              keys.period[d]>0 && keys.period[d]%4==0,
              "fast-wave: physical extent is incompatible with the unit-cell lattice");
      count[d]=keys.period[d]/4;
    }
    std::vector<C::Leaf> leaves;
    if (FastWaveAnalytic::amr) EnumerateAMR(leaves);
    else for (int i=0;i<count[0];++i) for (int j=0;j<count[1];++j) for (int k=0;k<count[2];++k) {
      Index lower{keys.origin[0]+4*i,keys.origin[1]+4*j,keys.origin[2]+4*k};
      leaves.push_back({lower,4,-1,{}});
      cells.push_back({lower,4});
    }
    std::vector<int> owner(cells.size(),0), copies=owner;
    Values initialB(3*cells.size());
    for (unsigned ib=0;ib<PIC::DomainBlockDecomposition::nLocalBlocks;++ib) {
      auto* leaf=PIC::DomainBlockDecomposition::BlockTable[ib];
      if (leaf->Thread!=PIC::ThisThread || leaf->IsGhostNodeFlag) continue;
      const Index widths{_BLOCK_CELLS_X_,_BLOCK_CELLS_Y_,_BLOCK_CELLS_Z_};
      Index origin{};
      bool physical=true;
      for (int d=0;d<3;++d) {
        physical &= leaf->xmin[d]>=Periodic::xminOriginal[d] && leaf->xmax[d]<=Periodic::xmaxOriginal[d];
        origin[d]=std::lround(leaf->xmin[d]/tick);
      }
      if (!physical) continue;
      const int w=std::lround(FastWaveAnalytic::CellWidth(leaf)/tick);
      for (int d=0;d<3;++d)
        Require(leaf->xmin[d]/tick==origin[d] &&
            (w==4 || (FastWaveAnalytic::refined && w==2)),
                "fast-wave: candidate expects a uniform physical mesh and declared width");
      for (int k=0;k<widths[2];++k) for (int j=0;j<widths[1];++j) for (int i=0;i<widths[0];++i) {
        const Index lower{origin[0]+w*i,origin[1]+w*j,origin[2]+w*k};
        const auto expected=mixedCellIds.find(lower);
        Require(!FastWaveAnalytic::amr || expected!=mixedCellIds.end(),
                "AMR wave: unexpected physical leaf after mesh reload");
        const int id=FastWaveAnalytic::amr ? expected->second : CellId(lower);
        Require(cells[id].width==w,"AMR wave: periodic physical leaf width mismatch");
        owner[id]=PIC::ThisThread;
        ++copies[id];
        const int bin=_getCenterNodeLocalNumber(i,j,k);
        auto* center=leaf->block->GetCenterNode(bin)->GetAssociatedDataBufferPointer()
          +PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset;
        auto* corner=leaf->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k))->GetAssociatedDataBufferPointer()
          +PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset;
        const int particleBin=i+widths[0]*(j+widths[1]*k);
        owned.push_back({id,leaf,particleBin,reinterpret_cast<double*>(corner+E::CurrentEOffset),
            reinterpret_cast<double*>(corner+E::OffsetE_HalfTimeStep),
            reinterpret_cast<double*>(center+E::CurrentBOffset),reinterpret_cast<double*>(center+E::PrevBOffset)});
        Require(FastWaveAnalytic::active || std::all_of(owned.back().fieldE,owned.back().fieldE+3,[](double e){return e==0.;}),
                "fast-wave: unexpected nonzero initial electric field");
        std::copy_n(owned.back().fieldB,3,initialB.begin()+3*id);
      }
    }
    for (auto* map:{&owner,&copies})
      MPI_Allreduce(MPI_IN_PLACE,map->data(),map->size(),MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    for (std::size_t i=0;i<owner.size();++i) {
      Require(copies[i]==1,"fast-wave: missing or duplicated physical leaf");
      leaves[i].owner=owner[i];
    }
    if (method==E::FieldMethod::ReconstructedSlab || method==E::FieldMethod::Reconstructed3D) {
      namespace A=FastWaveAnalytic;
      slab=std::make_unique<ReconstructedSlab>(cells,tick,Periodic::L[0],Periodic::L[1]*Periodic::L[2]);
      electric.resize(3*slab->line.size());
      guide.assign(electric.size(),0.);
      Values potential(electric.size());
      for(int i=0;i<slab->line.size();++i) {
        const double x=slab->line.knots[i],h=slab->line.width(i);
        if (A::active) {
          electric[3*i]=h*(A::amr ? A::ElectricAMR(x+h/2,h/2) : A::Electric(x+h/2,A::Sinc(A::k*h/2)))[0];
          const auto e=A::ElectricAMR(x);
          electric[3*i+1]=e[1];
          electric[3*i+2]=e[2];
          guide[3*i+2]=h*A::guide;
          potential[3*i+1]=A::VectorPotentialAMR(x);
        } else {
          // The legacy launch has B_y=Bscale*(.04+.004*sin(k*(x-xmin))).
          // Its whole-face integral is the harmonic flux plus -delta_x A_z,
          // with A_z=Bscale*.004*cos(k*(x-xmin))/k (per unit z length).
          const double wave=2*3.14159265/32.;
          const double scale=1.120998243279586E-3*892.062058076386;
          guide[3*i+1]=h*.04*scale;
          potential[3*i+2]=.004*scale*std::cos(wave*(x-Periodic::xminOriginal[0]))/wave;
        }
      }
      magnetic=V::Axpy(guide,1.,Curl(potential));
      if (method==E::FieldMethod::Reconstructed3D)
        reconstructed=std::make_unique<ReconstructedStep>(slab->line.knots,count[1],count[2],h,A::refined,electric,magnetic,guide,
            Vector{Periodic::xminOriginal[0],Periodic::xminOriginal[1],Periodic::xminOriginal[2]});
    } else if (method!=E::FieldMethod::EdgeFace) {
      nodal=std::make_unique<N::Operator>(cells,tick,4,keys);
      electric.resize(nodal->volume.size());
      V::OwnerMass::Sum(initialB);
      magnetic=std::move(initialB);
    } else {
      cochain=std::make_unique<C::Complex>(std::move(leaves),keys,tick);
      metric=std::make_unique<V::Operator>(*cochain);
      electric.resize(cochain->degrees[1].keys.size());
      if (FastWaveAnalytic::active) {
        // DOFs are oriented line integrals and face fluxes. A sinusoid
        // integrated in x has its midpoint value times sinc(k length/2).
        // A face with ascending x,y axes carries positive B_z flux.
        namespace A=FastWaveAnalytic;
        const auto& edges=cochain->degrees[1].keys;
        for (std::size_t j=0;j<edges.size();++j) {
          const auto& edge=edges[j];
          const double length=edge.step*tick, x=edge.lower[0]*tick;
          const int d=edge.axes==1 ? 0 : edge.axes==2 ? 1 : 2;
          const double halfX=d==0 ? length/2 : 0.;
          electric[j]=length*(A::amr ? A::ElectricAMR(x+halfX,halfX)
                                     : A::Electric(x+halfX,A::Sinc(A::k*halfX)))[d];
        }
        for (const auto& face:cochain->degrees[2].keys) {
          const double length=face.step*tick;
          magnetic.push_back(face.axes==3 ?
              length*length*(A::amr ? A::MagneticAMR(face.lower[0]*tick+length/2,0.,length/2)
              : A::Magnetic(face.lower[0]*tick+length/2,0.,A::Sinc(A::k*length/2)))[2] : 0.);
          guide.push_back(face.axes==3 ? length*length*A::guide : 0.);
        }
        if (A::amr) {
          // At a hanging face the fine flux is a restriction of the
          // coarse polynomial, whereas its opposite, interior face
          // would be sampled directly. Those fluxes need not give
          // div B = 0 even for the analytic solenoidal wave. Integrate
          // A on the independent y-edges and take the discrete curl.
          // The constrained trace commutes with curl, so D C A = 0.
          const double direct=CochainDivergence(C::Diff(magnetic,guide));
          Values potential(electric.size());
          for (std::size_t j=0;j<edges.size();++j) {
            const auto& edge=edges[j];
            if (edge.axes==2)
              potential[j]=edge.step*tick*A::VectorPotentialAMR(edge.lower[0]*tick);
          }
          magnetic=V::Axpy(guide,1.,Curl(potential));
          if (!PIC::ThisThread)
            std::printf("FW_AMR_COCHAIN_START direct_div_b=%.17g potential_div_b=%.17g\n",
                        direct,CochainDivergence(C::Diff(magnetic,guide)));
        }
      } else {
      // Use the source launch law integrated over each oriented face.
      // Only xz faces carry flux. Their canonical orientation is -y.
      const double k=2*3.14159265/32.;
      const double scale=1.120998243279586E-3*892.062058076386;
      for (const auto& face:cochain->degrees[2].keys) {
        const double h=face.step*C::tick;
        const double x=(face.lower[0]-keys.origin[0])*C::tick;
        const double average=.04+.004*std::sin(k*(x+h/2))*std::sin(k*h/2)/(k*h/2);
        magnetic.push_back(face.axes==5 ? -scale*h*h*average : 0.);
      }
      }
    }
    if (FastWaveAnalytic::active && nodal) {
      if (FastWaveAnalytic::amr && method!=E::FieldMethod::Native) {
        for (std::size_t j=0;j<nodal->nodes.size();++j) {
          const auto e=FastWaveAnalytic::ElectricAMR(tick*nodal->nodes[j][0]);
          std::copy(e.begin(),e.end(),electric.begin()+3*j);
        }
      } else ReadCartesian(electric,magnetic,false);
      guide.assign(magnetic.size(),0.);
      for (std::size_t i=2;i<guide.size();i+=3) guide[i]=FastWaveAnalytic::guide;
    }
    if (FastWaveAnalytic::amr || reconstructed) {
      if (FastWaveAnalytic::amr) PrepareAMR();
      expectedGuideResidual=reconstructed ? reconstructed->guideAdjointNorm() : LinkedCochainCrossing::Norm(Ampere(guide));
      const double guideNorm=reconstructed ? reconstructed->guideNorm() : LinkedCochainCrossing::Norm(guide);
      Require(expectedGuideResidual<=128*std::numeric_limits<double>::epsilon()*guideNorm*std::max(h,1/h),
          "AMR wave: discrete adjoint curl does not annihilate the guide");
      return;
    }
    for (auto& cell:owned) {
      const auto lower=cells[cell.id].lower;
      Vector x{};
      for (int d=0;d<3;++d) x[d]=lower[d]*tick+.375*h;
      const auto test=ElectricShape(cell.id,x);
      for (int d=0;d<3;++d) {
        Require(test[d].size()==std::size_t(ShapeSize()),"fast-wave: constrained or incomplete uniform particle stencil");
        for (int i=0;i<ShapeSize();++i) cell.indices[d][i]=test[d][i].first;
      }
    }
    if (cochain) {
      // Use the homogeneous unmagnetized particle response in the
      // preconditioner. For spatially uniform density its integral
      // over the edge basis is M_E times sum(n_s q_s^2/m_s), and
      // Ampère supplies 4 pi (dt/2)^2. Infer the mean from the
      // represented populations loaded on this mesh. Spatial variation
      // and the magnetic rotation remain in the exact Krylov action.
      for (const auto& cell:owned)
        for (long p=cell.leaf->block->FirstCellParticleTable[cell.bin];p!=-1;p=Particle::GetNext(p)) {
          const int species=Particle::GetI(p);
          const auto u=E::Units::ParticleChargeMass(species);
          const double weight=PIC::ParticleWeightTimeStep::GlobalParticleWeight[species]*
              Particle::GetIndividualStatWeightCorrection(Particle::GetParticleDataPointer(p));
          uniformResponse+=weight*u.qCode*u.qCode/u.mCode;
        }
      MPI_Allreduce(MPI_IN_PLACE,&uniformResponse,1,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
      uniformResponse*=fourPi*.25*dt*dt/(cells.size()*h*h*h);
    }
    if (FastWaveAnalytic::active) {
      const auto action=Ampere(guide);
      expectedGuideResidual=LinkedCochainCrossing::Norm(action);
      Require(expectedGuideResidual<=128*std::numeric_limits<double>::epsilon()*
          LinkedCochainCrossing::Norm(guide)*std::max(h,1/h),
          "analytic wave: discrete adjoint curl does not annihilate the guide");
    }
    if (method==E::FieldMethod::Native) return;
    // Group degrees by corner component (nodal) or edge parity and
    // orientation (cochains). In either case each group has one entry per
    // physical cell. Check the inverse against an asymmetric full action.
    const std::size_t width=cochain ? 24 : 3;
    const auto unset=electric.size();
    std::vector<std::vector<std::size_t>> order(width,std::vector<std::size_t>(cells.size(),unset));
    if (cochain) {
      const auto& edges=cochain->degrees[1].keys;
      for (std::size_t j=0;j<edges.size();++j) {
        const auto& edge=edges[j];
        const int orientation=edge.axes==1 ? 0 : edge.axes==2 ? 1 : 2;
        const auto& x=edge.lower;
        const int parity=((x[0]-keys.origin[0])%4)/2+
                         2*(((x[1]-keys.origin[1])%4)/2)+
                         4*(((x[2]-keys.origin[2])%4)/2);
        auto& slot=order[8*orientation+parity][CellId(x)];
        Require(edge.step==2 && slot==unset,"fast-wave: malformed periodic cochain layout");
        slot=j;
      }
    } else {
      for (std::size_t j=0;j<nodal->nodes.size();++j)
        for (int d=0;d<3;++d) order[d][CellId(nodal->nodes[j])]=3*j+d;
    }
    for (const auto& group:order)
      Require(std::find(group.begin(),group.end(),unset)==group.end(),
              "fast-wave: incomplete periodic vacuum layout");
    const auto approximate=[&](const Values& x) {
      return V::Axpy(VacuumAction(x),uniformResponse,ElectricMetric(x));
    };
    vacuumInverse=std::make_unique<PeriodicVacuumInverse>(count,std::move(order),approximate);
    Values trial(electric.size());
    for (std::size_t i=0;i<trial.size();++i) trial[i]=(int((i*3)%19)-9)/16.;
    const auto rhs=approximate(trial);
    const auto recovered=vacuumInverse->Apply(rhs);
    Require(LinkedCochainCrossing::Norm(C::Diff(recovered,trial))<=1e-11*LinkedCochainCrossing::Norm(trial),
            "fast-wave: Fourier inverse failed against uniform Maxwell and mass action");

  }

  void ReadCartesian(Values& e,Values& b,bool atMidpoint) const {
    e.assign(3*cells.size(),0.);
    b.assign(e.size(),0.);
    for (const auto& cell:owned) {
      std::copy_n(atMidpoint ? cell.midpointE : cell.fieldE,3,e.begin()+3*cell.id);
      // Native Faraday swaps the slot roles. Optional solvers keep
      // their own cochains and publish into fixed observation buffers.
      const auto* centre=method==E::FieldMethod::Native && E::CurrentBOffset!=initialBOffset
          ? cell.previousB : cell.fieldB;
      std::copy_n(centre,3,b.begin()+3*cell.id);
    }
    V::OwnerMass::Sum(e);
    V::OwnerMass::Sum(b);
  }

  double WaveEnergy(const Values& e,const Values& b) const {
    // Remove the static guide before contraction. Subtracting total
    // energies would round at the guide scale instead of the wave scale.
    return Energy(e,C::Diff(b,guide));
  }

  void BeforeNative() {
    oldFieldEnergy=WaveEnergy(electric,magnetic);
    CollectSamples();
  }

  void AuditNativeRows() {
    // Read the returned increment directly, before any E slot update,
    // and obtain the original assembled remote columns. Recontract in
    // extended precision independently of the ordered GMRES matvec.
    auto* system=E::Solver;
    auto* solution=system->SubdomainPartialUnknownsVector;
    auto* rhs=system->SubdomainPartialRHS;
    double** neighbours=nullptr;
    system->ExchangeIntermediateUnknownsData(solution,neighbours);
    long double totals[3]={};
    for (int i=0;i<system->MatrixRowTableLength;++i) {
      const auto* row=system->MatrixRowTable[i];
      Require(row->CornerNode,"analytic wave: missing native electric row");
      long double r=-static_cast<long double>(rhs[i]);
      for (int j=0;j<row->nNonZeroElements;++j) {
        const auto& entry=row->ElementDataTable[j];
        const auto* column=entry.Thread==PIC::ThisThread ? solution : neighbours[entry.Thread];
        r+=static_cast<long double>(entry.MatrixElementValue)*column[3*entry.UnknownVectorIndex+entry.iVar];
      }
      const auto* endpoints=reinterpret_cast<const double*>(row->CornerNode->GetAssociatedDataBufferPointer()+
          PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset+E::CurrentEOffset);
      totals[0]+=r*r;
      totals[1]+=static_cast<long double>(rhs[i])*rhs[i];
      totals[2]+=(static_cast<long double>(endpoints[row->iVar])+solution[i])*r;
    }
    for (int rank=0;rank<PIC::nTotalThreads;++rank) delete[] neighbours[rank];
    amps_free_managed(neighbours);
    MPI_Allreduce(MPI_IN_PLACE,totals,3,MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    // Native rows are current-density rows. Multiply by the corner
    // volume to convert the contraction to the Schur dual units.
    residualWork=2*h*h*h*totals[2]/fourPi;
    absoluteResidual=h*h*h*std::sqrt(totals[0]);
    rhsNorm=h*h*h*std::sqrt(totals[1]);
    relativeResidual=rhsNorm==0. ? absoluteResidual : absoluteResidual/rhsNorm;
  }

  void AfterNative() {
    Values endB;
    ReadCartesian(midpoint,endB,true);
    const auto j=V::Axpy(Current(nullptr),1.,Current(&midpoint));
    electricWork=dt*C::Dot(midpoint,j);
    iterations=E::LinearSolverReport.nGmresIterations;
    restarts=E::LinearSolverReport.nRestarts;
    ReadCartesian(electric,magnetic,false);
    ++step;
  }

  void CheckAMREquilibrium() {
    namespace A=FastWaveAnalytic;
    // In the zero-seed state different species cancel in the net charge
    // and give zero j0 even if the gather/deposit is wired incorrectly.
    // Audit each species separately. For constant E, each local basis
    // contributes its exact integral; all weights still fold through P^T.
    Require(!A::vacuum && A::amplitude==0.,"AMR wave: equilibrium control needs a loaded quiet start");
    CollectSamples();
    const std::size_t chargeSize=nodal ? nodal->nodes.size() : cochain->degrees[0].keys.size();
    Values densityExpected(chargeSize), integral(electric.size());
    std::array<Values,2> density{Values(chargeSize),Values(chargeSize)};
    for (const auto& cell:owned) {
      const auto& leaf=cells[cell.id];
      const double size=tick*leaf.width, volume=size*size*size;
      if (nodal) {
        for (unsigned c=0;c<8;++c)
          for (const auto& [row,factor]:cell.trace[0][c]) {
            densityExpected[row/3]+=factor*volume/8;
            for (std::size_t n=cell.first;n<cell.end;++n) {
              const auto& p=samples[n];
              density[p.species][row/3]+=factor*p.shape[0][c]*p.weight;
            }
          }
      } else {
        const auto& l=cochain->leaves[cell.id];
        for (std::size_t j=0;j<l.keys[0].size();++j) {
          // Q2 scalar shape moments on the interval are (1,4,1)/6.
          const auto index=C::LocalBasisIndex(l,l.keys[0][j]);
          double moment=volume;
          for (int d=0;d<3;++d) moment*=index[d]==1 ? 2./3 : 1./6;
          for (const auto& [row,factor]:cochain->local[0][cell.id][j])
            densityExpected[row]+=factor*moment;
          for (std::size_t n=cell.first;n<cell.end;++n) {
            const auto& p=samples[n];
            double w=p.weight;
            for (int d=0;d<3;++d)
              w*=C::Nodal((p.x[d]/tick-leaf.lower[d])/leaf.width)[index[d]];
            for (const auto& [row,factor]:cochain->local[0][cell.id][j])
              density[p.species][row]+=factor*w;
          }
        }
        for (std::size_t j=0;j<l.keys[1].size();++j) {
          // Along the edge, both 3-4t and 4t-1 integrate to 1.
          // h^3 volume times h^-1 from the shape gives h^2 scaling.
          const auto& edge=l.keys[1][j];
          const auto index=C::LocalBasisIndex(l,edge);
          double moment=size*size;
          for (int d=0;d<3;++d) if (!(edge.axes&(1u<<d)))
            moment*=index[d]==1 ? 2./3 : 1./6;
          for (const auto& [row,factor]:cochain->local[1][cell.id][j]) integral[row]+=factor*moment;
        }
      }
    }
    V::OwnerMass::Sum(densityExpected);
    for (auto& values:density) V::OwnerMass::Sum(values);
    if (nodal) integral=nodal->volume;
    else V::OwnerMass::Sum(integral);
    double worstDensity=0.,worstResponse=0.;
    for (int s=0;s<2;++s) {
      for (std::size_t row=0;row<chargeSize;++row)
        worstDensity=std::max(worstDensity,std::abs(density[s][row]-A::density*densityExpected[row]));
      const auto u=E::Units::ParticleChargeMass(s);
      // At uniform B0, solve the x-y two-by-two guide rotation
      // analytically for the reference, independently of P::Rotate.
      const double a=.5*dt*u.qCode/u.mCode,t=a*A::guide,f=1/(1+t*t);
      const double rotation[3][3]={{f,-t*f,0},{t*f,f,0},{0,0,1}};
      for (int j=0;j<3;++j) {
        Values constant(electric.size());
        const auto component=[&](std::size_t i) {
          if (nodal) return int(i%3);
          const auto axes=cochain->degrees[1].keys[i].axes;
          return axes==1 ? 0 : axes==2 ? 1 : 2;
        };
        for (std::size_t i=0;i<constant.size();++i) if (component(i)==j)
          constant[i]=nodal ? 1. : tick*cochain->degrees[1].keys[i].step;
        const auto response=Current(&constant,s);
        for (std::size_t i=0;i<response.size();++i) {
          const double expected=A::density*u.qCode*a*rotation[j][component(i)]*integral[i];
          worstResponse=std::max(worstResponse,std::abs(response[i]-expected)/(A::density*std::abs(u.qCode*a)));
        }
      }
    }
    worstDensity/=A::density;
    if (!PIC::ThisThread)
      std::printf("FW_AMR_EQUILIBRIUM density_rows=%zu response_rows=%zu max_density_integral_error=%.17g max_response_integral_error=%.17g\n",
          chargeSize,electric.size(),worstDensity,worstResponse);
    // All terms use dyadic volumes in this card. Absolute floors are in
    // units of the coarse volume and unit-length edge shape integral.
    constexpr double roundoff=512*std::numeric_limits<double>::epsilon();
    Require(worstDensity<=roundoff*h*h*h && worstResponse<=roundoff*h*h*(nodal ? h : 1.),
            "AMR wave: species density or response failed its equilibrium row check");
  }

  void ObserveAMR() {
    namespace A=FastWaveAnalytic;
    // Report wave energy with B0 removed before contraction. The
    // linear solve residual does signed work 2 E_mid^T r/(4 pi).
    // All marker moments come from physical post-exchange lists.
    Values ledger(5);
    for (const auto& cell:owned)
      for (long p=cell.leaf->block->FirstCellParticleTable[cell.bin];p!=-1;p=Particle::GetNext(p)) {
        const int species=Particle::GetI(p);
        const auto units=E::Units::ParticleChargeMass(species);
        const auto weight=PIC::ParticleWeightTimeStep::GlobalParticleWeight[species]*
            Particle::GetIndividualStatWeightCorrection(Particle::GetParticleDataPointer(p));
        Vector v{},x{};
        Particle::GetV(v.data(),p);
        Particle::GetX(x.data(),p);
        for (int d=0;d<3;++d) {
          const auto& leaf=cells[cell.id];
          Require(x[d]>=tick*leaf.lower[d] && x[d]<tick*(leaf.lower[d]+leaf.width),
                  "AMR wave: particle in wrong physical leaf after exchange");
        }
        ledger[0]+=.5*units.mCode*weight*P::Inner(v,v);
        ++ledger[1+species];
        ledger[3+species]+=weight;
      }
    V::OwnerMass::Sum(ledger);
    const double expected=A::vacuum ? 0. : double(A::SiteCount())*cells.size();
    const double population=A::vacuum ? 0. : A::density*A::periods[0]*A::periods[1]*A::periods[2];
    for (int s=0;s<2;++s) {
      Require(ledger[1+s]==expected,"AMR wave: wrong post-exchange particle population");
      Require(std::abs(ledger[3+s]-population)<=1e-9*population,
              "AMR wave: represented particle volume changed");
    }
    fieldEndpoint=reconstructed ? reconstructed->after : WaveEnergy(electric,magnetic);
    if (!step) waveEnergy=fieldEndpoint;
    const double fieldDefect=step ? fieldEndpoint-oldFieldEnergy+electricWork-residualWork : 0.;
    const double particleDefect=step ? ledger[0]-particleEndpoint-electricWork : 0.;
    particleEndpoint=ledger[0];
    if (PIC::ThisThread) return;
    if (!step) {
      const auto fine=std::count_if(cells.begin(),cells.end(),[](const auto& cell){return cell.width==2;});
      std::fprintf(A::diagnostics,"FW_AMR_RUN {\"method\":\"%s\",\"ranks\":%d,\"cells\":%zu,\"fine_cells\":%zu,"
          "\"images\":%d,\"h\":%.17g,\"steps\":%d,\"per\":%d,\"dt\":%.17g,\"amplitude\":%.17g,"
          "\"guide\":%.17g,\"density\":%.17g,\"packet\":%d,\"vacuum\":%d,\"reverse\":%d,"
          "\"interface\":%d,\"solve_budget\":%d,\"target\":%.17g,"
          "\"periods\":[%.17g,%.17g,%.17g],\"probes\":[",
          E::FieldMethodName(method),PIC::nTotalThreads,cells.size(),std::size_t(fine),
          Periodic::BlockPairTableLength,h,A::steps,A::perPeriod,dt,A::amplitude,A::guide,A::density,
          int(A::packet),int(A::vacuum),int(A::reverse),int(A::interfaceLaunch),A::solveBudget,A::solveTolerance,A::periods[0],A::periods[1],A::periods[2]);
      for (std::size_t i=0;i<probes.size();++i) {
        const auto& x=probes[i].second;
        std::fprintf(A::diagnostics,"%s[%.17g,%.17g,%.17g]",i ? "," : "",x[0],x[1],x[2]);
      }
      std::fputs("]}\n",A::diagnostics);
    }
    if (reconstructed) {
      const auto f=reconstructed->flux();
      const double floor=128*std::numeric_limits<double>::epsilon()*std::abs(A::guide)*(step+1)/h;
      Require(f[3]<=floor,"reconstructed 3D: cell magnetic divergence");
      std::fprintf(A::diagnostics,"FW_AMR_DIV_B %d %.17Lg %.17g\n",step,f[3],floor);
      std::fprintf(A::diagnostics,"RECONSTRUCTED_CUT %d %.21Lg %.21Lg %.21Lg\n",step,f[0],f[1],f[2]);
      std::fprintf(A::diagnostics,"RECONSTRUCTED_3D %d %d %d %.17g %.17g\n",step,guessIterations,iterations,
                   reconstructed->guessResidual,relativeResidual);
    } else if (slab) {
      // A cut normal to x samples one B_x node. The other two cuts
      // sum interval fluxes over a full period and one transverse span.
      long double by=0.,bz=0.;
      double div=0.;
      for(int i=0;i<slab->line.size();++i) {
        const int j=(i+1)%slab->line.size();
        div=std::max(div,std::abs(magnetic[3*j]-magnetic[3*i])/slab->line.width(i));
        by+=magnetic[3*i+1]; bz+=magnetic[3*i+2];
      }
      const double floor=128*std::numeric_limits<double>::epsilon()*std::abs(A::guide)*(step+1)/h;
      std::fprintf(A::diagnostics,"FW_AMR_DIV_B %d %.17g %.17g\n",step,div,floor);
      Require(div<=floor,"whole-edge slab: magnetic flux divergence");
      std::fprintf(A::diagnostics,"RECONSTRUCTED_CUT %d %.17g %.21Lg %.21Lg\n",step,
                   slab->area*magnetic[0],by*A::periods[2],bz*A::periods[1]);
    }
    if (cochain) {
      const double div=CochainDivergence(C::Diff(magnetic,guide));
      // The update stores total B. Subtracting the guide leaves error
      // from storing the face flux at guide scale, then dividing by the
      // smallest volume. Budget that storage per step.
      const double floor=128*std::numeric_limits<double>::epsilon()*std::abs(A::guide)*
                         (step+1)/h;
      std::fprintf(A::diagnostics,"FW_AMR_DIV_B %d %.17g %.17g\n",step,div,floor);
      Require(div<=floor,"AMR wave: nonzero cochain magnetic divergence");
    }
    if (A::compactPacket) {
      if (!step) {
        std::fprintf(A::diagnostics,"FW_DECISION_DOFS %zu %zu\n",reconstructed?std::size_t(reconstructed->size(1)):electric.size(),
                     reconstructed?std::size_t(reconstructed->size(2)):magnetic.size());
        std::fprintf(A::diagnostics,"FW_DECISION_PACKET %.17g %.17g %.17g %d %d\n",
                     A::patchLo[0],A::patchHi[0],A::packetCentre,A::packetCentreMode,A::packetEnvelopePower);
      }
      std::fprintf(A::diagnostics,"FW_DECISION_TIME %d %.17g\n",step,MPI_Wtime());
    }
    const auto bNodes=nodal ? MagneticNodes(magnetic) : Values{};
    std::fprintf(A::diagnostics,"FW_AMR {\"step\":%d,\"probes\":[",step);
    for (std::size_t i=0;i<probes.size();++i) {
      const auto& [l,x]=probes[i];
      const auto e=reconstructed ? reconstructed->field(1,slab->cellLine[l],x) : Gather(ElectricShape(l,x),electric);
      const auto b=reconstructed ? reconstructed->field(2,slab->cellLine[l],x) : MagneticGather(l,x,bNodes);
      std::fprintf(A::diagnostics,"%s[%.17g,%.17g,%.17g,%.17g,%.17g,%.17g]",i ? "," : "",
          e[0],e[1],e[2],b[0],b[1],b[2]-A::guide);
    }
    std::fprintf(A::diagnostics,"],\"counts\":[%.0f,%.0f],\"population\":[%.17g,%.17g],\"field\":%.17g,"
        "\"kinetic\":%.17g,\"W0\":%.17g,\"work\":%.17g,\"residual_work\":%.17g,"
        "\"field_defect\":%.17g,\"particle_defect\":%.17g,\"guide_adjoint\":%.17g,"
        "\"residual\":%.17g,\"absolute_residual\":%.17g,\"iterations\":%d,\"restarts\":%d}\n",
        ledger[1],ledger[2],ledger[3],ledger[4],fieldEndpoint,ledger[0],waveEnergy,electricWork,
        residualWork,fieldDefect,particleDefect,expectedGuideResidual,relativeResidual,
        absoluteResidual,iterations,restarts);
    std::fflush(A::diagnostics);
  }

  void Observe() {
    namespace A=FastWaveAnalytic;
    using Complex=std::complex<long double>;
    auto phase=[](double x) {return std::polar(1.L,-static_cast<long double>(A::k)*x);};
    const std::size_t groups=cochain ? 24 : 3;
    std::vector<Complex> ef(groups),bf(groups);
    // Each subcell group is Fourier analysed relative to the lower
    // corner of the physical cell, the phase convention of the Bloch
    // matrices. Keeping the groups exposes errors that cancel in means.
    if (cochain) {
      for (int degree:{1,2}) {
        const auto& values=degree==1 ? electric : magnetic;
        const auto& map=cochain->degrees[degree].keys;
        auto& modes=degree==1 ? ef : bf;
        for (std::size_t j=0;j<map.size();++j) {
          const auto& key=map[j];
          int d=0;
          while (bool(key.axes&(1u<<d))!=(degree==1)) ++d;
          const auto& x=key.lower;
          const int parity=(x[0]%4)/2+2*((x[1]%4)/2)+4*((x[2]%4)/2);
          const double value=degree==1 ? values[j] : values[j]-guide[j];
          modes[8*d+parity]+=static_cast<long double>(value)*phase(h*(x[0]/4));
        }
      }
    } else if (reconstructed) {
      // One positive-axis integral per Cartesian component and physical
      // cell on the uniform torus. The independent reference uses the
      // lower-cell Fourier phase, including for half-offset fluxes.
      const auto& e=reconstructed->electricIntegrals();
      const auto& b=reconstructed->magneticFluxes();
      const auto& b0=reconstructed->guideFluxes();
      for (std::size_t j=0;j<cells.size();++j) {
        const auto ph=phase(tick*cells[j].lower[0]);
        for (int d=0;d<3;++d) {
          auto index=d*cells.size()+j;
          ef[d]+=static_cast<long double>(e[index])*ph;
          bf[d]+=static_cast<long double>(b[index]-b0[index])*ph;
        }
      }
    } else {
      for (std::size_t j=0;j<cells.size();++j) {
        const auto ph=phase(tick*cells[j].lower[0]);
        for (int d=0;d<3;++d) {
          ef[d]+=static_cast<long double>(electric[3*j+d])*ph;
          bf[d]+=static_cast<long double>(magnetic[3*j+d]-guide[3*j+d])*ph;
        }
      }
    }
    // Group particles by immutable equilibrium label, carried by the
    // production particle exchange. Kinetic energy always uses the
    // physical owner and the represented weight.
    const int n=A::SiteCount();
    std::vector<long double> moment(12*n+8);
    auto* ledger=moment.data()+12*n;
    for (const auto& cell:owned)
      for (long p=cell.leaf->block->FirstCellParticleTable[cell.bin];p!=-1;p=Particle::GetNext(p)) {
        std::uint64_t label=0;
        std::memcpy(&label,Particle::GetParticleDataPointer(p)+A::labelOffset,sizeof(label));
        Require(label<cells.size()*n,"analytic wave: invalid particle label");
        const int species=Particle::GetI(p),site=label%n;
        const auto units=E::Units::ParticleChargeMass(species);
        const auto ph=phase(h*(label/n/(count[1]*count[2])));
        Vector v{};
        Particle::GetV(v.data(),p);
        const double weight=PIC::ParticleWeightTimeStep::GlobalParticleWeight[species]*
            Particle::GetIndividualStatWeightCorrection(Particle::GetParticleDataPointer(p));
        for (int d=0;d<3;++d) {
          const auto m=static_cast<long double>(v[d])*ph;
          const int i=2*(3*(species*n+site)+d);
          moment[i]+=m.real();
          moment[i+1]+=m.imag();
        }
        ledger[0]+=.5L*units.mCode*weight*P::Inner(v,v);
        ledger[1]+=1.;
        if (!step) {
          // Fourier coefficient of the actual longitudinal CIC corner
          // deposit, including the small ion-electron displacement.
          const double x=Particle::GetX(p)[0]/h;
          const double left=std::floor(x),f=x-left;
          const auto rho=static_cast<long double>(weight*units.qCode)*
              ((1.L-f)*phase(h*left)+static_cast<long double>(f)*phase(h*(left+1)));
          ledger[2+2*species]+=rho.real();
          ledger[3+2*species]+=rho.imag();
        }
      }
    MPI_Allreduce(MPI_IN_PLACE,moment.data(),moment.size(),MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    Require(ledger[1]==2.*n*cells.size(),"analytic wave: wrong post-exchange particle population");
    fieldEndpoint=reconstructed ? reconstructed->after : WaveEnergy(electric,magnetic);
    const double kinetic=ledger[0];
    if (!step) waveEnergy=fieldEndpoint;
    double startupGauss=0.;
    if (!step && A::amplitude!=0.) {
      // Analytic reference for the corner-CIC longitudinal deposit.
      // At startup every displaced site stays in its original cell.
      // Only the x derivative of the corner weight contributes at k.
      A::Phasor rho{};
      for (int s=0;s<2;++s) {
        A::Phasor meanPhase{};
        for (int site=0;site<A::sitesPerAxis;++site)
          meanPhase+=A::Phase(h*A::Site(site),dt/2)/double(A::sitesPerAxis);
        const auto units=E::Units::ParticleChargeMass(s);
        rho+=A::density*units.qCode*meanPhase*A::Phasor(0.,1./A::omega)*A::velocity[s][0]*
            (std::conj(A::Phase(h))-1.)/h;
      }
      const A::Phasor measuredCharge(2*(ledger[2]+ledger[4])/(32*8*4),2*(ledger[3]+ledger[5])/(32*8*4));
      const A::Phasor measuredEx=static_cast<A::Phasor>(ef[0]*(2.L/cells.size()));
      const auto projection=reconstructed ? h*A::Sinc(A::k*h/2)*A::Phase(h/2) : cochain ? (h/2)*A::Sinc(A::k*h/4)*A::Phase(h/4) : A::Phasor(1.);
      const A::Phasor exactCharge=A::Phasor(0.,A::k)*A::ex/fourPi;
      startupGauss=std::abs((measuredEx/projection-A::ex)*A::Phasor(0.,A::k/fourPi)-
          (measuredCharge-rho))/std::abs(exactCharge);
    }
    double plantedDefect=0.;
    if (step==1 && waveEnergy>0. && reconstructed) {
      const double q=.01*dt/A::period*waveEnergy;
      const double factor=std::sqrt(1.+q/reconstructed->magneticWaveEnergy());
      plantedDefect=reconstructed->energyWithScaledPerturbation(factor)-oldFieldEnergy+electricWork-residualWork;
    } else if (step==1 && waveEnergy>0.) {
      // Alter a copy of the measured B degrees, keeping midpoint work,
      // old field and particles fixed. Scale the perturbations so their
      // magnetic energy increases by exactly the prescribed q.
      auto perturbation=C::Diff(magnetic,guide);
      const double magneticEnergy=Energy(Values(electric.size(),0.),perturbation);
      const double q=.01*dt/A::period*waveEnergy;
      Require(magneticEnergy>0.,"analytic wave: missing magnetic carrier for work fault");
      const double scale=std::sqrt(1.+q/magneticEnergy);
      for (auto& b:perturbation) b*=scale;
      plantedDefect=Energy(electric,perturbation)-oldFieldEnergy+electricWork-residualWork;
    }
    if (!PIC::ThisThread) {
      const double unit=2./cells.size();
      std::printf("FW_ANALYTIC {\"step\":%d,\"e\":[",step);
      for (std::size_t i=0;i<ef.size();++i)
        std::printf("%s[%.17Lg,%.17Lg]",i?",":"",unit*ef[i].real(),unit*ef[i].imag());
      std::printf("],\"b\":[");
      for (std::size_t i=0;i<bf.size();++i)
        std::printf("%s[%.17Lg,%.17Lg]",i?",":"",unit*bf[i].real(),unit*bf[i].imag());
      std::printf("],\"v\":[");
      for (int i=0;i<6*n;++i)
        std::printf("%s[%.17Lg,%.17Lg]",i?",":"",unit*moment[2*i],unit*moment[2*i+1]);
      std::printf("],\"charge\":[[%.17Lg,%.17Lg],[%.17Lg,%.17Lg]],",
          2*ledger[2]/(32*8*4),2*ledger[3]/(32*8*4),2*ledger[4]/(32*8*4),2*ledger[5]/(32*8*4));
      std::printf("\"count\":%.0Lf,\"startup_gauss\":%.17g,\"field\":%.17g,\"kinetic\":%.17g,\"W0\":%.17g,"
          "\"work\":%.17g,\"residual_work\":%.17g,\"field_defect\":%.17g,\"particle_defect\":%.17g,"
          "\"fault_defect\":%.17g,\"guide_adjoint\":%.17g,\"residual\":%.17g,\"absolute_residual\":%.17g,\"rhs_norm\":%.17g,"
          "\"solver_residual\":%.17g,\"iterations\":%d,\"restarts\":%d}\n",
          ledger[1],startupGauss,fieldEndpoint,kinetic,waveEnergy,electricWork,residualWork,
          step ? fieldEndpoint-oldFieldEnergy+electricWork-residualWork : 0.,
          step ? kinetic-particleEndpoint-electricWork : 0.,plantedDefect,expectedGuideResidual,
          relativeResidual,absoluteResidual,rhsNorm,
          method==E::FieldMethod::Native ? E::LinearSolverReport.RelativeResidual : relativeResidual,
          iterations,restarts);
      std::fflush(stdout);
    }
    Require(step!=0 || startupGauss<=.01,"analytic wave: startup Gauss closure exceeds 1 percent of net-charge mode");
    particleEndpoint=kinetic;
  }

  void CompareNativeRows(bool loaded) {
    Require(nodal && _PIC_STENCIL_NUMBER_==81 && _PIC_ECSIM_MODE_==_PIC_ECSIM_MODE_NEW_,
            "fast-wave: row comparison requires the compact native operator");
    using Linear=cLinearSystemCornerNode<PIC::Mesh::cDataCornerNode,3,
        _PIC_STENCIL_NUMBER_,_PIC_STENCIL_NUMBER_+1,16,1,1>;
    // On this unit uniform mesh M_E is an identity. Translate three
    // independently applied nodal unit impulses, one per component, to
    // every actual native row. The nodal vacuum Schur operator is
    // symmetric, so its impulse columns give the transposed row entries.
    // Both native increment and nodal midpoint systems have this same
    // left-hand side. The magnetic part of the RHS is dt/2 L^T V_B B^n.
    std::array<Values,3> fieldRows,magneticRows;
    Values unit(electric.size());
    for (int d=0;d<3;++d) {
      unit[d]=1.;
      fieldRows[d]=VacuumAction(unit);
      magneticRows[d]=Curl(unit);
      unit[d]=0.;
    }
    auto shift=[&](const Index& target,const Index& row) {
      Index origin{};
      for (int d=0;d<3;++d) origin[d]=target[d]-row[d]+keys.origin[d];
      return CellId(keys.Canonical(origin));
    };
    Values knownCurrent;
    std::array<Values,2> probe,massProbe;
    if (loaded) {
      // Prescribe exactly the same old B for the native centre gather and
      // the nodal gather. The uniform guide reproduces directly under both
      // interpolants. Differences then test the assembled current, not a
      // difference in magnetic interpolation.
      constexpr Vector guide{0.,.03125,0.};
      for (std::size_t i=0;i<cells.size();++i)
        std::copy(guide.begin(),guide.end(),magnetic.begin()+3*i);
      for (const auto& cell:owned)
        std::copy(guide.begin(),guide.end(),cell.fieldB);
      PIC::BC::ExternalBoundary::UpdateData();
      E::UpdateJMassMatrix();
      CollectSamples();
      knownCurrent=Current(nullptr);
      for (std::size_t seed=0;seed<probe.size();++seed) {
        probe[seed].resize(electric.size());
        for (std::size_t i=0;i<electric.size();++i)
          probe[seed][i]=(int((i*(3+seed)+seed)%19)-9)/16.;
        massProbe[seed]=Current(&probe[seed]);
      }
    }
    double maxField=0., maxMagnetic=0., maxCurrent=0., maxMass=0.;
    Values rowE(electric.size()),rowB(magnetic.size());
    for (const auto& cell:owned) {
      const Index position{cell.bin%_BLOCK_CELLS_X_,
        (cell.bin/_BLOCK_CELLS_X_)%_BLOCK_CELLS_Y_,cell.bin/(_BLOCK_CELLS_X_*_BLOCK_CELLS_Y_)};
      std::map<PIC::Mesh::cDataCenterNode*,int> centers;
      for (int x=-1;x<=0;++x) for (int y=-1;y<=0;++y) for (int z=-1;z<=0;++z) {
        auto* center=cell.leaf->block->GetCenterNode(_getCenterNodeLocalNumber(
            position[0]+x,position[1]+y,position[2]+z));
        Require(center,"fast-wave: missing native magnetic stencil centre");
        centers.emplace(center,CellId(keys.Canonical(
            {keys.origin[0]+4*x,keys.origin[1]+4*y,keys.origin[2]+4*z})));
      }
      for (int d=0;d<3;++d) {
        Linear::cMatrixRowNonZeroElementTable entries[_PIC_STENCIL_NUMBER_];
        Linear::cRhsSupportTable corner[_PIC_STENCIL_NUMBER_+1],center[16];
        std::vector<Linear::cRhsSupportTable> eSupport,bSupport;
        int n=0,nCorner=0,nCenter=0;
        double source=0.;
        E::GetStencil(position[0],position[1],position[2],d,
            entries,n,source,corner,nCorner,center,nCenter,cell.leaf,eSupport,bSupport);
        std::fill(rowE.begin(),rowE.end(),0.);
        std::fill(rowB.begin(),rowB.end(),0.);
        const auto& row=cells[cell.id].lower;
        std::array<double,2> action{};
        for (int i=0;i<n;++i) {
          const auto& entry=entries[i];
          const Index coordinate{int(4*entry.Node->xmin[0])+4*entry.i,
            int(4*entry.Node->xmin[1])+4*entry.j,int(4*entry.Node->xmin[2])+4*entry.k};
          rowE[3*shift(coordinate,row)+entry.iVar]+=entry.MatrixElementParameterTable[0];
          if (loaded && entry.MatrixElementSupportTableLength) {
            const double coefficient=*static_cast<const double*>(entry.MatrixElementSupportTable[0]);
            const auto id=3*CellId(keys.Canonical(coordinate))+entry.iVar;
            for (std::size_t p=0;p<probe.size();++p) action[p]+=coefficient*probe[p][id];
          }
        }
        if (loaded) {
          const std::size_t id=3*cell.id+d;
          double actualCurrent=0.;
          const auto expected=Linear::cRhsSupportTable::Quantity::J;
          for (const auto& entry:eSupport)
            if (entry.quantity==expected) actualCurrent+=E::SampleRhsScalar(entry);
          maxCurrent=std::max(maxCurrent,std::abs(actualCurrent-knownCurrent[id]));
          for (std::size_t p=0;p<probe.size();++p)
            maxMass=std::max(maxMass,std::abs(action[p]-massProbe[p][id]));
        }
        for (const auto& entry:bSupport)
          rowB[3*centers.at(entry.center)+entry.component]+=entry.coeff;
        for (std::size_t i=0;i<rowE.size();++i) {
          maxField=std::max(maxField,std::abs(rowE[i]-fieldRows[d][i]));
          maxMagnetic=std::max(maxMagnetic,std::abs(rowB[i]-.5*dt*magneticRows[d][i]));
        }
      }
    }
    double error[]={maxField,maxMagnetic,maxCurrent,maxMass};
    MPI_Allreduce(MPI_IN_PLACE,error,4,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
    if (!PIC::ThisThread)
      std::printf("FAST_WAVE_NATIVE_NODAL_ROWS vacuum=%.17g magnetic_rhs=%.17g loaded=%d j0=%.17g mass=%.17g\n",
                  error[0],error[1],int(loaded),error[2],error[3]);
    Require(error[0]<=2e-13 && error[1]<=2e-13,"fast-wave: native/nodal vacuum row mismatch");
    if (loaded) {
      const auto peak=[](const Values& values) {
        double max=0.;
        for (double x:values) max=std::max(max,std::abs(x));
        return max;
      };
      Require(error[2]<=2e-13+2e-11*peak(knownCurrent) &&
              error[3]<=2e-13+2e-11*std::min(peak(massProbe[0]),peak(massProbe[1])),
              "fast-wave: native/nodal matched-B current or mass action mismatch");
    }
  }

  void Sample(long p,const double* x,double* e,double* b) const {
    if (reconstructed) {reconstructed->push(p,e,b); return;}
    const auto it=byParticle.find(p);
    Require(it!=byParticle.end(),"fast-wave: particle was not deposited before the push");
    const auto& marker=samples[it->second];
    Require(std::equal(x,x+3,marker.x.begin()),"fast-wave: particle moved before the push");
    for (int d=0;d<3;++d) {
      e[d]=0.;
      for (int i=0;i<ShapeSize();++i) {
        const auto& cell=*marker.cell;
        const double value=FastWaveAnalytic::amr ? C::Complex::RowValue(cell.trace[d][i],midpoint)
                                               : midpoint[cell.indices[d][i]];
        e[d]+=marker.shape[d][i]*value;
      }
      b[d]=marker.oldB[d];
    }
  }

  void Step() {
    // The stored cell indices, replica owners and field views all belong
    // to this fixed decomposition. A repartition requires rebuilding
    // that state before any old block pointer can be used.
    Require(meshGeneration==PIC::Mesh::mesh->nMeshModificationCounter,
            "fast-wave: experimental field geometry changed during the run");
    if(reconstructed && !axialInitialGuess) {
      // Comparable timing arm: start at E^n, precondition by diag(M_E),
      // and solve only the complete 3-D equations.
      reconstructed->solve(slab->cellLine,owned,{},dt,FastWaveAnalytic::solveTolerance,FastWaveAnalytic::solveBudget);
      iterations=reconstructed->iterations; restarts=reconstructed->restarts;
      residualWork=reconstructed->residualWork; relativeResidual=reconstructed->relative;
      absoluteResidual=reconstructed->absolute; rhsNorm=reconstructed->rhsNorm; electricWork=reconstructed->work;
      oldFieldEnergy=reconstructed->before;
      for(const auto& cell:owned) {
        Vector corner{},center{};
        const int i=slab->cellLine[cell.id];
        for(int d=0;d<3;++d) {
          corner[d]=cells[cell.id].lower[d]*tick;
          center[d]=corner[d]+cells[cell.id].width*tick/2;
        }
        const auto end=reconstructed->field(1,i,corner),mid=reconstructed->field(1,i,corner,true);
        const auto b=reconstructed->field(2,i,center);
        std::copy_n(cell.fieldB,3,cell.previousB);
        std::copy_n(end.begin(),3,cell.fieldE); std::copy_n(mid.begin(),3,cell.midpointE);
        std::copy_n(b.begin(),3,cell.fieldB);
      }
      ++step;
      return;
    }
    const double half=.5*dt;
    CollectSamples();
    const bool studying=nodalArm!=int(NodalStudy::Arm::Archived) || dumpNodalState;
    Require(!studying || (nodal && FastWaveAnalytic::active),"nodal study requires the analytic nodal fixture");
    const double setupStart=studying ? MPI_Wtime() : 0.;
    if(nodalArm!=int(NodalStudy::Arm::Archived) && !pointInverse) PreparePointInverse();
    const double setupSeconds=studying ? MPI_Wtime()-setupStart : 0.;
    double pcSeconds=0.,physicalSeconds=0.;
    int pcCalls=0,physicalCalls=0;
    const auto j0=Current(nullptr);
    // The uniform guide has zero discrete adjoint curl. Remove it
    // before Ampere so a quiet cold launch does not feed cancellation
    // of guide-scale face fluxes into its tiny perturbation RHS.
    const auto oldPerturbation=FastWaveAnalytic::active ? C::Diff(magnetic,guide) : magnetic;
    const auto rhs=V::Axpy(V::Axpy(ElectricMetric(electric),half,Ampere(oldPerturbation)),-fourPi*half,j0);
    if(studying) DumpPreSolve(rhs);
    const auto apply=[&](const Values& trial) {
      const double start=studying ? MPI_Wtime() : 0.;
      // Schur elimination of B_mid applies the same discrete curl in
      // both equations. K acts at fixed marker positions and old B.
      auto value=VacuumAction(trial);
      value=V::Axpy(std::move(value),fourPi*half,Current(&trial));
      if(studying){physicalSeconds+=MPI_Wtime()-start; ++physicalCalls;}
      return value;
    };
    // Right-precondition by the Fourier inverse of the uniform Maxwell
    // operator, with the mean isotropic edge/face particle response.
    // The inhomogeneous and nonsymmetric K stays in the complete
    // operator and the physical residual decides
    // convergence after the transform, including any Fourier roundoff.
    currentReductionSeconds=0.;
    timeCurrentReduction=studying;
    const double solveStart=studying ? MPI_Wtime() : 0.;
    auto solved=LinkedCochainCrossing::Solve(apply,rhs,electric,60,FastWaveAnalytic::amr ? FastWaveAnalytic::solveBudget : FastWaveAnalytic::active ? 240 : 120,
        FastWaveAnalytic::active ? FastWaveAnalytic::solveTolerance : 5e-13,
        [&](const Values& x){return C::Diff(rhs,apply(x));},
        [&](Values r){
          if(pointInverse) {
            const double start=MPI_Wtime();
            auto z=pointInverse->Apply(std::move(r));
            pcSeconds+=MPI_Wtime()-start; ++pcCalls;
            return z;
          }
          if (vacuumInverse) return vacuumInverse->Apply(r);
          for (std::size_t i=0;i<r.size();++i) r[i]/=mixedDiagonal[i];
          return r;
        });
    timeCurrentReduction=false;
    if(studying) {
      // Each physical action includes one reduction of a complete current
      // vector on this backend. Local action excludes that collective.
      // Maxima of distinct regions can belong to different MPI ranks.
      double timing[]={setupSeconds,MPI_Wtime()-solveStart,physicalSeconds,pcSeconds,
                       currentReductionSeconds,physicalSeconds-currentReductionSeconds};
      MPI_Allreduce(MPI_IN_PLACE,timing,6,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
      if(!PIC::ThisThread) std::printf("FW_NODAL_PC step=%d arm=%s columns=%d true_calls=%d candidate_calls=%d setup_s=%.9g solve_s=%.9g action_s=%.9g pc_s=%.9g residual=%.17g current_allreduce_s=%.9g local_action_s=%.9g collective_payload_bytes_per_rank=%zu\n",
          step+1,NodalStudy::names[nodalArm].data(),solved.iterations,physicalCalls,pcCalls,timing[0],timing[1],timing[2],timing[3],solved.residual,timing[4],timing[5],physicalCalls*rhs.size()*sizeof(double));
    }
    midpoint=std::move(solved.midpoint);
    const auto updatedB=V::Axpy(magnetic,-dt,Curl(midpoint));
    const auto updatedE=V::Axpy(C::Diff(midpoint,electric),1.,midpoint);
    const double work=dt*C::Dot(midpoint,V::Axpy(j0,1.,Current(&midpoint)));
    electricWork=work;
    const auto residual=C::Diff(apply(midpoint),rhs);
    const double residualWork=2*C::Dot(midpoint,residual)/fourPi;
    const double initial=FastWaveAnalytic::active ? WaveEnergy(electric,magnetic) : Energy(electric,magnetic);
    const double final=FastWaveAnalytic::active ? WaveEnergy(updatedE,updatedB) : Energy(updatedE,updatedB);
    const double fieldDrift=final-initial+work-residualWork;
    if (FastWaveAnalytic::active) {
      oldFieldEnergy=initial;
      this->residualWork=residualWork;
      absoluteResidual=LinkedCochainCrossing::Norm(residual);
      rhsNorm=LinkedCochainCrossing::Norm(rhs);
      relativeResidual=solved.residual;
      iterations=solved.iterations;
      restarts=solved.restarts;
    } else
    Require(std::isfinite(fieldDrift) && std::abs(fieldDrift)<=2e-11*initial,
            "fast-wave: periodic Maxwell work balance failed");

    // Publish Cartesian observation values to the legacy sampler. The
    // force callback reads the original nodal or cochain state instead.
    if (reconstructed) {
      reconstructed->solve(slab->cellLine,owned,midpoint,dt,FastWaveAnalytic::solveTolerance,FastWaveAnalytic::solveBudget);
      guessIterations=iterations;
      iterations=reconstructed->iterations; restarts=reconstructed->restarts;
      this->residualWork=reconstructed->residualWork; relativeResidual=reconstructed->relative;
      absoluteResidual=reconstructed->absolute; rhsNorm=reconstructed->rhsNorm; electricWork=reconstructed->work;
      oldFieldEnergy=reconstructed->before;
    }
    magnetic=updatedB;
    const auto projected=nodal ? MagneticNodes(magnetic) : Values{};
    Vector mode{};
    for (const auto& cell:owned) {
      const auto& lower=cells[cell.id].lower;
      Vector corner{}, center{};
      for (int d=0;d<3;++d) {corner[d]=lower[d]*tick; center[d]=corner[d]+.5*tick*cells[cell.id].width;}
      const auto shape=ElectricShape(cell.id,corner);
      const auto endpoint=reconstructed ? reconstructed->field(1,slab->cellLine[cell.id],corner) : Gather(shape,updatedE);
      const auto mid=reconstructed ? reconstructed->field(1,slab->cellLine[cell.id],corner,true) : Gather(shape,midpoint);
      const auto b=reconstructed ? reconstructed->field(2,slab->cellLine[cell.id],center) : MagneticGather(cell.id,center,projected);
      std::copy_n(cell.fieldB,3,cell.previousB);
      std::copy(endpoint.begin(),endpoint.end(),cell.fieldE);
      std::copy(mid.begin(),mid.end(),cell.midpointE);
      if (nodal) std::copy_n(magnetic.begin()+3*cell.id,3,cell.fieldB);
      else std::copy(b.begin(),b.end(),cell.fieldB);
      const double phase=2*std::acos(-1.)*(center[0]-Periodic::xminOriginal[0])/Periodic::L[0];
      mode[0]+=cell.fieldB[1]*std::cos(phase);
      mode[1]-=cell.fieldB[1]*std::sin(phase);
    }
    MPI_Allreduce(MPI_IN_PLACE,mode.data(),2,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    electric=updatedE;
    ++step;
    if (!PIC::ThisThread) std::printf("FAST_WAVE_EXPERIMENTAL_STEP method=%s step=%d residual=%.17g iterations=%d work=%.17g balance=%.17g By_real=%.17g By_imag=%.17g\n",
        E::FieldMethodName(method),step,reconstructed?relativeResidual:solved.residual,
        reconstructed?iterations:solved.iterations,reconstructed?electricWork:work,
        reconstructed?reconstructed->after-oldFieldEnergy+electricWork-this->residualWork:fieldDrift,
        2*mode[0]/cells.size(),2*mode[1]/cells.size());
  }

  void AfterExchange() {
    if (FastWaveAnalytic::active) return;
    // Mechanical energy comes from the final physical particle lists.
    // Its change must equal electric work, including across a seam.
    Require(meshGeneration==PIC::Mesh::mesh->nMeshModificationCounter,
            "fast-wave: experimental field geometry changed during particle exchange");
    Values ledger{reconstructed ? reconstructed->localKinetic : beforePushEnergy,0.,
                  double(reconstructed ? reconstructed->localCount() : samples.size()),0.};
    for (const auto& cell:owned)
      for (long p=cell.leaf->block->FirstCellParticleTable[cell.bin];p!=-1;p=Particle::GetNext(p)) {
        Vector v{};
        Particle::GetV(v.data(),p);
        const int species=Particle::GetI(p);
        const auto units=E::Units::ParticleChargeMass(species);
        const double weight=PIC::ParticleWeightTimeStep::GlobalParticleWeight[species]*
                            Particle::GetIndividualStatWeightCorrection(Particle::GetParticleDataPointer(p));
        ledger[1]+=.5*units.mCode*weight*P::Inner(v,v);
        ++ledger[3];
      }
    V::OwnerMass::Sum(ledger);
    const double defect=ledger[1]-ledger[0]-electricWork;
    Require(ledger[2]==ledger[3] && std::abs(defect)<=2e-11*ledger[0],
            "fast-wave: particle count or kinetic work balance failed");
    if (!PIC::ThisThread)
      std::printf("FAST_WAVE_EXPERIMENTAL_PUSH method=%s step=%d markers=%.0f kinetic_defect=%.17g\n",
                  E::FieldMethodName(method),step,ledger[3],defect);
  }
};

inline std::unique_ptr<Advance> backend;
inline void Sample(long p,const double* x,double* e,double* b) {backend->Sample(p,x,e,b);}
inline void Step() {
  backend->Step();
  PIC::Mover::LinkedParticleFields::sample=Sample;
}

inline void AfterExchange() {backend->AfterExchange();}

inline void Install(E::FieldMethod method) {
  if (method==E::FieldMethod::Native) return;
  // The verification backend caches physical owners and field-buffer
  // addresses for one rank layout. The native fast-wave application
  // may otherwise repartition during sampling, invalidating that cache.
  // Disable dynamic redistribution only for the selected experimental
  // fixed-layout run. The generation check remains a separate guard
  // against a mesh change initiated elsewhere.
  PIC::Parallel::DynamicLoadRebalancingEnabled=false;
  backend=std::make_unique<Advance>(method);
  E::LinkedAdvance::step=Step;
  E::LinkedAdvance::afterExchange=AfterExchange;
  if (!PIC::ThisThread) std::printf("FAST_WAVE_EXPERIMENTAL_METHOD method=%s images=%d rebalancing=off\n",
                                    E::FieldMethodName(method),Periodic::BlockPairTableLength);
}
inline void RunAnalytic(E::FieldMethod method) {
  namespace A=FastWaveAnalytic;
  // MPI can splice another rank's diagnostics into a long stdout
  // record. Only rank zero opens and writes the scientific history.
  // Flush each endpoint so a failed run retains all complete records.
  std::unique_ptr<std::FILE,decltype(&std::fclose)> output(nullptr,std::fclose);
  if (A::amr && !PIC::ThisThread) {
    output.reset(std::fopen("fw-amr.jsonl","w"));
    Require(bool(output),"AMR wave: cannot open fw-amr.jsonl");
    A::diagnostics=output.get();
  }
  PIC::Parallel::DynamicLoadRebalancingEnabled=false;
  // The application records the fields after every step. Suppress the
  // legacy warm sampler and its output schedule for this distinct case.
  PIC::RequiredSampleLength=std::max(A::steps,4*A::perPeriod)+1;
  for (int s=0;s<2;++s)
    PIC::ParticleWeightTimeStep::SetGlobalParticleWeight(s,A::density*A::h*A::h*A::h/A::SiteCount());
  E::LinearSolverSettings.Tol=A::solveTolerance;
  // The fast-wave drivers select preconditioners in their ecsim_method
  // block. The linear_solver keys of native-constrained-amr do not apply.
  if (E::SolverConfig::UsesNativeAmrOnlyOptions(E::SolverConfig::LinearSolverSelection()))
    exit(__LINE__,__FILE__,"ECSIM_NATIVE_AMR_OPTION_OUTSIDE_NATIVE_AMR: native_preconditioner and "
         "initial_guess = zero_perturbation apply only to native-constrained-amr");
  // The analytic driver uses three refinements by default. Let an
  // explicit solver deck override that limit for restart experiments.
  if (E::SolverConfig::LinearSolverSelection().maxRestarts<0)
    E::LinearSolverSettings.MaxRestarts=3;
  E::LinearSolverSettings.ResidualPolicy=E::LinearSolverResidualPolicy::Error;
  E::SetIC=A::SetFields;
  E::Init_IC();
  PIC::BC::ExternalBoundary::UpdateData();
  A::Load();
  const bool native=method==E::FieldMethod::Native;
  backend=std::make_unique<Advance>(method);
  if (native) E::AmpereAudit::observe=[](E::AmpereAudit::Stage stage) {
    if (stage==E::AmpereAudit::Stage::AfterSolve) backend->AuditNativeRows();
  };
  if (!native) {
    E::LinkedAdvance::step=Step;
    E::LinkedAdvance::afterExchange=AfterExchange;
  }
  if (!PIC::ThisThread)
    std::printf("FW_ANALYTIC_RUN {\"method\":\"%s\",\"ranks\":%d,\"h\":%.17g,\"per\":%d,\"steps\":%d,"
        "\"sites\":%d,\"amplitude\":%.17g,\"omega\":%.17g,\"dt\":%.17g,\"guide\":%.17g,"
        "\"density\":%.17g,\"target\":%.17g,\"fault_ex\":%d}\n",
        E::FieldMethodName(method),PIC::nTotalThreads,A::h,A::perPeriod,A::steps,
        A::SiteCount(),A::amplitude,A::omega,A::dt,A::guide,A::density,A::solveTolerance,int(A::suppressLongitudinal));
  if (A::amr) {
    if (!native && !A::vacuum && A::amplitude==0.) backend->CheckAMREquilibrium();
    backend->ObserveAMR();
  } else backend->Observe();
  for (int n=0;n<A::steps;++n) {
    if (native) backend->BeforeNative();
    PIC::TimeStep();
    PIC::BC::ExternalBoundary::UpdateData();
    if (native) backend->AfterNative();
    if (A::amr) backend->ObserveAMR();
    else backend->Observe();
  }
}
} // namespace FastWaveFields
