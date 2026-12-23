// Included only in the isolated fixed-volume injection-distance build.
// The caller still owns the AMPS Poisson, position, velocity and mover loop.
#include <array>
#include <limits>
#include <map>
#include <vector>

namespace GoceInteriorInjection {
static_assert(DIM==3 && _COMPILATION_MODE_==_COMPILATION_MODE__MPI_,
              "The GOCE interior source check requires three dimensions and one thread per rank");
static_assert(_PIC__PARTICLE_COLLISION_MODEL__MODE_==_PIC_MODE_OFF_ &&
              _PIC_BACKGROUND_ATMOSPHERE_MODE_==_PIC_BACKGROUND_ATMOSPHERE_MODE__OFF_ &&
              _PIC_BC__OPEN_FLOW_INJECTION__MODE_==_PIC_BC__OPEN_FLOW_INJECTION__MODE_OFF_,
              "The convex-box control assumes collisionless transport and a single source");

using Node=cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>;
using Index=long long;
using Tile=std::array<Index,4>;
struct Faces {
  std::array<bool,6> mask{};
  int initialOwner=-1;
};
constexpr Index lattice=1LL<<20;
constexpr Index innerLower=lattice/8,innerUpper=lattice-innerLower;
std::map<const Node*,Faces> insideFaces;
std::array<std::vector<Tile>,6> tiles;
double lower[3],upper[3],width[3],origin[3];
double weights[PIC::nTotalSpecies]={},steps[PIC::nTotalSpecies]={};
long double outerRate[6][PIC::nTotalSpecies]={},innerRate[6][PIC::nTotalSpecies]={};
long double expected[6][PIC::nTotalSpecies]={};
unsigned long long draws[6][PIC::nTotalSpecies]={},events[6][PIC::nTotalSpecies]={};
unsigned long long changedOwnerVisits=0;

Index latticeCoordinate(double x,int dim) {
  const auto exact=lattice*(x-origin[dim])/width[dim];
  const auto index=std::llround(exact);
  if (index<0 || index>lattice ||
      std::abs(exact-index)>256*std::numeric_limits<double>::epsilon()*lattice)
    exit(__LINE__,__FILE__,"AMR leaf coordinate does not lie on the checked dyadic lattice");
  return index;
}

void scan(const Node* node) {
  bool branched=false;
  for (const auto* child:node->downNode) if (child!=nullptr) {
    branched=true;
    scan(child);
  }
  if (branched) return;
  Index lo[3],hi[3];
  bool whollyInside=true;
  for (int dim=0;dim<3;++dim) {
    lo[dim]=latticeCoordinate(node->xmin[dim],dim);
    hi[dim]=latticeCoordinate(node->xmax[dim],dim);
    if (hi[dim]<=innerLower || lo[dim]>=innerUpper) return;
    whollyInside&=lo[dim]>=innerLower && hi[dim]<=innerUpper;
  }
  if (!whollyInside)
    exit(__LINE__,__FILE__,"A boundary of the inner injection box crosses an AMR block interior");
  Faces faces;
  faces.initialOwner=node->Thread;
  bool any=false;
  for (int face=0;face<6;++face) {
    const int dim=face/2,d0=(dim+1)%3,d1=(dim+2)%3;
    const bool selected=(face%2==0)? lo[dim]==innerLower : hi[dim]==innerUpper;
    faces.mask[face]=selected;
    any|=selected;
    if (selected) {
      tiles[face].push_back({lo[d0],hi[d0],lo[d1],hi[d1]});
      const double area=(node->xmax[d0]-node->xmin[d0])*(node->xmax[d1]-node->xmin[d1]);
      const double physical=(width[d0]/lattice)*(width[d1]/lattice)*(hi[d0]-lo[d0])*(hi[d1]-lo[d1]);
      if (std::abs(area-physical)>2.0e-12*physical)
        exit(__LINE__,__FILE__,"AMR block area differs from the independently tiled inner plane");
    }
  }
  if (any) insideFaces.emplace(node,faces);
}

bool select(const Node* node,bool* flags) {
  const auto item=insideFaces.find(node);
  for (int face=0;face<6;++face) flags[face]=(item!=insideFaces.end()) && item->second.mask[face];
  return item!=insideFaces.end();
}

bool indicator(Node* node) {
  bool faces[6];
  if (!select(node,faces)) return false;
  for (int f=0;f<6;++f) if (faces[f]) {
    double normal[3];
    node->GetExternalNormal(normal,f);
    if (Orbiter::NormalFlux::AnySpeciesEnters(PIC::nTotalSpecies,
        [&](int spec) { return UpstreamFaceNumberFlux(spec,normal); })) return true;
  }
  return false;
}

void install() {
  if (!Orbiter::UpstreamBC::UpstreamSourceMode || CutCell::nBoundaryTriangleNodes<=0)
    exit(__LINE__,__FILE__,"An active free-molecular GOCE test is required");
  auto* mesh=PIC::Mesh::mesh;
  for (int dim=0;dim<3;++dim) {
    origin[dim]=mesh->xGlobalMin[dim];
    width[dim]=mesh->xGlobalMax[dim]-origin[dim];
    lower[dim]=origin[dim]+width[dim]/8;
    upper[dim]=origin[dim]+7*width[dim]/8;
    if (!(width[dim]>0.0) || !std::isfinite(width[dim]))
      exit(__LINE__,__FILE__,"Invalid outer box");
  }
  for (int index=0;index<CutCell::nBoundaryTriangleNodes;++index)
    for (int dim=0;dim<3;++dim) {
      const double value=CutCell::BoundaryTriangleNodes[index].x[dim];
      if (!(value>lower[dim]+1.0e-9 && value<upper[dim]-1.0e-9))
        exit(__LINE__,__FILE__,"Spacecraft is not strictly inside the convex inner injection box");
    }
  scan(mesh->rootTree);
  for (int f=0;f<6;++f) {
    const auto& face=tiles[f];
    Index area=0;
    for (size_t i=0;i<face.size();++i) {
      const auto& a=face[i];
      area+=(a[1]-a[0])*(a[3]-a[2]);
      for (size_t j=0;j<i;++j) {
        const auto& b=face[j];
        if (std::max(a[0],b[0])<std::min(a[1],b[1]) &&
            std::max(a[2],b[2])<std::min(a[3],b[3]))
          exit(__LINE__,__FILE__,"Overlapping tiles on an inner source face");
      }
    }
    if (area!=(innerUpper-innerLower)*(innerUpper-innerLower))
      exit(__LINE__,__FILE__,"Incomplete integer tiling of the inner source face");
    const int d0=(f/2+1)%3,d1=(f/2+2)%3;
    double normal[3]={};
    normal[f/2]=(f%2==0)?-1.0:1.0;
    for (int spec=0;spec<PIC::nTotalSpecies;++spec) {
      outerRate[f][spec]=width[d0]*width[d1]*UpstreamFaceNumberFlux(spec,normal);
      innerRate[f][spec]=(upper[d0]-lower[d0])*(upper[d1]-lower[d1])*UpstreamFaceNumberFlux(spec,normal);
    }
  }
  for (int spec=0;spec<PIC::nTotalSpecies;++spec) {
    double ratio;
    weights[spec]=PIC::ParticleWeightTimeStep::GetMinLocalParticleWeightValue(spec,ratio);
    steps[spec]=PIC::ParticleWeightTimeStep::GetGlobalTimeStep(spec);
    if (!(weights[spec]>0.0 && steps[spec]>0.0))
      exit(__LINE__,__FILE__,"The baseline particle weights and steps must be initialized first");
  }
  PIC::BC::BlockInjectionBCindicatior=indicator;
  PIC::BC::boundingBoxInjectionBlocksList.clear();
  PIC::BC::InitBoundingBoxInjectionBlockList();
  if (PIC::ThisThread==0) {
    printf("GOCE_INTERIOR_PLAN {\"blocks\":%zu,\"tile_counts\":[",insideFaces.size());
    for (int f=0;f<6;++f) printf("%s%zu",f?",":"",tiles[f].size());
    printf("],\"lower_m\":[%.17g,%.17g,%.17g],\"upper_m\":[%.17g,%.17g,%.17g]}\n",
           lower[0],lower[1],lower[2],upper[0],upper[1],upper[2]);
  }
}

void record(const Node* node,int face,int spec,double rate,double dt,double weight) {
  const auto item=insideFaces.find(node);
  if (item==insideFaces.end() || !item->second.mask[face] || node->Thread!=PIC::ThisThread || node->block==nullptr)
    exit(__LINE__,__FILE__,"Inner source event points to a nonlocal or inactive AMR tile");
  if (std::abs(weight/weights[spec]-1.0)>2.0e-12 || std::abs(dt/steps[spec]-1.0)>2.0e-12)
    exit(__LINE__,__FILE__,"Inner source particle weight or step changed after redistribution");
  changedOwnerVisits+=node->Thread!=item->second.initialOwner;
  expected[face][spec]+=static_cast<long double>(rate)*dt;
  ++events[face][spec];
}

void report() {
  long double sums[6][PIC::nTotalSpecies]={};
  unsigned long long iDraws[6][PIC::nTotalSpecies]={},iEvents[6][PIC::nTotalSpecies]={},changed=0;
  MPI_Reduce(expected,sums,6*PIC::nTotalSpecies,MPI_LONG_DOUBLE,MPI_SUM,0,MPI_GLOBAL_COMMUNICATOR);
  MPI_Reduce(draws,iDraws,6*PIC::nTotalSpecies,MPI_UNSIGNED_LONG_LONG,MPI_SUM,0,MPI_GLOBAL_COMMUNICATOR);
  MPI_Reduce(events,iEvents,6*PIC::nTotalSpecies,MPI_UNSIGNED_LONG_LONG,MPI_SUM,0,MPI_GLOBAL_COMMUNICATOR);
  MPI_Reduce(&changedOwnerVisits,&changed,1,MPI_UNSIGNED_LONG_LONG,MPI_SUM,0,MPI_GLOBAL_COMMUNICATOR);
  if (PIC::ThisThread==0) {
    printf("GOCE_INTERIOR_COUNTS {\"owner_change_tile_visits\":%llu,\"rates\":[",changed);
    for (int face=0;face<6;++face) for (int spec=0;spec<PIC::nTotalSpecies;++spec)
      printf("%s{\"face\":%d,\"species\":\"%s\",\"outer_flux_s\":%.17Lg,\"inner_flux_s\":%.17Lg,"
             "\"models_per_step\":%.17Lg,\"lambda_sum\":%.17Lg,\"tile_calls\":%llu,\"draws\":%llu}",
             (face||spec)?",":"",face,PIC::MolecularData::GetChemSymbol(spec),outerRate[face][spec],innerRate[face][spec],
             innerRate[face][spec]*steps[spec]/weights[spec],sums[face][spec],iEvents[face][spec],iDraws[face][spec]);
    printf("]}\n");
  }
}
}
