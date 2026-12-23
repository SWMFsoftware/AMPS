// This source is included only in the isolated GOCE diagnostic mover copy.
#include "GoceTransportGeometry.h"
#include <map>
#include <utility>

namespace GoceTransportObserver {
using namespace GoceTransportGeometry;

enum Counter {
  moves, endpoints, endpoint_ambiguous, strict_inside, segments, segment_checks,
  all_face_checks, ambiguous_crossings, clear_agreements, clear_missed,
  clear_unexpected, clear_wrong_distance, same_move_repeat, mover_errors,
  geometry_valid, nCounters
};
constexpr unsigned long long stride=257;
unsigned long long counts[nCounters]={};
Surface body;

// Load the exact oriented triangles used by the production mover. Verify
// closed consistently oriented topology before using a winding-number
// classification. The trace never changes particle state or consumes RNG.
const Surface& geometry() {
  if (!body.faces.empty()) return body;
  using Edge=std::pair<Vec,Vec>;
  std::map<Edge,std::pair<unsigned,int>> edgeOrientations;
  long double volume6=0.0L;
  bool valid=CutCell::nBoundaryTriangleFaces>0;
  for (int index=0;index<CutCell::nBoundaryTriangleFaces;++index) {
    const auto& triangle=CutCell::BoundaryTriangleFaces[index];
    const Vec a=position(triangle.x0Face),b=position(triangle.x1Face),c=position(triangle.x2Face);
    body.append(a,b,c);
    const auto normal=position(triangle.ExternalNormal);
    valid&=dot(body.faces.back().n,normal)>0.0L;
    volume6+=dot(a,cross(b,c));
    const std::array<Vec,3> vertices{a,b,c};
    for (int i=0;i<3;++i) {
      const auto& u=vertices[i];
      const auto& v=vertices[(i+1)%3];
      const bool ascending=u<v;
      auto& edge=edgeOrientations[ascending ? Edge{u,v} : Edge{v,u}];
      ++edge.first;
      edge.second+=(ascending ? 1 : -1);
    }
  }
  for (const auto& edge:edgeOrientations) valid&=(edge.second.first==2 && edge.second.second==0);
  counts[geometry_valid]=valid && volume6>0.0L;
  return body;
}

bool beginMove(const double* x) {
  // Prime stride, with a different phase on each rank. No RNG call,
  // sorting change, or particle metadata is involved in selecting points.
  const bool sampled=(++counts[moves]+static_cast<unsigned>(PIC::ThisThread))%stride==0;
  if (sampled) {
    const auto& surface=geometry();
    if (counts[geometry_valid]) {
      const auto location=surface.occupancy(position(x));
      ++counts[endpoints];
      counts[endpoint_ambiguous]+=location==Occupancy::ambiguous;
      counts[strict_inside]+=location==Occupancy::inside;
    }
  }
  return sampled;
}

void endMove(bool sampled,const double* x) {
  if (!sampled||!counts[geometry_valid]) return;
  const auto location=geometry().occupancy(position(x));
  ++counts[endpoints];
  counts[endpoint_ambiguous]+=location==Occupancy::ambiguous;
  counts[strict_inside]+=location==Occupancy::inside;
}

void compare(const double* x,const double* delta,bool hit,double t,bool failure,bool repeat) {
  const auto ordinal=++counts[segments];
  counts[mover_errors]+=failure;
  counts[same_move_repeat]+=hit&&repeat;
  // Read all mover hits and a deterministic sample of the other events.
  // The latter is important for detecting crossings omitted by a cut list.
  if (!hit&&(ordinal+static_cast<unsigned>(PIC::ThisThread))%stride!=0) return;
  const auto& surface=geometry();
  if (!counts[geometry_valid]) return;
  ++counts[segment_checks];
  counts[all_face_checks]+=hit;
  const auto direction=position(delta);
  const auto length=norm(direction);
  const auto nativeDistance=hit ? t*length : none;
  const auto reference=surface.firstInward(position(x),direction);
  // A near contender can change the tie-break or the reported first face.
  // Exclude it only if it could precede either actual decisive candidate.
  if ((reference.ambiguous!=none && reference.ambiguous<=std::min(reference.clear,nativeDistance)+distanceMargin)
      || (hit&&(nativeDistance<=distanceMargin || nativeDistance>=length-distanceMargin))) {
    ++counts[ambiguous_crossings];
    return;
  }
  if (reference.clear==none) {
    ++counts[hit ? clear_unexpected : clear_agreements];
  } else if (!hit) {
    ++counts[clear_missed];
  } else {
    ++counts[std::abs(reference.clear-nativeDistance)>distanceMargin ? clear_wrong_distance : clear_agreements];
  }
}

void report() {
  unsigned long long sums[nCounters]={};
  MPI_Allreduce(counts,sums,nCounters,MPI_UNSIGNED_LONG_LONG,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  if (PIC::ThisThread==0) {
    const char* names[nCounters]={"moves","endpoints","endpoint_ambiguous","strict_inside","segments","segment_checks",
      "all_face_checks","ambiguous_crossings","clear_agreements","clear_missed","clear_unexpected","clear_wrong_distance",
      "same_move_repeat","mover_errors","geometry_valid"};
    std::printf("GOCE_TRANSPORT_OBSERVER {");
    for (int i=0;i<nCounters;++i) std::printf("%s\"%s\":%llu",i ? "," : "",names[i],sums[i]);
    std::printf("}\n");
  }
}
}
