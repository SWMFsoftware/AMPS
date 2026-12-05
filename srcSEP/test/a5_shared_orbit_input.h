#ifndef SRCSEP_TEST_A5_SHARED_ORBIT_INPUT_H
#define SRCSEP_TEST_A5_SHARED_ORBIT_INPUT_H

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace A5OrbitInput {
// One fixture section from a5_shared_orbit_fixture.json. The Python driver
// serializes the stored binary64 numbers without rounding, in this order.
// Both independently assembled operators start with identical physical SI
// inputs. This header contains only input decoding and range checks.
struct Deck {
  double mass,charge,light,field,alfven,permeability,volume,weight;
  double parallel,perpendicular,lower,start,upper,quantum;
  std::array<double,3> times;
  std::vector<double> edges,waves;
};

inline Deck Read(const std::string& path) {
  std::ifstream in(path);
  std::string tag,extra;
  Deck d{};
  std::size_t count=0;
  if (!(in>>tag) || tag!="A5-W1-E1-v1") throw std::runtime_error("unknown orbit input schema");
  in>>d.mass>>d.charge>>d.light>>d.field>>d.alfven>>d.permeability>>d.volume>>d.weight;
  in>>d.parallel>>d.perpendicular>>d.lower>>d.start>>d.upper>>d.quantum;
  for (auto& t:d.times) in>>t;
  in>>count;
  if (!in || (count!=1 && count!=2)) throw std::runtime_error("invalid orbit bin count");
  d.edges.resize(count+1); d.waves.resize(count);
  for (auto& k:d.edges) in>>k;
  for (auto& w:d.waves) in>>w;
  if (!in || in>>extra) throw std::runtime_error("invalid or trailing orbit input");
  for (double value:{d.mass,d.charge,d.light,d.field,d.alfven,d.permeability,d.volume,d.weight,
                     d.parallel,d.perpendicular,d.quantum})
    if (!(value>0 && std::isfinite(value))) throw std::runtime_error("invalid fixture SI value");
  if (!(0<d.lower && d.lower<d.start && d.start<d.upper && d.upper<1 &&
        d.times[0]>0 && d.times[0]<d.times[1] && d.times[1]<d.times[2] &&
        std::isfinite(d.times[2]) && d.alfven<d.light)) throw std::runtime_error("invalid orbit cuts");
  for (std::size_t i=0; i<count; ++i)
    if (!(d.waves[i]>0 && std::isfinite(d.waves[i]) && d.edges[i]>0 &&
          d.edges[i]<d.edges[i+1] && std::isfinite(d.edges[i+1])))
      throw std::runtime_error("invalid spectral support or magnetic energy");
  return d;
}
}
#endif
