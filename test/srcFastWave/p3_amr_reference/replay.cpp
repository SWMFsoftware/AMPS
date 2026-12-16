#include "ecsim/gauss_amr_level_replay.h"

#include <iomanip>
#include <iostream>
#include <map>
#include <string>

namespace Replay = PIC::FieldSolver::Electromagnetic::ECSIM::GaussLevelReplay;
using Replay::Cell;
using Replay::Vector;

namespace {
// These names describe the recorded topology. The record carries the
// independent grid status for the actual source FAB, including its halos.
enum CellStatus {
  LevelBoundary=1, DomainBoundary=2, LevelEdge=4,
  Refined=64, RefinedNeighbour=128, Body=256
};
using StatusKey=std::pair<int,Cell>;
using Status=std::map<StatusKey,int>;

int At(const Status& status, int box, const Cell& cell) {
  return status.at({box,cell});
}

bool ExcludedInterface(const Status& status,int box,int level,bool coupled,
                       const Replay::Coordinates& point) {
  const int home=At(status,box,point.cell);
  if (home&(Refined|LevelBoundary)) return true;
  if (coupled && level==0 && (home&LevelEdge)) return true;
  const bool coarse=home&RefinedNeighbour;
  const bool fine=level>0 && !coupled && (home&LevelEdge);
  if (!coarse && !fine) return false;

  // A face, edge or corner may be responsible for the freeze. A neighbour
  // offset is relevant only when the marker is in the adjoining quarter
  // of the home cell in every direction in which the offset is nonzero.
  for (int z=-1; z<=1; ++z) for (int y=-1; y<=1; ++y) for (int x=-1; x<=1; ++x) {
    if (x==0 && y==0 && z==0) continue;
    const Cell offset{x,y,z};
    Cell neighbour=point.cell;
    bool touches=true;
    for (int d=0; d<3; ++d) {
      neighbour[d]+=offset[d];
      if (offset[d]<0) touches&=point.fraction[d]<=.25;
      if (offset[d]>0) touches&=point.fraction[d]>=.75;
    }
    if (!touches) continue;
    const int bits=At(status,box,neighbour);
    if ((coarse && (bits&Refined)) ||
        (fine && (bits&LevelBoundary) && !(bits&DomainBoundary))) return true;
  }
  return false;
}

struct Row {
  std::array<double,3> density{};
  std::array<double,27> response{};
  int flags;
  double potential;
};

template<class T,std::size_t N>
std::istream& Read(std::istream& input,std::array<T,N>& array) {
  for (auto& item:array) input >> item;
  return input;
}
} // namespace

int main() {
  try {
    int target;
    bool coupled,bodyMask;
    if (!(std::cin >> target >> coupled >> bodyMask) || (target!=0 && target!=1))
      throw std::runtime_error("expected two-level replay header");
    std::array<Replay::Chart,2> charts;
    for (auto& chart:charts) for (int d=0; d<3; ++d)
      if (!(std::cin >> chart.lower[d] >> chart.spacing[d] >> chart.cells[d] >> chart.periodic[d]) ||
          !(chart.spacing[d]>0.) || chart.cells[d]<=0)
        throw std::runtime_error("invalid receiving chart");
    std::array<Status,2> status;
    const auto& receiving=charts[target];
    std::map<Cell,Row> rows;
    char type;
    std::cout << std::setprecision(17);
    while (std::cin >> type) {
      Cell cell{};
      if (type=='R') {
        Row row{};
        Read(std::cin,cell) >> row.flags >> row.potential;
        if (!rows.emplace(cell,row).second) throw std::runtime_error("duplicate receiving row");
      } else if (type=='S') {
        int level,box,bits;
        std::cin >> level >> box;
        if (!(Read(std::cin,cell) >> bits) || !status.at(level).emplace(StatusKey{box,cell},bits).second)
          throw std::runtime_error("duplicate or invalid topology record");
      } else if (type=='P') {
        int level,box;
        std::size_t token;
        double charge;
        Vector position{};
        if (!(std::cin >> level >> box >> token >> charge) || !Read(std::cin,position))
          throw std::runtime_error("invalid marker record");
        const auto& chart=charts.at(level);
        const auto point=Replay::Locate(chart,position,0.);
        const auto& source=status.at(level);
        const int home=At(source,box,point.cell);
        const bool own=level==target;
        if (own || (home&(RefinedNeighbour|LevelEdge))) {
          const int part=own ? 0 : level<target ? 1 : 2;
          Replay::AddDensity(receiving,position,charge,own,[&](const Cell& key,double value) {
            const auto row=rows.find(key);
            if (row!=rows.end()) row->second.density[part]+=value;
          });
        }
        if (!own) continue;
        const bool frozen=ExcludedInterface(source,box,level,coupled,point);
        bool wall=false;
        if (level==0 || !coupled)
          for (const auto& tap:Replay::CentreShape(chart,position))
            wall|=At(source,box,tap.cell)&DomainBoundary;
        std::cout << "P " << token << ' ' << frozen << ' ' << wall << '\n';
        if (frozen) continue;
        Replay::AddResponse(receiving,position,charge,[&](const Cell& key,int offset,double value) {
          const auto row=rows.find(key);
          if (row!=rows.end()) row->second.response[offset]+=value;
        });
      } else if (type=='M') {
        std::size_t token;
        double charge;
        Vector position{};
        std::array<double,8> potential{};
        std::cin >> token >> charge;
        if (!Read(Read(std::cin,position),potential))
          throw std::runtime_error("invalid trial shift record");
        const auto shift=Replay::Displacement(receiving,position,charge,potential);
        std::cout << "M " << token << ' ' << shift.limited;
        for (const double value:shift.value) std::cout << ' ' << value;
        std::cout << '\n';
      } else throw std::runtime_error("unknown input record");
      if (!std::cin) throw std::runtime_error("truncated input record");
    }
    for (auto& [cell,row]:rows) {
      const bool responseMasked=(row.flags&(Refined|LevelBoundary)) ||
          (target==0 && coupled && (row.flags&LevelEdge));
      const bool rhsMasked=responseMasked || (bodyMask && (row.flags&Body));
      if (responseMasked) row.response.fill(0.);
      double applied=0.;
      for (int i=0; i<27; ++i) {
        const Cell other{cell[0]+i/9-1,cell[1]+(i/3)%3-1,cell[2]+i%3-1};
        const auto tap=rows.find(Replay::Canonical(other,receiving));
        if (tap!=rows.end()) applied+=tap->second.potential*row.response[i];
      }
      const double fourPi=4.*std::acos(-1.);
      std::cout << "R " << cell[0] << ' ' << cell[1] << ' ' << cell[2]
                << ' ' << !rhsMasked << ' ' << fourPi*fourPi*applied;
      for (double value:row.density) std::cout << ' ' << value;
      for (double value:row.response) std::cout << ' ' << value;
      std::cout << '\n';
    }
  } catch (const std::exception& error) {
    std::cerr << "P3 level replay: " << error.what() << '\n';
    return 2;
  }
}
