#pragma once
#include "population_types.h"
namespace PIC::ParticlePopulation {
// Each stage has independent per-group draws. Uniform returns [0,1).
// Keys are explicit so callback ordering across cells cannot perturb them.
class DrawSource {
public:
  virtual ~DrawSource()=default;
  virtual double Uniform(Stage stage,std::uint64_t group,std::uint64_t attempt,std::uint64_t ordinal)=0;
  virtual void Finish() {}
};
}

#include <stdexcept>
namespace PIC::ParticlePopulation {
// Version 1 reserves its own population domain. Each draw is random access.
// A refusal, a different scheduling order and migration of an owner between
// ranks must not advance launch/inlet random streams. SplitMix64's finalizer
// mixes successive integer coordinates with unsigned modular arithmetic.
// Return the high 53 bits scaled exactly into [0,1), including zero.
class KeyedDraws final: public DrawSource {
  using Word=std::uint64_t;
  Word prefix_,count_=0;
  static Word append(Word h,Word x) {
    Word z=h+x+0x9e3779b97f4a7c15ULL;
    z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;
    z=(z^(z>>27))*0x94d049bb133111ebULL;
    return z^(z>>31);
  }
public:
  KeyedDraws(Word seed,CellKey cell,int species,Step step) {
    prefix_=append(0x504f50554c415401ULL,seed);
    for(Word x:std::array<Word,6>{cell.level,cell.i,cell.j,cell.k,Word(species),step.push})
      prefix_=append(prefix_,x);
  }
  Word count() const { return count_; }
  double Uniform(Stage stage,Word group,Word attempt,Word ordinal) override {
    ++count_;
    const auto h=append(append(append(prefix_,Word(stage)),group),attempt);
    return double(append(h,ordinal)>>11)*0x1p-53;
  }
};

struct Draw { Stage stage; std::uint64_t group,attempt,ordinal; double value; };
class TapeDraws final: public DrawSource {
  const std::vector<Draw>& data;
  std::size_t cursor=0;
public:
  explicit TapeDraws(const std::vector<Draw>& tape):data(tape) {}
  TapeDraws(std::vector<Draw>&&)=delete;
  std::size_t count() const { return cursor; }
  double Uniform(Stage stage,std::uint64_t group,std::uint64_t attempt,std::uint64_t ordinal) override {
    if(cursor==data.size()) throw std::invalid_argument("population tape exhausted");
    const Draw& d=data[cursor];
    if(d.stage!=stage || d.group!=group || d.attempt!=attempt || d.ordinal!=ordinal ||
       !(d.value>=0 && d.value<1)) throw std::invalid_argument("population tape mismatch");
    ++cursor;
    return d.value;
  }
  void Finish() override {
    if(cursor!=data.size()) throw std::invalid_argument("unused population draws");
  }
};
}
