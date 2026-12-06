// Verify the production decision with deliberately injected endpoint evaluations.
// This tests rare rejection branches without pretending a manufactured evaluator
// reproduces the charge actually deposited by the AMPS mover.
#include "ecsim/gauss_trial.h"
#include <array>
#include <cstdio>
#include <stdexcept>
namespace GT=PIC::FieldSolver::Electromagnetic::ECSIM::GaussTrial;
int main() {
  auto test=[](int fixture,int expected,bool accepted,GT::Verdict reason){
    int calls=0;
    auto result=GT::Search(1./64,.25,6,[&](double s){
      if(s!=std::ldexp(1./64,-calls)) throw std::runtime_error("wrong trial sequence");
      ++calls;
      GT::Decreases w{1.,1.,1.};
      if(fixture==1 && calls==1) w.actual=.125;
      if(fixture==2) w.actual=-.25;
      if(fixture==3) w.predicted=GT::Interval(-.01,.01);
      if(fixture==4) w.full=-.125;
      if(fixture==5) w.geometry=false;
      if(fixture==6) w.material=false;
      return w;
    });
    if(calls!=expected || result.accepted()!=accepted || result.attempts.front().verdict!=reason)
      throw std::runtime_error("line search chose wrong disposition");
  };
  test(0,1,true,GT::Verdict::Accepted);
  test(1,2,true,GT::Verdict::InsufficientDecrease);
  test(2,7,false,GT::Verdict::InsufficientDecrease);
  test(3,7,false,GT::Verdict::UnresolvedPrediction);
  test(4,7,false,GT::Verdict::FullNormIncrease);
  test(5,7,false,GT::Verdict::Geometry);
  test(6,7,false,GT::Verdict::MaterialBudget);
  try {GT::Search(1.,.25,6,[](double){return GT::Decreases{NAN,1.,1.};});}
  catch(const std::domain_error&){std::puts("PASS 8 endpoint acceptance and failure controls");return 0;}
  return 1;
}
