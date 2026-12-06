// Local codec/branch checks using the actual helpers called by both FLUID
// applications. Native historical writer layout is the independent oracle.
// Coupled field evolution and external boundary refresh require a linked SWMF run.
#include "ecsim/coupled_restart.h"
#include <array>
#include <cassert>
#include <cstdio>
#include <cstring>

int main() {
  namespace test=PIC::FieldSolver::Electromagnetic::ECSIM::CoupledRestart;
  constexpr int stride=3*sizeof(double);
  for (long n:{0L,3L,4L}) {
    int current=(n%2)*stride, previous=stride-current;
    std::array<unsigned char,sizeof(long)+2*sizeof(int)> expected{},got{};
    std::memcpy(expected.data(),&n,sizeof n);
    std::memcpy(expected.data()+sizeof n,&previous,sizeof previous);
    std::memcpy(expected.data()+sizeof n+sizeof previous,&current,sizeof current);
    FILE* f=std::tmpfile(); assert(f && test::Write(f,n,previous,current));
    std::rewind(f); assert(std::fread(got.data(),1,got.size(),f)==got.size() && got==expected);
    std::rewind(f); long restored=-1; int p=-1,c=-1;
    assert(test::Read(f,restored,p,c) && restored==n && p==previous && c==current);
    std::fclose(f);
    for (bool restart:{false,true}) assert(test::NeedsSetup(false,n,restart)==(n==0||restart) &&
        !test::NeedsSetup(true,n,restart));
  }
  for (int fault=0;fault<4;++fault) {
    FILE* f=std::tmpfile(); assert(f); long level=fault==0 ? -1 : 3;
    int old=fault==1 ? stride : 0,cur=fault==2 ? 7 : stride;
    std::fwrite(&level,sizeof level,1,f); std::fwrite(&old,sizeof old,1,f);
    if (fault!=3) std::fwrite(&cur,sizeof cur,1,f);
    std::rewind(f); long n=12;int b=0,a=stride;
    assert(!test::Read(f,n,a,b) && n==12 && a==stride && b==0);
    std::fclose(f);
  }
  std::puts("PASS FLUID native restart records; cycle-zero and resumed one-time setup; four corrupt/truncated input controls");
}
