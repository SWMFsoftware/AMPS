#include "fwe31_cases.h"
#include <iostream>
#include <stdexcept>
#include <string>
int main(int argc,char** argv) {
  try {
    if(argc!=3&&argc!=4)throw std::invalid_argument("usage: fwe31 GROUP DIRECTORY [EFFECTIVE_SEED]");
    const std::string group=argv[1];
    const std::string seedText=argc==4?argv[3]:"20261129";
    if(seedText.empty()||seedText.find_first_not_of("0123456789")!=std::string::npos)
      throw std::invalid_argument("seed must be an unsigned integer");
    const auto seed=std::stoull(seedText);
    if(group=="replay")return RunFwe31Replay(seed,argv[2]);
    if(group=="transitions")return RunFwe31Transitions(seed,argv[2]);
    if(group=="X1")return RunFwe31X1(seed,argv[2]);
    if(group=="exact-cuts")return RunFwe31ExactCuts(seed,argv[2]);
    throw std::invalid_argument("unknown FWE31 group");
  } catch(const std::ios_base::failure& ex) {std::cerr<<"ERROR "<<ex.what()<<'\n';return 2;}
    catch(const std::logic_error& ex) {std::cerr<<"ERROR "<<ex.what()<<'\n';return 2;}
    catch(const std::runtime_error& ex) {std::cerr<<"FAIL "<<ex.what()<<'\n';return 1;}
    catch(const std::exception& ex) { std::cerr<<"ERROR "<<ex.what()<<'\n';return 2;}
}
