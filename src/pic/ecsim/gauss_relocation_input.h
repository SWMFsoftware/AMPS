#pragma once

#include "../../general/input/amps_input.h"
#include <charconv>
#include <cmath>
#include <sstream>
#include <locale>

// This parser owns the optional runtime block for the uniform sphere
// experiment. The caller resolves physical species names to its internal
// table and passes the actual geometry, timestep and calibrated budget to
// the collective GaussCorrection::Configure API.
namespace PIC::FieldSolver::Electromagnetic::ECSIM::GaussCorrection {
struct PilotInput {
  enum class Species { Electrons, Ions, Joint };
  bool enabled=false;
  Species species=Species::Electrons;
  int passes=1;
  double eta=.5,cadence=0,maxCellFraction=1./64;
  // Positive one-based opportunity index. Zero represents omission only.
  // The driver checks the upper bound after it resolves the packet timestep.
  int lastCorrectionEvent=0;
  std::string budgetFile;
};

inline AMPS::Input::Status ParsePilotBlock(const AMPS::Input::Block& block,PilotInput& result) {
  namespace In=AMPS::Input;
  if(block.Label()!="gauss_relocation: ecsim" || !block.blocks.empty() || !block.Find("method"))
    return In::ErrorAt(block.begin,"expected #begin gauss_relocation: ecsim with a method");
  PilotInput value;
  for(const auto& a:block.assignments){
    if(a.key=="method"){
      if(a.value=="bounded-fit") value.enabled=true;
      else if(a.value!="off")
        return In::ErrorAt(a.where,"expected off or bounded-fit",a.text);
    }else if(a.key=="movable_species"){
      if(a.value=="electrons") value.species=PilotInput::Species::Electrons;
      else if(a.value=="ions") value.species=PilotInput::Species::Ions;
      else if(a.value=="electrons-and-ions") value.species=PilotInput::Species::Joint;
      else return In::ErrorAt(a.where,"invalid movable_species",a.text);
    }else if(a.key=="passes"){
      if(a.value=="3") value.passes=3;
      else if(a.value!="1") return In::ErrorAt(a.where,"expected passes = 1 or 3",a.text);
    }else if(a.key=="level_policy"){
      if(a.value!="uniform") return In::ErrorAt(a.where,"bounded pilot requires uniform levels",a.text);
    }else if(a.key=="budget_file"){
      if(a.value.empty()) return In::ErrorAt(a.where,"empty budget_file",a.text);
      value.budgetFile=a.value;
    }else if(a.key=="last_correction_event"){
      const char* end=a.value.data()+a.value.size();
      const auto parsed=std::from_chars(a.value.data(),end,value.lastCorrectionEvent);
      if(parsed.ec!=std::errc{} || parsed.ptr!=end || value.lastCorrectionEvent<=0)
        return In::ErrorAt(a.where,"last_correction_event must be a positive integer",a.text);
    }else if(a.key=="eta" || a.key=="cadence" || a.key=="max_cell_fraction"){
      std::istringstream in(a.value);
      in.imbue(std::locale::classic());
      double number=0;
      char extra;
      if(!(in>>number) || (in>>extra) || !std::isfinite(number) || number<=0)
        return In::ErrorAt(a.where,"expected a finite positive setting",a.text);
      if(a.key=="eta"){
        // Qualify the physical decay factor instead of requiring one
        // rounded decimal for eta. This accepts different binary64
        // evaluations of the same formula and rejects the old, unmatched
        // 1-sqrt(1/2) choice. The positive branch has eta below gamma.
        constexpr double gamma=.51;
        const double decay=1-number/gamma;
        const bool matched=number<gamma && std::abs(decay*decay-1./51.)<=1.e-14;
        if(number!=.5 && number!=.25 && number!=.125 && !matched)
          return In::ErrorAt(a.where,"unsupported pilot strength",a.text);
        value.eta=number;
      }
      if(a.key=="cadence") value.cadence=number;
      if(a.key=="max_cell_fraction"){
        if(number!=1./64 && number!=1./128)
          return In::ErrorAt(a.where,"expected cap of 1/64 or 1/128 cell",a.text);
        value.maxCellFraction=number;
      }
    }else return In::ErrorAt(a.where,"unknown Gauss relocation setting",a.text);
  }
  if(value.enabled && (!block.Find("movable_species") || value.cadence<=0 || value.budgetFile.empty()))
    return In::ErrorAt(block.begin,"bounded-fit requires movable_species, cadence and budget_file");
  if(!value.enabled && block.assignments.size()!=1)
    return In::ErrorAt(block.begin,"method = off accepts no other Gauss relocation settings");
  result=value;
  return In::Status::OK();
}
}
