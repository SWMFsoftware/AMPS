#pragma once

#include "../../general/input/amps_input.h"
#include "amr_population_input.h"
#include <charconv>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::AMRPolicies {
inline AMPS::Input::Status ParseBlock(const AMPS::Input::Block& block,Settings& result) {
  namespace In=AMPS::Input;
  if (block.Label()!="amr: ecsim" || !block.blocks.empty() || block.assignments.empty())
    return In::ErrorAt(block.begin,"expected nonempty #begin amr: ecsim block");

  Settings value;
  const auto* mode=block.Find("particle_population");
  const bool adaptive=mode && mode->value=="adaptive";
  for (const auto& a:block.assignments) {
    if (a.key=="weight_transport") {
      if (a.value=="build-default") value.weight=Weight::BuildDefault;
      else if (a.value=="legacy") value.weight=Weight::Legacy;
      else if (a.value=="conservative") value.weight=Weight::Conservative;
      else return In::ErrorAt(a.where,"expected weight_transport = build-default, legacy, or conservative",a.text);
    } else if (a.key=="weight_exchange") {
      if (a.value=="collective") value.exchange=Exchange::Collective;
      else if (a.value=="neighbors") value.exchange=Exchange::Neighbors;
      else return In::ErrorAt(a.where,"expected weight_exchange = collective or neighbors",a.text);
    } else if (a.key=="particle_population") {
      if (a.value=="none") value.population=Population::None;
      else if (a.value=="interface-presplit") value.population=Population::InterfacePresplit;
      else if (adaptive) value.population=Population::Adaptive;
      else return In::ErrorAt(a.where,"expected particle_population = none, interface-presplit or adaptive",a.text);
    } else if (a.key=="base_particles_per_cell" || a.key=="collar_cells") {
      int number=0;
      const auto* end=a.value.data()+a.value.size();
      const auto parsed=std::from_chars(a.value.data(),end,number);
      if (parsed.ec!=std::errc{} || parsed.ptr!=end || number<1)
        return In::ErrorAt(a.where,"expected a positive integer",a.text);
      if (a.key=="base_particles_per_cell") value.baseParticlesPerCell=number;
      else value.collarCells=number;
    } else if(!adaptive) return In::ErrorAt(a.where,"unknown ECSIM AMR setting '"+a.key+"'",a.text);
  }
  if(adaptive) {
    const auto status=PopulationInput::Read(block,value);
    if(!status.ok()) return status;
  }
  if (value.population==Population::InterfacePresplit && value.baseParticlesPerCell==0)
    return In::ErrorAt(block.begin,"interface-presplit requires base_particles_per_cell");
  if (value.population==Population::None && (block.Find("base_particles_per_cell") || block.Find("collar_cells")))
    return In::ErrorAt(block.begin,"population parameters require particle_population = interface-presplit");
  if (value.collarCells>2)
    return In::ErrorAt(block.begin,"interface-presplit supports collar_cells = 1 or 2");
  result=value;
  return In::Status::OK();
}
}
