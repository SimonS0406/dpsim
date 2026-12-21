// SPDX-License-Identifier: MPL-2.0

#pragma once

#include "../Examples.h"

namespace IEEE9EPowerSim {

inline CPS::SystemTopology runPowerFlow(const CPS::String &simName) {
  using namespace CPS;
  using namespace DPsim;
  namespace Data = CPS::CIM::Examples::Grids::IEEE9EPowerSim;

  Logger::setLogDir("logs/" + simName);

  // Nine buses, in the MATPOWER numbering used by the paper.
  std::array<SimNode<Complex>::Ptr, 9> nodes;
  auto logger = DataLogger::make(simName);
  SystemComponentList components;
  for (size_t i = 0; i < nodes.size(); ++i) {
    const String bus = std::to_string(i + 1);
    nodes[i] = SimNode<Complex>::make("BUS" + bus, PhaseType::Single);
    logger->logAttribute("v" + bus, nodes[i]->attribute("v"));
    logger->logAttribute("s" + bus, nodes[i]->attribute("s"));
  }

  // Synchronous-generator PF equivalents: slack at 1, PV at 2/3.
  for (const auto &data : Data::generators) {
    auto generator = SP::Ph1::SynchronGenerator::make(data.name);
    generator->setParameters(
        data.powerBase, Data::nominalVoltage, data.activePower,
        data.voltagePU * Data::nominalVoltage, data.busType, 0,
        data.reactivePowerMax, data.reactivePowerMin);
    generator->setBaseVoltage(Data::nominalVoltage);
    generator->connect({nodes[data.bus - 1]});
    components.push_back(generator);
  }

  // Three constant-PQ loads.
  for (const auto &data : Data::loads) {
    auto load = SP::Ph1::Load::make(data.name);
    load->setParameters(data.activePower, data.reactivePower,
                        Data::nominalVoltage);
    load->modifyPowerFlowBusType(PowerflowBusType::PQ);
    load->connect({nodes[data.bus - 1]});
    components.push_back(load);
  }

  // Six pi lines with the published series R/X and total charging B.
  for (const auto &data : Data::lines) {
    auto line = SP::Ph1::PiLine::make(data.name);
    line->setParameters(data.resistance(), data.inductance(),
                        data.capacitance(), 0);
    line->setBaseVoltage(Data::nominalVoltage);
    line->connect({nodes[data.fromBus - 1], nodes[data.toBus - 1]});
    components.push_back(line);
  }

  // Three transformer equivalents on the common 345 kV PF base.
  for (const auto &data : Data::transformers) {
    auto transformer = SP::Ph1::Transformer::make(data.name);
    transformer->setParameters(data.voltagePrimary, data.voltageSecondary,
                               data.ratio, data.phaseShift, data.resistance(),
                               data.inductance());
    transformer->setBaseVoltage(data.voltagePrimary);
    transformer->connect({nodes[data.fromBus - 1], nodes[data.toBus - 1]});
    components.push_back(transformer);
  }

  // Static Newton-Raphson power flow. PFSimulation excludes the MNA
  // fallback line conductance and default transformer magnetizing branch.
  Simulation sim(simName, Logger::Level::info);
  SystemTopology systemPF(
      Data::frequency, SystemNodeList(nodes.begin(), nodes.end()), components);
  sim.setSystem(systemPF);
  sim.setTimeStep(0.001);
  sim.setFinalTime(0.001);
  sim.setDomain(Domain::SP);
  sim.setSolverType(Solver::Type::NRP);
  sim.setSolverAndComponentBehaviour(Solver::Behaviour::Simulation);
  sim.setPFSolverEnforceReactiveLimits(true);
  sim.doInitFromNodesAndTerminals(false);
  sim.addLogger(logger);
  sim.run();
  return systemPF;
}

} // namespace IEEE9EPowerSim
