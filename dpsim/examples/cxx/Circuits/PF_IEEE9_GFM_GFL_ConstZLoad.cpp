// SPDX-License-Identifier: MPL-2.0

// IEEE9 power flow: one GFM slack, two GFL PQ injections and three constant-impedance loads.
// Models: NetworkInjection/Load PF equivalents and Shunt loads; Bisseling et al. (2024), doi:10.1049/icp.2024.3847; provisional line data.

#include "../Examples.h"
#include <dpsim/PFSolverPowerPolar.h>
#include <iostream>

using namespace CPS;
using namespace DPsim;
namespace Data = CPS::CIM::Examples::Grids::IEEE9Bisseling;

// Seed the HV bus angles with the transformer shift to select the high-voltage
// solution. The Newton-Raphson solve then updates these initial guesses.
class BisselingPowerFlow : public PFSolverPowerPolar {
public:
  using PFSolverPowerPolar::PFSolverPowerPolar;

  bool solve() {
    doInitFromNodesAndTerminals(false);
    // PFSimulation omits the default magnetizing branch (no paper data).
    setSolverAndComponentBehaviour(Solver::Behaviour::Simulation);
    initialize();
    generateInitialSolution(0);
    // All three transformers have the same shift; buses 4..9 are the HV grid.
    for (UInt bus = 4; bus <= 9; ++bus) {
      const UInt idx = mSystem.mNodes[bus - 1]->matrixNodeIndex();
      sol_D(idx) = -Data::transformers[0].phaseShift;
      sol_V_complex(idx) = std::polar(sol_V(idx), sol_D(idx));
    }
    if (!solvePowerflow())
      return false;
    setSolution();
    std::cout << "PF converged in " << mIterations << " iterations.\n";
    return true;
  }
};

int main() {
  const String simName = "PF_IEEE9_GFM_GFL_ConstZLoad";
  const String logDir = "logs/" + simName;
  Logger::setLogDir(logDir);

  // Nine buses, with the numbering used in Fig. 2 and Table 1.
  std::array<SimNode<Complex>::Ptr, 9> nodes;
  for (size_t i = 0; i < nodes.size(); ++i) {
    nodes[i] = SimNode<Complex>::make("BUS" + std::to_string(i + 1),
                                      PhaseType::Single);
  }

  // The GFL units inject fixed active and reactive power.
  auto gfl1 = SP::Ph1::Load::make("GFL1_PQ");
  const auto &bus1 = Data::buses[0];
  gfl1->setParameters(-bus1.activePower, -bus1.reactivePower,
                      bus1.nominalVoltage);
  gfl1->modifyPowerFlowBusType(PowerflowBusType::PQ);
  gfl1->connect({nodes[0]});

  auto gfl2 = SP::Ph1::Load::make("GFL2_PQ");
  const auto &bus2 = Data::buses[1];
  gfl2->setParameters(-bus2.activePower, -bus2.reactivePower,
                      bus2.nominalVoltage);
  gfl2->modifyPowerFlowBusType(PowerflowBusType::PQ);
  gfl2->connect({nodes[1]});

  // The grid-forming unit at bus 3 sets the slack voltage.
  const auto &slackData = Data::buses[Data::slackBus - 1];
  auto slack = SP::Ph1::NetworkInjection::make("GFM3_Slack");
  slack->setParameters(slackData.voltagePU * slackData.nominalVoltage);
  slack->setBaseVoltage(slackData.nominalVoltage);
  slack->modifyPowerFlowBusType(PowerflowBusType::VD);
  slack->connect({nodes[Data::slackBus - 1]});
  SystemComponentList components{gfl1, gfl2, slack};

  // Three transformers: paper ratings, copper losses and phase shift.
  for (const auto &data : Data::transformers) {
    auto transformer = SP::Ph1::Transformer::make(data.name, data.name,
                                                  Logger::Level::off, true);
    transformer->setParameters(data.voltageLV, data.voltageHV, data.ratedPower,
                               data.ratio(), data.phaseShift,
                               data.resistanceHV(), data.inductanceHV());
    transformer->setBaseVoltage(data.voltageHV);
    transformer->connect({nodes[data.busLV - 1], nodes[data.busHV - 1]});
    components.push_back(transformer);
  }

  // Six positive-sequence pi lines. C is the total line capacitance;
  // PiLine places half at each end. Per-km data are still provisional.
  // PiLine warns about an MNA fallback for G=0; PFSimulation excludes it.
  const auto &perKm = Data::provisionalLine;
  for (const auto &data : Data::lines) {
    auto line = SP::Ph1::PiLine::make(data.name);
    line->setParameters(data.lengthKm * perKm.lineResistancePerKm,
                        data.lengthKm * perKm.lineReactancePerKm / Data::omega,
                        data.lengthKm * perKm.lineSusceptancePerKm /
                            Data::omega,
                        data.lengthKm * perKm.lineConductancePerKm);
    line->setBaseVoltage(Data::buses[data.fromBus - 1].nominalVoltage);
    line->connect({nodes[data.fromBus - 1], nodes[data.toBus - 1]});
    components.push_back(line);
  }

  // Constant-impedance loads, as in the paper, represented by PF shunts.
  for (Int bus : {5, 6, 8}) {
    const auto &data = Data::buses[bus - 1];
    const Complex admittance = Data::loadAdmittance(data);
    auto load = SP::Ph1::Shunt::make("Load" + std::to_string(bus) + "_Z");
    load->setParameters(admittance.real(), admittance.imag());
    load->setBaseVoltage(data.nominalVoltage);
    load->connect({nodes[bus - 1]});
    components.push_back(load);
  }

  // One Newton-Raphson PF solve, with a suitable initial angle guess.
  BisselingPowerFlow pf(
      simName,
      SystemTopology(Data::frequency,
                     SystemNodeList(nodes.begin(), nodes.end()), components),
      0.001, Logger::Level::info);
  if (!pf.solve()) {
    std::cerr << "PF did not converge.\n";
    return 1;
  }

  // Log the solved operating point with the standard DPsim CSV logger.
  // v1..v9: complex line-to-line RMS voltages [V].
  // s1..s9: three-phase net injections P + jQ [W + jvar].
  auto logger = DataLogger::make(simName);
  for (size_t i = 0; i < nodes.size(); ++i) {
    const String bus = std::to_string(i + 1);
    logger->logAttribute("v" + bus, nodes[i]->attribute("v"));
    logger->logAttribute("s" + bus, nodes[i]->attribute("s"));
  }
  logger->start();
  logger->log(0.0, 0);
  logger->stop();
  return 0;
}
