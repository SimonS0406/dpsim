// SPDX-License-Identifier: MPL-2.0
// Four independent machines at fixed balanced terminal voltages.
// Smooth torque/field inputs exercise the equations for the Python reference test.

#include "../Examples.h"

using namespace CPS;
using namespace DPsim;
namespace Data = CPS::CIM::Examples::Grids::IEEE9EPowerSim;

int main(int argc, char *argv[]) {
  CommandLineArgs args(argc, argv, "EMT_Ph3_SynchronGenerator4OrderEPowerSim",
                       50e-6, 0.5, Data::frequency);
  Logger::setLogDir("logs/" + args.name);
  SystemNodeList nodes;
  SystemComponentList components;
  auto logger = DataLogger::make(args.name);

  auto addMachine = [&](const String &suffix, const Data::MachineData &machine,
                        Complex powerPU, Real voltagePU, Real angle,
                        Real shunt = 0.0) {
    const Complex voltage = std::polar(Data::nominalVoltage * voltagePU, angle);
    auto node = SimNode<Real>::make("BUS" + suffix, PhaseType::ABC);
    node->setInitialVoltage(voltage);
    auto source = EMT::Ph3::VoltageSource::make("VS" + suffix);
    source->setParameters(Math::singlePhaseVariableToThreePhase(voltage),
                          Data::frequency);
    source->connect({SimNode<Real>::GND, node});
    auto generator =
        EMT::Ph3::SynchronGenerator4OrderEPowerSim::make("SG" + suffix);
    generator->setParameters(
        Data::basePower, Data::nominalVoltage, Data::frequency,
        machine.resistancePU, machine.xd, machine.xq, machine.xdTransient,
        machine.xqTransient, machine.td0Transient, machine.tq0Transient,
        machine.inertia, machine.damping, shunt);
    generator->setInitialValues(powerPU * Data::basePower, voltage);
    generator->connect({node});
    nodes.push_back(node);
    components.push_back(source);
    components.push_back(generator);
    for (const String attribute :
         {"delta", "omega", "ed_prime", "eq_prime", "tau_m", "vf", "p", "q",
          "NIterations", "v_intf", "i_intf"})
      logger->logAttribute(attribute + suffix, generator->attribute(attribute));
    return generator;
  };

  // Case 4 amplifies stator losses, damping and shunt current.
  auto highLossMachine = Data::machines[2];
  highLossMachine.resistancePU = 0.02;
  highLossMachine.damping = 0.02;
  const std::array generators{
      addMachine("1", Data::machines[0], {0.7, 0.25}, 1.04, 0.0),
      addMachine("2", Data::machines[1], {1.63, 0.065}, 1.025, 0.16),
      addMachine("3", Data::machines[2], {0.85, -0.11}, 1.025, 0.08),
      addMachine("4", highLossMachine, {0.5, -0.2}, 1.025, -0.12, 0.1),
  };

  Simulation sim(args.name, Logger::Level::info);
  sim.setSystem(SystemTopology(Data::frequency, nodes, components));
  sim.setDomain(Domain::EMT);
  sim.setSolverType(Solver::Type::MNA);
  sim.setTimeStep(args.timeStep);
  sim.setFinalTime(args.duration);
  sim.addLogger(logger);
  sim.start();
  std::array<Real, 4> torque, field;
  for (size_t k = 0; k < generators.size(); ++k) {
    torque[k] = **generators[k]->mMechanicalTorque;
    field[k] = **generators[k]->mFieldVoltage;
  }
  Real time = args.timeStep;
  while (time < args.duration + DOUBLE_EPSILON) {
    for (size_t k = 0; k < generators.size(); ++k) {
      **generators[k]->mMechanicalTorque =
          torque[k] + 0.02 * std::sin(2 * PI * time);
      **generators[k]->mFieldVoltage =
          field[k] + 0.015 * (1 - std::cos(4 * PI * time));
    }
    time = sim.step();
  }
  sim.stop();
}
