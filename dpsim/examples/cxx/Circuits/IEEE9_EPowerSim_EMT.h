// SPDX-License-Identifier: MPL-2.0

#pragma once

#include "IEEE9_EPowerSim_PowerFlow.h"
#include <dpsim-models/EMT/EMT_Ph3_GFL.h>
#include <dpsim-models/EMT/EMT_Ph3_SeriesSwitch.h>

namespace IEEE9EPowerSim {

using namespace CPS;
using namespace DPsim;
namespace Data = CPS::CIM::Examples::Grids::IEEE9EPowerSim;

using EMTBuses = std::array<SimNode<Real>::Ptr, 9>;

inline EMTBuses makeBuses(DataLogger &logger) {
  EMTBuses buses;
  for (size_t i = 0; i < buses.size(); ++i) {
    const String number = std::to_string(i + 1);
    buses[i] = SimNode<Real>::make("BUS" + number, PhaseType::ABC);
    logger.logAttribute("v" + number, buses[i]->attribute("v"));
  }
  return buses;
}

inline Complex busPower(const SimNode<Complex>::Ptr &node) {
  return (**node->mApparentPower)(0, 0);
}

inline std::shared_ptr<EMT::Ph3::SynchronGeneratorVBR>
makeVBRGenerator(const Data::GeneratorData &data, SystemTopology &powerFlow,
                 DataLogger &logger) {
  const auto &machine = Data::machines[data.bus - 1];
  auto generator = EMT::Ph3::SynchronGeneratorVBR::make(data.name);
  generator->setBaseAndOperationalPerUnitParameters(
      Data::basePower, Data::nominalVoltage, Data::frequency, Data::poleNumber,
      Data::nominalFieldCurrent, machine.resistancePU, machine.xd, machine.xq,
      machine.xdTransient, machine.xqTransient, machine.xdSubtransient,
      machine.xqSubtransient, machine.leakage, machine.td0Transient,
      machine.tq0Transient, machine.td0Subtransient, machine.tq0Subtransient,
      machine.inertia);
  const auto pfBus = powerFlow.node<SimNode<Complex>>(data.bus - 1);
  const Complex voltage = pfBus->singleVoltage();
  const Complex power = busPower(pfBus);
  // Mechanical input includes stator copper losses at the PF operating point.
  const Real copperLoss =
      machine.resistancePU * Data::baseImpedance * std::norm(power / voltage);
  generator->setInitialValues(power.real(), power.imag(),
                              RMS3PH_TO_PEAK1PH * std::abs(voltage),
                              std::arg(voltage), power.real() + copperLoss);
  const String bus = std::to_string(data.bus);
  logger.logAttribute("i_gen" + bus, generator->attribute("i_intf"));
  logger.logAttribute("w_gen" + bus, generator->attribute("w_r"));
  return generator;
}

inline std::shared_ptr<EMT::Ph3::SynchronGenerator4OrderVBR>
makeFourthOrderVBRGenerator(const Data::GeneratorData &data,
                            SystemTopology &powerFlow, DataLogger &logger) {
  const auto &machine = Data::machines[data.bus - 1];
  auto generator = EMT::Ph3::SynchronGenerator4OrderVBR::make(data.name);
  // Approximate the unspecified zero-sequence reactance with the leakage reactance.
  generator->setOperationalParametersPerUnit(
      Data::basePower, Data::nominalVoltage, Data::frequency, machine.inertia,
      machine.xd, machine.xq, machine.leakage, machine.xdTransient,
      machine.xqTransient, machine.td0Transient, machine.tq0Transient);
  const auto pfBus = powerFlow.node<SimNode<Complex>>(data.bus - 1);
  const Complex voltage = pfBus->singleVoltage();
  const Complex power = busPower(pfBus);
  // This model has no stator resistance; voltage is a line-to-line RMS phasor.
  generator->setInitialValues(power, power.real(), voltage);
  const String bus = std::to_string(data.bus);
  logger.logAttribute("i_gen" + bus, generator->attribute("i_intf"));
  logger.logAttribute("w_gen" + bus, generator->attribute("w_r"));
  return generator;
}

inline std::shared_ptr<EMT::Ph3::SynchronGenerator4OrderEPowerSim>
makePaperGenerator(const Data::GeneratorData &data, SystemTopology &powerFlow,
                   DataLogger &logger) {
  const auto pfBus = powerFlow.node<SimNode<Complex>>(data.bus - 1);
  const Complex voltage = pfBus->singleVoltage();
  const Complex power = busPower(pfBus);
  const String bus = std::to_string(data.bus);
  const auto &machine = Data::machines[data.bus - 1];
  auto generator = EMT::Ph3::SynchronGenerator4OrderEPowerSim::make(data.name);
  generator->setParameters(Data::basePower, Data::nominalVoltage,
                           Data::frequency, machine.resistancePU, machine.xd,
                           machine.xq, machine.xdTransient, machine.xqTransient,
                           machine.td0Transient, machine.tq0Transient,
                           machine.inertia, machine.damping);
  generator->setInitialValues(power, voltage);
  logger.logAttribute("i_gen" + bus, generator->attribute("i_intf"));
  for (const String attribute : {"delta", "omega", "ed_prime", "eq_prime",
                                 "tau_m", "vf", "p", "q", "NIterations"})
    logger.logAttribute(attribute + "_gen" + bus,
                        generator->attribute(attribute));
  return generator;
}

inline std::shared_ptr<EMT::Ph3::VSIVoltageControlVCO>
makeGFM(const Data::GeneratorData &data, SystemTopology &powerFlow,
        DataLogger &logger) {
  const auto pfBus = powerFlow.node<SimNode<Complex>>(data.bus - 1);
  const Complex voltage = pfBus->singleVoltage();
  const Complex power = busPower(pfBus);
  const String bus = std::to_string(data.bus);
  namespace C = Data::Converter;
  auto generator = EMT::Ph3::VSIVoltageControlVCO::make(
      data.name, data.name, Logger::Level::off, false);
  // Power-invariant dq quantities: voltage magnitude equals LL RMS.
  const Complex current = std::conj(power / voltage);
  const Complex vc = voltage + C::rc * current;
  const Complex ifilter = current + Complex(0, Data::omega * C::cf) * vc;
  const Complex vs = vc + Complex(C::rf, Data::omega * C::lf) * ifilter;
  const Complex rotation = std::polar(1.0, -std::arg(vc));
  const Complex phi = ifilter * rotation / C::kiVoltage;
  const Complex gamma = (vs - vc) * rotation / C::kiCurrent;
  generator->setParameters(Data::omega, std::abs(vc), 0);
  generator->setControllerParameters(C::kpVoltage, C::kiVoltage, C::kpCurrent,
                                     C::kiCurrent, Data::omega);
  generator->setFilterParameters(C::lf, C::cf, C::rf, C::rc);
  generator->setInitialStateValues(phi.real(), phi.imag(), gamma.real(),
                                   gamma.imag());
  generator->withControl(true);
  // Seed the public source command for the first EMT step.
  Matrix initialCommand(3, 1);
  initialCommand << vs.real(), (vs * SHIFT_TO_PHASE_B).real(),
      (vs * SHIFT_TO_PHASE_C).real();
  generator->attributeTyped<Matrix>("Vsref")->set(RMS3PH_TO_PEAK1PH *
                                                  initialCommand);
  logger.logAttribute("i_gen" + bus, generator->attribute("i_intf"));
  logger.logAttribute("omega_gen" + bus, generator->attribute("Omega_nom"));
  return generator;
}

inline std::shared_ptr<EMT::Ph3::PQLoad> makePQLoad(const Data::LoadData &data,
                                                    DataLogger &logger) {
  auto load = EMT::Ph3::PQLoad::make(data.name);
  load->setParameters(data.activePower, data.reactivePower,
                      Data::nominalVoltage);
  load->setTolerance(1e-9);
  load->setMaxIterations(30);
  const String bus = std::to_string(data.bus);
  logger.logAttribute("p_load" + bus, load->attribute("p_inst"));
  logger.logAttribute("q_load" + bus, load->attribute("q_inst"));
  logger.logAttribute("iter_load" + bus, load->attribute("NIterations"));
  return load;
}

inline std::shared_ptr<EMT::Ph3::RXLoad> makeRXLoad(const Data::LoadData &data,
                                                    SystemTopology &powerFlow,
                                                    DataLogger &logger) {
  auto load = EMT::Ph3::RXLoad::make(data.name);
  // Parallel R/L load: per-phase powers at the actual PF bus voltage.
  load->setParameters(
      Matrix::Identity(3, 3) * data.activePower / 3.,
      Matrix::Identity(3, 3) * data.reactivePower / 3.,
      std::abs(
          powerFlow.node<SimNode<Complex>>(data.bus - 1)->singleVoltage()));
  const String bus = std::to_string(data.bus);
  logger.logAttribute("i_load" + bus, load->attribute("i_intf"));
  return load;
}

inline std::shared_ptr<EMT::Ph3::GFL> makeGFLLoad(const Data::LoadData &data,
                                                  DataLogger &logger) {
  const String bus = std::to_string(data.bus);
  namespace C = Data::Converter;
  auto load = EMT::Ph3::GFL::make(data.name);
  // GFL setpoints are total three-phase injections: negative = load.
  load->setParameters(Data::omega, Data::nominalVoltage, -data.activePower,
                      -data.reactivePower);
  load->setControllerParameters(C::kpPLL, C::kiPLL, C::kpPower, C::kiPower,
                                C::kpCurrent, C::kiCurrent, Data::omega);
  load->setFilterParameters(C::lf, C::cf, C::rf);
  logger.logAttribute("i_load" + bus, load->attribute("i_intf"));
  logger.logAttribute("omega_load" + bus, load->attribute("omega_pll"));
  return load;
}

inline void addLinesAndTransformers(const EMTBuses &buses,
                                    SystemComponentList &components) {
  const Matrix identity = Matrix::Identity(3, 3);
  for (const auto &data : Data::lines) {
    auto line = EMT::Ph3::PiLine::make(data.name);
    line->setParameters(
        identity * data.resistance(), identity * data.inductance(),
        identity * data.capacitance(), identity * Data::emtLineConductance);
    line->connect({buses[data.fromBus - 1], buses[data.toBus - 1]});
    components.push_back(line);
  }

  for (const auto &data : Data::transformers) {
    auto transformer = EMT::Ph3::Transformer::make(data.name);
    // ratedPower = 0 omits the unspecified magnetizing branch.
    transformer->setParameters(data.voltagePrimary, data.voltageSecondary, 0,
                               data.ratio, data.phaseShift,
                               identity * data.resistance(),
                               identity * data.inductance());
    transformer->connect({buses[data.fromBus - 1], buses[data.toBus - 1]});
    components.push_back(transformer);
  }
}

inline std::shared_ptr<EMT::Ph3::SeriesSwitch>
makeLoadSwitch(Complex pfVoltage, DataLogger &logger) {
  // Same resistive pulse in all disturbed cases, rated 9 MW at the PF voltage.
  auto pulse = EMT::Ph3::SeriesSwitch::make("LoadPulse5");
  pulse->setParameters(1e15, std::norm(pfVoltage) / Data::loadStepPower);
  pulse->open();
  pulse->attributeTyped<Matrix>("i_intf")->set(Matrix::Zero(3, 1));
  logger.logAttribute("i_pulse", pulse->attribute("i_intf"));
  return pulse;
}

} // namespace IEEE9EPowerSim
