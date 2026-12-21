// SPDX-License-Identifier: MPL-2.0

#pragma once

#include "../Examples.h"

namespace Kenyon {

// Keep the nominal-pi line conductance consistent in power flow and EMT.
// A zero EMT conductance would select the larger PiLine default shunt.
constexpr CPS::Real lineConductance = 1e-12;

inline void addLinesAndTransformers(
    const std::array<CPS::SimNode<CPS::Real>::Ptr, 9> &buses,
    DPsim::SystemComponentList &components) {
  using namespace CPS;
  namespace Data = CPS::CIM::Examples::Grids::IEEE9Kenyon2021;

  const Matrix identity = Matrix::Identity(3, 3);
  for (const auto &data : Data::lines) {
    auto line = EMT::Ph3::PiLine::make(data.name);
    line->setParameters(
        identity * data.resistance(), identity * data.inductance(),
        identity * data.capacitance(), identity * lineConductance);
    line->connect({buses[data.fromBus - 1], buses[data.toBus - 1]});
    components.push_back(line);
  }
  for (const auto &data : Data::transformers) {
    auto transformer = EMT::Ph3::Transformer::make(data.name);
    transformer->setParameters(data.voltageLV, data.voltageHV, 0, data.ratio(),
                               data.phaseShift, identity * data.resistanceHV(),
                               identity * data.inductanceHV());
    transformer->connect({buses[data.busLV - 1], buses[data.busHV - 1]});
    components.push_back(transformer);
  }
}

} // namespace Kenyon
