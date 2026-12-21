// SPDX-License-Identifier: MPL-2.0

// IEEE9 power flow: one slack/two PV synchronous-generator equivalents and three PQ loads.
// Models: SP::Ph1::SynchronGenerator and Load; Yusuff and Mosetlhe (2025), ePowerSim.jl; doi:10.3390/en18236289.

#include "IEEE9_EPowerSim_PowerFlow.h"

int main() {
  IEEE9EPowerSim::runPowerFlow("PF_IEEE9_SynGen_PQLoad");
  return 0;
}
