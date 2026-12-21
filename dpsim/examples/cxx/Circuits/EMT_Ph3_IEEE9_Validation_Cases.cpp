// SPDX-FileCopyrightText: 2026 Institute for Automation of Complex Power Systems, EONERC, RWTH Aachen University
// SPDX-License-Identifier: MPL-2.0

// Run the selection in main() or use --list and --case NAME [DPSim options].
#include "IEEE9_EPowerSim_EMT.h"
#include "IEEE9_Kenyon_EMT.h"
#include <cctype>
#include <dpsim-models/EMT/EMT_Ph3_PQLoad.h>
#include <dpsim-models/EMT/EMT_Ph3_RXLoad.h>
#include <dpsim/PFSolverPowerPolar.h>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string_view>
#ifdef DPSIM_IEEE9_HAS_FORK
#include <cerrno>
#include <cstdlib>
#include <dpsim-models/EMT/EMT_Ph3_InverterKenyon2021.h>
#include <sys/wait.h>
#include <unistd.h>
#endif

namespace IEEE9Validation {
using namespace CPS;
using namespace DPsim;

struct Case {
  const char *name;
  double timeStep;
  double duration;
  int scenario;
  std::function<int(CommandLineArgs &)> simulate;

  int run(int argc = 0, char **argv = nullptr) const;
};

int Case::run(int argc, char **argv) const {
  try {
    CommandLineArgs args =
        argc
            ? CommandLineArgs(argc, argv, name, timeStep, duration, 60.,
                              scenario, Logger::Level::info, Logger::Level::off,
                              false, false, false, Domain::EMT)
            : CommandLineArgs(name, timeStep, duration, 60., scenario,
                              Logger::Level::info, Logger::Level::off, false,
                              false, false, Domain::EMT);
    // Record AVR/governor waveforms unless explicitly disabled.
    args.options.emplace("log", "true");
    return simulate(args);
  } catch (const std::exception &error) {
    std::cerr << name << ": " << error.what() << '\n';
    return 1;
  }
}

namespace {
namespace EPowerSim {
using namespace IEEE9EPowerSim;

enum class Source { VBR9, VBR4, Norton4, GFM };
enum class Load { RX, PQ, GFL };
enum class Pulse { Absent, Open, Switched };

SimPowerComp<Real>::Ptr makeSource(Source model,
                                   const Data::GeneratorData &data,
                                   SystemTopology &pf, DataLogger &logger) {
  switch (model) {
  case Source::VBR9:
    return makeVBRGenerator(data, pf, logger);
  case Source::VBR4:
    return makeFourthOrderVBRGenerator(data, pf, logger);
  case Source::Norton4:
    return makePaperGenerator(data, pf, logger);
  case Source::GFM:
    return makeGFM(data, pf, logger);
  }
  throw std::invalid_argument("Unknown ePowerSim source model");
}

SimPowerComp<Real>::Ptr makeLoad(Load model, const Data::LoadData &data,
                                 SystemTopology &pf, DataLogger &logger) {
  switch (model) {
  case Load::RX:
    return makeRXLoad(data, pf, logger);
  case Load::PQ:
    return makePQLoad(data, logger);
  case Load::GFL:
    return makeGFLLoad(data, logger);
  }
  throw std::invalid_argument("Unknown ePowerSim load model");
}

// ePowerSim.jl machines and network data, Yusuff and Mosetlhe (2025),
// doi:10.3390/en18236289. The switched resistor draws 9 MW at its PF voltage.
int simulate(CommandLineArgs &args, Source source, Load load, Pulse pulse) {
  std::filesystem::create_directories("logs/" + args.name + "_PF");
  auto pf = runPowerFlow(args.name + "_PF");
  Logger::setLogDir("logs/" + args.name);
  const UInt stride = pulse == Pulse::Absent
                          ? 1
                          : std::max(1L, std::lround(1e-3 / args.timeStep));
  auto logger = DataLogger::make(args.name, true, stride);
  const auto buses = makeBuses(*logger);
  SystemComponentList components;
  for (const auto &data : Data::generators) {
    auto gen = makeSource(source, data, pf, *logger);
    gen->connect({buses[data.bus - 1]});
    components.push_back(gen);
  }
  for (const auto &data : Data::loads) {
    auto consumer = makeLoad(load, data, pf, *logger);
    consumer->connect({buses[data.bus - 1]});
    components.push_back(consumer);
  }
  addLinesAndTransformers(buses, components);
  std::shared_ptr<EMT::Ph3::SeriesSwitch> loadSwitch;
  if (pulse != Pulse::Absent) {
    loadSwitch = makeLoadSwitch(
        pf.node<SimNode<Complex>>("BUS5")->singleVoltage(), *logger);
    loadSwitch->connect({EMT::SimNode::GND, buses[4]});
    components.push_back(loadSwitch);
  }

  SystemTopology grid(Data::frequency,
                      SystemNodeList(buses.begin(), buses.end()), components);
  grid.initWithPowerflow(pf, Domain::EMT);
  if (source == Source::GFM) {
    // The VCO inverter initializer uses positive generated terminal power.
    for (const auto &data : Data::generators)
      grid.component<EMT::Ph3::VSIVoltageControlVCO>(data.name)
          ->terminal(0)
          ->setPower(busPower(pf.node<SimNode<Complex>>(data.bus - 1)));
  }

  Simulation sim(args.name, Logger::Level::info);
  sim.setSystem(grid);
  sim.setDomain(Domain::EMT);
  sim.setSolverType(Solver::Type::MNA);
  sim.setTimeStep(args.timeStep);
  sim.setFinalTime(args.duration);
  sim.addLogger(logger);
  if (pulse == Pulse::Switched) {
    sim.addEvent(SwitchEvent::make(Data::loadStepStart, loadSwitch, true));
    sim.addEvent(SwitchEvent::make(Data::loadStepEnd, loadSwitch, false));
  }
  sim.run();
  return 0;
}

Case makeCase(const char *name, double duration, Source source, Load load,
              Pulse pulse) {
  return {name, 50e-6, duration, -1, [=](CommandLineArgs &args) {
            return simulate(args, source, load, pulse);
          }};
}
} // namespace EPowerSim

namespace RTDS {
namespace Data = CPS::CIM::Examples::Grids::IEEE9;
using GfmParams = CPS::CIM::Examples::Components::GFM::Ieee9SsnGridForming;
using GflParams = CPS::CIM::Examples::Components::GFL::Ieee9AvVsi;

auto makeGovernedGenerator(const Data::Gen &gen, const Data::Exciter &exc,
                           const Data::Governor &gov, Real frequency,
                           const String &controlName) {
  auto machine =
      EMT::Ph3::SynchronGenerator4OrderVBR::make(gen.Name, Logger::Level::off);
  machine->setOperationalParametersPerUnit(
      gen.RatedPower, gen.RatedVoltage, frequency, gen.H, gen.Xd, gen.Xq,
      gen.Xa, gen.XdPrime, gen.XqPrime, gen.TdoPrime, gen.TqoPrime);
  auto params = std::make_shared<Signal::ExciterDC1SimpParameters>();
  params->Ta = exc.TA;
  params->Ka = exc.KA;
  params->Tef = exc.TE;
  params->Kef = exc.KE;
  params->Tf = exc.TF;
  params->Kf = exc.KF;
  params->Tr = 0.01;
  params->MaxVa = exc.VRmax;
  params->MinVa = exc.VRmin;
  params->Bef = std::log(exc.S_EX2 / exc.S_EX1) / (exc.EX2 - exc.EX1);
  params->Aef = exc.S_EX1 / std::exp(params->Bef * exc.EX1);
  auto exciter = Signal::ExciterDC1Simp::make(controlName + "_Exciter",
                                              Logger::Level::off);
  exciter->setParameters(params);
  machine->addExciter(exciter);
  auto governor = Signal::TurbineGovernorType1::make(
      controlName + "_TurbineGovernor", Logger::Level::off);
  // T4 and T5 are both one in the DPSim adaptation of this governor.
  governor->setParameters(gov.T2, 1., 1., gov.T3, gov.T1, gov.R, gov.Vmin,
                          gov.Vmax, 1.);
  machine->addGovernor(governor);
  return machine;
}

SystemTopology buildTopology(CommandLineArgs &args,
                             const std::shared_ptr<DataLoggerInterface> &logger,
                             bool mixedSources) {

  String simName = args.name;

  Data::ScenarioConfig ieee9(args.sysFreq);

  // POWER FLOW FOR INITIALIZATION
  CPS::Logger::get(args.name)->info("Creating power flow initialization.");

  String simNamePF = simName + "_PF";
  CPS::Logger::setLogDir("logs/" + simNamePF);

  // Nodes
  auto n1PF = SimNode<Complex>::make("BUS1", PhaseType::Single);
  auto n2PF = SimNode<Complex>::make("BUS2", PhaseType::Single);
  auto n3PF = SimNode<Complex>::make("BUS3", PhaseType::Single);
  auto n4PF = SimNode<Complex>::make("BUS4", PhaseType::Single);
  auto n5PF = SimNode<Complex>::make("BUS5", PhaseType::Single);
  auto n6PF = SimNode<Complex>::make("BUS6", PhaseType::Single);
  auto n7PF = SimNode<Complex>::make("BUS7", PhaseType::Single);
  auto n8PF = SimNode<Complex>::make("BUS8", PhaseType::Single);
  auto n9PF = SimNode<Complex>::make("BUS9", PhaseType::Single);

  auto gen1PF = SP::Ph1::SynchronGenerator::make(ieee9.gen1.Name,
                                                 CPS::Logger::Level::off);
  gen1PF->setParameters(ieee9.gen1.RatedPower, ieee9.gen1.RatedVoltage,
                        ieee9.gen1.InitialPower, ieee9.gen1.InitialVoltage,
                        ieee9.gen1.BusType);
  gen1PF->setBaseVoltage(ieee9.gen1.RatedVoltage);

  auto gen2PF = SP::Ph1::SynchronGenerator::make(ieee9.gen2.Name,
                                                 CPS::Logger::Level::off);
  gen2PF->setParameters(ieee9.gen2.RatedPower, ieee9.gen2.RatedVoltage,
                        ieee9.gen2.InitialPower, ieee9.gen2.InitialVoltage,
                        ieee9.gen2.BusType);
  gen2PF->setBaseVoltage(ieee9.gen2.RatedVoltage);

  const GflParams gfl;
  SimPowerComp<Complex>::Ptr gen3PF;
  if (mixedSources) {
    // gen3's PF image: a negative PQ load injecting the PCC-side power (the
    // rc-corrected filter reference).
    const auto [gfl3PPcc, gfl3QPcc] = Math::pccPowerFromFilterPowerReference(
        ieee9.gen3.InitialPower, ieee9.gen3.InitialPowerReactive, gfl.Rc,
        ieee9.gen3.RatedVoltage);
    auto gfl3PF = SP::Ph1::Load::make(ieee9.gen3.Name, CPS::Logger::Level::off);
    gfl3PF->setParameters(-gfl3PPcc, -gfl3QPcc, ieee9.gen3.RatedVoltage);
    gfl3PF->modifyPowerFlowBusType(PowerflowBusType::PQ);

    gen3PF = gfl3PF;
  } else {
    auto generator = SP::Ph1::SynchronGenerator::make(ieee9.gen3.Name,
                                                      CPS::Logger::Level::off);
    generator->setParameters(ieee9.gen3.RatedPower, ieee9.gen3.RatedVoltage,
                             ieee9.gen3.InitialPower, ieee9.gen3.InitialVoltage,
                             ieee9.gen3.BusType);
    generator->setBaseVoltage(ieee9.gen3.RatedVoltage);

    gen3PF = generator;
  }

  // Loads
  auto load5PF = SP::Ph1::Load::make(ieee9.load5.Name, CPS::Logger::Level::off);
  load5PF->setParameters(ieee9.load5.RealPower, ieee9.load5.ReactivePower,
                         ieee9.load5.BaseVoltage);
  load5PF->modifyPowerFlowBusType(PowerflowBusType::PQ);

  auto load6PF = SP::Ph1::Load::make(ieee9.load6.Name, CPS::Logger::Level::off);
  load6PF->setParameters(ieee9.load6.RealPower, ieee9.load6.ReactivePower,
                         ieee9.load6.BaseVoltage);
  load6PF->modifyPowerFlowBusType(PowerflowBusType::PQ);

  auto load8PF = SP::Ph1::Load::make(ieee9.load8.Name, CPS::Logger::Level::off);
  load8PF->setParameters(ieee9.load8.RealPower, ieee9.load8.ReactivePower,
                         ieee9.load8.BaseVoltage);
  load8PF->modifyPowerFlowBusType(PowerflowBusType::PQ);

  // Transmission Lines

  auto line54PF =
      SP::Ph1::PiLine::make(ieee9.line54.Name, CPS::Logger::Level::off);
  line54PF->setParameters(ieee9.line54.Resistance, ieee9.line54.Inductance,
                          ieee9.line54.Capacitance, ieee9.line54.Conductance);
  line54PF->setBaseVoltage(ieee9.line54.BaseVoltage);

  auto line64PF =
      SP::Ph1::PiLine::make(ieee9.line64.Name, CPS::Logger::Level::off);
  line64PF->setParameters(ieee9.line64.Resistance, ieee9.line64.Inductance,
                          ieee9.line64.Capacitance, ieee9.line64.Conductance);
  line64PF->setBaseVoltage(ieee9.line64.BaseVoltage);

  auto line75PF =
      SP::Ph1::PiLine::make(ieee9.line75.Name, CPS::Logger::Level::off);
  line75PF->setParameters(ieee9.line75.Resistance, ieee9.line75.Inductance,
                          ieee9.line75.Capacitance, ieee9.line75.Conductance);
  line75PF->setBaseVoltage(ieee9.line75.BaseVoltage);

  auto line96PF =
      SP::Ph1::PiLine::make(ieee9.line96.Name, CPS::Logger::Level::off);
  line96PF->setParameters(ieee9.line96.Resistance, ieee9.line96.Inductance,
                          ieee9.line96.Capacitance, ieee9.line96.Conductance);
  line96PF->setBaseVoltage(ieee9.line96.BaseVoltage);

  auto line78PF =
      SP::Ph1::PiLine::make(ieee9.line78.Name, CPS::Logger::Level::off);
  line78PF->setParameters(ieee9.line78.Resistance, ieee9.line78.Inductance,
                          ieee9.line78.Capacitance, ieee9.line78.Conductance);
  line78PF->setBaseVoltage(ieee9.line78.BaseVoltage);

  auto line89PF =
      SP::Ph1::PiLine::make(ieee9.line89.Name, CPS::Logger::Level::off);
  line89PF->setParameters(ieee9.line89.Resistance, ieee9.line89.Inductance,
                          ieee9.line89.Capacitance, ieee9.line89.Conductance);
  line89PF->setBaseVoltage(ieee9.line89.BaseVoltage);

  // Transformers

  auto transf14PF =
      SP::Ph1::Transformer::make(ieee9.transf14.Name, CPS::Logger::Level::off);
  transf14PF->setParameters(
      ieee9.transf14.VoltageLVSide, ieee9.transf14.VoltageHVSide,
      ieee9.transf14.Ratio, 0.0, // No phase shift (ratioPhase = 0.0)
      ieee9.transf14.Resistance, ieee9.transf14.Inductance);
  transf14PF->setBaseVoltage(ieee9.transf14.VoltageHVSide);

  auto transf27PF =
      SP::Ph1::Transformer::make(ieee9.transf27.Name, CPS::Logger::Level::off);
  transf27PF->setParameters(ieee9.transf27.VoltageLVSide,
                            ieee9.transf27.VoltageHVSide, ieee9.transf27.Ratio,
                            0.0, ieee9.transf27.Resistance,
                            ieee9.transf27.Inductance);
  transf27PF->setBaseVoltage(ieee9.transf27.VoltageHVSide);

  auto transf39PF =
      SP::Ph1::Transformer::make(ieee9.transf39.Name, CPS::Logger::Level::off);
  transf39PF->setParameters(ieee9.transf39.VoltageLVSide,
                            ieee9.transf39.VoltageHVSide, ieee9.transf39.Ratio,
                            0.0, ieee9.transf39.Resistance,
                            ieee9.transf39.Inductance);
  transf39PF->setBaseVoltage(ieee9.transf39.VoltageHVSide);

  // Connect components
  gen1PF->connect({n1PF});
  gen2PF->connect({n2PF});
  gen3PF->connect({n3PF});

  load5PF->connect({n5PF});
  load6PF->connect({n6PF});
  load8PF->connect({n8PF});

  line54PF->connect({n5PF, n4PF});
  line64PF->connect({n6PF, n4PF});
  line75PF->connect({n7PF, n5PF});
  line96PF->connect({n9PF, n6PF});
  line78PF->connect({n7PF, n8PF});
  line89PF->connect({n8PF, n9PF});

  transf14PF->connect({n1PF, n4PF});
  transf27PF->connect({n2PF, n7PF});
  transf39PF->connect({n3PF, n9PF});

  // Create system topology
  auto systemPF = SystemTopology(
      ieee9.nomFreq,
      SystemNodeList{n1PF, n2PF, n3PF, n4PF, n5PF, n6PF, n7PF, n8PF, n9PF},
      SystemComponentList{gen1PF, gen2PF, gen3PF, load5PF, load6PF, load8PF,
                          line54PF, line64PF, line75PF, line96PF, line78PF,
                          line89PF, transf14PF, transf27PF, transf39PF});

  // Logger
  auto loggerPF = DataLogger::make(simNamePF, CPS::Logger::Level::off);
  // Log node voltages
  loggerPF->logAttribute("v_bus1", n1PF->attribute("v"));
  loggerPF->logAttribute("v_bus2", n2PF->attribute("v"));
  loggerPF->logAttribute("v_bus3", n3PF->attribute("v"));
  loggerPF->logAttribute("v_bus4", n4PF->attribute("v"));
  loggerPF->logAttribute("v_bus5", n5PF->attribute("v"));
  loggerPF->logAttribute("v_bus6", n6PF->attribute("v"));
  loggerPF->logAttribute("v_bus7", n7PF->attribute("v"));
  loggerPF->logAttribute("v_bus8", n8PF->attribute("v"));
  loggerPF->logAttribute("v_bus9", n9PF->attribute("v"));
  // Log node powers
  loggerPF->logAttribute("s_bus1", n1PF->attribute("s"));
  loggerPF->logAttribute("s_bus2", n2PF->attribute("s"));
  loggerPF->logAttribute("s_bus3", n3PF->attribute("s"));
  loggerPF->logAttribute("s_bus4", n4PF->attribute("s"));
  loggerPF->logAttribute("s_bus5", n5PF->attribute("s"));
  loggerPF->logAttribute("s_bus6", n6PF->attribute("s"));
  loggerPF->logAttribute("s_bus7", n7PF->attribute("s"));
  loggerPF->logAttribute("s_bus8", n8PF->attribute("s"));
  loggerPF->logAttribute("s_bus9", n9PF->attribute("s"));

  // Run power flow simulation
  Simulation simPF(simNamePF, CPS::Logger::Level::off);
  simPF.setSystem(systemPF);
  simPF.setTimeStep(args.timeStep);
  simPF.setFinalTime(1 * args.timeStep);
  simPF.setDomain(Domain::SP);
  simPF.setSolverType(Solver::Type::NRP);
  simPF.setSolverAndComponentBehaviour(Solver::Behaviour::Simulation);
  simPF.addLogger(loggerPF);
  simPF.run();
  CPS::Logger::get(args.name)->info("Power flow simulation finished.");

  if (mixedSources) {
    // Seed voltages for the step-2 inverters: converged n2 (GFM PCC) and
    // n3 (GFL PCC) node voltages, magnitude [kV] and angle [deg]. Dedicated
    // console-enabled logger so the seeds survive the setLogDir churn.
    Complex v2PF = n2PF->singleVoltage();
    Complex v3PF = n3PF->singleVoltage();
    auto seedLog =
        CPS::Logger::get(simNamePF + "_seed", CPS::Logger::Level::info,
                         CPS::Logger::Level::info);
    seedLog->info(
        "PF seed n2 (BUS2): |V| = {:.4f} kV ({:.4f} pu), angle = {:.4f} deg",
        std::abs(v2PF) / 1e3, std::abs(v2PF) / ieee9.gen2.RatedVoltage,
        std::arg(v2PF) * 180.0 / PI);
    seedLog->info(
        "PF seed n3 (BUS3): |V| = {:.4f} kV ({:.4f} pu), angle = {:.4f} deg",
        std::abs(v3PF) / 1e3, std::abs(v3PF) / ieee9.gen3.RatedVoltage,
        std::arg(v3PF) * 180.0 / PI);
  }

  // DYNAMIC SIMULATION - EMT
  CPS::Logger::get(args.name)->info("Dynamic simulation initialization.");
  String simNameEMT = simName + "_EMT";
  CPS::Logger::setLogDir("logs/" + simNameEMT);

  // Nodes
  auto n1EMT = SimNode<Real>::make("BUS1", PhaseType::ABC);
  auto n2EMT = SimNode<Real>::make("BUS2", PhaseType::ABC);
  auto n3EMT = SimNode<Real>::make("BUS3", PhaseType::ABC);
  auto n4EMT = SimNode<Real>::make("BUS4", PhaseType::ABC);
  auto n5EMT = SimNode<Real>::make("BUS5", PhaseType::ABC);
  auto n6EMT = SimNode<Real>::make("BUS6", PhaseType::ABC);
  auto n7EMT = SimNode<Real>::make("BUS7", PhaseType::ABC);
  auto n8EMT = SimNode<Real>::make("BUS8", PhaseType::ABC);
  auto n9EMT = SimNode<Real>::make("BUS9", PhaseType::ABC);

  // Generators
  auto gen1EMT = makeGovernedGenerator(ieee9.gen1, ieee9.exc1, ieee9.gov1,
                                       ieee9.nomFreq, "Gen1");
  SimPowerComp<Real>::Ptr gen2EMT, gen3EMT;
  if (mixedSources) {
    const Real omegaN = 2.0 * PI * ieee9.nomFreq;

    // gen2 replaced by a grid-forming SSN inverter, keeping the GEN2 identity.
    // nominalVoltage is the peak phase target at the 1.025 pu PV setpoint.
    const Real gfmNominalVoltage =
        RMS3PH_TO_PEAK1PH * ieee9.gen2.InitialVoltage;
    GfmParams gfm;
    // Optional overrides for studying the grid-forming tuning from a notebook.
    auto opt = [&](const String &key, Real def) {
      return args.options.find(key) != args.options.end()
                 ? args.getOptionReal(key)
                 : def;
    };
    gfm.dampingCoefficient = opt("gfm_d", gfm.dampingCoefficient);
    gfm.KpVoltage = opt("gfm_kpv", gfm.KpVoltage);
    gfm.KiVoltage = opt("gfm_kiv", gfm.KiVoltage);
    gfm.reactivePowerDroop = opt("gfm_dq", gfm.reactivePowerDroop);
    gfm.reactiveDroopCutoff = opt("gfm_dqc", gfm.reactiveDroopCutoff);
    const Real gfmFeedforward = opt("gfm_ff", gfm.gridCurrentFeedforward);
    const Real gfmVirtualResistance = opt("gfm_rv", 0.0);

    auto gfm2 = EMT::Ph3::SSN_GFM::make(ieee9.gen2.Name, ieee9.gen2.Name,
                                        CPS::Logger::Level::off);
    gfm2->setNumericalLinearizationParameters(1e-6, 1e-8);
    gfm2->setParameters(gfm.Lf, gfm.Cf, gfm.Rf, gfm.Rc, gfmNominalVoltage,
                        omegaN, ieee9.gen2.InitialPower,
                        ieee9.gen2.InitialPowerReactive, gfm.virtualInertia,
                        gfm.dampingCoefficient, gfm.voltageDroopGain,
                        gfm.reactiveIntegralGain, gfm.KpVoltage, gfm.KiVoltage,
                        gfm.KpCurrent, gfm.KiCurrent, gfm.activeDampingGain,
                        gfm.powerFilterCutoff, gfm.delayBandwidth);
    // Grid-connected control: no grid-current feedforward, proportional Q-V droop.
    gfm2->setGridCurrentFeedforward(gfmFeedforward);
    gfm2->setVirtualImpedance(gfmVirtualResistance, 0.0);
    gfm2->setReactivePowerDroop(gfm.reactivePowerDroop,
                                gfm.reactiveDroopCutoff);

    // gen3 replaced by a grid-following averaged VSI (SSN), keeping the GEN3
    // identity so the topology wiring is unchanged.
    auto gfl3 = EMT::Ph3::AvVoltSourceInverterStateSpace::make(
        ieee9.gen3.Name, CPS::Logger::Level::off);
    // Optional overrides for studying the grid-following tuning from a notebook.
    gfl3->setParameters(
        gfl.Lf, gfl.Cf, gfl.Rf, gfl.Rc, omegaN, opt("gfl_kppll", gfl.KpPLL),
        opt("gfl_kipll", gfl.KiPLL), omegaN, ieee9.gen3.InitialPower,
        ieee9.gen3.InitialPowerReactive, opt("gfl_kpp", gfl.KpPowerCtrl),
        opt("gfl_kip", gfl.KiPowerCtrl), opt("gfl_kpi", gfl.KpCurrCtrl),
        opt("gfl_kii", gfl.KiCurrCtrl));

    gen2EMT = gfm2;
    gen3EMT = gfl3;
  } else {
    gen2EMT = makeGovernedGenerator(ieee9.gen2, ieee9.exc2, ieee9.gov2,
                                    ieee9.nomFreq, "Gen2");
    gen3EMT = makeGovernedGenerator(ieee9.gen3, ieee9.exc3, ieee9.gov3,
                                    ieee9.nomFreq, "Gen3");
  }

  // Loads
  auto load5EMT =
      EMT::Ph3::RXLoad::make(ieee9.load5.Name, CPS::Logger::Level::off);
  load5EMT->setParameters(
      Math::singlePhasePowerToThreePhase(ieee9.load5.RealPower),
      Math::singlePhasePowerToThreePhase(ieee9.load5.ReactivePower),
      ieee9.load5.BaseVoltage);

  auto load6EMT =
      EMT::Ph3::RXLoad::make(ieee9.load6.Name, CPS::Logger::Level::off);
  load6EMT->setParameters(
      Math::singlePhasePowerToThreePhase(ieee9.load6.RealPower),
      Math::singlePhasePowerToThreePhase(ieee9.load6.ReactivePower),
      ieee9.load6.BaseVoltage);

  auto load8EMT =
      EMT::Ph3::RXLoad::make(ieee9.load8.Name, CPS::Logger::Level::off);
  load8EMT->setParameters(
      Math::singlePhasePowerToThreePhase(ieee9.load8.RealPower),
      Math::singlePhasePowerToThreePhase(ieee9.load8.ReactivePower),
      ieee9.load8.BaseVoltage);

  // Lines
  auto line54EMT =
      EMT::Ph3::PiLine::make(ieee9.line54.Name, CPS::Logger::Level::off);
  line54EMT->setParameters(
      Math::singlePhaseParameterToThreePhase(ieee9.line54.Resistance),
      Math::singlePhaseParameterToThreePhase(ieee9.line54.Inductance),
      Math::singlePhaseParameterToThreePhase(ieee9.line54.Capacitance),
      Math::singlePhaseParameterToThreePhase(ieee9.line54.Conductance));

  auto line64EMT =
      EMT::Ph3::PiLine::make(ieee9.line64.Name, CPS::Logger::Level::off);
  line64EMT->setParameters(
      Math::singlePhaseParameterToThreePhase(ieee9.line64.Resistance),
      Math::singlePhaseParameterToThreePhase(ieee9.line64.Inductance),
      Math::singlePhaseParameterToThreePhase(ieee9.line64.Capacitance),
      Math::singlePhaseParameterToThreePhase(ieee9.line64.Conductance));

  auto line75EMT =
      EMT::Ph3::PiLine::make(ieee9.line75.Name, CPS::Logger::Level::off);
  line75EMT->setParameters(
      Math::singlePhaseParameterToThreePhase(ieee9.line75.Resistance),
      Math::singlePhaseParameterToThreePhase(ieee9.line75.Inductance),
      Math::singlePhaseParameterToThreePhase(ieee9.line75.Capacitance),
      Math::singlePhaseParameterToThreePhase(ieee9.line75.Conductance));

  auto line96EMT =
      EMT::Ph3::PiLine::make(ieee9.line96.Name, CPS::Logger::Level::off);
  line96EMT->setParameters(
      Math::singlePhaseParameterToThreePhase(ieee9.line96.Resistance),
      Math::singlePhaseParameterToThreePhase(ieee9.line96.Inductance),
      Math::singlePhaseParameterToThreePhase(ieee9.line96.Capacitance),
      Math::singlePhaseParameterToThreePhase(ieee9.line96.Conductance));

  auto line78EMT =
      EMT::Ph3::PiLine::make(ieee9.line78.Name, CPS::Logger::Level::off);
  line78EMT->setParameters(
      Math::singlePhaseParameterToThreePhase(ieee9.line78.Resistance),
      Math::singlePhaseParameterToThreePhase(ieee9.line78.Inductance),
      Math::singlePhaseParameterToThreePhase(ieee9.line78.Capacitance),
      Math::singlePhaseParameterToThreePhase(ieee9.line78.Conductance));

  auto line89EMT =
      EMT::Ph3::PiLine::make(ieee9.line89.Name, CPS::Logger::Level::off);
  line89EMT->setParameters(
      Math::singlePhaseParameterToThreePhase(ieee9.line89.Resistance),
      Math::singlePhaseParameterToThreePhase(ieee9.line89.Inductance),
      Math::singlePhaseParameterToThreePhase(ieee9.line89.Capacitance),
      Math::singlePhaseParameterToThreePhase(ieee9.line89.Conductance));

  // Transformers
  auto transf14EMT =
      EMT::Ph3::Transformer::make(ieee9.transf14.Name, CPS::Logger::Level::off);
  transf14EMT->setParameters(
      ieee9.transf14.VoltageLVSide, ieee9.transf14.VoltageHVSide,
      ieee9.transf14.RatedPower, ieee9.transf14.Ratio, 0.0,
      Math::singlePhaseParameterToThreePhase(ieee9.transf14.Resistance),
      Math::singlePhaseParameterToThreePhase(ieee9.transf14.Inductance));

  auto transf27EMT =
      EMT::Ph3::Transformer::make(ieee9.transf27.Name, CPS::Logger::Level::off);
  transf27EMT->setParameters(
      ieee9.transf27.VoltageLVSide, ieee9.transf27.VoltageHVSide,
      ieee9.transf27.RatedPower, ieee9.transf27.Ratio, 0.0,
      Math::singlePhaseParameterToThreePhase(ieee9.transf27.Resistance),
      Math::singlePhaseParameterToThreePhase(ieee9.transf27.Inductance));

  auto transf39EMT =
      EMT::Ph3::Transformer::make(ieee9.transf39.Name, CPS::Logger::Level::off);
  transf39EMT->setParameters(
      ieee9.transf39.VoltageLVSide, ieee9.transf39.VoltageHVSide,
      ieee9.transf39.RatedPower, ieee9.transf39.Ratio, 0.0,
      Math::singlePhaseParameterToThreePhase(ieee9.transf39.Resistance),
      Math::singlePhaseParameterToThreePhase(ieee9.transf39.Inductance));

  // Connect components to nodes
  gen1EMT->connect({n1EMT});
  if (mixedSources) {
    gen2EMT->connect({SimNode<Real>::GND, n2EMT});
    gen3EMT->connect({SimNode<Real>::GND, n3EMT});
  } else {
    gen2EMT->connect({n2EMT});
    gen3EMT->connect({n3EMT});
  }

  load5EMT->connect({n5EMT});
  load6EMT->connect({n6EMT});
  load8EMT->connect({n8EMT});

  line54EMT->connect({n5EMT, n4EMT});
  line64EMT->connect({n6EMT, n4EMT});
  line75EMT->connect({n7EMT, n5EMT});
  line96EMT->connect({n9EMT, n6EMT});
  line78EMT->connect({n7EMT, n8EMT});
  line89EMT->connect({n8EMT, n9EMT});

  transf14EMT->connect({n1EMT, n4EMT});
  transf27EMT->connect({n2EMT, n7EMT});
  transf39EMT->connect({n3EMT, n9EMT});

  // Create system topology
  auto systemEMT = SystemTopology(
      ieee9.nomFreq,
      SystemNodeList{n1EMT, n2EMT, n3EMT, n4EMT, n5EMT, n6EMT, n7EMT, n8EMT,
                     n9EMT},
      SystemComponentList{gen1EMT, gen2EMT, gen3EMT, load5EMT, load6EMT,
                          load8EMT, line54EMT, line64EMT, line75EMT, line96EMT,
                          line78EMT, line89EMT, transf14EMT, transf27EMT,
                          transf39EMT});

  systemEMT.initWithPowerflow(systemPF, Domain::EMT);

  // Logger
  if (logger) {
    // Logging
    logger->logAttribute("BUS1", n1EMT->attribute("v"));
    logger->logAttribute("BUS2", n2EMT->attribute("v"));
    logger->logAttribute("BUS3", n3EMT->attribute("v"));
    logger->logAttribute("BUS4", n4EMT->attribute("v"));
    logger->logAttribute("BUS5", n5EMT->attribute("v"));
    logger->logAttribute("BUS6", n6EMT->attribute("v"));
    logger->logAttribute("BUS7", n7EMT->attribute("v"));
    logger->logAttribute("BUS8", n8EMT->attribute("v"));
    logger->logAttribute("BUS9", n9EMT->attribute("v"));

    if (mixedSources) {
      // GFM inverter (gen2) signals
      logger->logAttribute("GEN2.I", gen2EMT->attribute("i_intf"));
      logger->logAttribute("GEN2.V", gen2EMT->attribute("v_intf"));
      logger->logAttribute("GEN2.p_inst", gen2EMT->attribute("p_inst"));
      logger->logAttribute("GEN2.q_inst", gen2EMT->attribute("q_inst"));
      logger->logAttribute("GEN2.omega", gen2EMT->attribute("omega_gfm"));
      logger->logAttribute("GEN2.vc_d", gen2EMT->attribute("vc_d"));
      logger->logAttribute("GEN2.vc_q", gen2EMT->attribute("vc_q"));

      // GFL inverter (gen3) signals
      logger->logAttribute("GEN3.I", gen3EMT->attribute("i_intf"));
      logger->logAttribute("GEN3.V", gen3EMT->attribute("v_intf"));
      logger->logAttribute("GEN3.p_inst", gen3EMT->attribute("p_inst"));
      logger->logAttribute("GEN3.q_inst", gen3EMT->attribute("q_inst"));
      logger->logAttribute("GEN3.omega_pll", gen3EMT->attribute("omega_pll"));
      logger->logAttribute("GEN3.vc_d", gen3EMT->attribute("vc_d"));
      logger->logAttribute("GEN3.vc_q", gen3EMT->attribute("vc_q"));
    }

    // log generator's current
    for (auto comp : systemEMT.mComponents) {
      if (std::dynamic_pointer_cast<CPS::EMT::Ph3::SynchronGenerator4OrderVBR>(
              comp)) {
        logger->logAttribute(comp->name() + ".I", comp->attribute("i_intf"));
        logger->logAttribute(comp->name() + ".V", comp->attribute("v_intf"));
        logger->logAttribute(comp->name() + ".omega", comp->attribute("w_r"));
        logger->logAttribute(comp->name() + ".delta", comp->attribute("delta"));
      }
    }

    // log transfomers voltages & currents
    for (auto comp : systemEMT.mComponents) {
      if (std::dynamic_pointer_cast<CPS::EMT::Ph3::Transformer>(comp)) {
        logger->logAttribute(comp->name() + ".I", comp->attribute("i_intf"));
        logger->logAttribute(comp->name() + ".V", comp->attribute("v_intf"));
      }
    }

    // log Lines voltages & currents
    for (auto comp : systemEMT.mComponents) {
      if (std::dynamic_pointer_cast<CPS::EMT::Ph3::PiLine>(comp)) {
        logger->logAttribute(comp->name() + ".I", comp->attribute("i_intf"));
        logger->logAttribute(comp->name() + ".V", comp->attribute("v_intf"));
      }
    }
  }

  return systemEMT;
}

int simulate(CommandLineArgs &args, bool mixedSources) {
  CPS::Logger::setLogDir("./logs/" + args.name);
  bool log = args.options.find("log") != args.options.end() &&
             args.getOptionBool("log");

  std::filesystem::path logFilename =
      "./logs/" + args.name + "/" + args.name + ".csv";
  std::shared_ptr<DataLoggerInterface> logger = nullptr;

  if (log) {
    logger =
        RealTimeDataLogger::make(logFilename, args.duration, args.timeStep);
  }

  auto sys = buildTopology(args, logger, mixedSources);

  Simulation sim(args.name, args);
  sim.setSystem(sys);
  sim.setDomain(Domain::EMT);
  sim.doSystemMatrixRecomputation(true);
  if (log) {
    sim.addLogger(logger);
  }
  sim.run();

  CPS::Logger::get(args.name)->info("Simulation finished.");
  return 0;
}
} // namespace RTDS

// Kenyon et al. (2021), doi:10.1109/KPEC51835.2021.9446243.
// SSN inverter study with configurable RX/PQ loads.
namespace KenyonSSN {
namespace Data = CPS::CIM::Examples::Grids::IEEE9Kenyon2021;
using GfmParameters = CPS::CIM::Examples::Components::GFM::Ieee9SsnGridForming;
using GflParameters = CPS::CIM::Examples::Components::GFL::Ieee9AvVsi;

std::ofstream openReport(const String &directory, const String &filename) {
  std::ofstream stream(directory + "/" + filename);
  if (!stream)
    throw std::runtime_error("Cannot write " + filename + ".");
  stream << std::setprecision(12);
  return stream;
}

// Expose the existing NR solve for a scalar outer solve of the slack voltage.
// Table III gives Q1 but no V1: Q1 determines V1, while P1 balances losses.
// No PF or inverter control equations are modified.
class KenyonPowerFlow : public PFSolverPowerPolar {
public:
  using PFSolverPowerPolar::PFSolverPowerPolar;

  void prepare() {
    doInitFromNodesAndTerminals(false);
    setSolverAndComponentBehaviour(Solver::Behaviour::Simulation);
    mTolerance = 1e-11;
    mMaxIterations = 50;
    initialize();
  }

  void solveAtVoltage(const std::shared_ptr<SP::Ph1::NetworkInjection> &slack,
                      Real voltage) {
    slack->setParameters(voltage);
    slack->calculatePerUnitParameters(mBaseApparentPower, Data::omega);
    generateInitialSolution(0.0);
    if (!solvePowerflow())
      throw std::runtime_error(fmt::format(
          "Kenyon PF failed at V1={} V after {} iterations; residual={} pu.",
          voltage, mIterations, mF.cwiseAbs().maxCoeff()));
    setSolution();
  }
};

Real option(CommandLineArgs &args, const String &key, Real fallback) {
  return args.options.count(key) ? args.getOptionReal(key) : fallback;
}

// Existing models measure power at the capacitor, upstream of Rc. The PF
// specifies PCC injections. For total three-phase S and LL RMS V, the
// coupling loss is Rc*|S|^2/|V|^2; no extra factor of three is required.
Complex filterPower(Complex powerPcc, Complex voltagePcc, Real rc) {
  return powerPcc +
         Complex(rc * std::norm(powerPcc) / std::norm(voltagePcc), 0);
}

Matrix quadrature(const Matrix &abc) {
  Matrix result(3, 1);
  result << abc(1, 0) - abc(2, 0), abc(2, 0) - abc(0, 0), abc(0, 0) - abc(1, 0);
  return result / std::sqrt(3.0);
}

struct InverterMonitor {
  std::shared_ptr<EMT::Ph3::TwoTerminalVTypeVariableSSNComp> component;
  SimNode<Real>::Ptr node;
  Attribute<Real>::Ptr omega;
  Real voltagePF, ratedVoltage, ratedPower;
  Complex powerPF;
  Real maxDV = 0, maxDP = 0, maxDQ = 0, maxDF = 0;
  Real firstDeviation = -1;

  // Balanced instantaneous abc norm equals LL RMS. P/Q are generated PCC
  // powers; the component's interface current is positive into the inverter.
  std::array<Real, 4> measurements() const {
    const Matrix v = node->voltage();
    const Matrix i = **component->attributeTyped<Matrix>("i_intf");
    return {v.norm(), -v.cwiseProduct(i).sum(),
            -quadrature(v).cwiseProduct(i).sum(), **omega / (2 * PI)};
  }

  bool sample(Real time, bool undisturbed) {
    const auto values = measurements();
    if (!(**component->attributeTyped<Matrix>("x")).allFinite() ||
        !std::all_of(values.begin(), values.end(),
                     [](Real value) { return Math::isFinite(value); }))
      return false;
    if (undisturbed) {
      maxDV = std::max(maxDV, std::abs(values[0] - voltagePF) / ratedVoltage);
      maxDP =
          std::max(maxDP, std::abs(values[1] - powerPF.real()) / ratedPower);
      maxDQ =
          std::max(maxDQ, std::abs(values[2] - powerPF.imag()) / ratedPower);
      maxDF = std::max(maxDF, std::abs(values[3] - Data::frequency));
      // Diagnostic thresholds, not a formal stability or paper-validation test.
      if (firstDeviation < 0 &&
          (maxDV > 0.05 || maxDP > 0.05 || maxDQ > 0.05 || maxDF > 0.1))
        firstDeviation = time;
    }
    return true;
  }
};

SystemTopology runPowerFlow(const CommandLineArgs &args, const String &logDir,
                            const Logger::Log &report) {
  std::array<SimNode<Complex>::Ptr, 9> pfNodes;
  SystemComponentList pfComponents;
  for (size_t i = 0; i < pfNodes.size(); ++i) {
    pfNodes[i] = SimNode<Complex>::make("BUS" + std::to_string(i + 1),
                                        PhaseType::Single);
  }

  auto slack = SP::Ph1::NetworkInjection::make("GFM1_PF");
  slack->setParameters(Data::inverters[0].ratedVoltage);
  slack->setBaseVoltage(Data::inverters[0].ratedVoltage);
  slack->modifyPowerFlowBusType(PowerflowBusType::VD);
  slack->connect({pfNodes[0]});
  pfComponents.push_back(slack);
  for (size_t i = 1; i < Data::inverters.size(); ++i) {
    const auto &data = Data::inverters[i];
    auto injection = SP::Ph1::Load::make(String(data.name) + "_PF");
    injection->setParameters(-data.referenceActivePower,
                             -data.referenceReactivePower, data.ratedVoltage);
    injection->modifyPowerFlowBusType(PowerflowBusType::PQ);
    injection->connect({pfNodes[data.bus - 1]});
    pfComponents.push_back(injection);
  }
  for (const auto &data : Data::loads) {
    auto load = SP::Ph1::Load::make(data.name);
    load->setParameters(data.activePower, data.reactivePower,
                        Data::nominalBusVoltages[data.bus - 1]);
    load->modifyPowerFlowBusType(PowerflowBusType::PQ);
    load->connect({pfNodes[data.bus - 1]});
    pfComponents.push_back(load);
  }
  for (const auto &data : Data::lines) {
    auto line = SP::Ph1::PiLine::make(data.name);
    line->setParameters(data.resistance(), data.inductance(),
                        data.capacitance(), Kenyon::lineConductance);
    line->setBaseVoltage(Data::nominalVoltage);
    line->connect({pfNodes[data.fromBus - 1], pfNodes[data.toBus - 1]});
    pfComponents.push_back(line);
  }
  for (const auto &data : Data::transformers) {
    auto transformer = SP::Ph1::Transformer::make(data.name);
    // Rated power 0 disables the unspecified magnetizing branch. The series
    // impedance was already converted using the source's 100 MVA rating.
    transformer->setParameters(data.voltageLV, data.voltageHV, 0, data.ratio(),
                               data.phaseShift, data.resistanceHV(),
                               data.inductanceHV());
    transformer->setBaseVoltage(data.voltageHV);
    transformer->connect({pfNodes[data.busLV - 1], pfNodes[data.busHV - 1]});
    pfComponents.push_back(transformer);
  }

  SystemTopology systemPF(Data::frequency,
                          SystemNodeList(pfNodes.begin(), pfNodes.end()),
                          pfComponents);
  KenyonPowerFlow pf(args.name, systemPF, 1e-3, args.logLevel);
  pf.prepare();
  auto reactiveMismatch = [&](Real voltagePU) {
    pf.solveAtVoltage(slack, voltagePU * Data::inverters[0].ratedVoltage);
    return (**pfNodes[0]->mApparentPower)(0, 0).imag() -
           Data::inverters[0].referenceReactivePower;
  };
  // Bracket the normal-voltage solution. With fixed P/Q at both remote
  // inverters, 0.9 pu is already below the solvable branch of this case.
  Real lower = 1.0, upper = 1.15;
  Real lowerMismatch = reactiveMismatch(lower);
  const Real upperMismatch = reactiveMismatch(upper);
  if (lowerMismatch * upperMismatch > 0)
    throw std::runtime_error("Could not bracket V1 for the paper's Q1 target.");
  bool matched = false;
  for (Int iteration = 0; iteration < 40; ++iteration) {
    const Real middle = (lower + upper) / 2;
    const Real mismatch = reactiveMismatch(middle);
    if (std::abs(mismatch) < 1.0) { // Less than 1 var at bus 1.
      matched = true;
      break;
    }
    if (lowerMismatch * mismatch > 0) {
      lower = middle;
      lowerMismatch = mismatch;
    } else {
      upper = middle;
    }
  }
  if (!matched)
    throw std::runtime_error("Slack-voltage solve did not meet the Q1 target.");

  // Human-readable PF table as well as native complex voltage/power logging.
  auto pfTable = openReport(logDir, "powerflow_summary.csv");
  pfTable << "bus,V_LL_V,V_pu,angle_deg,P_W,Q_var\n";
  auto pfLogger = DataLogger::make("powerflow");
  for (size_t i = 0; i < pfNodes.size(); ++i) {
    const Complex voltage = pfNodes[i]->singleVoltage();
    const Complex power = (**pfNodes[i]->mApparentPower)(0, 0);
    pfTable << i + 1 << ',' << std::abs(voltage) << ','
            << std::abs(voltage) / Data::nominalBusVoltages[i] << ','
            << std::arg(voltage) * 180 / PI << ',' << power.real() << ','
            << power.imag() << '\n';
    pfLogger->logAttribute("v" + std::to_string(i + 1),
                           pfNodes[i]->attribute("v"));
    pfLogger->logAttribute("s" + std::to_string(i + 1),
                           pfNodes[i]->attribute("s"));
    if (i < Data::inverters.size())
      SPDLOG_LOGGER_INFO(report,
                         "PF bus {}: V={:.6f} pu, P={:.6f} MW, Q={:.6f} Mvar; "
                         "paper P/Q={:.3f}/{:.3f}",
                         i + 1, std::abs(voltage) / Data::nominalBusVoltages[i],
                         power.real() / 1e6, power.imag() / 1e6,
                         Data::inverters[i].referenceActivePower / 1e6,
                         Data::inverters[i].referenceReactivePower / 1e6);
  }
  pfLogger->start();
  pfLogger->log(0, 0);
  pfLogger->stop();
  return systemPF;
}

void checkInitialInverters(std::vector<InverterMonitor> &monitors,
                           const String &logDir) {
  auto initialTable = openReport(logDir, "initialization.csv");
  auto stateTable = openReport(logDir, "initial_states.csv");
  initialTable << "inverter,V_LL_V,P_PCC_W,Q_PCC_var,f_Hz,dV_pu,dP_pu,dQ_pu\n";
  stateTable << "inverter,state,value,derivative,expected_derivative\n";
  for (auto &monitor : monitors) {
    const String name = monitor.component->name();
    if (!monitor.sample(0, true) || monitor.maxDV > 1e-6 ||
        monitor.maxDP > 1e-6 || monitor.maxDQ > 1e-6 || monitor.maxDF > 1e-6)
      throw std::runtime_error("PF-to-EMT initialization mismatch at " + name);
    const auto values = monitor.measurements();
    initialTable << name;
    for (Real value : values)
      initialTable << ',' << value;
    initialTable << ',' << monitor.maxDV << ',' << monitor.maxDP << ','
                 << monitor.maxDQ << '\n';

    const Matrix state = **monitor.component->attributeTyped<Matrix>("x");
    const auto names = monitor.component->getLocalStateNames();
    // The existing GFM exposes its nonlinear derivative. In steady operation
    // only theta and the abc electrical states rotate; the dq controls rest.
    const auto gfm =
        std::dynamic_pointer_cast<EMT::Ph3::SSN_GFM>(monitor.component);
    Matrix derivative, expected = Matrix::Zero(state.rows(), 1);
    if (gfm) {
      derivative = gfm->getStateDerivative();
      for (Int i = 0; i < state.rows(); ++i)
        if (names[i] == "theta")
          expected(i, 0) = Data::omega;
      for (const auto &block : gfm->getLocalAbcStateBlocks()) {
        Matrix abc(3, 1);
        for (size_t i = 0; i < 3; ++i)
          abc(i, 0) = state(block.indices[i], 0);
        const Matrix rotation = -Data::omega * quadrature(abc);
        for (size_t i = 0; i < 3; ++i)
          expected(block.indices[i], 0) = rotation(i, 0);
      }
    }
    for (Int i = 0; i < state.rows(); ++i) {
      stateTable << name << ',' << names[i] << ',' << state(i, 0) << ',';
      if (gfm)
        stateTable << derivative(i, 0) << ',' << expected(i, 0);
      else
        stateTable << ','; // GFL has no public nonlinear-derivative accessor.
      stateTable << '\n';
    }
  }
}

int simulate(CommandLineArgs &args) try {
  const Real logStep = option(args, "log_dt", 100e-6);
  const Real stepTime = option(args, "step_time", 0.5);
  String loadModel = args.options.count("load_model")
                         ? args.getOptionString("load_model")
                         : "PQ";
  std::transform(loadModel.begin(), loadModel.end(), loadModel.begin(),
                 [](unsigned char ch) { return std::toupper(ch); });
  if (loadModel != "PQ" && loadModel != "RX")
    throw std::invalid_argument("load_model must be PQ or RX.");
  const Real pqBus = option(args, "pq_bus", 0);
  const Real idealSources = option(args, "ideal_sources", 0);
  if ((pqBus != 0 && pqBus != 5 && pqBus != 6 && pqBus != 8) ||
      (idealSources != 0 && idealSources != 1 && idealSources != 3))
    throw std::invalid_argument(
        "pq_bus selects one PQ load (5, 6, 8), ideal_sources selects 0, 1 "
        "(GFM1) or 3 (all).");
  if ((pqBus || idealSources) && args.scenario != 0)
    throw std::invalid_argument(
        "Source and load isolation probes require undisturbed scenario 0.");
  if (pqBus && loadModel != "PQ")
    throw std::invalid_argument(
        "pq_bus selects mixed loads from the PQ baseline.");
  const bool rxLoads = loadModel == "RX";
  if (pqBus)
    loadModel = "PQ" + std::to_string(static_cast<Int>(pqBus));
  auto isRx = [&](Int bus) { return rxLoads || (pqBus && pqBus != bus); };
  if ((pqBus || idealSources) &&
      args.name == "EMT_Ph3_IEEE9_SSN_2GFM_1GFL_PQLoad_or_RXLoad")
    args.name += "_" + loadModel + "_Ideal" +
                 std::to_string(static_cast<Int>(idealSources));
  if (rxLoads && args.scenario != 0)
    throw std::invalid_argument(
        "The RX comparison supports the undisturbed scenario 0 only.");
  if (rxLoads && args.name == "EMT_Ph3_IEEE9_SSN_2GFM_1GFL_PQLoad_or_RXLoad")
    args.name += "_RX";
  if (!Math::isFinite(args.timeStep) || args.timeStep <= 0 ||
      !Math::isFinite(args.duration) || args.duration < args.timeStep ||
      !Math::isFinite(logStep) || logStep <= 0 ||
      args.sysFreq != Data::frequency || args.scenario < 0 || args.scenario > 1)
    throw std::invalid_argument(
        "Use positive timestep/duration/log_dt, 60 Hz and scenario 0 or 1.");
  // A short run can end before the default 0.5 s load step.
  if (args.scenario == 1 &&
      (!Math::isFinite(stepTime) || stepTime <= 0 ||
       (args.options.count("step_time") && stepTime >= args.duration)))
    throw std::invalid_argument(
        "An explicit step_time must lie inside the simulation.");

  const String logDir = "logs/" + args.name;
  std::filesystem::create_directories(logDir);
  Logger::setLogDir(logDir);
  auto report = Logger::get(args.name + "_summary", Logger::Level::info,
                            Logger::Level::info);
  SPDLOG_LOGGER_INFO(report,
                     "Kenyon IEEE9: GFM1, GFL2, GFM3. Number of ideal source "
                     "substitutions: {}.",
                     idealSources);
  SPDLOG_LOGGER_INFO(report,
                     "EMT load model: {}. Both load models use the same solved "
                     "PF operating point.",
                     loadModel);
  auto configuration = openReport(logDir, "configuration.csv");
  configuration << "load_model,timestep_s,duration_s,requested_log_dt_s,"
                   "scenario,ideal_sources\n"
                << loadModel << ',' << args.timeStep << ',' << args.duration
                << ',' << logStep << ',' << args.scenario << ',' << idealSources
                << '\n';
  configuration.close();

  auto systemPF = runPowerFlow(args, logDir, report);

  std::array<SimNode<Real>::Ptr, 9> emtNodes;
  SystemComponentList emtComponents;
  const UInt downsampling = std::max(1L, std::lround(logStep / args.timeStep));
  auto emtLogger = DataLogger::make("emt", true, downsampling);
  for (size_t i = 0; i < emtNodes.size(); ++i) {
    emtNodes[i] =
        SimNode<Real>::make("BUS" + std::to_string(i + 1), PhaseType::ABC);
    emtLogger->logAttribute("v" + std::to_string(i + 1),
                            emtNodes[i]->attribute("v"));
  }

  std::vector<InverterMonitor> monitors;
  for (const auto &data : Data::inverters) {
    const auto pfBus = systemPF.node<SimNode<Complex>>(data.bus - 1);
    const Complex voltage = pfBus->singleVoltage();
    const Complex power = (**pfBus->mApparentPower)(0, 0);
    if (idealSources == 3 || (idealSources == 1 && data.bus == 1)) {
      auto source = EMT::Ph3::VoltageSource::make(String(data.name) + "_ideal");
      source->setParameters(Math::singlePhaseVariableToThreePhase(voltage),
                            Data::frequency);
      source->connect({SimNode<Real>::GND, emtNodes[data.bus - 1]});
      emtComponents.push_back(source);
      continue;
    }
    std::shared_ptr<EMT::Ph3::TwoTerminalVTypeVariableSSNComp> inverter;
    String frequencyAttribute;
    Real rc;
    if (data.type == Data::InverterType::GFM) {
      const GfmParameters p;
      const Real voltageScale = data.ratedVoltage / p.ratedVoltage;
      const Real powerScale = data.ratedPower / p.ratedPower;
      const Real impedanceScale = voltageScale * voltageScale / powerScale;
      rc = p.Rc * impedanceScale;
      const Complex reference = filterPower(power, voltage, rc);
      auto gfm = EMT::Ph3::SSN_GFM::make(data.name);
      // Preserve the existing per-unit tuning and bandwidths. J and D scale
      // with power; voltage/current gains scale as admittance/impedance.
      gfm->setParameters(
          p.Lf * impedanceScale, p.Cf / impedanceScale, p.Rf * impedanceScale,
          rc, RMS3PH_TO_PEAK1PH * std::abs(voltage), Data::omega,
          reference.real(), reference.imag(), p.virtualInertia * powerScale,
          p.dampingCoefficient * powerScale, p.voltageDroopGain,
          p.reactiveIntegralGain * voltageScale / powerScale,
          p.KpVoltage / impedanceScale, p.KiVoltage / impedanceScale,
          p.KpCurrent * impedanceScale, p.KiCurrent * impedanceScale,
          p.activeDampingGain * impedanceScale, p.powerFilterCutoff,
          p.delayBandwidth);
      gfm->setGridCurrentFeedforward(p.gridCurrentFeedforward);
      gfm->setReactivePowerDroop(p.reactivePowerDroop * voltageScale /
                                     powerScale,
                                 p.reactiveDroopCutoff);
      inverter = gfm;
      frequencyAttribute = "omega_gfm";
    } else {
      const GflParameters p;
      const Real voltageScale = data.ratedVoltage / p.ratedVoltage;
      const Real powerScale = data.ratedPower / p.ratedPower;
      const Real impedanceScale = voltageScale * voltageScale / powerScale;
      rc = p.Rc * impedanceScale;
      const Complex reference = filterPower(power, voltage, rc);
      auto gfl = EMT::Ph3::AvVoltSourceInverterStateSpace::make(data.name);
      gfl->setParameters(
          p.Lf * impedanceScale, p.Cf / impedanceScale, p.Rf * impedanceScale,
          rc, Data::omega, p.KpPLL / voltageScale, p.KiPLL / voltageScale,
          Data::omega, reference.real(), reference.imag(),
          p.KpPowerCtrl / voltageScale, p.KiPowerCtrl / voltageScale,
          p.KpCurrCtrl * impedanceScale, p.KiCurrCtrl * impedanceScale);
      inverter = gfl;
      frequencyAttribute = "omega_pll";
    }
    inverter->connect({SimNode<Real>::GND, emtNodes[data.bus - 1]});
    emtComponents.push_back(inverter);
    monitors.push_back({inverter, emtNodes[data.bus - 1],
                        inverter->attributeTyped<Real>(frequencyAttribute),
                        std::abs(voltage), data.ratedVoltage, data.ratedPower,
                        power});
    // i_intf is positive INTO the inverter. p_filter/q_filter are measured
    // upstream of Rc; PCC power follows from the logged bus voltage/current.
    const String name = data.name;
    emtLogger->logAttribute("i_" + name, inverter->attribute("i_intf"));
    emtLogger->logAttribute("p_filter_" + name, inverter->attribute("p_inst"));
    emtLogger->logAttribute("q_filter_" + name, inverter->attribute("q_inst"));
    emtLogger->logAttribute("omega_" + name,
                            inverter->attribute(frequencyAttribute));
    emtLogger->logAttribute("x_" + name, inverter->attribute("x"));
    SPDLOG_LOGGER_INFO(report,
                       "{}: PCC P={:.6f} MW; internal P_ref={:.6f} MW "
                       "including Rc losses.",
                       name, power.real() / 1e6,
                       filterPower(power, voltage, rc).real() / 1e6);
  }

  std::shared_ptr<EMT::Ph3::PQLoad> stepLoad;
  std::vector<std::shared_ptr<EMT::Ph3::PQLoad>> emtLoads;
  std::vector<std::shared_ptr<MNASimPowerComp<Real>>> measuredLoads;
  auto loadParameters = openReport(logDir, "load_parameters.csv");
  loadParameters << "load,bus,model,V_PF_LL_V,P_W,Q_var,R_parallel_ohm,X_"
                    "parallel_ohm,L_parallel_H\n";
  for (const auto &data : Data::loads) {
    const Real voltage = std::abs(
        systemPF.node<SimNode<Complex>>(data.bus - 1)->singleVoltage());
    std::shared_ptr<MNASimPowerComp<Real>> load;
    loadParameters << data.name << ',' << data.bus << ','
                   << (isRx(data.bus) ? "RX" : "PQ") << ',' << voltage << ','
                   << data.activePower << ',' << data.reactivePower << ',';
    if (isRx(data.bus)) {
      auto rx = EMT::Ph3::RXLoad::make(data.name);
      // Parallel R/L at the ACTUAL PF voltage, not at nominal voltage. This
      // gives the same initial total P/Q as PQ, then a constant impedance.
      // The inductors retain their EMT dynamics; no algebraic U^2 shortcut.
      rx->setParameters(Matrix::Identity(3, 3) * data.activePower / 3,
                        Matrix::Identity(3, 3) * data.reactivePower / 3,
                        voltage);
      load = rx;
      const Real resistance = voltage * voltage / data.activePower;
      const Real reactance = voltage * voltage / data.reactivePower;
      loadParameters << resistance << ',' << reactance << ','
                     << reactance / Data::omega;
    } else {
      auto pq = EMT::Ph3::PQLoad::make(data.name);
      pq->setParameters(data.activePower, data.reactivePower,
                        Data::nominalBusVoltages[data.bus - 1]);
      pq->setTolerance(1e-10);
      pq->setMaxIterations(100);
      emtLoads.push_back(pq);
      for (const String attribute : {"p_inst", "q_inst", "NIterations"})
        emtLogger->logAttribute(String(data.name) + "_" + attribute,
                                pq->attribute(attribute));
      if (data.bus == Data::loadStepBus)
        stepLoad = pq;
      load = pq;
      loadParameters << ",,";
    }
    loadParameters << '\n';
    load->connect({emtNodes[data.bus - 1]});
    emtComponents.push_back(load);
    measuredLoads.push_back(load);
    emtLogger->logAttribute(String("i_") + data.name,
                            load->attribute("i_intf"));
  }
  loadParameters.close();
  Kenyon::addLinesAndTransformers(emtNodes, emtComponents);

  SystemTopology systemEMT(Data::frequency,
                           SystemNodeList(emtNodes.begin(), emtNodes.end()),
                           emtComponents);
  systemEMT.initWithPowerflow(systemPF, Domain::EMT);
  // The models' existing initializers solve their filter phasors and PI/PLL
  // states from these voltages and the loss-corrected references above.
  // In the default case the two GFMs establish the grid.
  Simulation emt(args.name, Logger::Level::info);
  emt.setSystem(systemEMT);
  emt.setDomain(Domain::EMT);
  emt.setSolverType(Solver::Type::MNA);
  emt.setTimeStep(args.timeStep);
  emt.setFinalTime(args.duration);
  emt.doSystemMatrixRecomputation(true);
  emt.addLogger(emtLogger);
  if (args.scenario == 1) {
    emt.addEvent(AttributeEvent<Real>::make(stepTime, stepLoad->mActivePower,
                                            **stepLoad->mActivePower +
                                                Data::loadStepActivePower));
    emt.addEvent(AttributeEvent<Real>::make(stepTime, stepLoad->mReactivePower,
                                            **stepLoad->mReactivePower +
                                                Data::loadStepReactivePower));
  }
  SPDLOG_LOGGER_INFO(report,
                     "EMT: dt={} s, duration={} s, scenario={}, "
                     "CSV interval={} s. Logs: {}",
                     args.timeStep, args.duration, args.scenario,
                     downsampling * args.timeStep, logDir);
  emt.initialize();
  for (size_t idx = 0; idx < emtNodes.size(); ++idx) {
    const Matrix initial = emtNodes[idx]->voltage();
    const Real vpf =
        std::abs(systemPF.node<SimNode<Complex>>(idx)->singleVoltage());
    if (!initial.allFinite() ||
        std::abs(initial.norm() - vpf) > 1e-6 * Data::nominalBusVoltages[idx])
      throw std::runtime_error("PF-to-EMT voltage mismatch at bus " +
                               std::to_string(idx + 1));
  }
  auto initialLoads = openReport(logDir, "initialization_loads.csv");
  initialLoads << "load,model,P_W,Q_var,dP_W,dQ_var\n";
  for (size_t idx = 0; idx < measuredLoads.size(); ++idx) {
    const auto &data = Data::loads[idx];
    const Matrix v = emtNodes[data.bus - 1]->voltage();
    const Matrix i = **measuredLoads[idx]->attributeTyped<Matrix>("i_intf");
    const Real p = v.cwiseProduct(i).sum();
    const Real q = quadrature(v).cwiseProduct(i).sum();
    initialLoads << data.name << ',' << (isRx(data.bus) ? "RX" : "PQ") << ','
                 << p << ',' << q << ',' << p - data.activePower << ','
                 << q - data.reactivePower << '\n';
    if (!v.allFinite() || !i.allFinite() ||
        std::abs(p - data.activePower) > 1 ||
        std::abs(q - data.reactivePower) > 1)
      throw std::runtime_error("PF-to-EMT load initialization mismatch at " +
                               String(data.name));
  }
  initialLoads.close();
  checkInitialInverters(monitors, logDir);
  SPDLOG_LOGGER_INFO(report,
                     "PF-to-EMT t=0 checks passed at all nine buses, all three "
                     "loads and {} dynamic inverters.",
                     monitors.size());

  // Inspect every integration step, independently of CSV downsampling. Stop
  // on non-finite states instead of silently writing the rest of a NaN trace.
  bool finite = true;
  UInt loadIterationLimitSteps = 0;
  Real firstLimitTime = -1;
  emt.start();
  Real time = args.timeStep;
  while (time < args.duration + DOUBLE_EPSILON) {
    const Real sampleTime = time;
    time = emt.step();
    for (auto &monitor : monitors)
      finite = monitor.sample(sampleTime,
                              args.scenario == 0 || sampleTime < stepTime) &&
               finite;
    for (const auto &node : emtNodes)
      finite = node->voltage().allFinite() && finite;
    bool iterationLimit = false;
    for (const auto &load : emtLoads) {
      iterationLimit =
          **load->attributeTyped<Int>("NIterations") >= 100 || iterationLimit;
      finite = Math::isFinite(**load->mMeasuredActivePower) &&
               Math::isFinite(**load->mMeasuredReactivePower) && finite;
    }
    for (const auto &load : measuredLoads)
      finite = (**load->attributeTyped<Matrix>("i_intf")).allFinite() && finite;
    loadIterationLimitSteps += iterationLimit;
    if (iterationLimit && firstLimitTime < 0)
      firstLimitTime = sampleTime;
    if (!finite) {
      SPDLOG_LOGGER_ERROR(
          report,
          "Non-finite EMT result at t={} s; stopping. This run is invalid.",
          sampleTime);
      break;
    }
  }
  emt.stop();
  auto networkTable = openReport(logDir, "network_summary.csv");
  networkTable << "finite,load_iteration_limit_steps,first_iteration_limit_s,"
                  "last_time_s\n"
               << finite << ',' << loadIterationLimitSteps << ','
               << firstLimitTime << ',' << time - args.timeStep << '\n';
  auto runTable = openReport(logDir, "run_summary.csv");
  runTable << "inverter,undisturbed_max_dV_pu,undisturbed_max_dP_pu,"
              "undisturbed_max_dQ_pu,undisturbed_max_df_Hz,"
              "first_deviation_s,finite,load_iteration_limit_steps,load_model,"
              "last_time_s\n";
  for (const auto &monitor : monitors) {
    runTable << monitor.component->name() << ',' << monitor.maxDV << ','
             << monitor.maxDP << ',' << monitor.maxDQ << ',' << monitor.maxDF
             << ',' << monitor.firstDeviation << ',' << finite << ','
             << loadIterationLimitSteps << ',' << loadModel << ','
             << time - args.timeStep << '\n';
    if (monitor.firstDeviation >= 0)
      SPDLOG_LOGGER_WARN(
          report,
          "{}: undisturbed deviation threshold exceeded at {} s. See "
          "run_summary.csv; this is not a quiet baseline.",
          monitor.component->name(), monitor.firstDeviation);
  }
  if (loadIterationLimitSteps > 0)
    SPDLOG_LOGGER_WARN(report,
                       "PQ-load iteration limit reached in {} steps; affected "
                       "samples are not converged.",
                       loadIterationLimitSteps);
  SPDLOG_LOGGER_INFO(report,
                     "Logs written: powerflow_summary.csv, initialization.csv, "
                     "initial_states.csv, emt.csv, run_summary.csv.");
  report->flush();
  return finite && loadIterationLimitSteps == 0 ? 0 : 2;
} catch (const std::exception &error) {
  auto log =
      Logger::get("Kenyon_error", Logger::Level::err, Logger::Level::err);
  SPDLOG_LOGGER_ERROR(log, "{}", error.what());
  return 1;
}
} // namespace KenyonSSN

#ifdef DPSIM_IEEE9_HAS_FORK
// Kenyon PSCAD controls: branch the initialized state to compare RX and PQ.
namespace KenyonTransfer {
namespace Data = CPS::CIM::Examples::Grids::IEEE9Kenyon2021;

namespace Ph3 = EMT::Ph3;
using ABC = Eigen::Vector3d;
using Node = SimNode<Real>::Ptr;

Complex power(const ABC &v, const ABC &i) {
  ABC quad(v[1] - v[2], v[2] - v[0], v[0] - v[1]);
  return {v.dot(i), quad.dot(i) / std::sqrt(3.)};
}

struct Load {
  Node bus;
  std::shared_ptr<Ph3::RXLoad> rx;
  std::shared_ptr<Ph3::PQLoad> pq;
  std::shared_ptr<Ph3::Switch> contact;
  void transfer() {
    auto measured = power(bus->voltage(), **rx->mIntfCurrent);
    **pq->mActivePower = measured.real();
    **pq->mReactivePower = measured.imag();
    contact->openSwitch();
  }
};

int simulate(CommandLineArgs &args) {
  const auto dt = args.timeStep;
  if (!(dt > 0 && dt <= .00005 && args.duration > 0 && args.sysFreq == 60.) ||
      (args.scenario != 0 && args.scenario != 1))
    throw std::invalid_argument(
        "Use 0 < dt <= 50 us, 60 Hz and scenario 0 (fork) or 1 (cold PQ).");
  bool cold = args.scenario == 1;
  const auto forkStep = std::llround(args.duration / dt);
  auto endStep = cold ? forkStep : forkStep + std::llround(.06 / dt);
  // An absolute end time can truncate the startup or vary the length of both
  // branches while keeping the same fork time and warmed inverter states.
  if (args.options.count("end_time")) {
    const Real endTime = args.getOptionReal("end_time");
    if (!Math::isFinite(endTime) || endTime < dt)
      throw std::invalid_argument(
          "end_time must cover at least one time step.");
    endStep =
        static_cast<long long>(std::floor((endTime + DOUBLE_EPSILON) / dt));
  }
  const auto warmSteps = cold ? endStep : std::min(forkStep, endStep);
  const String dir = "logs/" + args.name;
  std::filesystem::create_directories(dir);
  Logger::setLogDir(dir);
  SystemComponentList components;
  const Matrix eye = Matrix::Identity(3, 3);
  std::array<Node, 9> buses;
  for (size_t b = 0; b < buses.size(); ++b)
    buses[b] =
        SimNode<Real>::make("Bus" + std::to_string(b + 1), PhaseType::ABC);
  SystemNodeList nodes(buses.begin(), buses.end());
  // Bus 1 and bus 3 are grid-forming. Bus 2 is grid-following.
  auto gfm1 = Ph3::InverterKenyon2021::make("Kenyon1");
  auto gfl2 = Ph3::InverterKenyon2021::make("Kenyon2");
  auto gfm3 = Ph3::InverterKenyon2021::make("Kenyon3");
  gfm1->setParameters(Ph3::InverterKenyon2021::InverterType::GridForming1);
  gfl2->setParameters(Ph3::InverterKenyon2021::InverterType::GridFollowing);
  gfm3->setParameters(Ph3::InverterKenyon2021::InverterType::GridForming3);
  gfm1->connect({buses[0]});
  gfl2->connect({buses[1]});
  gfm3->connect({buses[2]});
  components = {gfm1, gfl2, gfm3};
  const std::array inverters{gfm1, gfl2, gfm3};
  Kenyon::addLinesAndTransformers(buses, components);
  std::vector<Load> loads;
  for (auto &d : Data::loads) {
    auto bus = buses[d.bus - 1];
    auto rxBus = SimNode<Real>::make(String(d.name) + "RX", PhaseType::ABC);
    nodes.push_back(rxBus);
    auto rx = Ph3::RXLoad::make(String(d.name) + "_rx");
    // Match the source fixed-load component's rated 230 kV voltage at energization.
    rx->setParameters(eye * d.activePower / 3., eye * d.reactivePower / 3.,
                      Data::nominalVoltage);
    rx->connect({rxBus});
    auto sw = Ph3::Switch::make(String(d.name) + "_transfer");
    sw->setParameters(eye * 1e12, eye * .001, !cold);
    sw->connect({bus, rxBus});
    auto pq = Ph3::PQLoad::make(String(d.name) + "_pq");
    pq->setParameters(cold ? d.activePower : 0., cold ? d.reactivePower : 0.,
                      Data::nominalVoltage);
    pq->setMaxIterations(100);
    pq->setTolerance(1e-10);
    pq->connect({bus});
    components.insert(components.end(), {rx, sw, pq});
    loads.push_back({bus, rx, pq, sw});
  }
  SystemTopology grid(60, nodes, components);
  Simulation sim(args.name, Logger::Level::off);
  sim.setSystem(grid);
  sim.setDomain(Domain::EMT);
  sim.setSolverType(Solver::Type::MNA);
  sim.doSystemMatrixRecomputation(true);
  sim.setTimeStep(dt);
  sim.setFinalTime(endStep * dt);
  sim.start();
  auto advance = [&](bool perturb) {
    **gfm1->mVoltagePerturbation = perturb ? 1e-4 : 0.;
    sim.step();
  };
  auto openTrace = [&](String path) {
    std::ofstream out(dir + "/" + path + ".csv");
    if (!out)
      throw std::runtime_error("Cannot open " + path);
    out << "time_s,relative_s";
    for (size_t b = 0; b < 9; ++b)
      out << ",V" << b + 1 << "_pu";
    for (size_t b = 0; b < 3; ++b)
      out << ",P" << b + 1 << "_MW,Q" << b + 1 << "_Mvar,f" << b + 1 << "_Hz";
    out << ",GFM1_released,GFL2_Pref_pu,GFM3_released";
    for (auto &d : Data::loads)
      out << ",Pload" << d.bus << "_MW,Qload" << d.bus << "_Mvar,iterations"
          << d.bus;
    out << '\n' << std::setprecision(14);
    return out;
  };
  auto snapshot = [&](std::ostream &out, double t, double rel) {
    out << t << ',' << rel;
    for (size_t b = 0; b < 9; ++b) {
      if (!buses[b]->voltage().allFinite())
        throw std::runtime_error("Non-finite network voltage at t=" +
                                 std::to_string(t));
      out << ',' << buses[b]->voltage().norm() / Data::nominalBusVoltages[b];
    }
    for (size_t b = 0; b < 3; ++b) {
      Complex s =
          power(buses[b]->voltage(), **inverters[b]->mIntfCurrent) * 1e-6;
      out << ',' << s.real() << ',' << s.imag() << ','
          << **inverters[b]->mFrequency;
    }
    for (const auto &inv : inverters)
      out << ',' << **inv->mControlStatus;
    for (auto &ld : loads) {
      // Both branches are referenced into the load, including the open-contact leakage.
      ABC i = **ld.pq->mIntfCurrent + **ld.rx->mIntfCurrent;
      Complex s = power(ld.bus->voltage(), i) * 1e-6;
      out << ',' << s.real() << ',' << s.imag() << ','
          << **ld.pq->attributeTyped<Int>("NIterations");
    }
    out << '\n';
  };
  auto atIterationLimit = [&]() {
    for (const auto &load : loads)
      if (**load.pq->attributeTyped<Int>("NIterations") >= 100)
        return true;
    return false;
  };
  auto trace = openTrace(cold ? "cold_PQ" : "startup_RX");
  long long stride = std::max(1LL, std::llround(.001 / dt));
  // Qualify the fork over the last quarter second, including both GFM releases.
  Eigen::Matrix<double, 9, 1> minimum = Eigen::Matrix<double, 9, 1>::Constant(
      std::numeric_limits<double>::infinity());
  Eigen::Matrix<double, 9, 1> maximum = -minimum;
  for (long long tick = 1; tick <= warmSteps; ++tick) {
    advance(false);
    if (!cold && (warmSteps - tick) * dt < .25 && tick % stride == 0) {
      Eigen::Matrix<double, 9, 1> signals;
      for (size_t b = 0; b < 3; ++b) {
        auto s =
            power(buses[b]->voltage(), **inverters[b]->mIntfCurrent) * 1e-6;
        signals[3 * b] = s.real();
        signals[3 * b + 1] = s.imag();
        signals[3 * b + 2] = **inverters[b]->mFrequency;
      }
      minimum = minimum.cwiseMin(signals);
      maximum = maximum.cwiseMax(signals);
    }
    const bool failed = atIterationLimit();
    if (tick % stride == 0 || tick == warmSteps || failed)
      snapshot(trace, tick * dt, tick * dt);
    if (failed) {
      trace.close();
      sim.stop();
      std::cout << "PQ iteration limit during energization at " << tick * dt
                << " s\n";
      return 2;
    }
  }
  trace.close();
  if (cold || endStep == warmSteps || args.duration < 5.) {
    sim.stop();
    return 0;
  }
  for (size_t b = 0; b < 3; ++b) {
    auto range = maximum - minimum;
    if (**gfm1->mControlStatus < .5 || **gfm3->mControlStatus < .5 ||
        range[3 * b] > .05 || range[3 * b + 1] > .05 || range[3 * b + 2] > .001)
      throw std::runtime_error(
          "RX startup has not settled at the requested fork time.");
  }
  // The default sequential scheduler has no worker threads. fork copies the
  // complete MNA history, controller memory and load states at the same tick.
  std::cout.flush();
  std::cerr.flush();
  pid_t child = fork();
  if (child < 0)
    throw std::runtime_error("Cannot fork warmed simulation");
  auto runBranch = [&](bool pqCase) {
    auto branch = openTrace(pqCase ? "warm_PQ" : "warm_RX");
    snapshot(branch, warmSteps * dt, 0);
    if (pqCase)
      for (auto &load : loads)
        load.transfer();
    for (long long tick = 1; tick <= endStep - warmSteps; ++tick) {
      advance(tick <= std::max(1LL, std::llround(20e-6 / dt)));
      snapshot(branch, (warmSteps + tick) * dt, tick * dt);
      if (atIterationLimit())
        break;
    }
    branch.close();
    sim.stop();
  };
  if (child == 0) {
    try {
      runBranch(true);
      _exit(EXIT_SUCCESS);
    } catch (const std::exception &error) {
      std::cerr << "Warm PQ branch: " << error.what() << '\n';
      _exit(EXIT_FAILURE);
    }
  }
  int status;
  pid_t waited;
  do {
    waited = waitpid(child, &status, 0);
  } while (waited < 0 && errno == EINTR);
  // Reap the child even if tracing the RX branch raises an exception.
  runBranch(false);
  if (waited < 0 || !WIFEXITED(status) || WEXITSTATUS(status) != 0)
    throw std::runtime_error("Warm PQ child failed");
  return 0;
}

} // namespace KenyonTransfer
#endif
} // namespace

using EPowerSim::Load;
using EPowerSim::Pulse;
using EPowerSim::Source;

const Case synGen9OrderVBR_RXLoad =
    EPowerSim::makeCase("EMT_Ph3_IEEE9_SynGen9OrderVBR_RXLoad", 20.,
                        Source::VBR9, Load::RX, Pulse::Absent);
const Case synGen9OrderVBR_PQLoad =
    EPowerSim::makeCase("EMT_Ph3_IEEE9_SynGen9OrderVBR_PQLoad", 20.,
                        Source::VBR9, Load::PQ, Pulse::Absent);
const Case synGen4OrderVBR_PQLoad =
    EPowerSim::makeCase("EMT_Ph3_IEEE9_SynGen4OrderVBR_PQLoad", 1.,
                        Source::VBR4, Load::PQ, Pulse::Absent);
const Case synGen4OrderNorton_RXLoad =
    EPowerSim::makeCase("EMT_Ph3_IEEE9_SynGen4OrderNorton_RXLoad", 20.,
                        Source::Norton4, Load::RX, Pulse::Open);
const Case synGen4OrderNorton_RXLoad_LoadStep =
    EPowerSim::makeCase("EMT_Ph3_IEEE9_SynGen4OrderNorton_RXLoad_LoadStep", 20.,
                        Source::Norton4, Load::RX, Pulse::Switched);
const Case synGen4OrderNorton_GFLLoad_LoadStep =
    EPowerSim::makeCase("EMT_Ph3_IEEE9_SynGen4OrderNorton_GFLLoad_LoadStep",
                        20., Source::Norton4, Load::GFL, Pulse::Switched);
const Case gfm_GFLLoad_LoadStep =
    EPowerSim::makeCase("EMT_Ph3_IEEE9_GFM_GFLLoad_LoadStep", 20., Source::GFM,
                        Load::GFL, Pulse::Switched);

const Case synGen4OrderVBR_AVR_Governor_RXLoad{
    "EMT_Ph3_IEEE9_SynGen4OrderVBR_AVR_Governor_RXLoad", 50e-6, 0.6, -1,
    [](CommandLineArgs &args) { return RTDS::simulate(args, false); }};
const Case synGen4OrderVBR_AVR_Governor_SSN_GFM_GFL_RXLoad{
    "EMT_Ph3_IEEE9_SynGen4OrderVBR_AVR_Governor_SSN_GFM_GFL_RXLoad", 50e-6, 0.6,
    -1, [](CommandLineArgs &args) { return RTDS::simulate(args, true); }};

const Case ssn2GFM_1GFL_RXLoad{
    "EMT_Ph3_IEEE9_SSN_2GFM_1GFL_PQLoad_or_RXLoad_RX", 20e-6, 1., 0,
    [](CommandLineArgs &args) {
      args.options["load_model"] = "RX";
      return KenyonSSN::simulate(args);
    }};
const Case ssn2GFM_1GFL_PQLoad{"EMT_Ph3_IEEE9_SSN_2GFM_1GFL_PQLoad_or_RXLoad",
                               20e-6, 1., 0, KenyonSSN::simulate};
const Case ssn2GFM_1GFL_PQLoad_LoadStep{
    "EMT_Ph3_IEEE9_SSN_2GFM_1GFL_PQLoad_or_RXLoad_PQ_LoadStep", 20e-6, 1., 1,
    KenyonSSN::simulate};
#ifdef DPSIM_IEEE9_HAS_FORK
const Case kenyon2GFM_1GFL_RXLoad_to_PQLoad{
    "EMT_Ph3_IEEE9_2GFM_1GFL_RXLoad_to_PQLoad", 20e-6, 9., 0,
    KenyonTransfer::simulate};
const Case kenyon2GFM_1GFL_ColdPQLoad{
    "EMT_Ph3_IEEE9_2GFM_1GFL_RXLoad_to_PQLoad_cold_PQ", 20e-6, 9., 1,
    KenyonTransfer::simulate};
#endif

// Keep diagnostics available to the notebook even when disabled in main().
int runSelected(int argc, char **argv) {
  const Case *cases[] = {
      &synGen9OrderVBR_RXLoad,
      &synGen4OrderNorton_RXLoad,
      &synGen4OrderNorton_RXLoad_LoadStep,
      &synGen4OrderNorton_GFLLoad_LoadStep,
      &gfm_GFLLoad_LoadStep,
      &synGen4OrderVBR_AVR_Governor_RXLoad,
      &synGen4OrderVBR_AVR_Governor_SSN_GFM_GFL_RXLoad,
      &ssn2GFM_1GFL_RXLoad,
      &synGen4OrderVBR_PQLoad,
      &synGen9OrderVBR_PQLoad,
      &ssn2GFM_1GFL_PQLoad,
      &ssn2GFM_1GFL_PQLoad_LoadStep,
#ifdef DPSIM_IEEE9_HAS_FORK
      &kenyon2GFM_1GFL_RXLoad_to_PQLoad,
      &kenyon2GFM_1GFL_ColdPQLoad,
#endif
  };
  const std::string_view option(argv[1]);
  if (argc == 2 && option == "--list") {
    for (const auto *entry : cases)
      std::cout << entry->name << '\n';
    return 0;
  }
  if (argc >= 3 && option == "--case") {
    const std::string_view name(argv[2]);
    for (const auto *entry : cases)
      if (name == entry->name)
        return entry->run(argc - 2, argv + 2);
    std::cerr << "Unknown IEEE 9-bus case: " << name << '\n';
  }
  std::cerr << "Usage: " << argv[0]
            << " [--list | --case NAME [DPSim options]]\n";
  return option == "--help" || option == "-h" ? 0 : 1;
}
} // namespace IEEE9Validation

int main(int argc, char **argv) {
  using namespace IEEE9Validation;
  if (argc > 1)
    return runSelected(argc, argv);

  int status = 0;
  auto run = [&](const Case &validationCase) {
    const int result = validationCase.run();
    if (result != 0)
      status = result;
  };

  // Selection required complete, finite traces and converged iterations.
  // Bus voltages had to stay within 0.10 pu of their PF values, and source
  // and PLL frequencies within 1 Hz of 60 Hz. Over the final 10% of each
  // run the respective limits were 0.05 pu and 0.2 Hz.
  run(synGen9OrderVBR_RXLoad);
  run(synGen4OrderNorton_RXLoad);
  run(synGen4OrderNorton_RXLoad_LoadStep);
  run(synGen4OrderNorton_GFLLoad_LoadStep);
  // run(gfm_GFLLoad_LoadStep);
  // run(synGen4OrderVBR_AVR_Governor_RXLoad);
  // run(synGen4OrderVBR_AVR_Governor_SSN_GFM_GFL_RXLoad);
  // run(ssn2GFM_1GFL_RXLoad);

  // PQ corrector reached 30 iterations at 21.45 ms (4th order) and 27.05 ms (9th order).
  // run(synGen4OrderVBR_PQLoad);
  // run(synGen9OrderVBR_PQLoad);

  // SSN PQ reaches 100 iterations at 22.6 ms, before the optional load step at 0.5 s.
  // run(ssn2GFM_1GFL_PQLoad);
  // run(ssn2GFM_1GFL_PQLoad_LoadStep);

#ifdef DPSIM_IEEE9_HAS_FORK
  // After RX startup, RX completes 60 ms and PQ reaches its limit after 26.6 ms.
  // run(kenyon2GFM_1GFL_RXLoad_to_PQLoad);
  // Cold PQ reaches the iteration limit on the first 20 us step.
  // run(kenyon2GFM_1GFL_ColdPQLoad);
#endif
  return status;
}
