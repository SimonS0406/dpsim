// SPDX-License-Identifier: MPL-2.0

#pragma once

#include <array>
#include <dpsim-models/CompositePowerComp.h>
#include <dpsim-models/EMT/EMT_Ph3_Capacitor.h>
#include <dpsim-models/EMT/EMT_Ph3_ControlledVoltageSource.h>
#include <dpsim-models/EMT/EMT_Ph3_Inductor.h>
#include <dpsim-models/EMT/EMT_Ph3_Switch.h>
#include <memory>

namespace CPS {
namespace EMT {
namespace Ph3 {

/// Inverter controls and LCL filter from Kenyon et al.'s 2021 PSCAD project.
/// The three variants retain the published instance parameters and startup
/// sequences. Controllers exchange measurements once per EMT step in kV/kA.
/// The controls are implemented in C++. The nominal frequency is 60 Hz.
/// Interface current and total three-phase P/Q are positive into the grid.
class InverterKenyon2021 : public CompositePowerComp<Real>,
                           public MNAVariableCompInterface,
                           public SharedFactory<InverterKenyon2021> {
public:
  enum class InverterType {
    GridForming1 = 1,
    GridFollowing = 2,
    GridForming3 = 3,
  };

  /// Instantaneous generated active power [W].
  const Attribute<Real>::Ptr mActivePower;
  /// Instantaneous generated reactive power [var].
  const Attribute<Real>::Ptr mReactivePower;
  /// Controller frequency measurement [Hz].
  const Attribute<Real>::Ptr mFrequency;
  /// GFM release flag or GFL active-power reference [pu].
  const Attribute<Real>::Ptr mControlStatus;
  /// Relative bridge-voltage perturbation, applied after the controller.
  const Attribute<Real>::Ptr mVoltagePerturbation;

  InverterKenyon2021(String uid, String name,
                     Logger::Level logLevel = Logger::Level::off);
  InverterKenyon2021(String name, Logger::Level logLevel = Logger::Level::off);
  ~InverterKenyon2021() override;

  void setParameters(InverterType type);
  SimPowerComp<Real>::Ptr clone(String name) override;
  void createSubComponents() override;
  void initializeParentFromNodesAndTerminals(Real frequency) override;

  void mnaCompInitialize(Real omega, Real timeStep,
                         Attribute<Matrix>::Ptr leftVector) override;
  void mnaParentPreStep(Real time, Int timeStepCount) override;
  void mnaParentPostStep(Real time, Int timeStepCount,
                         Attribute<Matrix>::Ptr &leftVector) override;
  void mnaParentAddPreStepDependencies(
      AttributeBase::List &prevStepDependencies,
      AttributeBase::List &attributeDependencies,
      AttributeBase::List &modifiedAttributes) override;
  void
  mnaParentAddPostStepDependencies(AttributeBase::List &prevStepDependencies,
                                   AttributeBase::List &attributeDependencies,
                                   AttributeBase::List &modifiedAttributes,
                                   Attribute<Matrix>::Ptr &leftVector) override;
  Bool hasParameterChanged() override;

protected:
  void control(Real time);

  InverterType mInverterType = InverterType::GridForming1;
  Real mTimeStep = 20e-6;
  struct Controller;
  std::unique_ptr<Controller> mController;
  SimNode::Ptr mBridgeNode, mFilterNode, mPccInside;
  std::shared_ptr<ControlledVoltageSource> mSubVoltageSource;
  std::shared_ptr<Inductor> mSubFilterInductor, mSubCouplingInductor;
  std::shared_ptr<Capacitor> mSubCapacitor;
  std::vector<std::pair<Int, std::shared_ptr<Switch>>> mBreakers;
  Eigen::Matrix<Real, 3, 7> mPorts = Eigen::Matrix<Real, 3, 7>::Zero();
  Eigen::Vector3d mCommand = Eigen::Vector3d::Zero();
  std::array<Real, 6> mPassives{};
  std::array<Real, 36> mContacts{};
  std::array<Real, 4> mReport{};
};

} // namespace Ph3
} // namespace EMT
} // namespace CPS
