// SPDX-License-Identifier: MPL-2.0

#pragma once

#include <dpsim-models/MNASimPowerComp.h>
#include <dpsim-models/Solver/MNASyncGenInterface.h>
#include <dpsim-models/Solver/MNAVariableCompInterface.h>

namespace CPS {
namespace EMT {
namespace Ph3 {

/// Four-state machine equations of ePowerSim.jl SM_2axis_cb_v6.
/// Source: DSI-NRF-PENO/ePowerSim.jl, commit
/// 9e64b72b2fdff2d072a715ed1bdd2bdd06db1586,
/// network_current_SM_2axis_cb_v6! in sd-dynamics-node-components-structure.jl.
///
/// The original algebraic dq stator equations are connected to instantaneous
/// abc voltages. This adapter is intended for balanced EMT networks; it injects
/// no zero-sequence current and adds no subtransient or stator-flux states.
/// Delta is relative to the nominal-frequency reference; omega is in rad/s.
/// Current is positive OUT of the machine. P/Q are total three-phase powers.
/// Uses implicit trapezoidal integration with same-step MNA correction.
/// Excitation and mechanical torque are inputs, not built-in AVR/governor models.
class SynchronGenerator4OrderEPowerSim
    : public MNASimPowerComp<Real>,
      public MNASyncGenInterface,
      public MNAVariableCompInterface,
      public SharedFactory<SynchronGenerator4OrderEPowerSim> {
public:
  using Ptr = std::shared_ptr<SynchronGenerator4OrderEPowerSim>;

  const Attribute<Real>::Ptr mDelta;
  const Attribute<Real>::Ptr mOmega;
  const Attribute<Real>::Ptr mSpeed;
  const Attribute<Real>::Ptr mEdPrime;
  const Attribute<Real>::Ptr mEqPrime;
  /// Source input tau_m [pu]. Initialized to electrical air-gap torque.
  const Attribute<Real>::Ptr mMechanicalTorque;
  /// Source input vf [pu]. Initialized to the field voltage at the PF point.
  const Attribute<Real>::Ptr mFieldVoltage;
  const Attribute<Real>::Ptr mActivePower;
  const Attribute<Real>::Ptr mReactivePower;

  SynchronGenerator4OrderEPowerSim(String uid, String name,
                                   Logger::Level logLevel = Logger::Level::off);
  SynchronGenerator4OrderEPowerSim(String name,
                                   Logger::Level logLevel = Logger::Level::off);

  /// S is total three-phase VA; U is line-to-line RMS V; f is Hz.
  /// Rs and X are on this S/U base. H and open-circuit time constants are s.
  /// D multiplies (omega - omega_s) in rad/s, exactly as in ePowerSim.
  /// Y_n is the optional source-model shunt susceptance in pu (default zero).
  void setParameters(Real nominalPower, Real nominalVoltage, Real frequency,
                     Real Rs, Real Xd, Real Xq, Real XdPrime, Real XqPrime,
                     Real Td0Prime, Real Tq0Prime, Real H, Real D,
                     Real shuntSusceptance = 0.0);
  /// Generator injection [W+jvar] and line-to-line RMS voltage phasor [V].
  /// Without this call, initialization uses the connected PF terminal data.
  void setInitialValues(Complex power, Complex voltage);
  SimPowerComp<Real>::Ptr clone(String name) override;
  void initializeFromNodesAndTerminals(Real frequency) override;

  void mnaCompInitialize(Real omega, Real timeStep,
                         Attribute<Matrix>::Ptr leftVector) override;
  void mnaCompApplySystemMatrixStamp(SparseMatrixRow &systemMatrix) override;
  void mnaCompApplyRightSideVectorStamp(Matrix &rightVector) override;
  void mnaCompPreStep(Real time, Int timeStepCount) override;
  void mnaCompPostStep(Real time, Int timeStepCount,
                       Attribute<Matrix>::Ptr &leftVector) override;
  void mnaCompAddPreStepDependencies(
      AttributeBase::List &prevStepDependencies,
      AttributeBase::List &attributeDependencies,
      AttributeBase::List &modifiedAttributes) override;
  void
  mnaCompAddPostStepDependencies(AttributeBase::List &prevStepDependencies,
                                 AttributeBase::List &attributeDependencies,
                                 AttributeBase::List &modifiedAttributes,
                                 Attribute<Matrix>::Ptr &leftVector) override;
  Bool hasParameterChanged() override { return true; }
  void updateVoltage(const Matrix &leftVector) override;
  void correctorStep() override;
  bool requiresIteration() override;

private:
  using State = Eigen::Matrix<Real, 4, 1>;
  using Dq = Eigen::Matrix<Real, 2, 1>;
  using Abc = Eigen::Matrix<Real, 3, 1>;
  using Park = Eigen::Matrix<Real, 2, 3>;
  Park park(Real delta, Real time) const;
  Dq statorCurrent(const State &state, const Dq &voltage) const;
  State derivative(const State &state, const Abc &voltage, Real time) const;
  Abc terminalCurrent(const State &state, const Abc &voltage, Real time) const;
  void updateNortonMatrix();
  void publishState();

  Real mNominalPower = 0, mNominalVoltage = 0, mFrequency = 0;
  Real mOmegaS = 0, mBaseV = 0, mBaseI = 0, mBaseZ = 0;
  Real mRs = 0, mXd = 0, mXq = 0, mXdPrime = 0, mXqPrime = 0;
  Real mTd0Prime = 0, mTq0Prime = 0, mH = 0, mD = 0, mShunt = 0;
  Real mTimeStep = 0, mStepTime = 0;
  bool mInitialValuesSet = false;
  Complex mInitialPower = 0, mInitialVoltage = 0;
  State mState = State::Zero(), mPreviousState = State::Zero();
  State mPreviousDerivative = State::Zero(), mLastDerivative = State::Zero();
  Abc mVoltage = Abc::Zero(), mNortonSource = Abc::Zero();
  Eigen::Matrix<Real, 2, 2> mStatorAdmittance;
  Eigen::Matrix<Real, 3, 3> mConductance = Eigen::Matrix<Real, 3, 3>::Zero();
};

} // namespace Ph3
} // namespace EMT
} // namespace CPS
