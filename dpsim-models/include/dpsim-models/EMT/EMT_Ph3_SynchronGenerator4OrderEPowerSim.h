// SPDX-License-Identifier: MPL-2.0

#pragma once

#include <memory>

#include <dpsim-models/MNASimPowerComp.h>
#include <dpsim-models/Solver/MNASyncGenInterface.h>
#include <dpsim-models/Solver/MNAVariableCompInterface.h>

namespace CPS {
namespace EMT {
namespace Ph3 {

/// Four-state machine equations of ePowerSim.jl SM_2axis_cb_v6.
///
/// The algebraic dq stator equations are connected to instantaneous
/// abc voltages. This model injects no zero-sequence current and
/// introduces no subtransient or stator-flux states.
///
/// Delta is relative to the nominal-frequency reference.
/// Omega is in rad/s.
/// Current is positive out of the machine.
/// P/Q are total three-phase powers.
///
/// Uses implicit trapezoidal integration with same-step MNA correction.
class SynchronGenerator4OrderEPowerSim
    : public MNASimPowerComp<Real>,
      public MNASyncGenInterface,
      public MNAVariableCompInterface,
      public SharedFactory<SynchronGenerator4OrderEPowerSim> {
public:
  using Ptr = std::shared_ptr<SynchronGenerator4OrderEPowerSim>;

  // State and output attributes
  const Attribute<Real>::Ptr mDelta;
  const Attribute<Real>::Ptr mOmega;
  const Attribute<Real>::Ptr mSpeed;
  const Attribute<Real>::Ptr mEdPrime;
  const Attribute<Real>::Ptr mEqPrime;

  // Control inputs
  const Attribute<Real>::Ptr mMechanicalTorque;
  const Attribute<Real>::Ptr mFieldVoltage;

  // Power outputs
  const Attribute<Real>::Ptr mActivePower;
  const Attribute<Real>::Ptr mReactivePower;

  SynchronGenerator4OrderEPowerSim(String uid, String name,
                                   Logger::Level logLevel = Logger::Level::off);

  SynchronGenerator4OrderEPowerSim(String name,
                                   Logger::Level logLevel = Logger::Level::off);

  void setParameters(Real nominalPower, Real nominalVoltage, Real frequency,
                     Real Rs, Real Xd, Real Xq, Real XdPrime, Real XqPrime,
                     Real Td0Prime, Real Tq0Prime, Real H, Real D,
                     Real shuntSusceptance = 0.0);

  void setInitialValues(Complex power, Complex voltage);

  SimPowerComp<Real>::Ptr clone(String name) override;

  void initializeFromNodesAndTerminals(Real frequency) override;

  // MNA component interface
  void mnaCompInitialize(Real omega, Real timeStep,
                         Attribute<Matrix>::Ptr leftVector) override;

  void mnaCompApplySystemMatrixStamp(SparseMatrixRow &systemMatrix) override;

  void mnaCompApplyRightSideVectorStamp(RhsVector &rightVector) override;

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

  // Variable system matrix interface
  Bool hasParameterChanged() override { return true; }

  Bool hasContinuouslyChangingSystemMatrix() const override { return true; }

  // Iterative synchronous-generator interface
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

  // Nominal values
  Real mNominalPower = 0.0;
  Real mNominalVoltage = 0.0;
  Real mFrequency = 0.0;

  Real mOmegaS = 0.0;
  Real mBaseV = 0.0;
  Real mBaseI = 0.0;
  Real mBaseZ = 0.0;

  // Machine parameters
  Real mRs = 0.0;
  Real mXd = 0.0;
  Real mXq = 0.0;
  Real mXdPrime = 0.0;
  Real mXqPrime = 0.0;
  Real mTd0Prime = 0.0;
  Real mTq0Prime = 0.0;
  Real mH = 0.0;
  Real mD = 0.0;
  Real mShunt = 0.0;

  // Simulation timing
  Real mTimeStep = 0.0;
  Real mStepTime = 0.0;

  // Initialization
  bool mParametersSet = false;
  bool mInitialValuesSet = false;

  Complex mInitialPower = 0.0;
  Complex mInitialVoltage = 0.0;

  // Integration states
  State mState = State::Zero();
  State mPreviousState = State::Zero();
  State mPreviousDerivative = State::Zero();
  State mLastDerivative = State::Zero();

  // Terminal quantities
  Abc mVoltage = Abc::Zero();
  Abc mNortonSource = Abc::Zero();

  // Electrical matrices
  Eigen::Matrix<Real, 2, 2> mStatorAdmittance =
      Eigen::Matrix<Real, 2, 2>::Zero();

  Eigen::Matrix<Real, 3, 3> mConductance = Eigen::Matrix<Real, 3, 3>::Zero();
};

} // namespace Ph3
} // namespace EMT
} // namespace CPS
