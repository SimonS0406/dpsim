// SPDX-License-Identifier: MPL-2.0

#include <dpsim-models/EMT/EMT_Ph3_SynchronGenerator4OrderEPowerSim.h>

#include <algorithm>
#include <cmath>
#include <complex>
#include <stdexcept>
#include <string>

using namespace CPS;
using Generator = EMT::Ph3::SynchronGenerator4OrderEPowerSim;

Generator::SynchronGenerator4OrderEPowerSim(String uid, String name,
                                            Logger::Level logLevel)
    : MNASimPowerComp<Real>(uid, name, true, true, logLevel),
      mDelta(mAttributes->create<Real>("delta", 0.0)),
      mOmega(mAttributes->create<Real>("omega", 0.0)),
      mSpeed(mAttributes->create<Real>("w_r", 1.0)),
      mEdPrime(mAttributes->create<Real>("ed_prime", 0.0)),
      mEqPrime(mAttributes->create<Real>("eq_prime", 0.0)),
      mMechanicalTorque(mAttributes->createDynamic<Real>("tau_m")),
      mFieldVoltage(mAttributes->createDynamic<Real>("vf")),
      mActivePower(mAttributes->create<Real>("p", 0.0)),
      mReactivePower(mAttributes->create<Real>("q", 0.0)) {
  mPhaseType = PhaseType::ABC;
  setTerminalNumber(1);

  **mIntfVoltage = Abc::Zero();
  **mIntfCurrent = Abc::Zero();

  **mMechanicalTorque = 0.0;
  **mFieldVoltage = 0.0;

  mNumIter = mAttributes->create<Int>("NIterations", 0);
  mTolerance = 1e-12;
  mMaxIter = 30;
}

Generator::SynchronGenerator4OrderEPowerSim(String name, Logger::Level logLevel)
    : SynchronGenerator4OrderEPowerSim(name, name, logLevel) {}

void Generator::setParameters(Real nominalPower, Real nominalVoltage,
                              Real frequency, Real Rs, Real Xd, Real Xq,
                              Real XdPrime, Real XqPrime, Real Td0Prime,
                              Real Tq0Prime, Real H, Real D,
                              Real shuntSusceptance) {

  for (Real value : {nominalPower, nominalVoltage, frequency, Xd, Xq, XdPrime,
                     XqPrime, Td0Prime, Tq0Prime, H}) {
    if (!std::isfinite(value) || value <= 0) {
      throw std::invalid_argument(
          "EPowerSim machine: bases, reactances, time "
          "constants and H must be positive and finite.");
    }
  }

  if (!std::isfinite(Rs) || Rs < 0 || !std::isfinite(D) || D < 0 ||
      !std::isfinite(shuntSusceptance) || Xd < XdPrime || Xq < XqPrime) {
    throw std::invalid_argument("EPowerSim machine: invalid Rs, D, shunt or "
                                "transient reactance.");
  }

  mNominalPower = nominalPower;
  mNominalVoltage = nominalVoltage;
  mFrequency = frequency;

  mOmegaS = 2.0 * PI * frequency;

  mBaseV = RMS3PH_TO_PEAK1PH * nominalVoltage;
  mBaseI = RMS3PH_TO_PEAK1PH * nominalPower / nominalVoltage;
  mBaseZ = nominalVoltage * nominalVoltage / nominalPower;

  mRs = Rs;
  mXd = Xd;
  mXq = Xq;

  mXdPrime = XdPrime;
  mXqPrime = XqPrime;

  mTd0Prime = Td0Prime;
  mTq0Prime = Tq0Prime;

  mH = H;
  mD = D;
  mShunt = shuntSusceptance;

  // Inverse of the algebraic stator impedance matrix:
  //
  // [ Rs, -Xq' ]^-1
  // [ Xd', Rs  ]
  //
  // Maps the dq voltage difference to stator current.

  mStatorAdmittance << Rs, XqPrime, -XdPrime, Rs;

  mStatorAdmittance /= Rs * Rs + XdPrime * XqPrime;

  mParametersSet = true;
}

void Generator::setInitialValues(Complex power, Complex voltage) {

  if (!std::isfinite(power.real()) || !std::isfinite(power.imag()) ||
      !std::isfinite(voltage.real()) || !std::isfinite(voltage.imag()) ||
      std::abs(voltage) == 0) {
    throw std::invalid_argument(
        "EPowerSim machine: invalid initial P/Q or voltage.");
  }

  mInitialPower = power;
  mInitialVoltage = voltage;
  mInitialValuesSet = true;
}

SimPowerComp<Real>::Ptr Generator::clone(String name) {

  auto copy = Generator::make(name, mLogLevel);

  if (mParametersSet) {
    copy->setParameters(mNominalPower, mNominalVoltage, mFrequency, mRs, mXd,
                        mXq, mXdPrime, mXqPrime, mTd0Prime, mTq0Prime, mH, mD,
                        mShunt);
  }

  if (mInitialValuesSet) {
    copy->setInitialValues(mInitialPower, mInitialVoltage);
  }

  copy->setTolerance(mTolerance);
  copy->setMaxIterations(mMaxIter);

  return copy;
}

Generator::Park Generator::park(Real delta, Real time) const {

  Park result;

  const Real theta = delta + mOmegaS * time - PI / 2.0;

  for (Int phase = 0; phase < 3; ++phase) {
    const Real angle = theta - phase * 2.0 * PI / 3.0;

    result(0, phase) = (2.0 / 3.0) * std::cos(angle);
    result(1, phase) = -(2.0 / 3.0) * std::sin(angle);
  }

  return result;
}

Generator::Dq Generator::statorCurrent(const State &state,
                                       const Dq &voltage) const {

  return mStatorAdmittance * (state.tail<2>() - voltage);
}

Generator::State Generator::derivative(const State &state, const Abc &voltage,
                                       Real time) const {

  const Dq v = park(state(0), time) * voltage / mBaseV;
  const Dq i = statorCurrent(state, v);

  const Real torque =
      state(2) * i(0) + state(3) * i(1) + (mXqPrime - mXdPrime) * i(0) * i(1);

  State dx;

  dx << state(1) - mOmegaS,

      mOmegaS / (2.0 * mH) *
          (**mMechanicalTorque - torque - mD * (state(1) - mOmegaS)),

      ((mXq - mXqPrime) * i(1) - state(2)) / mTq0Prime,

      (**mFieldVoltage - (mXd - mXdPrime) * i(0) - state(3)) / mTd0Prime;

  return dx;
}

Generator::Abc Generator::terminalCurrent(const State &state,
                                          const Abc &voltage, Real time) const {

  const Park transform = park(state(0), time);
  const Dq v = transform * voltage / mBaseV;

  Dq i = statorCurrent(state, v);

  // Machine current = network injection + j Y_n voltage.
  i(0) += mShunt * v(1);
  i(1) -= mShunt * v(0);

  return 1.5 * transform.transpose() * i * mBaseI;
}

void Generator::initializeFromNodesAndTerminals(Real frequency) {

  if (!mParametersSet) {
    throw std::logic_error("EPowerSim machine: call setParameters first.");
  }

  if (std::abs(frequency - mFrequency) > 1e-9 * mFrequency) {
    throw std::invalid_argument(
        "EPowerSim machine and network frequency differ.");
  }

  if (!mInitialValuesSet) {
    setInitialValues(-terminal(0)->singlePower(), initialSingleVoltage(0));
  }

  const Complex v = mInitialVoltage / mNominalVoltage;

  const Complex current =
      std::conj(mInitialPower / mNominalPower / v) + Complex(0, mShunt) * v;

  const Real delta = std::arg(v + Complex(mRs, mXq) * current);

  const Complex rotation = std::polar(1.0, PI / 2.0 - delta);

  const Complex vdq = v * rotation;
  const Complex idq = current * rotation;

  mState << delta, mOmegaS,
      vdq.real() + mRs * idq.real() - mXqPrime * idq.imag(),
      vdq.imag() + mRs * idq.imag() + mXdPrime * idq.real();

  **mFieldVoltage = mState(3) + (mXd - mXdPrime) * idq.real();

  **mMechanicalTorque = mState(2) * idq.real() + mState(3) * idq.imag() +
                        (mXqPrime - mXdPrime) * idq.real() * idq.imag();

  for (Int phase = 0; phase < 3; ++phase) {
    mVoltage(phase) =
        mBaseV * (v * std::polar(1.0, -phase * 2.0 * PI / 3.0)).real();
  }

  **mIntfVoltage = mVoltage;
  **mIntfCurrent = terminalCurrent(mState, mVoltage, 0);

  mLastDerivative = derivative(mState, mVoltage, 0);

  publishState();
}

void Generator::publishState() {

  **mDelta = mState(0);
  **mOmega = mState(1);
  **mSpeed = mState(1) / mOmegaS;

  **mEdPrime = mState(2);
  **mEqPrime = mState(3);

  **mActivePower = (**mIntfVoltage).cwiseProduct(**mIntfCurrent).sum();

  Abc quadrature;

  quadrature << mVoltage(1) - mVoltage(2), mVoltage(2) - mVoltage(0),
      mVoltage(0) - mVoltage(1);

  **mReactivePower =
      quadrature.cwiseProduct(**mIntfCurrent).sum() / std::sqrt(3.0);
}

void Generator::updateNortonMatrix() {

  const Park transform = park(mState(0), mStepTime);

  Eigen::Matrix<Real, 2, 2> admittance = mStatorAdmittance;

  admittance(0, 1) -= mShunt;
  admittance(1, 0) += mShunt;

  mConductance = 1.5 * transform.transpose() * admittance * transform / mBaseZ;

  mNortonSource = 1.5 * transform.transpose() * mStatorAdmittance *
                  mState.tail<2>() * mBaseI;
}

void Generator::mnaCompInitialize(Real /*omega*/, Real timeStep,
                                  Attribute<Matrix>::Ptr /*leftVector*/) {

  if (!std::isfinite(timeStep) || timeStep <= 0 || !std::isfinite(mTolerance) ||
      mTolerance <= 0 || mMaxIter < 1) {
    throw std::invalid_argument(
        "EPowerSim machine: invalid step or iteration settings.");
  }

  updateMatrixNodeIndices();

  mTimeStep = timeStep;
  mStepTime = 0;

  // Register all potentially varying MNA entries.
  mVariableSystemMatrixEntries.clear();

  if (terminalNotGrounded(0)) {
    for (UInt row = 0; row < 3; ++row) {
      for (UInt col = 0; col < 3; ++col) {
        mVariableSystemMatrixEntries.emplace_back(matrixNodeIndex(0, row),
                                                  matrixNodeIndex(0, col));
      }
    }
  }

  updateNortonMatrix();
}

void Generator::mnaCompApplySystemMatrixStamp(SparseMatrixRow &systemMatrix) {

  if (terminalNotGrounded(0)) {
    MNAStampUtils::stamp3x3ConductanceMatrixNodeToGround(
        mConductance, systemMatrix, matrixNodeIndex(0), mSLog);
  }
}

// Sparse RHS stamping for the current MNA interface.
void Generator::mnaCompApplyRightSideVectorStamp(RhsVector &rightVector) {

  rightVector.setZero();

  if (terminalNotGrounded(0)) {
    for (UInt phase = 0; phase < 3; ++phase) {
      rightVector.coeffRef(matrixNodeIndex(0, phase), 0) = mNortonSource(phase);
    }
  }
}

void Generator::mnaCompPreStep(Real time, Int /*timeStepCount*/) {

  mStepTime = time;
  **mNumIter = 0;

  mPreviousState = mState;
  mPreviousDerivative = mLastDerivative;

  // Trapezoidal predictor.
  mState = mPreviousState + mTimeStep * mPreviousDerivative;

  updateNortonMatrix();

  mnaCompApplyRightSideVectorStamp(**mRightVector);
}

void Generator::updateVoltage(const Matrix &leftVector) {

  mVoltage.setZero();

  if (terminalNotGrounded(0)) {
    for (UInt phase = 0; phase < 3; ++phase) {
      mVoltage(phase) =
          Math::realFromVectorElement(leftVector, matrixNodeIndex(0, phase));
    }
  }
}

void Generator::correctorStep() {

  ++**mNumIter;

  // Implicit trapezoidal correction.
  mState = mPreviousState +
           0.5 * mTimeStep *
               (mPreviousDerivative + derivative(mState, mVoltage, mStepTime));

  // Keep the conductance matrix fixed during the
  // same-step iterations. Update the nonlinear RHS.
  mNortonSource =
      terminalCurrent(mState, mVoltage, mStepTime) + mConductance * mVoltage;

  mnaCompApplyRightSideVectorStamp(**mRightVector);
}

bool Generator::requiresIteration() {

  State stateError =
      mState - mPreviousState -
      0.5 * mTimeStep *
          (mPreviousDerivative + derivative(mState, mVoltage, mStepTime));

  // Normalize angular speed error.
  stateError(1) /= mOmegaS;

  const Abc currentError = (terminalCurrent(mState, mVoltage, mStepTime) -
                            (mNortonSource - mConductance * mVoltage)) /
                           mBaseI;

  if (!stateError.allFinite() || !currentError.allFinite()) {
    throw std::runtime_error(name() +
                             ": non-finite EPowerSim machine iterate.");
  }

  const Real residual = std::max(stateError.cwiseAbs().maxCoeff(),
                                 currentError.cwiseAbs().maxCoeff());

  if (residual <= mTolerance) {
    return false;
  }

  if (**mNumIter >= mMaxIter) {
    throw std::runtime_error(name() +
                             ": EPowerSim machine corrector did not "
                             "converge at t=" +
                             std::to_string(mStepTime) +
                             "; residual=" + std::to_string(residual));
  }

  return true;
}

void Generator::mnaCompPostStep(Real time, Int /*timeStepCount*/,
                                Attribute<Matrix>::Ptr &leftVector) {

  updateVoltage(**leftVector);

  **mIntfVoltage = mVoltage;

  **mIntfCurrent = mNortonSource - mConductance * mVoltage;

  mLastDerivative = derivative(mState, mVoltage, time);

  publishState();
}

void Generator::mnaCompAddPreStepDependencies(
    AttributeBase::List &prevStepDependencies,
    AttributeBase::List &attributeDependencies,
    AttributeBase::List &modifiedAttributes) {

  prevStepDependencies.push_back(mIntfVoltage);

  attributeDependencies.push_back(mMechanicalTorque);
  attributeDependencies.push_back(mFieldVoltage);

  modifiedAttributes.push_back(mRightVector);
  modifiedAttributes.push_back(mNumIter);
}

void Generator::mnaCompAddPostStepDependencies(
    AttributeBase::List & /*prevStepDependencies*/,
    AttributeBase::List &attributeDependencies,
    AttributeBase::List &modifiedAttributes,
    Attribute<Matrix>::Ptr &leftVector) {

  attributeDependencies.push_back(leftVector);

  modifiedAttributes.insert(modifiedAttributes.end(),
                            {mIntfVoltage, mIntfCurrent, mDelta, mOmega, mSpeed,
                             mEdPrime, mEqPrime, mActivePower, mReactivePower});
}
