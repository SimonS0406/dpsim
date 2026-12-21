// SPDX-License-Identifier: MPL-2.0

#include <dpsim-models/EMT/EMT_Ph3_InverterKenyon2021.h>
#include <dpsim-models/EMT/EMT_Ph3_Resistor.h>

#include <algorithm>
#include <cmath>
#include <stdexcept>

using namespace CPS;

// Native port of the three fixed controller configurations in
// Kenyon's 9_Bus_Zero_Inertia PSCAD project. Electrical measurements are kV/kA.
// Each instance owns its sampled signals and trapezoidal integration history.
struct EMT::Ph3::InverterKenyon2021::Controller {
  using Ports = Eigen::Matrix<Real, 3, 7>;
  struct ControlState {
    Real value = 0;
    Real previousInput = 0;
  };
  Real time = 0, step = 20e-6;
  bool first = true;
  Eigen::Vector3d bridge = Eigen::Vector3d::Zero();
  std::array<Real, 6> passives{};
  std::array<Real, 36> contacts{};
  std::array<Real, 4> reported{};

  // Trapezoidal blocks preserve the sampled-control semantics of the source project.
  static Real limit(Real value, Real lower, Real upper) {
    return std::max(lower, std::min(upper, value));
  }
  Real lag(ControlState &state, Real input, Real tau, Real initial = 0,
           Real lower = -1e20, Real upper = 1e20) {
    if (first)
      state.value = initial;
    else if (tau > 0)
      state.value = ((2 * tau - step) * state.value +
                     step * (input + state.previousInput)) /
                    (2 * tau + step);
    else
      state.value = input;
    state.previousInput = input;
    return limit(state.value, lower, upper);
  }
  Real integrate(ControlState &state, Real input, Real lower, Real upper,
                 Real reset = 0) {
    if (first)
      state.value = 0;
    else
      state.value = limit(
          state.value + step * (input + state.previousInput) / 2, lower, upper);
    if (reset != 0)
      state.value = 0;
    state.previousInput = input;
    return state.value;
  }
  Real limitedPI(ControlState &state, Real input, Real kp, Real integralTime,
                 Real lower, Real upper) {
    const Real proportional = kp * input;
    if (first)
      state.value = 0;
    else if (integralTime > 0)
      state.value = limit(state.value + step * kp / integralTime *
                                            (input + state.previousInput) / 2,
                          lower - proportional, upper - proportional);
    state.previousInput = input;
    return limit(proportional + state.value, lower, upper);
  }
  Real hold(ControlState &state, Real input, Real released) {
    if (released != 1)
      state.value = input;
    return state.value;
  }
  Real sample(ControlState &state, Real input, Real rate) {
    if (first || std::floor(time * rate) > std::floor((time - step) * rate))
      state.value = input;
    return state.value;
  }
  Real timer(ControlState &state, Real delay, Real input) {
    state.value = input > 0 ? state.value + step : 0;
    return input > 0 && state.value >= delay;
  }
  static Eigen::Vector3d toDq(const Eigen::Vector3d &abc, Real angle) {
    Eigen::Vector3d cosine, sine;
    const std::array<Real, 3> offsets{0, -2 * PI / 3, 2 * PI / 3};
    for (Int phase = 0; phase < 3; ++phase) {
      const Real phaseAngle = angle + offsets[phase];
      cosine(phase) = std::cos(phaseAngle);
      sine(phase) = std::sin(phaseAngle);
    }
    return {2.0 / 3.0 * abc.dot(cosine), 2.0 / 3.0 * abc.dot(sine),
            abc.sum() / 3.0};
  }
  static Eigen::Vector3d toAbc(const Eigen::Vector3d &dq, Real angle) {
    Eigen::Vector3d result;
    const std::array<Real, 3> offsets{0, -2 * PI / 3, 2 * PI / 3};
    for (Int phase = 0; phase < 3; ++phase) {
      const Real phaseAngle = angle + offsets[phase];
      result(phase) =
          std::cos(phaseAngle) * dq(0) + std::sin(phaseAngle) * dq(1) + dq(2);
    }
    return result;
  }
  void advance(Int variant, Real t, Real h, const Ports &ports) {
    if (t == 0)
      *this = Controller();
    time = t;
    step = h;
    first = t == 0;
    switch (variant) {
    case 1:
      advanceGridForming1(ports);
      break;
    case 2:
      advanceGridFollowing(ports);
      break;
    case 3:
      advanceGridForming3(ports);
      break;
    }
  }
  void feedback(Int variant, Real t, Real h, const Ports &ports) {
    time = t;
    step = h;
    first = t == 0;
    switch (variant) {
    case 1:
      feedbackGridForming1(ports);
      break;
    case 2:
      feedbackGridFollowing(ports);
      break;
    case 3:
      feedbackGridForming3(ports);
      break;
    }
  }

  struct GridForming1State {
    Real pllAngle = 0;
    Real controlAngle = 0;
    Real activePower = 0;
    Real gridVoltageD = 0;
    Real gridVoltageQ = 0;
    Real gridCurrentD = 0;
    Real currentReferenceD = 0;
    Real voltageMagnitude = 0;
    ControlState pllVoltageFilter;
    ControlState pllErrorIntegral;
    ControlState pllAngleIntegral;
    ControlState secondaryFrequencyFilter;
    ControlState secondaryIntegral;
    ControlState secondarySample;
    ControlState maximumPowerLimiter;
    ControlState activePowerFilter;
    ControlState activePowerAtRelease;
    ControlState minimumPowerLimiter;
    ControlState controlAngleIntegral;
    ControlState reactivePowerFilter;
    ControlState reactivePowerAtRelease;
    ControlState avrIntegral;
    ControlState reactiveDroopFilter;
    ControlState voltageAtRelease;
    ControlState virtualVoltageDFilter;
    ControlState virtualVoltageQFilter;
    ControlState reactiveVoltageAtRelease;
    ControlState voltageQIntegral;
    ControlState voltageDIntegral;
    ControlState capacitanceAtRelease;
    ControlState limiterVoltageFilter;
    ControlState capacitorCompensationAtRelease;
    ControlState currentQIntegral;
    ControlState currentDIntegral;
    ControlState measuredVoltageFilter;
  };
  GridForming1State mGridForming1;

  struct GridFollowingState {
    Real gridVoltageD = 0;
    Real voltageMagnitude = 0;
    ControlState activeDispatchIntegral;
    ControlState reactiveDispatchIntegral;
    ControlState cessationTimer;
    ControlState recoveryTimer;
    ControlState recoveryIntegral;
    ControlState pllVoltageFilter;
    ControlState pllErrorIntegral;
    ControlState pllAngleIntegral;
    ControlState reactivePowerFilter;
    ControlState activePowerFilter;
    ControlState reactivePowerIntegral;
    ControlState activePowerIntegral;
    ControlState capacitanceAtRelease;
    ControlState limiterVoltageFilter;
    ControlState capacitorCompensationAtRelease;
    ControlState currentQIntegral;
    ControlState currentDIntegral;
    ControlState measuredVoltageFilter;
  };
  GridFollowingState mGridFollowing;

  struct GridForming3State {
    Real pllAngle = 0;
    Real overloadFrequency = 0;
    Real controlAngle = 0;
    Real activePower = 0;
    Real gridVoltageQ = 0;
    Real currentReferenceQ = 0;
    Real currentReferenceD = 0;
    Real gridCurrentD = 0;
    Real gridCurrentQ = 0;
    Real voltageMagnitude = 0;
    Real released = 0;
    Real reactiveRampComplete = 0;
    ControlState activePowerFilter;
    ControlState pllVoltageFilter;
    ControlState pllErrorIntegral;
    ControlState pllAngleIntegral;
    ControlState synchronizationLatch;
    ControlState secondaryFrequencyFilter;
    ControlState activePowerAtRelease;
    ControlState secondaryIntegral;
    ControlState secondarySample;
    ControlState activeRampIntegral;
    ControlState frequencyAtRelease;
    ControlState controlAngleIntegral;
    ControlState reactivePowerFilter;
    ControlState reactiveRampAtRelease;
    ControlState reactiveSettlingTimer;
    ControlState reactiveReleaseTimer;
    ControlState avrReleaseTimer;
    ControlState avrEnableTimer;
    ControlState maximumPowerLimiter;
    ControlState minimumPowerLimiter;
    ControlState reactivePowerAtRelease;
    ControlState reactiveIntegral;
    ControlState reactiveDroopFilter;
    ControlState voltageAtRelease;
    ControlState voltageRecoveryAtRelease;
    ControlState virtualVoltageDFilter;
    ControlState virtualVoltageQFilter;
    ControlState capacitanceAtRelease;
    ControlState limiterVoltageFilter;
    ControlState capacitorCompensationAtRelease;
    ControlState voltageQIntegral;
    ControlState voltageDIntegral;
    ControlState currentQIntegral;
    ControlState currentDIntegral;
    ControlState measuredVoltageFilter;
  };
  GridForming3State mGridForming3;
  void advanceGridForming1(const Ports &ports) {
    // Preserve the source controller's sampled feedback and release sequence.
    auto &state = mGridForming1;
    const Real ratedPower = 200e6;
    const Real ratedVoltage = 16500.0;
    const Real nominalOmega = 2 * PI * 60;
    const Real baseImpedance = ratedVoltage * ratedVoltage / ratedPower;
    const Real filterInductance = 0.15 * baseImpedance / nominalOmega;
    const Real filterCapacitance = 1 / (nominalOmega * 2.6 * baseImpedance);
    const Real powerFilterTime = 2 * PI / 120;
    const Real maximumCurrent =
        1.1 * RMS3PH_TO_PEAK1PH * ratedPower / ratedVoltage;
    const Real virtualResistance = 0.4 * baseImpedance;

    const Real overloadEnable = (5.5 < time);
    const Real maximumPowerLimiterOutput =
        limitedPI(state.maximumPowerLimiter,
                  ((overloadEnable == 1.0)
                       ? (((ratedPower)-state.activePower) / (ratedPower))
                       : 0.0),
                  0.1, 0.01, -12.566370614359172, 0.0);
    const Eigen::Vector3d gridCurrentDq =
        toDq({(1000.0 * ports(0, 5)), (1000.0 * ports(1, 5)),
              (1000.0 * ports(2, 5))},
             state.controlAngle);
    const Real gridCurrentQ = gridCurrentDq(1);
    const Real instantaneousPower =
        (1.5 * ((state.gridVoltageD * state.gridCurrentD) +
                (state.gridVoltageQ * gridCurrentQ)));
    const Real activePower =
        lag(state.activePowerFilter, instantaneousPower, (powerFilterTime));
    const Real minimumPowerLimiterOutput =
        limitedPI(state.minimumPowerLimiter,
                  ((overloadEnable == 1.0)
                       ? (((0.2 * ratedPower) - activePower) / (ratedPower))
                       : 0.0),
                  0.1, 0.01, 0.0, 12.566370614359172);
    const Real overloadFrequency =
        (maximumPowerLimiterOutput + minimumPowerLimiterOutput);
    const Real released = (5.0 < time);
    const Real agcEnable = (10.0 < time);
    const Eigen::Vector3d pllVoltageDq =
        toDq({(1000.0 * ports(0, 2)), (1000.0 * ports(1, 2)),
              (1000.0 * ports(2, 2))},
             state.pllAngle);
    const Real pllVoltageD = pllVoltageDq(0);
    const Real pllVoltageFilterOutput =
        lag(state.pllVoltageFilter, pllVoltageD, (2 * PI / 500));
    const Real pllErrorIntegralOutput = integrate(
        state.pllErrorIntegral, pllVoltageFilterOutput, -10000000.0, 1000000.0);
    const Real unlimitedPllFrequency =
        ((((52 / ratedVoltage) * pllVoltageFilterOutput) +
          ((415 / ratedVoltage) * pllErrorIntegralOutput)) +
         (nominalOmega));
    const Real pllAngularFrequency =
        std::max((0.8 * nominalOmega),
                 std::min((1.1 * nominalOmega), unlimitedPllFrequency));
    const Real pllFrequency = (pllAngularFrequency / (2 * PI));
    const Real secondaryFrequencyFilterOutput =
        lag(state.secondaryFrequencyFilter, pllFrequency, 0.1);
    const Real frequencyError =
        (60.0 - ((agcEnable == 1.0) ? secondaryFrequencyFilterOutput : 60.0));
    const Real secondaryIntegralOutput =
        integrate(state.secondaryIntegral,
                  (0.1 * (frequencyError * (ratedPower))), -100000.0, 100000.0);
    const Real secondaryPowerCorrection =
        sample(state.secondarySample, secondaryIntegralOutput, 10.0);
    const Real activeSetpoint =
        hold(state.activePowerAtRelease, activePower, released);
    const Real droopFrequencyCorrection =
        (overloadFrequency +
         (9.424777960769379e-08 *
          ((released == 1.0)
               ? ((secondaryPowerCorrection + activeSetpoint) - activePower)
               : 0.0)));
    const Real controlFrequency = (droopFrequencyCorrection + (nominalOmega));
    const Real controlAngleIntegralOutput = integrate(
        state.controlAngleIntegral, controlFrequency, -100000.0, 100000.0);
    const Real controlAngle = std::atan2(std::sin(controlAngleIntegralOutput),
                                         std::cos(controlAngleIntegralOutput));
    const Real controlAngle2 = (controlAngle + (2 * PI));
    const Real wrappedControlAngle =
        ((controlAngle <= 0.0) ? controlAngle2 : controlAngle);
    const Eigen::Vector3d filterVoltageDq =
        toDq({(1000.0 * ports(0, 1)), (1000.0 * ports(1, 1)),
              (1000.0 * ports(2, 1))},
             wrappedControlAngle);
    const Real filterVoltageD = filterVoltageDq(0);
    const Real limiterEnabled = (5.0 < time);
    const Real filterVoltageQ = filterVoltageDq(1);
    const Real cReactiveVar = ((nominalOmega * filterCapacitance) *
                               ((1000.0 * state.voltageMagnitude) *
                                (1000.0 * state.voltageMagnitude)));
    const Real capacitanceAtRelease =
        hold(state.capacitanceAtRelease, (0.6666666666666666 * cReactiveVar),
             limiterEnabled);
    const Real capacitorCompensationInput =
        capacitanceAtRelease / std::max(filterVoltageQ, 1.0);
    const Real limiterVoltageFilterOutput =
        lag(state.limiterVoltageFilter, capacitorCompensationInput, 0.1);
    const Real capacitorCurrentCompensation =
        hold(state.capacitorCompensationAtRelease, limiterVoltageFilterOutput,
             limiterEnabled);
    const Real uncompensatedCurrentD =
        (state.currentReferenceD - capacitorCurrentCompensation);
    const Real gridCurrentD = gridCurrentDq(0);
    const Real instantaneousReactivePower =
        (1.5 * ((-1.0 * (state.gridVoltageD * gridCurrentQ)) +
                (state.gridVoltageQ * gridCurrentD)));
    const Real reactivePower =
        lag(state.reactivePowerFilter, instantaneousReactivePower,
            (powerFilterTime));
    const Real reactiveSetpoint =
        hold(state.reactivePowerAtRelease, reactivePower, released);
    const Real reactiveDroopFilterOutput =
        lag(state.reactiveDroopFilter,
            (-1.0 * (reactiveSetpoint - reactivePower)), 0.1);
    const Real avrReleased = (time > 0.2);
    const Real filterVoltageSquared =
        ((filterVoltageD * filterVoltageD) + (filterVoltageQ * filterVoltageQ));
    const Real filterVoltageMagnitude = std::sqrt(filterVoltageSquared);
    const Eigen::Vector3d gridVoltageDq =
        toDq({(1000.0 * ports(0, 2)), (1000.0 * ports(1, 2)),
              (1000.0 * ports(2, 2))},
             wrappedControlAngle);
    const Real gridVoltageD = gridVoltageDq(0);
    const Real gridVoltageQ = gridVoltageDq(1);
    const Real gridVoltageSquared =
        ((gridVoltageD * gridVoltageD) + (gridVoltageQ * gridVoltageQ));
    const Real gridVoltageMagnitude = std::sqrt(gridVoltageSquared);
    const Real couplingVoltageDifference =
        (((filterVoltageSquared <= 0.0) ? 0.0 : filterVoltageMagnitude) -
         ((gridVoltageSquared <= 0.0) ? 0.0 : gridVoltageMagnitude));
    const Real initialReferenceVoltage =
        (couplingVoltageDifference + (1.04 * RMS3PH_TO_PEAK1PH * ratedVoltage));
    const Real voltageErrorPu =
        ((avrReleased == 1.0)
             ? ((initialReferenceVoltage - ((filterVoltageSquared <= 0.0)
                                                ? 0.0
                                                : filterVoltageMagnitude)) /
                (ratedVoltage))
             : 0.0);
    const Real avrIntegralOutput =
        integrate(state.avrIntegral, voltageErrorPu, -100000.0, 100000.0);
    const Real voltageAtReleaseOutput =
        hold(state.voltageAtRelease,
             ((filterVoltageSquared <= 0.0) ? 0.0 : filterVoltageMagnitude),
             released);
    const Real voltageReference =
        (((33000.0 * voltageErrorPu) + (330000.0 * avrIntegralOutput)) +
         voltageAtReleaseOutput);
    const Real reactiveVoltageAtReleaseOutput = hold(
        state.reactiveVoltageAtRelease,
        ((avrReleased == 1.0) ? voltageReference : initialReferenceVoltage),
        released);
    const Real reactiveVoltageReference =
        ((-1.0 * (-4.1249999999999995e-06 * reactiveDroopFilterOutput)) +
         reactiveVoltageAtReleaseOutput);
    const Real virtualVoltageQFilterOutput =
        lag(state.virtualVoltageQFilter, ((virtualResistance)*gridCurrentQ),
            (2 * PI / 60));
    const Real virtualVoltageQ =
        (virtualVoltageQFilterOutput - ((virtualResistance)*gridCurrentQ));
    const Real voltageReferenceQ = (reactiveVoltageReference + virtualVoltageQ);
    const Real voltageErrorQ = (voltageReferenceQ - filterVoltageQ);
    const Real voltageQIntegralOutput = integrate(
        state.voltageQIntegral, voltageErrorQ, -100000000.0, 100000000.0);
    const Real reactiveCurrentCommand =
        (((1e-06 *
           ((filterCapacitance * 1e6) * (controlFrequency * filterVoltageD))) *
          -1.0) +
         (((0.52 / baseImpedance) * voltageErrorQ) +
          ((1.16 / baseImpedance) * voltageQIntegralOutput)));
    const Real currentReferenceQ = (reactiveCurrentCommand + gridCurrentQ);
    const Real currentMagnitudeSquared =
        ((uncompensatedCurrentD * uncompensatedCurrentD) +
         (currentReferenceQ * currentReferenceQ));
    const Real currentMagnitude = std::sqrt(currentMagnitudeSquared);
    const Real currentLimited =
        (((limiterEnabled == 1.0)
              ? ((maximumCurrent) -
                 ((currentMagnitudeSquared <= 0.0) ? 0.0 : currentMagnitude))
              : 1.0) < 0.0);
    const Real limiterDenominator = std::max(
        ((currentMagnitudeSquared <= 0.0) ? 0.0 : currentMagnitude), 1.0);
    const Real idqScale = ((maximumCurrent) / limiterDenominator);
    const Real currentScale = idqScale;
    const Real limitedCurrentD =
        ((currentLimited == 1.0) ? (currentScale * state.currentReferenceD)
                                 : state.currentReferenceD);
    const Eigen::Vector3d filterCurrentDq =
        toDq({(1000.0 * ports(0, 4)), (1000.0 * ports(1, 4)),
              (1000.0 * ports(2, 4))},
             wrappedControlAngle);
    const Real filterCurrentD = filterCurrentDq(0);
    const Real currentDIntegralOutput =
        integrate(state.currentDIntegral, (limitedCurrentD - filterCurrentD),
                  -100000000.0, 100000000.0);
    const Real filterCurrentQ = filterCurrentDq(1);
    const Real voltageReferenceD =
        ((filterVoltageD +
          (((0.73 * baseImpedance) * (limitedCurrentD - filterCurrentD)) +
           ((1.19 * baseImpedance) * currentDIntegralOutput))) -
         (((filterInductance) * (controlFrequency * filterCurrentQ)) * -1.0));
    const Real limitedCurrentQ =
        ((currentLimited == 1.0) ? (currentScale * currentReferenceQ)
                                 : currentReferenceQ);
    const Real currentQIntegralOutput =
        integrate(state.currentQIntegral, (limitedCurrentQ - filterCurrentQ),
                  -100000000.0, 100000000.0);
    const Real bridgeVoltageQCorrection =
        ((((filterInductance) * (controlFrequency * filterCurrentD)) * -1.0) +
         (((0.73 * baseImpedance) * (limitedCurrentQ - filterCurrentQ)) +
          ((1.19 * baseImpedance) * currentQIntegralOutput)));
    const Real voltageReferenceQ2 = (bridgeVoltageQCorrection + filterVoltageQ);
    const Eigen::Vector3d bridgeVoltageAbc = toAbc(
        {voltageReferenceD, voltageReferenceQ2, 0.0}, wrappedControlAngle);
    const Real ea = (0.001 * bridgeVoltageAbc(0));
    const Real eb = (0.001 * bridgeVoltageAbc(1));
    const Real ec = (0.001 * bridgeVoltageAbc(2));
    const Real pOut = (0.001 * activePower);
    const Real qOut = (-0.001 * reactivePower);
    const Real frequency = (controlFrequency / (2 * PI));
    const Real pllAngleIntegralOutput = integrate(
        state.pllAngleIntegral, pllAngularFrequency, -100000.0, 100000.0);
    const Real theta = std::atan2(std::sin(pllAngleIntegralOutput),
                                  std::cos(pllAngleIntegralOutput));
    const Real theta2 = (theta + (2 * PI));
    const Real pllAngle = ((theta <= 0.0) ? theta2 : theta);
    const Real virtualVoltageDFilterOutput =
        lag(state.virtualVoltageDFilter, ((virtualResistance)*gridCurrentD),
            (2 * PI / 60));
    const Real virtualVoltageD =
        (virtualVoltageDFilterOutput - ((virtualResistance)*gridCurrentD));
    const Real voltageErrorD = (virtualVoltageD - filterVoltageD);
    const Real voltageDIntegralOutput = integrate(
        state.voltageDIntegral, voltageErrorD, -100000000.0, 100000000.0);
    const Real currentReferenceD =
        ((gridCurrentD + (((0.52 / baseImpedance) * voltageErrorD) +
                          ((1.16 / baseImpedance) * voltageDIntegralOutput))) -
         ((1e-06 *
           ((filterCapacitance * 1e6) * (controlFrequency * filterVoltageQ))) *
          -1.0));
    bridge = {ea, eb, ec};
    passives = {
        0.005 * baseImpedance,   filterInductance,      0,
        filterCapacitance * 1e6, 0.005 * baseImpedance, filterInductance};
    contacts.fill(0);
    reported = {pOut, qOut, frequency, static_cast<Real>(released)};
    state.pllAngle = pllAngle;
    state.controlAngle = wrappedControlAngle;
    state.activePower = activePower;
    state.gridVoltageD = gridVoltageD;
    state.gridVoltageQ = gridVoltageQ;
    state.gridCurrentD = gridCurrentD;
    state.currentReferenceD = currentReferenceD;
  }

  void feedbackGridForming1(const Ports &ports) {
    auto &state = mGridForming1;
    const Real ratio = (((ports(0, 1) + ports(1, 1)) + ports(2, 1)) / 3.0);
    const Real sqrt = std::sqrt(((std::pow((ports(0, 1) - ratio), 2.0) +
                                  std::pow((ports(1, 1) - ratio), 2.0)) +
                                 std::pow((ports(2, 1) - ratio), 2.0)));
    const Real voltageMagnitude =
        lag(state.measuredVoltageFilter, sqrt, 0.02, sqrt, -1e+300, 1e+300);
    state.voltageMagnitude = voltageMagnitude;
  }

  void advanceGridFollowing(const Ports &ports) {
    // Preserve the source controller's sampled feedback and release sequence.
    auto &state = mGridFollowing;
    const Real ratedPower = 200e6;
    const Real ratedVoltage = 18000.0;
    const Real nominalOmega = 2 * PI * 60;
    const Real baseImpedance = ratedVoltage * ratedVoltage / ratedPower;
    const Real filterInductance = 0.009 * baseImpedance / nominalOmega;
    const Real filterCapacitance = 1 / (nominalOmega * 2.55 * baseImpedance);
    const Real powerFilterTime = 2 * PI / 50;
    const Real maximumCurrent =
        1.1 * RMS3PH_TO_PEAK1PH * ratedPower / ratedVoltage;

    const Real pllVoltageFilterOutput =
        lag(state.pllVoltageFilter, state.gridVoltageD, (2 * PI / 500));
    const Real pllErrorIntegralOutput = integrate(
        state.pllErrorIntegral, pllVoltageFilterOutput, -10000000.0, 1000000.0);
    const Real unlimitedPllFrequency =
        ((((52 / ratedVoltage) * pllVoltageFilterOutput) +
          ((415 / ratedVoltage) * pllErrorIntegralOutput)) +
         (nominalOmega));
    const Real pllAngularFrequency =
        std::max((0.8 * nominalOmega),
                 std::min((1.1 * nominalOmega), unlimitedPllFrequency));
    const Real pllAngleIntegralOutput = integrate(
        state.pllAngleIntegral, pllAngularFrequency, -100000.0, 100000.0);
    const Real theta = std::atan2(std::sin(pllAngleIntegralOutput),
                                  std::cos(pllAngleIntegralOutput));
    const Real theta2 = (theta + (2 * PI));
    const Real pllAngle = ((theta <= 0.0) ? theta2 : theta);
    const Eigen::Vector3d filterVoltageDq =
        toDq({(1000.0 * ports(0, 1)), (1000.0 * ports(1, 1)),
              (1000.0 * ports(2, 1))},
             pllAngle);
    const Real filterVoltageD = filterVoltageDq(0);
    const Real limiterEnabled = (time > 10.0);
    const Real activeDispatch =
        integrate(state.activeDispatchIntegral,
                  (((time > 1.0) == 1.0) ? 0.818 : 0.0), -0.818, 0.818);
    const Real activeDispatchKW = (activeDispatch * 200000.0);
    const Real activeDispatchPower = (1000.0 * activeDispatchKW);
    const Real activePowerReference =
        std::max(0.0, std::min((ratedPower), activeDispatchPower));
    const Real qmaxPpriority =
        std::sqrt(((ratedPower * ratedPower) -
                   (activePowerReference * activePowerReference)));
    const Real maximumReactivePower =
        ((((ratedPower * ratedPower) -
           (activePowerReference * activePowerReference)) <= 0.0)
             ? 0.0
             : qmaxPpriority);
    const Real reactiveDispatch =
        integrate(state.reactiveDispatchIntegral,
                  (((time > 1.0) == 1.0) ? 0.0245 : 0.0), -0.0245, 0.0245);
    const Real reactiveDispatchPower =
        (-1000.0 * (reactiveDispatch * 200000.0));
    const Real clampedReactivePower =
        std::max(-(ratedPower), std::min((ratedPower), reactiveDispatchPower));
    const Real reactivePowerReference =
        (((-1.0 * maximumReactivePower) <= maximumReactivePower)
             ? std::max((-1.0 * maximumReactivePower),
                        std::min(maximumReactivePower, clampedReactivePower))
             : clampedReactivePower);
    const Eigen::Vector3d gridVoltageDq =
        toDq({(1000.0 * ports(0, 2)), (1000.0 * ports(1, 2)),
              (1000.0 * ports(2, 2))},
             pllAngle);
    const Real gridVoltageD = gridVoltageDq(0);
    const Eigen::Vector3d gridCurrentDq =
        toDq({(1000.0 * ports(0, 5)), (1000.0 * ports(1, 5)),
              (1000.0 * ports(2, 5))},
             pllAngle);
    const Real gridCurrentQ = gridCurrentDq(1);
    const Real gridVoltageQ = gridVoltageDq(1);
    const Real gridCurrentD = gridCurrentDq(0);
    const Real instantaneousReactivePower =
        (1.5 * ((-1.0 * (gridVoltageD * gridCurrentQ)) +
                (gridVoltageQ * gridCurrentD)));
    const Real reactivePower =
        lag(state.reactivePowerFilter, instantaneousReactivePower,
            (powerFilterTime));
    const Real reactivePowerIntegralOutput = integrate(
        state.reactivePowerIntegral,
        ((20.8 / ratedVoltage) * (reactivePowerReference - reactivePower)),
        -100000000.0, 100000000.0);
    const Real currentReferenceD =
        (((2.08 / ratedVoltage) * (reactivePowerReference - reactivePower)) +
         reactivePowerIntegralOutput);
    const Real cReactiveVar = ((nominalOmega * filterCapacitance) *
                               ((1000.0 * state.voltageMagnitude) *
                                (1000.0 * state.voltageMagnitude)));
    const Real capacitanceAtRelease =
        hold(state.capacitanceAtRelease, (0.6666666666666666 * cReactiveVar),
             limiterEnabled);
    const Real capacitorCompensationInput =
        capacitanceAtRelease / std::max(gridVoltageQ, 1.0);
    const Real limiterVoltageFilterOutput =
        lag(state.limiterVoltageFilter, capacitorCompensationInput, 0.1);
    const Real capacitorCurrentCompensation =
        hold(state.capacitorCompensationAtRelease, limiterVoltageFilterOutput,
             limiterEnabled);
    const Real uncompensatedCurrentD =
        (currentReferenceD - capacitorCurrentCompensation);
    const Real cessationEnabled = (time > 100.0);
    const Real pccVoltagePu = (state.voltageMagnitude / 18.0);
    const Real aboveLimit =
        (0.5 > ((cessationEnabled == 1.0) ? pccVoltagePu : 1.0));
    const Real cessationTimerOutput =
        timer(state.cessationTimer, 0.016, static_cast<Real>(aboveLimit));
    const Real cessationBreaker = std::lround(cessationTimerOutput);
    const Real recoveryTimerOutput =
        timer(state.recoveryTimer, 0.016,
              static_cast<Real>(((aboveLimit != 0.0) ? 0.0 : 1.0)));
    const Real recoveryRamp =
        integrate(state.recoveryIntegral,
                  (static_cast<Real>(std::lround(recoveryTimerOutput)) / 0.8),
                  0.0, 1.0, static_cast<Real>(cessationBreaker));
    const Real cessationPowerScale =
        (static_cast<Real>(((cessationBreaker != 0.0) ? 0.0 : 1.0)) *
         recoveryRamp);
    const Real instantaneousPower =
        (1.5 * ((gridVoltageD * gridCurrentD) + (gridVoltageQ * gridCurrentQ)));
    const Real activePower =
        lag(state.activePowerFilter, instantaneousPower, (powerFilterTime));
    const Real activePowerError =
        ((activePowerReference *
          ((cessationEnabled == 1.0) ? cessationPowerScale : 1.0)) -
         activePower);
    const Real activePowerIntegralOutput = integrate(
        state.activePowerIntegral, ((21 / ratedVoltage) * activePowerError),
        -100000000.0, 100000000.0);
    const Real currentReferenceQ =
        (((2.1 / ratedVoltage) * activePowerError) + activePowerIntegralOutput);
    const Real currentMagnitudeSquared =
        ((uncompensatedCurrentD * uncompensatedCurrentD) +
         (currentReferenceQ * currentReferenceQ));
    const Real currentMagnitude = std::sqrt(currentMagnitudeSquared);
    const Real currentLimited =
        (((limiterEnabled == 1.0)
              ? ((maximumCurrent) -
                 ((currentMagnitudeSquared <= 0.0) ? 0.0 : currentMagnitude))
              : 1.0) < 0.0);
    const Real limiterDenominator = std::max(
        ((currentMagnitudeSquared <= 0.0) ? 0.0 : currentMagnitude), 1.0);
    const Real idqScale = ((maximumCurrent) / limiterDenominator);
    const Real currentScale = idqScale;
    const Real limitedCurrentD =
        ((currentLimited == 1.0) ? (currentScale * currentReferenceD)
                                 : currentReferenceD);
    const Eigen::Vector3d filterCurrentDq =
        toDq({(1000.0 * ports(0, 4)), (1000.0 * ports(1, 4)),
              (1000.0 * ports(2, 4))},
             pllAngle);
    const Real filterCurrentD = filterCurrentDq(0);
    const Real currentDIntegralOutput =
        integrate(state.currentDIntegral, (limitedCurrentD - filterCurrentD),
                  -100000000.0, 100000000.0);
    const Real filterCurrentQ = filterCurrentDq(1);
    const Real voltageReferenceD =
        ((filterVoltageD +
          (((0.38 * baseImpedance) * (limitedCurrentD - filterCurrentD)) +
           ((0.7 * baseImpedance) * currentDIntegralOutput))) -
         (((filterInductance) * (pllAngularFrequency * filterCurrentQ)) *
          -1.0));
    const Real limitedCurrentQ =
        ((currentLimited == 1.0) ? (currentScale * currentReferenceQ)
                                 : currentReferenceQ);
    const Real currentQIntegralOutput =
        integrate(state.currentQIntegral, (limitedCurrentQ - filterCurrentQ),
                  -100000000.0, 100000000.0);
    const Real bridgeVoltageQCorrection =
        ((((filterInductance) * (pllAngularFrequency * filterCurrentD)) *
          -1.0) +
         (((0.38 * baseImpedance) * (limitedCurrentQ - filterCurrentQ)) +
          ((0.7 * baseImpedance) * currentQIntegralOutput)));
    const Real filterVoltageQ = filterVoltageDq(1);
    const Real voltageReferenceQ = (bridgeVoltageQCorrection + filterVoltageQ);
    const Eigen::Vector3d bridgeVoltageAbc =
        toAbc({voltageReferenceD, voltageReferenceQ, 0.0}, pllAngle);
    const Real ea = (0.001 * bridgeVoltageAbc(0));
    const Real eb = (0.001 * bridgeVoltageAbc(1));
    const Real ec = (0.001 * bridgeVoltageAbc(2));
    const Real pOut = (0.001 * activePower);
    const Real qOut = (-0.001 * reactivePower);
    const Real pllFrequency = (pllAngularFrequency / (2 * PI));
    bridge = {ea, eb, ec};
    passives = {0.016 * baseImpedance,  filterInductance,
                0.0005 * baseImpedance, filterCapacitance * 1e6,
                0.003 * baseImpedance,  0.0017 * baseImpedance / nominalOmega};
    contacts.fill(0);
    contacts[27] = contacts[28] = contacts[29] = 0.0001;
    contacts[30] = contacts[31] = contacts[32] = 1000000000.0;
    contacts[33] = contacts[34] = contacts[35] =
        ((std::lround((1.0 - static_cast<Real>(cessationBreaker))) == 1.0)
             ? 0.0001
             : 1000000000.0);
    reported = {pOut, qOut, pllFrequency, activeDispatch};
    state.gridVoltageD = gridVoltageD;
  }

  void feedbackGridFollowing(const Ports &ports) {
    auto &state = mGridFollowing;
    const Real ratio = (((ports(0, 2) + ports(1, 2)) + ports(2, 2)) / 3.0);
    const Real sqrt = std::sqrt(((std::pow((ports(0, 2) - ratio), 2.0) +
                                  std::pow((ports(1, 2) - ratio), 2.0)) +
                                 std::pow((ports(2, 2) - ratio), 2.0)));
    const Real voltageMagnitude =
        lag(state.measuredVoltageFilter, sqrt, 0.02, sqrt, -1e+300, 1e+300);
    state.voltageMagnitude = voltageMagnitude;
  }

  void advanceGridForming3(const Ports &ports) {
    // Preserve the source controller's sampled feedback and release sequence.
    auto &state = mGridForming3;
    const Real ratedPower = 200e6;
    const Real ratedVoltage = 13800.0;
    const Real nominalOmega = 2 * PI * 60;
    const Real baseImpedance = ratedVoltage * ratedVoltage / ratedPower;
    const Real filterInductance = 0.15 * baseImpedance / nominalOmega;
    const Real filterCapacitance = 1 / (nominalOmega * 2.6 * baseImpedance);
    const Real powerFilterTime = 2 * PI / 120;
    const Real maximumCurrent =
        1.1 * RMS3PH_TO_PEAK1PH * ratedPower / ratedVoltage;
    const Real virtualResistance = 0.2 * baseImpedance;

    const Eigen::Vector3d gridVoltageDq =
        toDq({(1000.0 * ports(0, 2)), (1000.0 * ports(1, 2)),
              (1000.0 * ports(2, 2))},
             state.controlAngle);
    const Real gridVoltageD = gridVoltageDq(0);
    const Eigen::Vector3d pllVoltageDq =
        toDq({(1000.0 * ports(0, 3)), (1000.0 * ports(1, 3)),
              (1000.0 * ports(2, 3))},
             state.pllAngle);
    const Real pllVoltageD = pllVoltageDq(0);
    const Real pllVoltageQ = pllVoltageDq(1);
    const Real gridVoltageQ = gridVoltageDq(1);
    const Real synchronizationError =
        ((std::abs(((-1.0 * gridVoltageD) + pllVoltageD)) +
          std::abs((pllVoltageQ - gridVoltageQ))) /
         (ratedVoltage));
    const Real synchronizationLatchOutput =
        hold(state.synchronizationLatch,
             static_cast<Real>(((((2.0 < time) != 0.0) &&
                                 ((synchronizationError < 0.1) != 0.0))
                                    ? 1.0
                                    : 0.0)),
             state.released);
    const Real released = std::lround(synchronizationLatchOutput);
    const Real agcEnable = (20.0 < time);
    const Real pllVoltageFilterOutput =
        lag(state.pllVoltageFilter, pllVoltageD, (2 * PI / 500));
    const Real pllErrorIntegralOutput = integrate(
        state.pllErrorIntegral, pllVoltageFilterOutput, -10000000.0, 1000000.0);
    const Real unlimitedPllFrequency =
        ((((52 / ratedVoltage) * pllVoltageFilterOutput) +
          ((415 / ratedVoltage) * pllErrorIntegralOutput)) +
         (nominalOmega));
    const Real pllAngularFrequency =
        std::max((0.8 * nominalOmega),
                 std::min((1.1 * nominalOmega), unlimitedPllFrequency));
    const Real pllFrequency = (pllAngularFrequency / (2 * PI));
    const Real secondaryFrequencyFilterOutput =
        lag(state.secondaryFrequencyFilter, pllFrequency, 0.5);
    const Real frequencyError =
        (60.0 - ((agcEnable == 1.0) ? secondaryFrequencyFilterOutput : 60.0));
    const Real secondaryIntegralOutput =
        integrate(state.secondaryIntegral,
                  (0.1 * (frequencyError * (ratedPower))), -100000.0, 100000.0);
    const Real secondaryPowerCorrection =
        sample(state.secondarySample, secondaryIntegralOutput, 1.0);
    const Real instantaneousPower =
        (1.5 * ((gridVoltageD * state.gridCurrentD) +
                (state.gridVoltageQ * state.gridCurrentQ)));
    const Real activePower =
        lag(state.activePowerFilter, instantaneousPower, (powerFilterTime));
    const Real initialActivePower =
        hold(state.activePowerAtRelease, activePower, released);
    const Real pDiff = ((0.43 * ratedPower) - initialActivePower);
    const Real pDiffN = (-1.0 * pDiff);
    const Real recoveryPower =
        integrate(state.activeRampIntegral,
                  (((time > 2.1) == 1.0) ? pDiff : 0.0), pDiffN, pDiff);
    const Real activeSetpoint = (initialActivePower + recoveryPower);
    const Real droopFrequencyCorrection =
        (state.overloadFrequency +
         (9.424777960769379e-08 *
          ((released == 1.0)
               ? ((secondaryPowerCorrection + activeSetpoint) - activePower)
               : 0.0)));
    const Real frequencyAtReleaseOutput =
        hold(state.frequencyAtRelease, pllAngularFrequency, released);
    const Real controlFrequency =
        (droopFrequencyCorrection + frequencyAtReleaseOutput);
    const Real controlAngleIntegralOutput = integrate(
        state.controlAngleIntegral, controlFrequency, -100000.0, 100000.0);
    const Real controlAngle = std::atan2(std::sin(controlAngleIntegralOutput),
                                         std::cos(controlAngleIntegralOutput));
    const Real controlAngle2 = (controlAngle + (2 * PI));
    const Real wrappedControlAngle =
        ((controlAngle <= 0.0) ? controlAngle2 : controlAngle);
    const Eigen::Vector3d filterVoltageDq =
        toDq({(1000.0 * ports(0, 1)), (1000.0 * ports(1, 1)),
              (1000.0 * ports(2, 1))},
             wrappedControlAngle);
    const Real filterVoltageD = filterVoltageDq(0);
    const Real limiterEnabled = (5.0 < time);
    const Real filterVoltageQ = filterVoltageDq(1);
    const Real cReactiveVar = ((nominalOmega * filterCapacitance) *
                               ((1000.0 * state.voltageMagnitude) *
                                (1000.0 * state.voltageMagnitude)));
    const Real capacitanceAtRelease =
        hold(state.capacitanceAtRelease, (0.6666666666666666 * cReactiveVar),
             limiterEnabled);
    const Real capacitorCompensationInput =
        capacitanceAtRelease / std::max(filterVoltageQ, 1.0);
    const Real limiterVoltageFilterOutput =
        lag(state.limiterVoltageFilter, capacitorCompensationInput, 0.1);
    const Real capacitorCurrentCompensation =
        hold(state.capacitorCompensationAtRelease, limiterVoltageFilterOutput,
             limiterEnabled);
    const Real uncompensatedCurrentD =
        (state.currentReferenceD - capacitorCurrentCompensation);
    const Real currentMagnitudeSquared =
        ((uncompensatedCurrentD * uncompensatedCurrentD) +
         (state.currentReferenceQ * state.currentReferenceQ));
    const Real currentMagnitude = std::sqrt(currentMagnitudeSquared);
    const Real currentLimited =
        (((limiterEnabled == 1.0)
              ? ((maximumCurrent) -
                 ((currentMagnitudeSquared <= 0.0) ? 0.0 : currentMagnitude))
              : 1.0) < 0.0);
    const Real limiterDenominator = std::max(
        ((currentMagnitudeSquared <= 0.0) ? 0.0 : currentMagnitude), 1.0);
    const Real idqScale = ((maximumCurrent) / limiterDenominator);
    const Real currentScale = idqScale;
    const Real limitedCurrentD =
        ((currentLimited == 1.0) ? (currentScale * state.currentReferenceD)
                                 : state.currentReferenceD);
    const Eigen::Vector3d filterCurrentDq =
        toDq({(1000.0 * ports(0, 4)), (1000.0 * ports(1, 4)),
              (1000.0 * ports(2, 4))},
             wrappedControlAngle);
    const Real filterCurrentD = filterCurrentDq(0);
    const Real currentDIntegralOutput =
        integrate(state.currentDIntegral, (limitedCurrentD - filterCurrentD),
                  -100000000.0, 100000000.0);
    const Real filterCurrentQ = filterCurrentDq(1);
    const Real voltageReferenceD =
        ((filterVoltageD +
          (((0.73 * baseImpedance) * (limitedCurrentD - filterCurrentD)) +
           ((1.19 * baseImpedance) * currentDIntegralOutput))) -
         (((filterInductance) * (controlFrequency * filterCurrentQ)) * -1.0));
    const Real limitedCurrentQ =
        ((currentLimited == 1.0) ? (currentScale * state.currentReferenceQ)
                                 : state.currentReferenceQ);
    const Real currentQIntegralOutput =
        integrate(state.currentQIntegral, (limitedCurrentQ - filterCurrentQ),
                  -100000000.0, 100000000.0);
    const Real bridgeVoltageQCorrection =
        ((((filterInductance) * (controlFrequency * filterCurrentD)) * -1.0) +
         (((0.73 * baseImpedance) * (limitedCurrentQ - filterCurrentQ)) +
          ((1.19 * baseImpedance) * currentQIntegralOutput)));
    const Real voltageReferenceQ = (bridgeVoltageQCorrection + filterVoltageQ);
    const Eigen::Vector3d bridgeVoltageAbc =
        toAbc({voltageReferenceD, voltageReferenceQ, 0.0}, wrappedControlAngle);
    const Real ea = (0.001 * bridgeVoltageAbc(0));
    const Real eb = (0.001 * bridgeVoltageAbc(1));
    const Real ec = (0.001 * bridgeVoltageAbc(2));
    const Real pMeasKw = (0.001 * activePower);
    const Real instantaneousReactivePower =
        (1.5 * ((-1.0 * (gridVoltageD * state.gridCurrentQ)) +
                (state.gridVoltageQ * state.gridCurrentD)));
    const Real reactivePower =
        lag(state.reactivePowerFilter, instantaneousReactivePower,
            (powerFilterTime));
    const Real qOut = (-0.001 * reactivePower);
    const Real frequency = (controlFrequency / (2 * PI));
    const Real pllAngleIntegralOutput = integrate(
        state.pllAngleIntegral, pllAngularFrequency, -100000.0, 100000.0);
    const Real theta = std::atan2(std::sin(pllAngleIntegralOutput),
                                  std::cos(pllAngleIntegralOutput));
    const Real theta2 = (theta + (2 * PI));
    const Real pllAngle = ((theta <= 0.0) ? theta2 : theta);
    const Real reactivePowerErrorPu = ((0.0 - reactivePower) / (ratedPower));
    const Real reactiveRampAtReleaseOutput =
        hold(state.reactiveRampAtRelease, std::abs(reactivePowerErrorPu),
             state.reactiveRampComplete);
    const Real reactiveSettlingTimerOutput =
        timer(state.reactiveSettlingTimer, 0.25,
              static_cast<Real>((0.005 > reactiveRampAtReleaseOutput)));
    const Real reactiveControlReleased =
        (time > 2.0 && std::lround(reactiveSettlingTimerOutput) != 0) ? 1.0
                                                                      : 0.0;
    const Real reactiveReleaseTimerOutput =
        timer(state.reactiveReleaseTimer, 0.0,
              static_cast<Real>(reactiveControlReleased));
    const Real avrReleaseTimerOutput =
        timer(state.avrReleaseTimer, 0.2, static_cast<Real>(released));
    const Real avrReleased = std::lround(avrReleaseTimerOutput);
    const Real avrEnableTimerOutput =
        timer(state.avrEnableTimer, 0.0, static_cast<Real>(avrReleased));
    const Real powerLimiterEnabled =
        (((std::lround(reactiveReleaseTimerOutput) != 0.0) ||
          (std::lround(avrEnableTimerOutput) != 0.0))
             ? 1.0
             : 0.0);
    const Real maximumPowerLimiterOutput =
        limitedPI(state.maximumPowerLimiter,
                  ((powerLimiterEnabled == 1.0)
                       ? (((ratedPower)-state.activePower) / (ratedPower))
                       : 0.0),
                  0.1, 0.01, -3.141592653589793, 0.0);
    const Real minimumPowerLimiterOutput = limitedPI(
        state.minimumPowerLimiter,
        ((powerLimiterEnabled == 1.0)
             ? (((0.2 * ratedPower) - state.activePower) / (ratedPower))
             : 0.0),
        0.1, 0.01, 0.0, PI);
    const Real overloadFrequency =
        (maximumPowerLimiterOutput + minimumPowerLimiterOutput);
    const Real reactiveSetpoint = hold(state.reactivePowerAtRelease,
                                       reactivePower, reactiveControlReleased);
    const Real reactiveDroopFilterOutput =
        lag(state.reactiveDroopFilter,
            (-1.0 * (reactiveSetpoint - reactivePower)), 0.1);
    const Real initialVoltage =
        hold(state.voltageAtRelease, filterVoltageQ, released);
    const Real reactiveControlError =
        (((time > 3.6) == 1.0) ? (-1.0 * reactivePowerErrorPu) : 0.0);
    const Real reactiveIntegralOutput = integrate(
        state.reactiveIntegral, reactiveControlError, -100000.0, 100000.0);
    const Real recoveryVoltage = hold(
        state.voltageRecoveryAtRelease,
        ((1380.0 * reactiveControlError) + (41400.0 * reactiveIntegralOutput)),
        reactiveControlReleased);
    const Real reactiveVoltageSetpoint = (initialVoltage + recoveryVoltage);
    const Real reactiveVoltageReference =
        ((-1.0 * (-3.45e-06 * reactiveDroopFilterOutput)) +
         reactiveVoltageSetpoint);
    const Eigen::Vector3d gridCurrentDq =
        toDq({(1000.0 * ports(0, 5)), (1000.0 * ports(1, 5)),
              (1000.0 * ports(2, 5))},
             wrappedControlAngle);
    const Real gridCurrentQ = gridCurrentDq(1);
    const Real virtualDropQ = ((virtualResistance)*gridCurrentQ);
    const Real virtualVoltageDFilterOutput =
        lag(state.virtualVoltageDFilter, virtualDropQ, (2 * PI / 60));
    const Real virtualVoltageQ = (virtualVoltageDFilterOutput - virtualDropQ);
    const Real reactiveVoltageCommand =
        (reactiveVoltageReference + virtualVoltageQ);
    const Real voltageReferenceQ2 =
        ((released == 1.0) ? reactiveVoltageCommand : pllVoltageQ);
    const Real voltageErrorQ = (voltageReferenceQ2 - filterVoltageQ);
    const Real voltageQIntegralOutput = integrate(
        state.voltageQIntegral, voltageErrorQ, -100000000.0, 100000000.0);
    const Real reactiveCurrentCommand =
        (((1e-06 *
           ((filterCapacitance * 1e6) * (controlFrequency * filterVoltageD))) *
          -1.0) +
         (((0.52 / baseImpedance) * voltageErrorQ) +
          ((1.16 / baseImpedance) * voltageQIntegralOutput)));
    const Real currentReferenceQ = (reactiveCurrentCommand + gridCurrentQ);
    const Real gridCurrentD = gridCurrentDq(0);
    const Real virtualDropD = ((virtualResistance)*gridCurrentD);
    const Real virtualVoltageQFilterOutput =
        lag(state.virtualVoltageQFilter, virtualDropD, (2 * PI / 60));
    const Real virtualVoltageD = (virtualVoltageQFilterOutput - virtualDropD);
    const Real voltageErrorD = (virtualVoltageD - filterVoltageD);
    const Real voltageDIntegralOutput = integrate(
        state.voltageDIntegral, voltageErrorD, -100000000.0, 100000000.0);
    const Real currentReferenceD =
        ((gridCurrentD + (((0.52 / baseImpedance) * voltageErrorD) +
                          ((1.16 / baseImpedance) * voltageDIntegralOutput))) -
         ((1e-06 *
           ((filterCapacitance * 1e6) * (controlFrequency * filterVoltageQ))) *
          -1.0));
    bridge = {ea, eb, ec};
    passives = {
        0.005 * baseImpedance,   filterInductance,      0,
        filterCapacitance * 1e6, 0.005 * baseImpedance, filterInductance};
    contacts.fill(0);
    contacts[27] = contacts[28] = contacts[29] =
        ((std::lround((1.0 - ((released == 1.0) ? 0.0 : 1.0))) == 1.0)
             ? 0.005
             : 1000000.0);
    reported = {pMeasKw, qOut, frequency, static_cast<Real>(released)};
    state.pllAngle = pllAngle;
    state.overloadFrequency = overloadFrequency;
    state.controlAngle = wrappedControlAngle;
    state.activePower = activePower;
    state.gridVoltageQ = gridVoltageQ;
    state.currentReferenceQ = currentReferenceQ;
    state.currentReferenceD = currentReferenceD;
    state.gridCurrentD = gridCurrentD;
    state.gridCurrentQ = gridCurrentQ;
    state.released = released;
    state.reactiveRampComplete = reactiveControlReleased;
  }

  void feedbackGridForming3(const Ports &ports) {
    auto &state = mGridForming3;
    const Real ratio = (((ports(0, 1) + ports(1, 1)) + ports(2, 1)) / 3.0);
    const Real sqrt = std::sqrt(((std::pow((ports(0, 1) - ratio), 2.0) +
                                  std::pow((ports(1, 1) - ratio), 2.0)) +
                                 std::pow((ports(2, 1) - ratio), 2.0)));
    const Real voltageMagnitude =
        lag(state.measuredVoltageFilter, sqrt, 0.02, sqrt, -1e+300, 1e+300);
    state.voltageMagnitude = voltageMagnitude;
  }
};

EMT::Ph3::InverterKenyon2021::InverterKenyon2021(String uid, String name,
                                                 Logger::Level logLevel)
    : CompositePowerComp<Real>(uid, name, true, true, logLevel),
      mActivePower(mAttributes->create<Real>("p", 0.0)),
      mReactivePower(mAttributes->create<Real>("q", 0.0)),
      mFrequency(mAttributes->create<Real>("frequency", 60.0)),
      mControlStatus(mAttributes->create<Real>("control_status", 0.0)),
      mVoltagePerturbation(
          mAttributes->createDynamic<Real>("voltage_perturbation")) {
  mPhaseType = PhaseType::ABC;
  setTerminalNumber(1);
  **mIntfVoltage = Matrix::Zero(3, 1);
  **mIntfCurrent = Matrix::Zero(3, 1);
  **mVoltagePerturbation = 0;
  mController = std::make_unique<Controller>();
}

EMT::Ph3::InverterKenyon2021::InverterKenyon2021(String name,
                                                 Logger::Level logLevel)
    : InverterKenyon2021(name, name, logLevel) {}

EMT::Ph3::InverterKenyon2021::~InverterKenyon2021() = default;

void EMT::Ph3::InverterKenyon2021::setParameters(InverterType type) {
  if (mSubCompCreated)
    throw std::logic_error("Kenyon inverter is already initialized.");
  if (type != InverterType::GridForming1 &&
      type != InverterType::GridFollowing && type != InverterType::GridForming3)
    throw std::invalid_argument("Unknown Kenyon inverter type.");
  mInverterType = type;
  mParametersSet = true;
}

SimPowerComp<Real>::Ptr EMT::Ph3::InverterKenyon2021::clone(String name) {
  auto copy = InverterKenyon2021::make(name, mLogLevel);
  if (mParametersSet)
    copy->setParameters(mInverterType);
  **copy->mVoltagePerturbation = **mVoltagePerturbation;
  return copy;
}

void EMT::Ph3::InverterKenyon2021::control(Real time) {
  mController->advance(static_cast<Int>(mInverterType), time, mTimeStep,
                       mPorts);
  mCommand = mController->bridge;
  mPassives = mController->passives;
  mContacts = mController->contacts;
  mReport = mController->reported;
  **mFrequency = mReport[2];
  **mControlStatus = mReport[3];
}

void EMT::Ph3::InverterKenyon2021::createSubComponents() {
  if (mSubCompCreated)
    return;
  if (!mParametersSet)
    throw std::logic_error("Kenyon inverter requires setParameters first.");
  control(0);
  if (!(mPassives[1] > 0 && mPassives[3] > 0 && mPassives[5] > 0))
    throw std::runtime_error("Invalid Kenyon LCL parameters.");

  const Matrix identity = Matrix::Identity(3, 3);
  SimNode::List nodes;
  auto node = [&](const String &tag) {
    auto result = SimNode::make(**mName + tag, PhaseType::ABC);
    nodes.push_back(result);
    return result;
  };
  auto add = [&](SimPowerComp<Real>::Ptr component,
                 const SimNode::List &terminals) {
    component->connect(terminals);
    addMNASubComponent(component, MNA_SUBCOMP_TASK_ORDER::TASK_BEFORE_PARENT,
                       MNA_SUBCOMP_TASK_ORDER::TASK_BEFORE_PARENT, true);
  };
  auto resistor = [&](const String &tag, SimNode::Ptr start, Real resistance) {
    if (resistance == 0)
      return start;
    auto end = node(tag);
    auto component = Resistor::make(**mName + tag + "R", mLogLevel);
    component->setParameters(identity * resistance);
    add(component, {end, start});
    return end;
  };
  auto breaker = [&](const String &tag, SimNode::Ptr start, Int branch, Real on,
                     Real off) {
    auto end = node(tag);
    auto component = Switch::make(**mName + tag + "Switch", mLogLevel);
    component->setParameters(identity * off, identity * on,
                             mContacts.at(branch - 1) < 1.0);
    // The source restricts opening to a current zero for these contacts.
    if (mInverterType == InverterType::GridForming3 || branch == 31)
      component->setSwitchingMode(Switch::SwitchingMode::CurrentZero);
    add(component, {start, end});
    mBreakers.emplace_back(branch, component);
    return end;
  };

  mBridgeNode = node("_bridge");
  mSubVoltageSource =
      ControlledVoltageSource::make(**mName + "_source", mLogLevel);
  mSubVoltageSource->setParameters(mCommand * 1000.0);
  mSubVoltageSource->connect({SimNode::GND, mBridgeNode});
  // The parent updates the command before running the source's pre-step.
  addMNASubComponent(mSubVoltageSource, MNA_SUBCOMP_TASK_ORDER::NO_TASK,
                     MNA_SUBCOMP_TASK_ORDER::TASK_BEFORE_PARENT, true);

  mFilterNode = node("_filter");
  mSubFilterInductor = Inductor::make(**mName + "_Lf", mLogLevel);
  mSubFilterInductor->setParameters(identity * mPassives[1]);
  add(mSubFilterInductor,
      {mFilterNode, resistor("_Rf", mBridgeNode, mPassives[0])});
  auto capNode = resistor("_Rd", mFilterNode, mPassives[2]);
  if (mInverterType == InverterType::GridFollowing)
    capNode = breaker("_cap", capNode, 31, 0.0001, 1e9);
  mSubCapacitor = Capacitor::make(**mName + "_Cf", mLogLevel);
  // PSCAD expresses capacitance in microfarads.
  mSubCapacitor->setParameters(identity * (mPassives[3] * 1e-6));
  add(mSubCapacitor, {SimNode::GND, capNode});

  mPccInside = terminal(0)->node();
  auto outside = mPccInside;
  if (mInverterType == InverterType::GridForming3)
    mPccInside = outside = breaker("_grid", outside, 28, 0.005, 1e6);
  if (mInverterType == InverterType::GridFollowing) {
    outside = breaker("_momentary_cessation", outside, 34, 0.0001, 1e9);
    outside = breaker("_ride_through", outside, 28, 0.0001, 1e9);
  }
  mSubCouplingInductor = Inductor::make(**mName + "_Lc", mLogLevel);
  mSubCouplingInductor->setParameters(identity * mPassives[5]);
  add(mSubCouplingInductor,
      {outside, resistor("_Rc", mFilterNode, mPassives[4])});

  // Register the internal electrical nodes and the source's MNA current node
  // with the parent so variable-component node collection includes them all.
  nodes.push_back(mSubVoltageSource->virtualNode(0));
  setVirtualNodeNumber(nodes.size());
  for (UInt index = 0; index < nodes.size(); ++index)
    setVirtualNodeAt(nodes[index], index);
  mSubCompCreated = true;
}

void EMT::Ph3::InverterKenyon2021::initializeParentFromNodesAndTerminals(
    Real frequency) {
  if (std::abs(frequency - 60.0) > 1e-9)
    throw std::invalid_argument("Kenyon inverter requires a 60 Hz network.");
}

void EMT::Ph3::InverterKenyon2021::mnaCompInitialize(
    Real omega, Real timeStep, Attribute<Matrix>::Ptr leftVector) {
  if (!(timeStep > 0 && timeStep <= 50e-6))
    throw std::invalid_argument("Kenyon inverter requires 0 < dt <= 50 us.");
  mTimeStep = timeStep;
  mPorts.setZero();
  control(0);
  **mSubVoltageSource->mVoltageRef = 1000.0 * mCommand;
  CompositePowerComp<Real>::mnaCompInitialize(omega, timeStep, leftVector);
}

void EMT::Ph3::InverterKenyon2021::mnaParentPreStep(Real time,
                                                    Int timeStepCount) {
  // Evaluate the source's sampled controls at integer multiples of the step.
  control((timeStepCount + 1) * mTimeStep);
  for (const auto &[branch, component] : mBreakers) {
    const Bool closed = mContacts.at(branch - 1) < 1.0;
    if (closed != component->isClosed()) {
      if (closed)
        component->closeSwitch();
      else
        component->openSwitch();
    }
  }
  **mSubVoltageSource->mVoltageRef =
      1000.0 * mCommand * (1.0 + **mVoltagePerturbation);
  mSubVoltageSource->mnaPreStep(time, timeStepCount);
  mnaCompApplyRightSideVectorStamp(**mRightVector);
}

void EMT::Ph3::InverterKenyon2021::mnaParentPostStep(
    Real time, Int timeStepCount, Attribute<Matrix>::Ptr &leftVector) {
  // The solver updates network nodes. Internal electrical nodes belong here.
  for (const auto &node : mVirtualNodes)
    node->mnaUpdateVoltage(**leftVector);
  **mIntfVoltage = terminal(0)->node()->voltage();
  **mIntfCurrent = **mSubCouplingInductor->mIntfCurrent;
  **mActivePower = (**mIntfVoltage).cwiseProduct(**mIntfCurrent).sum();
  const Eigen::Vector3d voltage = **mIntfVoltage;
  const Eigen::Vector3d current = **mIntfCurrent;
  const Eigen::Vector3d quad(voltage(1) - voltage(2), voltage(2) - voltage(0),
                             voltage(0) - voltage(1));
  **mReactivePower = quad.dot(current) / std::sqrt(3.0);

  mPorts.col(0) = mBridgeNode->voltage() / 1000.0;
  mPorts.col(1) = mFilterNode->voltage() / 1000.0;
  mPorts.col(2) = mPccInside->voltage() / 1000.0;
  mPorts.col(3) = **mIntfVoltage / 1000.0;
  mPorts.col(4) = **mSubFilterInductor->mIntfCurrent / 1000.0;
  mPorts.col(5) = **mIntfCurrent / 1000.0;
  mPorts.col(6) = **mSubCapacitor->mIntfCurrent / 1000.0;
  mController->feedback(static_cast<Int>(mInverterType),
                        (timeStepCount + 1) * mTimeStep, mTimeStep, mPorts);
}

void EMT::Ph3::InverterKenyon2021::mnaParentAddPreStepDependencies(
    AttributeBase::List &prevStepDependencies,
    AttributeBase::List &attributeDependencies,
    AttributeBase::List &modifiedAttributes) {
  prevStepDependencies.push_back(mIntfCurrent);
  attributeDependencies.push_back(mVoltagePerturbation);
  modifiedAttributes.push_back(mFrequency);
  modifiedAttributes.push_back(mControlStatus);
  modifiedAttributes.push_back(mRightVector);
}

void EMT::Ph3::InverterKenyon2021::mnaParentAddPostStepDependencies(
    AttributeBase::List &prevStepDependencies,
    AttributeBase::List &attributeDependencies,
    AttributeBase::List &modifiedAttributes,
    Attribute<Matrix>::Ptr &leftVector) {
  attributeDependencies.push_back(leftVector);
  modifiedAttributes.push_back(mIntfVoltage);
  modifiedAttributes.push_back(mIntfCurrent);
  modifiedAttributes.push_back(mActivePower);
  modifiedAttributes.push_back(mReactivePower);
}

Bool EMT::Ph3::InverterKenyon2021::hasParameterChanged() {
  Bool changed = false;
  for (const auto &[branch, component] : mBreakers)
    changed |= component->hasParameterChanged();
  return changed;
}
