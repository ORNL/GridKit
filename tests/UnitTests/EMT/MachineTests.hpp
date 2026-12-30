/**
 * @file MachineTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT synchronous machine.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <functional>
#include <numbers>
#include <span>
#include <vector>

#include <GridKit/Model/EMT/Component/Controller/Tgov1/Tgov1.hpp>
#include <GridKit/Model/EMT/Component/Source/Machine/Machine.hpp>

#include "TestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class MachineTests
    {
      using MachineDataT  = EMT::MachineData<double, size_t>;
      using Parameters    = MachineDataT::Parameters;
      using Inputs        = MachineDataT::SignalInputs;
      using Outputs       = MachineDataT::SignalOutputs;
      using InitialValues = MachineDataT::InitialValues;

    public:
      /// Each documented condition on the parameters and the bus port is enforced.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto v       = constant({0.0, 0.0, 0.0});
        const auto machine = makeMachineData();

        success *= !rejects(makeMachineSystem(v, machine));
        success *= rejects(makeMachineSystem(constant({0.0, 0.0}), machine));

        auto invalid = machine;
        invalid.buses.clear();
        success *= rejects(makeMachineSystem(v, invalid));

        for (const auto parameter : {Parameters::S,
                                     Parameters::V,
                                     Parameters::f,
                                     Parameters::H,
                                     Parameters::Ll,
                                     Parameters::Lmd,
                                     Parameters::Lmq,
                                     Parameters::Rfd,
                                     Parameters::Llfd,
                                     Parameters::R1d,
                                     Parameters::Ll1d,
                                     Parameters::R1q,
                                     Parameters::Ll1q,
                                     Parameters::R2q,
                                     Parameters::Ll2q})
        {
          invalid = machine;
          invalid.parameters.erase(parameter);
          success                       *= rejects(makeMachineSystem(v, invalid));
          invalid.parameters[parameter]  = 0.0;
          success                       *= rejects(makeMachineSystem(v, invalid));
        }

        for (const auto parameter : {Parameters::F, Parameters::Rs, Parameters::S10, Parameters::Rfe})
        {
          invalid = machine;
          invalid.parameters.erase(parameter);
          success                       *= !rejects(makeMachineSystem(v, invalid));
          invalid.parameters[parameter]  = -0.5;
          success                       *= rejects(makeMachineSystem(v, invalid));
        }

        // A machine without both saturation factors does not saturate.
        invalid = machine;
        invalid.parameters.erase(Parameters::S12);
        success *= rejects(makeMachineSystem(v, invalid));
        invalid.parameters.erase(Parameters::S10);
        success                             *= !rejects(makeMachineSystem(v, invalid));
        invalid.parameters[Parameters::S12]  = -0.5;
        success                             *= rejects(makeMachineSystem(v, invalid));
        invalid                              = machine;
        invalid.parameters[Parameters::S10]  = 0.06;
        success                             *= rejects(makeMachineSystem(v, invalid));

        // The zero-sequence inductance is the leakage inductance if it is omitted.
        invalid = machine;
        invalid.parameters.erase(Parameters::L0);
        success                            *= !rejects(makeMachineSystem(v, invalid));
        invalid.parameters[Parameters::L0]  = 0.0;
        success                            *= rejects(makeMachineSystem(v, invalid));

        return success.report(__func__);
      }

      /// The bus voltage, the currents and the rotor angle set the flux linkages.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        // At half of the rated speed, the d and q axes have 0.8 and 1 p.u. of the voltage and 2 and 1.2 p.u. of the current, which
        // contains the iron loss, and both saturate. A load takes the current of the machine.
        const auto v           = balanced(2.0, -0.64, 2.48);
        const auto load        = makeLoadData("LD1", makeLoadImpedance(0.46, 0.39), balanced(2.0, -2.0, -2.0));
        auto       machine     = makeMachineData();
        machine.initial_values = {{InitialValues::pmech, constant({1.99})},
                                  {InitialValues::efd, constant({14.4})},
                                  {InitialValues::speed, constant({-0.5})},
                                  {InitialValues::ifd, constant({14.4})},
                                  {InitialValues::i, balanced(2.0, 2.0, 2.0)},
                                  {InitialValues::theta, constant({THETA})}};

        SystemT system(makeMachineSystem(v, machine, {load}));
        success *= system.allocate() == 0;
        system.yp().setToConst(1.0);
        success *= system.initialize() == 0;

        const auto*         component = system.getComponent("Machine_G1");
        std::vector<double> y{THETA, -0.5, 2.3, -2.1, 0.0, 5.2, 2.8, -1.8, -1.8, 2.8, -1.8, 14.4};
        std::vector<double> yp(12, 0.0);
        yp[0] = 2.0;
        for (const auto& [re, im] : balanced(2.0, 2.0, 2.0).values)
        {
          y.push_back(re);
          yp.push_back(-2.0 * im);
        }
        success *= matches("y", component->y(), y);
        success *= matches("yp", component->yp(), yp);

        // A negative sequence rotates at twice the rated speed relative to the rotor.
        auto reverse = balanced(4.0, 0.2, 0.0);
        std::swap(reverse.values[1], reverse.values[2]);
        auto unloaded = makeMachineData();
        unloaded.parameters.erase(Parameters::Rfe);
        unloaded.parameters[Parameters::F] = 0.0;
        SystemT ripple(makeMachineSystem(reverse, unloaded));
        success     *= ripple.allocate() == 0;
        success     *= ripple.initialize() == 0;
        auto* rotor  = ripple.getComponent("Machine_G1");
        success     *= std::abs(rotor->y().getData()[3] - 0.1) < 1e-12;
        success     *= std::abs(rotor->yp().getData()[2] - 0.8) < 1e-12;

        // Each value must agree with the others.
        for (const auto value : {InitialValues::pmech, InitialValues::efd, InitialValues::speed, InitialValues::ifd, InitialValues::theta})
        {
          auto invalid                   = machine;
          invalid.initial_values[value]  = constant({0.75});
          success                       *= !initializes(makeMachineSystem(v, invalid, {load}));
        }
        auto stopped                                  = machine;
        stopped.initial_values[InitialValues::speed]  = constant({-1.0});
        success                                      *= !initializes(makeMachineSystem(v, stopped, {load}));

        auto unbalanced                                           = machine;
        unbalanced.initial_values[InitialValues::i].values[1][1] += 1.0;
        success                                                  *= !initializes(makeMachineSystem(v, unbalanced, {load}));

        machine.initial_values.clear();
        success *= !initializes(makeMachineSystem(v, machine, {load}));

        return success.report(__func__);
      }

      /// Close the speed and mechanical power loop in both device orders.
      TestOutcome governor()
      {
        TestStatus success  = true;
        using GovernorT     = EMT::Tgov1<double, size_t>;
        using GovernorDataT = GovernorT::ModelDataT;
        using ParameterT    = GovernorDataT::Parameters;
        using InitialValueT = GovernorDataT::InitialValues;

        // At rated speed, 18 W supplies the friction of the 9 VA machine.
        auto machine                                 = makeMachineData();
        machine.signal_outputs                       = {{Outputs::speed, 1}};
        machine.signal_inputs                        = {{Inputs::pmech, 2}};
        machine.initial_values[InitialValues::pmech] = constant({1.0});
        machine.initial_values[InitialValues::i]     = balanced(4.0, 0.0, 0.0);

        GovernorDataT governor;
        governor.device_class          = "Tgov1";
        governor.disambiguation_string = "GOV1";
        governor.parameters            = {{ParameterT::Trate, 36.0e-6}, {ParameterT::R, 0.5}, {ParameterT::T1, 1.0}, {ParameterT::Dt, 0.25}};
        governor.signal_inputs         = {{GovernorDataT::SignalInputs::speed, 1}};
        governor.signal_outputs        = {{GovernorDataT::SignalOutputs::pmech, 2}};
        governor.initial_values        = {{InitialValueT::speed, constant({0.0})},
                                          {InitialValueT::pref, constant({0.5})},
                                          {InitialValueT::pmech, constant({1.0})}};

        auto data = makeMachineSystem(balanced(4.0, 0.0, 0.0), machine);
        data.device.push_back(EMT::deviceData(GovernorT::MANIFEST, governor));
        for (int order = 0; order < 2; ++order)
        {
          SystemT system(data);
          success *= system.allocate() == 0;
          success *= system.initialize() == 0;

          const auto& turbine   = *system.getComponent("Tgov1_GOV1");
          const auto  speed     = system.getComponent("Machine_G1")->getVariableIndex(static_cast<size_t>(EMT::MachineInternalVariables::OMEGA));
          const auto  power     = turbine.getVariableIndex(static_cast<size_t>(GovernorT::InternalVariablesT::PMECH));
          const auto  jacobian  = evaluateJacobian(system);
          success              *= isEqual(jacobian.at(speed).at(power), 2.0);
          success              *= isEqual(jacobian.at(power).at(speed), -0.5);

          success *= system.set("Tgov1_GOV1", "pref", {0.75});
          success *= system.evaluateResidual() == 0;
          success *= matches("reference step", turbine.getResidual(), {0.0, 0.25, 0.0});
          success *= system.initialize() == 0;
          std::ranges::reverse(data.device);
        }
        return success.report(__func__);
      }

      /// Every documented equation, output and monitor, evaluated by hand at one state, and the derivatives.
      TestOutcome equations()
      {
        TestStatus success = true;

        auto machine = makeMachineData();
        monitorAll(machine);
        success *= outputsMatch<EMT::Machine<double, size_t>>(machine,
                                                              {{Outputs::speed, {1}}, {Outputs::ifd, {11}}, {Outputs::i, {12, 13, 14}}});

        // The mechanical power follows the speed deviation, and the field voltage the field current.
        machine.signal_inputs  = {{Inputs::pmech, 1}, {Inputs::efd, 2}};
        machine.signal_outputs = {{Outputs::speed, 1}, {Outputs::ifd, 2}};

        SystemT system(makeMachineSystem(constant({0.0, 0.0, 0.0}), machine));
        success         *= system.allocate() == 0;
        auto* component  = system.getComponent("Machine_G1");
        success         *= system.getBus(1)->initialize() == 0;
        success         *= component->initialize() == 0;

        // The axes d, q and 0 have the voltages 2.2, 0.4 and 0.5 and the currents 1, 2 and -2. The air-gap flux linkages are 1 and
        // 2 beyond the onset of saturation, which divides the magnetizing inductances by 1.5 and 3.
        constexpr double SQRT3 = std::numbers::sqrt3;
        assign(system.getBus(1)->y(), {3.0, 2.0 * SQRT3, -2.0 * SQRT3});
        assign(component->y(), {THETA, 1.0, 1.55, -3.3, 1.25, 2.05, 4.3, -1.3, -3.55, 1.8, -2.8, 3.0, 1.0, 2.0, -4.0});
        assign(component->yp(), {2.0, 0.25, 1.0, -1.0, 2.0, 1.0, 0.5, -0.5, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0});

        success *= system.evaluateResidual() == 0;
        success *= matches("bus", system.getBus(1)->getResidual(), {1.0, 2.0, -4.0});
        success *= matches("machine", component->getResidual(), {
                                                                    6.0,          // -2 + 4 * 2
                                                                    -11.4,        // -8 * 0.25 + 2 * 1 / 2 - (1.55 * 2 + 3.3 * 1) - 2 * 2
                                                                    -4.525,       // -1 / 4 - 2 * 3.3 + 0.125 * 1 + 2.2
                                                                    -2.2,         // 1 / 4 - 2 * 1.55 + 0.125 * 2 + 0.4
                                                                    -0.25,        // -2 / 4 - 0.125 * 2 + 0.5
                                                                    0.625,        // -1 / 4 + 1.75 * (3 / 3 - 0.5)
                                                                    -7.125,       // -0.5 / 4 - 3.5 * 2
                                                                    -3.375,       // 0.5 / 4 - 0.875 * 4
                                                                    1.0,          // -1 / 4 + 2.5 * 0.5
                                                                    1.2,          // -1.8 + 3 / 1.5 * (0.5 + 2 - 1)
                                                                    3.925,        // 2.8 + 2.25 / 3 * (4 - 0.5 - 2)
                                                                    -1.5,         // -3 + 3 * 0.5
                                                                    -16.0,        // -1 + 3 * (-2 - 1) - 2 * 3
                                                                    -6.5 - SQRT3, // -2 + 3 * (-2 + 0.5 + sqrt(3)) - 4 * sqrt(3)
                                                                    -0.5 + SQRT3, // 4 + 3 * (-2 + 0.5 - sqrt(3)) + 4 * sqrt(3)
                                                                },
                           ROUNDING);
        // theta, omega, speed, the nine flux linkages, id, iq, i0, ifd, i1d, i1q, i2q, te, i
        success *= monitorsMatch(system, 0.0, "t,Machine_G1_theta,Machine_G1_omega,Machine_G1_speed,Machine_G1_psid,Machine_G1_psiq,"
                                              "Machine_G1_psi0,Machine_G1_psifd,Machine_G1_psi1d,Machine_G1_psi1q,Machine_G1_psi2q,"
                                              "Machine_G1_psiad,Machine_G1_psiaq,Machine_G1_id,Machine_G1_iq,Machine_G1_i0,"
                                              "Machine_G1_ifd,Machine_G1_i1d,Machine_G1_i1q,Machine_G1_i2q,Machine_G1_te,"
                                              "Machine_G1_i[1],Machine_G1_i[2],Machine_G1_i[3]",
                                 {0.0, THETA, 1.0, 2.0, 1.55, -3.3, 1.25, 2.05, 4.3, -1.3, -3.55, 1.8, -2.8, 0.5, 1.0, -1.0, 3.0, 1.0, 2.0, -0.25, 3.2, 1.0, 2.0, -4.0},
                                 ROUNDING);

        // At speed deviation 1, pmech follows speed on a system base twice the machine rating.
        // With alpha = 0.5 the speed derivative is -2 H alpha + 2 / (1 + speed)^2 - F.
        const auto speed     = component->getVariableIndex(static_cast<size_t>(EMT::MachineInternalVariables::OMEGA));
        const auto jacobian  = evaluateJacobian(system);
        success             *= isEqual(jacobian.at(speed).at(speed), -5.5);

        // The opposite flux linkages saturate equally.
        using StateT = EMT::MachineInternalVariables;
        auto* flux   = component->y().getData() + static_cast<size_t>(StateT::PSID);
        std::transform(flux, flux + 9, flux, std::negate<>());
        component->y().setDataUpdated();
        success *= system.evaluateResidual() == 0;
        success *= matches("saturated", std::span(component->getResidual().getData() + static_cast<size_t>(StateT::PSIAD), 2), {-1.2, -3.925}, ROUNDING);

        // The magnetizing inductances of a machine without saturation factors are constant.
        machine.parameters.erase(Parameters::S10);
        machine.parameters.erase(Parameters::S12);
        SystemT unsaturated(makeMachineSystem(constant({0.0, 0.0, 0.0}), machine));
        success      *= unsaturated.allocate() == 0;
        auto& linear  = *unsaturated.getComponent("Machine_G1");
        std::copy_n(component->y().getData(), component->size(), linear.y().getData());
        linear.y().setDataUpdated();
        success *= unsaturated.evaluateResidual() == 0;
        success *= matches("unsaturated", std::span(linear.getResidual().getData() + static_cast<size_t>(StateT::PSIAD), 2), {-2.7, -6.175}, ROUNDING);

        // Mechanical torque varies as 1 / (1 + speed). Resolve the curvature near standstill.
        success *= jacobianMatchesResidual(system, 1.0e-6);

        return success.report(__func__);
      }

      /// The motion and the winding flux linkages are differential, and tolerances are per unit or follow the system base.
      TestOutcome solverSettings()
      {
        TestStatus success = true;

        SystemT system(makeMachineSystem(constant({0.0, 0.0, 0.0}), makeMachineData()));
        success *= system.allocate() == 0;

        const auto&       model = *system.getComponent("Machine_G1");
        std::vector<bool> differential(system.size(), false);
        for (size_t j = 0; j < 9; ++j)
        {
          differential[model.getVariableIndex(j)] = true;
        }
        success *= system.tagDifferentiable() == 0;
        success *= system.tag() == differential;

        // 18 VA over 1 kV
        std::vector<double> tolerance(15, 0.001);
        std::fill_n(tolerance.begin() + 12, 3, 18.0e-6);
        success *= system.setAbsoluteTolerance(0.001) == 0;
        success *= matches("tolerance", system.getComponent("Machine_G1")->absoluteTolerance(), tolerance);

        return success.report(__func__);
      }

    private:
      /// Rounding of terms that cancel, at most 6.1e-16
      static constexpr double ROUNDING = 1.0e-15;

      /// Rotor angle with the cosine 0.6 and the sine 0.8
      static inline const double THETA = std::atan2(4.0, 3.0);

      /// Machine on bus 1 at the rated speed, without voltages and currents. The rated frequency is 4 rad/s and the peak bases are
      /// 2 V and 3 A. The machine saturates from 0.8 p.u. with the coefficient 0.5.
      static MachineDataT makeMachineData()
      {
        MachineDataT data;
        data.device_class          = "Machine";
        data.disambiguation_string = "G1";
        data.parameters            = {{Parameters::S, 9.0},
                                      {Parameters::V, std::sqrt(6.0)},
                                      {Parameters::f, 2.0 * std::numbers::inv_pi},
                                      {Parameters::H, 4.0},
                                      {Parameters::F, 2.0},
                                      {Parameters::Rs, 0.125},
                                      {Parameters::Ll, 0.25},
                                      {Parameters::Lmd, 3.0},
                                      {Parameters::Lmq, 2.25},
                                      {Parameters::L0, 0.625},
                                      {Parameters::Rfd, 1.75},
                                      {Parameters::Llfd, 0.5},
                                      {Parameters::R1d, 3.5},
                                      {Parameters::Ll1d, 1.25},
                                      {Parameters::R1q, 0.875},
                                      {Parameters::Ll1q, 0.375},
                                      {Parameters::R2q, 2.5},
                                      {Parameters::Ll2q, 1.5},
                                      {Parameters::S10, 0.02},
                                      {Parameters::S12, 0.08},
                                      {Parameters::Rfe, 0.75}};
        data.buses                 = {{EMT::MachineBuses::bus, {1, {}}}};
        data.initial_values        = {{InitialValues::pmech, constant({0.0})},
                                      {InitialValues::efd, constant({0.0})},
                                      {InitialValues::speed, constant({0.0})},
                                      {InitialValues::ifd, constant({0.0})},
                                      {InitialValues::i, constant({0.0, 0.0, 0.0})},
                                      {InitialValues::theta, constant({0.0})}};
        return data;
      }

      /// Impedance `R + L s` of three uncoupled phases
      static VectorFitData makeLoadImpedance(double R, double L)
      {
        VectorFitData data;
        data.D = {{R, 0.0, 0.0}, {0.0, R, 0.0}, {0.0, 0.0, R}};
        data.E = {{L, 0.0, 0.0}, {0.0, L, 0.0}, {0.0, 0.0, L}};
        return data;
      }

      /// Bus 1 with the voltage `v`, and the given devices, on a base of twice the rated power of the machine
      static SystemDataT makeMachineSystem(const InitialValue& v, const MachineDataT& machine, const std::vector<LoadZDataT>& loads = {})
      {
        auto data = makeSystemData(v, loads);
        data.device.push_back(EMT::deviceData(EMT::MACHINE_MANIFEST, machine));
        data.va_base = 18.0;
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
