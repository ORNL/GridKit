/**
 * @file MmcControlTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT power control with frequency and voltage support.
 */

#pragma once

#include <cmath>
#include <numbers>
#include <utility>
#include <vector>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/EMT/Component/Controller/MmcControl/MmcControl.hpp>

#include "ControllerTestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class MmcControlTests
    {
      using ModelT          = EMT::MmcControl<double, size_t>;
      using MmcControlDataT = ModelT::ModelDataT;
      using Parameters      = MmcControlDataT::Parameters;
      using Outputs         = MmcControlDataT::SignalOutputs;
      using InitialValues   = MmcControlDataT::InitialValues;

    public:
      /// Each documented condition on the parameters is enforced.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto controller = makeMmcControlData();

        success *= !rejects(makeControllerSystem<ModelT>(controller));
        for (const auto& [parameter, value] : std::vector<std::pair<Parameters, double>>{{Parameters::Imax, 0.0}, {Parameters::Tf, 0.0}, {Parameters::Kd, -0.5}, {Parameters::Ki, -0.5}, {Parameters::Kv, -0.5}})
        {
          auto invalid                   = controller;
          invalid.parameters[parameter]  = value;
          success                       *= rejects(makeControllerSystem<ModelT>(invalid));
        }

        return success.report(__func__);
      }

      /// The frequency sets the measured one, and the current orders have the powers with their support.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        const auto controller = makeMmcControlData();

        SystemT system(makeControllerSystem<ModelT>(controller));
        success *= system.allocate() == 0;
        system.yp().setToConst(1.0);
        success *= system.initialize() == 0;

        const auto* component  = system.getComponent("MmcControl_MC1");
        success               *= matches("y", component->y(), {0.25, 0.375, 0.5});
        success               *= matches("yp", component->yp(), {0.0, 0.0, 0.0});

        // Inputs that the case leaves out keep their initial values, and each value must agree with the others.
        auto       data    = makeControllerSystem<ModelT>(controller);
        auto&      unwired = data.device.back();
        const auto initial = unwired.initial_values;
        unwired.signal_inputs.clear();
        success *= initializes(data);
        for (const auto& [value, wrong] : std::vector<std::pair<InitialValues, double>>{{InitialValues::vt, 2.5},
                                                                                        {InitialValues::omega, OMEGA_BASE},
                                                                                        {InitialValues::pref, 0.75},
                                                                                        {InitialValues::qref, 0.5},
                                                                                        {InitialValues::vref, 3.0},
                                                                                        {InitialValues::support, 0.25},
                                                                                        {InitialValues::ipcmd, 0.5},
                                                                                        {InitialValues::iqcmd, 0.75}})
        {
          unwired.initial_values                                            = initial;
          unwired.initial_values[std::string(Utilities::enum_name(value))]  = constant({wrong});
          success                                                          *= !initializes(data);
        }

        return success.report(__func__);
      }

      /// Every documented equation, output and monitor, evaluated by hand within the current limit, at it and at low voltage, and the derivatives.
      TestOutcome equations()
      {
        TestStatus success = true;

        auto controller = makeMmcControlData();
        monitorAll(controller);
        success *= outputsMatch<ModelT>(controller, {{Outputs::ipcmd, {1}}, {Outputs::iqcmd, {2}}});

        SystemT system(makeControllerSystem<ModelT>(controller));
        success *= system.allocate() == 0;

        // The frequency is 0.25 p.u. below the base and falls by 0.25 p.u./s, and the voltage is 0.5 p.u. below its reference.
        success *= matches("f", evaluateController(system, "MmcControl_MC1", {2.0, 0.75 * OMEGA_BASE, 0.5, 0.25, 2.5, 0.5}, {0.125, 0.25, 0.75}, {1.0, 0.0, 0.0}), {
                                                                                                                                                                       -0.75,                             // -1 + 2 * (0.25 - 0.125)
                                                                                                                                                                       -0.25 + 0.5 * (0.5 + 0.5 * 0.625), // 2 * 0.125 + 1.5 * 0.25 = 0.625
                                                                                                                                                                       -0.25,                             // -0.75 + 0.5 * (0.25 + 0.5 * 3 * 0.5)
                                                                                                                                                                   });
        success *= monitorsMatch(system, 0.0, "t,MmcControl_MC1_df,MmcControl_MC1_ipcmd,MmcControl_MC1_iqcmd", {0.0, 0.125, 0.25, 0.75});

        // Powers of 3 and 4 at a voltage of 2 are twice the current limit.
        success *= matches("limit", evaluateController(system, "MmcControl_MC1", {2.0, 0.75 * OMEGA_BASE, 3.0 - 0.5 * 0.625, 3.25, 2.5, 0.5}, {0.125, 0.25, 0.75}, {1.0, 0.0, 0.0}), {-0.75, 0.5, 0.25});

        // Without support, the smooth maximum blends the voltage floor and the current limit.
        const double scale  = std::sqrt(Math::max(0.05 * 0.05, 0.04 * 0.04));
        success            *= matches("low voltage", evaluateController(system, "MmcControl_MC1", {-0.5, OMEGA_BASE, 0.03, 0.04, 2.5, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}), {0.0, 0.03 / scale, 0.04 / scale});

        success *= jacobianMatchesResidual(system);

        return success.report(__func__);
      }

      /// The measured frequency is differential, and all tolerances are per unit.
      TestOutcome solverSettings()
      {
        TestStatus success = true;

        SystemT system(makeControllerSystem<ModelT>(makeMmcControlData()));
        success *= system.allocate() == 0;

        success *= system.tagDifferentiable() == 0;
        success *= controllerTags(system, "MmcControl_MC1") == std::vector<bool>{true, false, false};

        success *= system.setAbsoluteTolerance(0.001) == 0;
        success *= matches("tolerance", system.getComponent("MmcControl_MC1")->absoluteTolerance(), {0.001, 0.001, 0.001});

        return success.report(__func__);
      }

    private:
      static constexpr double OMEGA_BASE = 120.0 * std::numbers::pi;

      /// Controller with half of its support, at 45 Hz and 0.5 p.u. below the voltage reference
      static MmcControlDataT makeMmcControlData()
      {
        MmcControlDataT data;
        data.device_class          = "MmcControl";
        data.disambiguation_string = "MC1";
        data.parameters            = {{Parameters::Imax, 1.25}, {Parameters::Tf, 0.5}, {Parameters::Kd, 2.0}, {Parameters::Ki, 1.5}, {Parameters::Kv, 3.0}};
        data.initial_values        = {{InitialValues::vt, constant({2.0})}, {InitialValues::omega, constant({0.75 * OMEGA_BASE})}, {InitialValues::pref, constant({0.5})}, {InitialValues::qref, constant({0.25})}, {InitialValues::vref, constant({2.5})}, {InitialValues::support, constant({0.5})}, {InitialValues::ipcmd, constant({0.375})}, {InitialValues::iqcmd, constant({0.5})}};
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
