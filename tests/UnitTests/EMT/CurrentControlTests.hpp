/**
 * @file CurrentControlTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT converter current control.
 */

#pragma once

#include <cmath>
#include <utility>
#include <vector>

#include <GridKit/Model/EMT/Component/Controller/CurrentControl/CurrentControl.hpp>

#include "ControllerTestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class CurrentControlTests
    {
      using ModelT              = EMT::CurrentControl<double, size_t>;
      using CurrentControlDataT = ModelT::ModelDataT;
      using Parameters          = CurrentControlDataT::Parameters;
      using Buses               = CurrentControlDataT::Buses;
      using Outputs             = CurrentControlDataT::SignalOutputs;
      using InitialValues       = CurrentControlDataT::InitialValues;

    public:
      /// Each documented condition on the parameters and the bus ports is enforced.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto controller = makeCurrentControlData();

        success *= !rejects(makeRailSystem(controller, 0.0, 0.0));
        for (const auto& [parameter, value] : std::vector<std::pair<Parameters, double>>{{Parameters::V, 0.0}, {Parameters::Kp, 0.0}, {Parameters::Ki, 0.0}, {Parameters::L, 0.0}, {Parameters::C, -0.5}, {Parameters::G, -0.5}, {Parameters::Tv, -0.5}, {Parameters::Mmax, 0.0}})
        {
          auto invalid                   = controller;
          invalid.parameters[parameter]  = value;
          success                       *= rejects(makeRailSystem(invalid, 0.0, 0.0));
        }

        for (const auto bus : {Buses::vpos, Buses::vneg})
        {
          auto invalid = controller;
          invalid.buses.erase(bus);
          success *= rejects(makeRailSystem(invalid, 0.0, 0.0));
        }

        return success.report(__func__);
      }

      /// The modulation signals set the integral states, and the current errors are zero.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        const auto controller = makeCurrentControlData();

        SystemT system(makeRailSystem(controller, 40.0, -24.0));
        success *= system.allocate() == 0;
        system.yp().setToConst(1.0);
        success *= system.initialize() == 0;

        const auto* component  = system.getComponent("CurrentControl_CC1");
        success               *= matches("y", component->y(), {
                                                    12.5,  // 32 * 0.25 - 4 + 2 * 4.25
                                                    -15.0, // -32 * 0.125 + 2 - 2 * 6.5
                                                    4.0,
                                                    -2.0,
                                                    0.25,
                                                    -0.125,
                                                });
        success               *= matches("yp", component->yp(), {0.0, 0.0, 0.0, 0.0, 0.0, 0.0});

        // Inputs that the case leaves out keep their initial values, and each value must agree with the others.
        auto       data    = makeRailSystem(controller, 40.0, -24.0);
        auto&      unwired = data.device.back();
        const auto initial = unwired.initial_values;
        unwired.signal_inputs.clear();
        success *= initializes(data);
        for (const auto& [value, wrong] : std::vector<std::pair<InitialValues, std::vector<double>>>{{InitialValues::vdq, {4.5, -2.0}},
                                                                                                     {InitialValues::vdq, {4.0, -2.5}},
                                                                                                     {InitialValues::idq, {7.0, 4.25}},
                                                                                                     {InitialValues::idq, {6.5, 4.75}},
                                                                                                     {InitialValues::omega, {8.5}},
                                                                                                     {InitialValues::ipcmd, {0.5}},
                                                                                                     {InitialValues::iqcmd, {0.25}},
                                                                                                     {InitialValues::mdq, {0.5, 0.5}}})
        {
          unwired.initial_values                                            = initial;
          unwired.initial_values[std::string(Utilities::enum_name(value))]  = constant(wrong);
          success                                                          *= !initializes(data);
        }

        // The DC link needs a voltage.
        for (const double vneg : {40.0, 64.0})
        {
          SystemT unpowered(makeRailSystem(controller, 40.0, vneg));
          success *= unpowered.allocate() == 0;
          success *= unpowered.getComponent("CurrentControl_CC1")->initialize() != 0;
        }

        return success.report(__func__);
      }

      /// Every documented equation, output and monitor, evaluated by hand within the largest modulation signal and at it, and the derivatives.
      TestOutcome equations()
      {
        TestStatus success = true;

        auto controller = makeCurrentControlData();
        monitorAll(controller);
        success *= outputsMatch<ModelT>(controller, {{Outputs::mdq, {4, 5}}});

        SystemT system(makeRailSystem(controller, 0.0, 0.0));
        success *= system.allocate() == 0;

        // The current errors are 6 and 4.375, and twice the voltage orders are 20 and 2.375.
        success *= matches("f", evaluateController(system, "CurrentControl_CC1", {40.0, -24.0, 3.0, -2.0, 1.5, -0.5, 8.0, 0.75, -0.25}, {2.0, -1.0, 4.0, -3.0, 0.5, 0.25}, {0.5, -0.5, 1.0, 2.0, 0.0, 0.0}, 2), {
                                                                                                                                                                                                                    4.0, // -0.5 + 0.75 * 6
                                                                                                                                                                                                                    0.5 + 0.75 * 4.375,
                                                                                                                                                                                                                    -1.625, // -0.625 - 4 + 3
                                                                                                                                                                                                                    -0.25,  // -0.625 * 2 + 3 - 2
                                                                                                                                                                                                                    -0.5 + 20.0 / 64.0,
                                                                                                                                                                                                                    -0.25 + 2.375 / 64.0,
                                                                                                                                                                                                                });
        success *= monitorsMatch(system, 0.0, "t,CurrentControl_CC1_xdq[1],CurrentControl_CC1_xdq[2],CurrentControl_CC1_vf[1],CurrentControl_CC1_vf[2],CurrentControl_CC1_mdq[1],CurrentControl_CC1_mdq[2]", {0.0, 2.0, -1.0, 4.0, -3.0, 0.5, 0.25});

        // The voltage orders 3 and 4 need twice the DC voltage of 10, so the integral states follow half of them.
        success *= matches("limit", evaluateController(system, "CurrentControl_CC1", {8.0, -2.0, 3.0, -2.0, 1.5, -0.5, 8.0, 0.75, -0.25}, {-5.0, 4.0 - 0.5 * 4.375, 4.0, -3.0, 0.5, 0.25}, {0.5, -0.5, 1.0, 2.0, 0.0, 0.0}, 2), {
                                                                                                                                                                                                                                    1.75, // -0.5 + 0.75 * (6 - 3)
                                                                                                                                                                                                                                    0.5 + 0.75 * 0.375,
                                                                                                                                                                                                                                    -1.625,
                                                                                                                                                                                                                                    -0.25,
                                                                                                                                                                                                                                    -0.2, // -0.5 + 0.5 * 0.6
                                                                                                                                                                                                                                    0.15, // -0.25 + 0.5 * 0.8
                                                                                                                                                                                                                                });

        success *= jacobianMatchesResidual(system);

        return success.report(__func__);
      }

      /// The measured voltages are differential with a time constant, and the tolerances of voltages follow the rated voltage.
      TestOutcome solverSettings()
      {
        TestStatus success = true;

        auto controller = makeCurrentControlData();
        for (const auto& [Tv, differential] : std::vector<std::pair<double, bool>>{{0.625, true}, {0.0, false}})
        {
          controller.parameters[Parameters::Tv] = Tv;
          SystemT system(makeRailSystem(controller, 0.0, 0.0));
          success *= system.allocate() == 0;

          success *= system.tagDifferentiable() == 0;
          success *= controllerTags(system, "CurrentControl_CC1") == std::vector<bool>{true, true, differential, differential, false, false};

          success *= system.setAbsoluteTolerance(0.001) == 0;
          success *= matches("tolerance", system.getComponent("CurrentControl_CC1")->absoluteTolerance(), {0.001 * RATED, 0.001 * RATED, 0.001 * RATED, 0.001 * RATED, 0.001, 0.001});
        }

        return success.report(__func__);
      }

    private:
      /// Rated voltage at which one per unit on 1 MVA has a peak phase current of 4 A
      static inline const double RATED = 250000.0 * std::sqrt(2.0 / 3.0);

      /// Controller that reads the rails at the voltages `vpos` and `vneg`, and the signals of `makeControllerSystem`
      static SystemDataT makeRailSystem(const CurrentControlDataT& controller, double vpos, double vneg)
      {
        auto data = makeControllerSystem<ModelT>(controller);
        data.bus.push_back(makeBusData(2, constant({vpos})));
        data.bus.push_back(makeBusData(3, constant({vneg})));
        return data;
      }

      /// Controller whose inductor voltage is 2 V/A and whose capacitor current is 1 A/V at 8 rad/s
      static CurrentControlDataT makeCurrentControlData()
      {
        CurrentControlDataT data;
        data.device_class          = "CurrentControl";
        data.disambiguation_string = "CC1";
        data.parameters            = {{Parameters::V, RATED}, {Parameters::Kp, 0.5}, {Parameters::Ki, 0.75}, {Parameters::L, 0.25}, {Parameters::C, 0.125}, {Parameters::G, 0.375}, {Parameters::Tv, 0.625}, {Parameters::Mmax, 0.5}};
        data.buses                 = {{Buses::vpos, {2, {}}}, {Buses::vneg, {3, {}}}};
        data.initial_values        = {{InitialValues::vdq, constant({4.0, -2.0})}, {InitialValues::idq, constant({6.5, 4.25})}, {InitialValues::omega, constant({8.0})}, {InitialValues::ipcmd, constant({0.75})}, {InitialValues::iqcmd, constant({-0.25})}, {InitialValues::mdq, constant({0.25, -0.125})}};
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
