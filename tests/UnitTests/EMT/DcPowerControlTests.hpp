/**
 * @file DcPowerControlTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT DC-DC converter power control.
 */

#pragma once

#include <utility>
#include <vector>

#include <GridKit/Model/EMT/Component/Controller/DcPowerControl/DcPowerControl.hpp>

#include "ControllerTestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class DcPowerControlTests
    {
      using ModelT              = EMT::DcPowerControl<double, size_t>;
      using DcPowerControlDataT = ModelT::ModelDataT;
      using Parameters          = DcPowerControlDataT::Parameters;
      using Buses               = DcPowerControlDataT::Buses;
      using Outputs             = DcPowerControlDataT::SignalOutputs;
      using InitialValues       = DcPowerControlDataT::InitialValues;

    public:
      /// Each documented condition on the parameters and the bus ports is enforced.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto controller = makeDcPowerControlData();

        success *= !rejects(makeRailSystem(controller, 0.0, 0.0));
        for (const auto parameter : {Parameters::Tp, Parameters::Kp, Parameters::Ki})
        {
          auto invalid                   = controller;
          invalid.parameters[parameter]  = 0.0;
          success                       *= rejects(makeRailSystem(invalid, 0.0, 0.0));
        }

        for (const auto bus : {Buses::vlow, Buses::vneg})
        {
          auto invalid = controller;
          invalid.buses.erase(bus);
          success *= rejects(makeRailSystem(invalid, 0.0, 0.0));
        }

        return success.report(__func__);
      }

      /// The voltage and the current set the measured power, and the duty ratio sets the integral state.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        const auto controller = makeDcPowerControlData();

        SystemT system(makeRailSystem(controller, 1250.0, 250.0));
        success *= system.allocate() == 0;
        system.yp().setToConst(1.0);
        success *= system.initialize() == 0;

        const auto* component  = system.getComponent("DcPowerControl_PC1");
        success               *= matches("y", component->y(), {0.5, 0.375, 0.375});
        success               *= matches("yp", component->yp(), {0.0, 0.0, 0.0});

        // Inputs that the case leaves out keep their initial values, and each value must agree with the others.
        auto       data    = makeRailSystem(controller, 1250.0, 250.0);
        auto&      unwired = data.device.back();
        const auto initial = unwired.initial_values;
        unwired.signal_inputs.clear();
        success *= initializes(data);
        for (const auto& [value, wrong] : std::vector<std::pair<InitialValues, double>>{{InitialValues::i, 750.0}, {InitialValues::pref, 0.25}, {InitialValues::duty, 1.5}})
        {
          unwired.initial_values                                            = initial;
          unwired.initial_values[std::string(Utilities::enum_name(value))]  = constant({wrong});
          success                                                          *= !initializes(data);
        }

        return success.report(__func__);
      }

      /// Every documented equation, output and monitor, evaluated by hand between the limits and at them, and the derivatives.
      TestOutcome equations()
      {
        TestStatus success = true;

        auto controller = makeDcPowerControlData();
        monitorAll(controller);
        success *= outputsMatch<ModelT>(controller, {{Outputs::duty, {2}}});

        SystemT system(makeRailSystem(controller, 0.0, 0.0));
        success *= system.allocate() == 0;

        success *= matches("f", evaluateController(system, "DcPowerControl_PC1", {1250.0, 250.0, 500.0, -0.5}, {0.25, 0.125, 0.75}, {1.0, 2.0, 0.0}, 2), {
                                                                                                                                                             1.0, // -1 + 8 * (0.5 - 0.25)
                                                                                                                                                             -2.0 + 1.5 * 0.625,
                                                                                                                                                             -0.25, // -0.75 + 0.125 + 0.5 * (0.25 + 0.5)
                                                                                                                                                         });
        success *= monitorsMatch(system, 0.0, "t,DcPowerControl_PC1_p,DcPowerControl_PC1_x,DcPowerControl_PC1_duty", {0.0, 0.25, 0.125, 0.75});

        // The duty ratio stays between 0 and 1.
        success *= matches("upper limit", evaluateController(system, "DcPowerControl_PC1", {1250.0, 250.0, 500.0, -5.0}, {0.25, 0.125, 0.75}, {1.0, 2.0, 0.0}, 2), {1.0, -2.0 + 1.5 * 0.625, 0.25});
        success *= matches("lower limit", evaluateController(system, "DcPowerControl_PC1", {1250.0, 250.0, 500.0, 5.0}, {0.25, 0.125, 0.75}, {1.0, 2.0, 0.0}, 2), {1.0, -2.0 + 1.5 * 0.625, -0.75});

        success *= jacobianMatchesResidual(system);

        return success.report(__func__);
      }

      /// The measured power and the integral state are differential, and all tolerances are per unit.
      TestOutcome solverSettings()
      {
        TestStatus success = true;

        SystemT system(makeRailSystem(makeDcPowerControlData(), 0.0, 0.0));
        success *= system.allocate() == 0;

        success *= system.tagDifferentiable() == 0;
        success *= controllerTags(system, "DcPowerControl_PC1") == std::vector<bool>{true, true, false};

        success *= system.setAbsoluteTolerance(0.001) == 0;
        success *= matches("tolerance", system.getComponent("DcPowerControl_PC1")->absoluteTolerance(), {0.001, 0.001, 0.001});

        return success.report(__func__);
      }

    private:
      /// Controller that reads the rails at the voltages `vlow` and `vneg`, and the signals of `makeControllerSystem`
      static SystemDataT makeRailSystem(const DcPowerControlDataT& controller, double vlow, double vneg)
      {
        auto data = makeControllerSystem<ModelT>(controller);
        data.bus.push_back(makeBusData(2, constant({vlow})));
        data.bus.push_back(makeBusData(3, constant({vneg})));
        return data;
      }

      /// Controller at a power of 0.5 MW from the low side
      static DcPowerControlDataT makeDcPowerControlData()
      {
        DcPowerControlDataT data;
        data.device_class          = "DcPowerControl";
        data.disambiguation_string = "PC1";
        data.parameters            = {{Parameters::Tp, 0.125}, {Parameters::Kp, 0.5}, {Parameters::Ki, 0.75}};
        data.buses                 = {{Buses::vlow, {2, {}}}, {Buses::vneg, {3, {}}}};
        data.initial_values        = {{InitialValues::i, constant({500.0})}, {InitialValues::pref, constant({0.5})}, {InitialValues::duty, constant({0.375})}};
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
