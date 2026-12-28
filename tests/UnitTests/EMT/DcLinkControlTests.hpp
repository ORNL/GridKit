/**
 * @file DcLinkControlTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT DC-link voltage and reactive-power control.
 */

#pragma once

#include <utility>
#include <vector>

#include <GridKit/Model/EMT/Component/Controller/DcLinkControl/DcLinkControl.hpp>

#include "ControllerTestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class DcLinkControlTests
    {
      using ModelT             = EMT::DcLinkControl<double, size_t>;
      using DcLinkControlDataT = ModelT::ModelDataT;
      using Parameters         = DcLinkControlDataT::Parameters;
      using Buses              = DcLinkControlDataT::Buses;
      using Outputs            = DcLinkControlDataT::SignalOutputs;
      using InitialValues      = DcLinkControlDataT::InitialValues;

    public:
      /// Each documented condition on the parameters and the bus ports is enforced.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto controller = makeDcLinkControlData();

        success *= !rejects(makeRailSystem(controller, 0.0, 0.0));
        for (const auto parameter : {Parameters::Kvp, Parameters::Kvi, Parameters::Kqp, Parameters::Kqi, Parameters::Imax})
        {
          auto invalid                   = controller;
          invalid.parameters[parameter]  = 0.0;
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

      /// The current orders set the integral states, and the errors are zero.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        const auto controller = makeDcLinkControlData();

        SystemT system(makeRailSystem(controller, 5.0, 1.0));
        success *= system.allocate() == 0;
        system.yp().setToConst(1.0);
        success *= system.initialize() == 0;

        const auto* component  = system.getComponent("DcLinkControl_VC1");
        success               *= matches("y", component->y(), {0.5, -0.75, 0.5, -0.75});
        success               *= matches("yp", component->yp(), {0.0, 0.0, 0.0, 0.0});

        // Inputs that the case leaves out keep their initial values, and each value must agree with the others.
        auto       data    = makeRailSystem(controller, 5.0, 1.0);
        auto&      unwired = data.device.back();
        const auto initial = unwired.initial_values;
        unwired.signal_inputs.clear();
        success *= initializes(data);
        for (const auto& [value, wrong] : std::vector<std::pair<InitialValues, double>>{{InitialValues::vref, 4.5}, {InitialValues::q, 1.0}, {InitialValues::qref, 2.0}, {InitialValues::ipcmd, 3.0}, {InitialValues::iqcmd, 3.0}})
        {
          unwired.initial_values                                            = initial;
          unwired.initial_values[std::string(Utilities::enum_name(value))]  = constant({wrong});
          success                                                          *= !initializes(data);
        }

        return success.report(__func__);
      }

      /// Every documented equation, output and monitor, evaluated by hand within the current limit and at it, and the derivatives.
      TestOutcome equations()
      {
        TestStatus success = true;

        auto controller = makeDcLinkControlData();
        monitorAll(controller);
        success *= outputsMatch<ModelT>(controller, {{Outputs::ipcmd, {2}}, {Outputs::iqcmd, {3}}});

        SystemT system(makeRailSystem(controller, 0.0, 0.0));
        success *= system.allocate() == 0;

        // The DC link is 2 V above its reference, and the reactive power 1 p.u. below its order.
        success *= matches("f", evaluateController(system, "DcLinkControl_VC1", {7.0, 1.0, 4.0, 0.5, 1.5}, {0.25, -0.5, 0.5, 0.75}, {0.5, 1.5, 0.0, 0.0}, 2), {
                                                                                                                                                                  -0.375, // -0.5 + 0.5 * (0.5 - 0.25)
                                                                                                                                                                  -0.875, // -1.5 + 0.5 * (0.75 + 0.5)
                                                                                                                                                                  0.75,   // -0.5 + 0.25 + 0.5 * 2
                                                                                                                                                                  -0.5,   // -0.75 - 0.5 + 0.75
                                                                                                                                                              });
        success *= monitorsMatch(system, 0.0, "t,DcLinkControl_VC1_xv,DcLinkControl_VC1_xq,DcLinkControl_VC1_ipcmd,DcLinkControl_VC1_iqcmd", {0.0, 0.25, -0.5, 0.5, 0.75});

        // Orders of 3 and 4 are twice the limit.
        success *= matches("limit", evaluateController(system, "DcLinkControl_VC1", {7.0, 1.0, 4.0, 0.5, 1.5}, {2.0, 3.25, 0.5, 0.75}, {0.5, 1.5, 0.0, 0.0}, 2), {-1.25, -2.75, 1.0, 1.25});

        success *= jacobianMatchesResidual(system);

        return success.report(__func__);
      }

      /// The integral states are differential, and all tolerances are per unit.
      TestOutcome solverSettings()
      {
        TestStatus success = true;

        SystemT system(makeRailSystem(makeDcLinkControlData(), 0.0, 0.0));
        success *= system.allocate() == 0;

        success *= system.tagDifferentiable() == 0;
        success *= controllerTags(system, "DcLinkControl_VC1") == std::vector<bool>{true, true, false, false};

        success *= system.setAbsoluteTolerance(0.001) == 0;
        success *= matches("tolerance", system.getComponent("DcLinkControl_VC1")->absoluteTolerance(), {0.001, 0.001, 0.001, 0.001});

        return success.report(__func__);
      }

    private:
      /// Controller that reads the rails at the voltages `vpos` and `vneg`, and the signals of `makeControllerSystem`
      static SystemDataT makeRailSystem(const DcLinkControlDataT& controller, double vpos, double vneg)
      {
        auto data = makeControllerSystem<ModelT>(controller);
        data.bus.push_back(makeBusData(2, constant({vpos})));
        data.bus.push_back(makeBusData(3, constant({vneg})));
        return data;
      }

      static DcLinkControlDataT makeDcLinkControlData()
      {
        DcLinkControlDataT data;
        data.device_class          = "DcLinkControl";
        data.disambiguation_string = "VC1";
        data.parameters            = {{Parameters::Kvp, 0.5}, {Parameters::Kvi, 0.25}, {Parameters::Kqp, 0.75}, {Parameters::Kqi, 0.375}, {Parameters::Imax, 2.5}};
        data.buses                 = {{Buses::vpos, {2, {}}}, {Buses::vneg, {3, {}}}};
        data.initial_values        = {{InitialValues::vref, constant({4.0})}, {InitialValues::q, constant({1.5})}, {InitialValues::qref, constant({1.5})}, {InitialValues::ipcmd, constant({0.5})}, {InitialValues::iqcmd, constant({-0.75})}};
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
