/**
 * @file MpptTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT maximum power point tracking.
 */

#pragma once

#include <vector>

#include <GridKit/Model/EMT/Component/Controller/Mppt/Mppt.hpp>

#include "ControllerTestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class MpptTests
    {
      using ModelT        = EMT::Mppt<double, size_t>;
      using MpptDataT     = ModelT::ModelDataT;
      using Parameters    = MpptDataT::Parameters;
      using Buses         = MpptDataT::Buses;
      using Outputs       = MpptDataT::SignalOutputs;
      using InitialValues = MpptDataT::InitialValues;

    public:
      /// Each documented condition on the parameters and the bus ports is enforced.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto controller = makeMpptData();

        success *= !rejects(makeRailSystem(controller, 0.0, 0.0));
        for (const auto parameter : {Parameters::Tp, Parameters::Veps, Parameters::Km, Parameters::Kp, Parameters::Ki})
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

      /// The array sets the measurements and the voltage reference, and the power order sets the integral state.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        SystemT system(makeRailSystem(makeMpptData(), 1250.0, 250.0));
        success *= system.allocate() == 0;
        system.yp().setToConst(1.0);
        success *= system.initialize() == 0;

        const auto* component  = system.getComponent("Mppt_MP1");
        success               *= matches("y", component->y(), {1000.0, 0.5, 1000.0, 0.375, 0.375});
        success               *= matches("yp", component->yp(), {0.0, 0.0, 0.0, 0.0, 0.0});

        // The current keeps its initial value if the case leaves it out.
        auto data = makeRailSystem(makeMpptData(), 1250.0, 250.0);
        data.device.back().signal_inputs.clear();
        success *= initializes(data);

        return success.report(__func__);
      }

      /// Every documented equation, output and monitor, evaluated by hand, and the derivatives.
      TestOutcome equations()
      {
        TestStatus success = true;

        auto controller = makeMpptData();
        monitorAll(controller);
        success *= outputsMatch<ModelT>(controller, {{Outputs::pref, {4}}});

        SystemT system(makeRailSystem(controller, 0.0, 0.0));
        success *= system.allocate() == 0;

        // The voltage rises by 2 V and the power by 0.25 p.u.
        success *= matches("f", evaluateController(system, "Mppt_MP1", {1250.0, 250.0, 500.0}, {998.0, 0.25, 990.0, 0.5, -0.5}, {3.0, 0.25, 0.5, 0.75, 0.0}, 2), {
                                                                                                                                                                     5.0,               // -3 + 2 / 0.25
                                                                                                                                                                     0.75,              // -0.25 + 0.25 / 0.25
                                                                                                                                                                     -0.5 + 0.25 / 8.0, // 0.5 * 0.25 * 2 / (4 + 4)
                                                                                                                                                                     0.25,              // -0.75 + 0.125 * 8
                                                                                                                                                                     7.0,               // 0.5 + 0.5 + 0.75 * 8
                                                                                                                                                                 });
        success *= monitorsMatch(system, 0.0, "t,Mppt_MP1_v,Mppt_MP1_p,Mppt_MP1_vref,Mppt_MP1_x,Mppt_MP1_pref", {0.0, 998.0, 0.25, 990.0, 0.5, -0.5});

        success *= jacobianMatchesResidual(system);

        return success.report(__func__);
      }

      /// Only the power order is algebraic, and all tolerances are the relative one.
      TestOutcome solverSettings()
      {
        TestStatus success = true;

        SystemT system(makeRailSystem(makeMpptData(), 0.0, 0.0));
        success *= system.allocate() == 0;

        success *= system.tagDifferentiable() == 0;
        success *= controllerTags(system, "Mppt_MP1") == std::vector<bool>{true, true, true, true, false};

        success *= system.setAbsoluteTolerance(0.001) == 0;
        success *= matches("tolerance", system.getComponent("Mppt_MP1")->absoluteTolerance(), {0.001, 0.001, 0.001, 0.001, 0.001});

        return success.report(__func__);
      }

    private:
      /// Controller that reads the rails at the voltages `vpos` and `vneg`, and the signals of `makeControllerSystem`
      static SystemDataT makeRailSystem(const MpptDataT& controller, double vpos, double vneg)
      {
        auto data = makeControllerSystem<ModelT>(controller);
        data.bus.push_back(makeBusData(2, constant({vpos})));
        data.bus.push_back(makeBusData(3, constant({vneg})));
        return data;
      }

      /// Controller of an array at 1000 V and 0.5 MW
      static MpptDataT makeMpptData()
      {
        MpptDataT data;
        data.device_class          = "Mppt";
        data.disambiguation_string = "MP1";
        data.parameters            = {{Parameters::Tp, 0.25}, {Parameters::Veps, 2.0}, {Parameters::Km, 0.5}, {Parameters::Kp, 0.75}, {Parameters::Ki, 0.125}};
        data.buses                 = {{Buses::vpos, {2, {}}}, {Buses::vneg, {3, {}}}};
        data.initial_values        = {{InitialValues::i, constant({500.0})}, {InitialValues::pref, constant({0.375})}};
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
