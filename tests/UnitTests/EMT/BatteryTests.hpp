/**
 * @file BatteryTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT battery.
 */

#pragma once

#include <vector>

#include <GridKit/Model/EMT/Component/Source/Battery/Battery.hpp>

#include "TestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class BatteryTests
    {
      using ModelT        = EMT::Battery<double, size_t>;
      using BatteryDataT  = ModelT::ModelDataT;
      using Parameters    = BatteryDataT::Parameters;
      using Buses         = BatteryDataT::Buses;
      using InitialValues = BatteryDataT::InitialValues;

    public:
      /// Each documented condition on the parameters and the bus ports is enforced.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto v       = constant({0.0});
        const auto battery = makeBatteryData(18.0);

        success *= !rejects(makeBatterySystem(v, v, {battery}));
        success *= rejects(makeBatterySystem(constant({0.0, 0.0}), v, {battery}));
        success *= rejects(makeBatterySystem(v, constant({0.0, 0.0}), {battery}));

        for (const auto parameter : {Parameters::E, Parameters::R})
        {
          auto invalid                   = battery;
          invalid.parameters[parameter]  = 0.0;
          success                       *= rejects(makeBatterySystem(v, v, {invalid}));
        }
        for (const auto bus : {Buses::vpos, Buses::vneg})
        {
          auto invalid = battery;
          invalid.buses.erase(bus);
          success *= rejects(makeBatterySystem(v, v, {invalid}));
        }

        return success.report(__func__);
      }

      /// One battery charges another.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        const auto battery = makeBatteryData(18.0);

        auto charged                      = makeBatteryData(-18.0);
        charged.disambiguation_string     = "BAT2";
        charged.parameters[Parameters::E] = 2.5;
        charged.parameters[Parameters::R] = 0.25;

        const auto vpos = constant({9.0});
        const auto vneg = constant({2.0});
        SystemT    system(makeBatterySystem(vpos, vneg, {battery, charged}));
        success *= system.allocate() == 0;
        system.yp().setToConst(1.0);
        success *= system.initialize() == 0;
        success *= matches("y", system.getComponent("Battery_BAT1")->y(), {18.0});
        success *= matches("yp", system.getComponent("Battery_BAT1")->yp(), {0.0});

        success *= !initializes(makeBatterySystem(vpos, vneg, {makeBatteryData(17.0), charged}));

        return success.report(__func__);
      }

      /// The documented equation, the terminal currents and the monitor, evaluated by hand, and the derivatives.
      TestOutcome equations()
      {
        TestStatus success = true;

        const auto v       = constant({0.0});
        auto       battery = makeBatteryData(18.0);
        monitorAll(battery);

        SystemT system(makeBatterySystem(v, v, {battery}));
        success *= system.allocate() == 0;
        assign(system.getBus(1)->y(), {9.0});
        assign(system.getBus(2)->y(), {2.0});
        assign(system.getComponent("Battery_BAT1")->y(), {3.0});
        success *= system.evaluateResidual() == 0;
        success *= matches("f", system.getComponent("Battery_BAT1")->getResidual(), {15.0});
        success *= matches("positive terminal", system.getBus(1)->getResidual(), {3.0});
        success *= matches("negative terminal", system.getBus(2)->getResidual(), {-3.0});
        success *= monitorsMatch(system, 0.0, "t,Battery_BAT1_i", {0.0, 3.0});

        success *= jacobianMatchesResidual(system);

        return success.report(__func__);
      }

      /// The current is algebraic, and its tolerance is that of the system power base at the open-circuit voltage.
      TestOutcome solverSettings()
      {
        TestStatus success = true;

        const auto v = constant({0.0});
        SystemT    system(makeBatterySystem(v, v, {makeBatteryData(18.0)}));
        success *= system.allocate() == 0;

        success *= system.tagDifferentiable() == 0;
        success *= !system.tag()[system.getComponent("Battery_BAT1")->getVariableIndex(0)];

        // 1 kVA over 16 V
        success *= system.setAbsoluteTolerance(0.001) == 0;
        success *= matches("tolerance", system.getComponent("Battery_BAT1")->absoluteTolerance(), {62.5});

        return success.report(__func__);
      }

    private:
      static SystemDataT makeBatterySystem(const InitialValue& v, const InitialValue& vneg, const std::vector<BatteryDataT>& devices)
      {
        auto data = makeSystemData(v);
        data.bus.push_back(makeBusData(2, vneg));
        for (const auto& device : devices)
        {
          data.device.push_back(EMT::deviceData(ModelT::MANIFEST, device));
        }
        return data;
      }

      /// Battery of 16 V behind 0.5 ohm from bus 2 to bus 1 with the current `i`
      static BatteryDataT makeBatteryData(double i)
      {
        BatteryDataT data;
        data.device_class          = "Battery";
        data.disambiguation_string = "BAT1";
        data.parameters            = {{Parameters::E, 16.0}, {Parameters::R, 0.5}};
        data.buses                 = {{Buses::vpos, {1, {}}}, {Buses::vneg, {2, {}}}};
        data.initial_values        = {{InitialValues::i, constant({i})}};
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
