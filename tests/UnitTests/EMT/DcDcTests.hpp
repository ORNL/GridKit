/**
 * @file DcDcTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT DC-DC converter.
 */

#pragma once

#include <array>
#include <utility>
#include <vector>

#include <GridKit/Model/EMT/Component/Converter/DcDc/DcDc.hpp>

#include "ControllerTestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class DcDcTests
    {
      using ModelT        = EMT::DcDc<double, size_t>;
      using DcDcDataT     = ModelT::ModelDataT;
      using Parameters    = DcDcDataT::Parameters;
      using Buses         = DcDcDataT::Buses;
      using Outputs       = DcDcDataT::SignalOutputs;
      using InitialValues = DcDcDataT::InitialValues;

    public:
      /// Each documented condition on the parameters and the bus ports is enforced.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto converter = makeDcDcData();

        success *= !rejects(makeDcDcSystem(converter, 0.0, 0.0, 0.0));
        for (const auto& [parameter, value] : std::vector<std::pair<Parameters, double>>{{Parameters::R, -0.5}, {Parameters::L, 0.0}, {Parameters::fc, 0.0}, {Parameters::mu, 0.0}, {Parameters::alignment, 1.5}})
        {
          auto invalid                   = converter;
          invalid.parameters[parameter]  = value;
          success                       *= rejects(makeDcDcSystem(invalid, 0.0, 0.0, 0.0));
        }
        for (const auto bus : {Buses::vpos, Buses::vneg, Buses::vlow})
        {
          auto invalid = converter;
          invalid.buses.erase(bus);
          success *= rejects(makeDcDcSystem(invalid, 0.0, 0.0, 0.0));
        }

        return success.report(__func__);
      }

      /// The switched pole sets the slope of the current, and a load on each bus takes its current.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        SystemT system(makeLoadedSystem(0.75, 4.0));
        success *= system.allocate() == 0;
        system.yp().setToConst(1.0);
        success *= system.initialize() == 0;

        const auto* component  = system.getComponent("DcDc_DC1");
        success               *= matches("y", component->y(), {4.0, 0.75});
        success               *= matches("yp", component->yp(), {-60.0, 0.0}); // 4 * (-8 - 5 - 0.5 * 4)

        // The switching function and the current set the currents of the buses.
        success *= !initializes(makeLoadedSystem(0.5, 4.0));
        success *= !initializes(makeLoadedSystem(0.75, 5.0));

        return success.report(__func__);
      }

      /// Every documented equation, output, bus current and monitor, evaluated by hand, and the derivatives for each series of the modulation.
      TestOutcome equations()
      {
        TestStatus success = true;

        auto converter = makeDcDcData();
        monitorAll(converter);
        success *= outputsMatch<ModelT>(converter, {{Outputs::i, {0}}});

        SystemT system(makeDcDcSystem(converter, 0.0, 0.0, 0.0));
        success *= system.allocate() == 0;

        // A slow edge gives the duty ratio, and the pole is at 1 + 0.25 * 6.
        success *= matches("f", evaluateController(system, "DcDc_DC1", {7.0, 1.0, 4.0, 0.75}, {2.0, 0.25}, {0.5, 0.0}, 3), {1.5, 0.5});
        success *= matches("positive rail", system.getBus(2)->getResidual(), {0.5});
        success *= matches("negative rail", system.getBus(3)->getResidual(), {1.5});
        success *= matches("low side", system.getBus(4)->getResidual(), {-2.0});
        success *= monitorsMatch(system, 0.0, "t,DcDc_DC1_i,DcDc_DC1_s", {0.0, 2.0, 0.25});

        // Pulses, harmonics and the duty ratio
        for (const auto& [fc, mu] : std::vector<std::pair<double, double>>{{0.5, 4.0}, {0.5, 1.0}, {1000.0, 200.0}})
        {
          converter.parameters[Parameters::fc] = fc;
          converter.parameters[Parameters::mu] = mu;
          SystemT switched(makeDcDcSystem(converter, 0.0, 0.0, 0.0));
          success *= switched.allocate() == 0;
          success *= jacobianMatchesResidual(switched);
        }

        // At a duty ratio of 0.5 the pulse is from 0.125 to 0.625 of the carrier period.
        converter.parameters[Parameters::fc] = 1.0;
        SystemT pulses(makeDcDcSystem(converter, 0.0, 0.0, 0.0));
        success *= pulses.allocate() == 0;
        for (const auto& [time, s] : std::vector<std::array<double, 2>>{{0.375, 1.0}, {0.875, 0.0}, {3.375, 1.0}})
        {
          pulses.updateTime(time, 0.0);
          success *= matches("pulse", evaluateController(pulses, "DcDc_DC1", {7.0, 1.0, 4.0, 0.5}, {2.0, 0.25}, {0.5, 0.0}, 3), {1.5, s - 0.25});
        }

        return success.report(__func__);
      }

      /// The current is differential, and its tolerance follows the system power base and the base voltage of the low side.
      TestOutcome solverSettings()
      {
        TestStatus success = true;

        SystemT system(makeDcDcSystem(makeDcDcData(), 0.0, 0.0, 0.0));
        success *= system.allocate() == 0;

        success *= system.tagDifferentiable() == 0;
        success *= controllerTags(system, "DcDc_DC1") == std::vector<bool>{true, false};

        // 1 kVA over 1 kV
        success *= system.setAbsoluteTolerance(0.001) == 0;
        success *= matches("tolerance", system.getComponent("DcDc_DC1")->absoluteTolerance(), {1.0, 0.001});

        return success.report(__func__);
      }

    private:
      /// Converter between buses 2, 3 and 4 with the given voltages, and the signal of `makeControllerSystem`
      static SystemDataT makeDcDcSystem(const DcDcDataT& converter, double vpos, double vneg, double vlow)
      {
        auto data = makeControllerSystem<ModelT>(converter);
        data.bus.push_back(makeBusData(2, constant({vpos})));
        data.bus.push_back(makeBusData(3, constant({vneg})));
        data.bus.push_back(makeBusData(4, constant({vlow})));
        return data;
      }

      /// Converter without its signal, and loads that take the currents of a duty ratio of 0.75 and an inductor current of 4 A
      static SystemDataT makeLoadedSystem(double duty, double i)
      {
        auto converter                                = makeDcDcData();
        converter.initial_values[InitialValues::duty] = constant({duty});
        converter.initial_values[InitialValues::i]    = constant({i});

        auto data = makeDcDcSystem(converter, 6.0, 2.0, -8.0);
        data.device.back().signal_inputs.clear();
        data.device.push_back(makeRailLoad("POS", 2, 6.0, 3.0));
        data.device.push_back(makeRailLoad("NEG", 3, 2.0, 1.0));
        data.device.push_back(makeRailLoad("LOW", 4, -8.0, -4.0));
        return data;
      }

      static DcDcDataT makeDcDcData()
      {
        DcDcDataT data;
        data.device_class          = "DcDc";
        data.disambiguation_string = "DC1";
        data.parameters            = {{Parameters::R, 0.5}, {Parameters::L, 0.25}, {Parameters::fc, 1000.0}, {Parameters::alignment, 0.25}, {Parameters::mu, 200.0}};
        data.buses                 = {{Buses::vpos, {2, {}}}, {Buses::vneg, {3, {}}}, {Buses::vlow, {4, {}}}};
        data.initial_values        = {{InitialValues::duty, constant({0.75})}, {InitialValues::i, constant({4.0})}};
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
