/**
 * @file PvArrayTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT photovoltaic array.
 */

#pragma once

#include <array>
#include <utility>
#include <vector>

#include <GridKit/Model/EMT/Component/Source/PvArray/PvArray.hpp>

#include "ControllerTestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class PvArrayTests
    {
      using ModelT        = EMT::PvArray<double, size_t>;
      using PvArrayDataT  = ModelT::ModelDataT;
      using Parameters    = PvArrayDataT::Parameters;
      using Buses         = PvArrayDataT::Buses;
      using Outputs       = PvArrayDataT::SignalOutputs;
      using InitialValues = PvArrayDataT::InitialValues;

    public:
      /// Each documented condition on the curve and the bus ports is enforced.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto v     = constant({0.0});
        const auto array = makePvArrayData();

        success *= !rejects(makePvArraySystem(array, v, v));
        success *= rejects(makePvArraySystem(array, constant({0.0, 0.0}), v));
        success *= rejects(makePvArraySystem(array, v, constant({0.0, 0.0})));

        for (const auto& [parameter, points] : std::vector<std::pair<Parameters, std::vector<double>>>{{Parameters::V, {0.0, 4.0, 32.0, 60.0}},
                                                                                                       {Parameters::V, {1.0, 4.0, 32.0, 60.0, 64.0}},
                                                                                                       {Parameters::V, {0.0, 4.0, 4.0, 60.0, 64.0}},
                                                                                                       {Parameters::I, {40.0, 39.0, 25.0, 0.0}},
                                                                                                       {Parameters::I, {40.0, 39.0, 40.0, 4.0, 0.0}},
                                                                                                       {Parameters::I, {40.0, 39.0, 25.0, 4.0, 2.0}},
                                                                                                       {Parameters::I, {0.0, 0.0, 0.0, 0.0, 0.0}}})
        {
          auto invalid                   = array;
          invalid.parameters[parameter]  = points;
          success                       *= rejects(makePvArraySystem(invalid, v, v));
        }
        for (const auto bus : {Buses::vpos, Buses::vneg})
        {
          auto invalid = array;
          invalid.buses.erase(bus);
          success *= rejects(makePvArraySystem(invalid, v, v));
        }

        return success.report(__func__);
      }

      /// The array at half the irradiance of its curve feeds a load on each rail.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        SystemT system(makeLoadedSystem(0.5, 16.5));
        success *= system.allocate() == 0;
        system.yp().setToConst(1.0);
        success *= system.initialize() == 0;
        success *= matches("y", system.getComponent("PvArray_PV1")->y(), {16.5});
        success *= matches("yp", system.getComponent("PvArray_PV1")->yp(), {0.0});

        // Above its open-circuit voltage the array takes a current.
        success *= initializes(makeLoadedSystem(0.5, -32.0, 124.0));

        success *= !initializes(makeLoadedSystem(0.75, 16.5));
        success *= !initializes(makeLoadedSystem(0.5, 17.0));
        success *= !initializes(makeLoadedSystem(-0.5, -16.5));

        return success.report(__func__);
      }

      /// The documented equation on each segment of the curve, the output, the terminal currents and the monitor, and the derivatives.
      TestOutcome equations()
      {
        TestStatus success = true;

        const auto v     = constant({0.0});
        auto       array = makePvArrayData();
        monitorAll(array);
        success *= outputsMatch<ModelT>(array, {{Outputs::i, {0}}});

        SystemT system(makePvArraySystem(array, v, v));
        success *= system.allocate() == 0;

        // Voltage, irradiance and current of the curve at that irradiance
        for (const auto& [voltage, irradiance, current] : std::vector<std::array<double, 3>>{{-64.0, 2.0, 112.0}, {16.0, 0.5, 16.5}, {48.0, 2.0, 26.0}, {128.0, 0.5, -32.0}})
        {
          success *= matches("f", evaluateController(system, "PvArray_PV1", {voltage - 3.0, -3.0, irradiance}, {5.0}, {0.0}, 2), {current - 5.0});
          success *= matches("positive terminal", system.getBus(2)->getResidual(), {5.0});
          success *= matches("negative terminal", system.getBus(3)->getResidual(), {-5.0});
        }
        success *= monitorsMatch(system, 0.0, "t,PvArray_PV1_i", {0.0, 5.0});

        // The same slopes within the voltages of the derivative check
        array.parameters[Parameters::V] = std::vector<double>{0.0, 1.0, 2.0, 3.0, 4.0};
        array.parameters[Parameters::I] = std::vector<double>{2.5, 2.25, 1.75, 1.0, 0.0};
        SystemT narrow(makePvArraySystem(array, v, v));
        success *= narrow.allocate() == 0;
        success *= jacobianMatchesResidual(narrow);

        return success.report(__func__);
      }

      /// The current is algebraic, and its tolerance follows the short-circuit current.
      TestOutcome solverSettings()
      {
        TestStatus success = true;

        const auto v = constant({0.0});
        SystemT    system(makePvArraySystem(makePvArrayData(), v, v));
        success *= system.allocate() == 0;

        success *= system.tagDifferentiable() == 0;
        success *= !controllerTags(system, "PvArray_PV1").front();

        success *= system.setAbsoluteTolerance(0.001) == 0;
        success *= matches("tolerance", system.getComponent("PvArray_PV1")->absoluteTolerance(), {0.04});

        return success.report(__func__);
      }

    private:
      /// Array between buses 2 and 3 with the given voltages, and the signal of `makeControllerSystem`
      static SystemDataT makePvArraySystem(const PvArrayDataT& array, const InitialValue& vpos, const InitialValue& vneg)
      {
        auto data = makeControllerSystem<ModelT>(array);
        data.bus.push_back(makeBusData(2, vpos));
        data.bus.push_back(makeBusData(3, vneg));
        return data;
      }

      /// Array from -4 V to `vpos` without its signal, and the loads that take the current `i` from its terminals
      static SystemDataT makeLoadedSystem(double irradiance, double i, double vpos = 12.0)
      {
        auto array                                      = makePvArrayData();
        array.initial_values[InitialValues::irradiance] = constant({irradiance});
        array.initial_values[InitialValues::i]          = constant({i});

        auto data = makePvArraySystem(array, constant({vpos}), constant({-4.0}));
        data.device.back().signal_inputs.clear();
        data.device.push_back(makeRailLoad("POS", 2, vpos, i));
        data.device.push_back(makeRailLoad("NEG", 3, -4.0, -i));
        return data;
      }

      /// Array whose curve falls by 0.25, 0.5, 0.75 and 1 A/V
      static PvArrayDataT makePvArrayData()
      {
        PvArrayDataT data;
        data.device_class          = "PvArray";
        data.disambiguation_string = "PV1";
        data.parameters            = {{Parameters::V, std::vector<double>{0.0, 4.0, 32.0, 60.0, 64.0}}, {Parameters::I, std::vector<double>{40.0, 39.0, 25.0, 4.0, 0.0}}};
        data.buses                 = {{Buses::vpos, {2, {}}}, {Buses::vneg, {3, {}}}};
        data.initial_values        = {{InitialValues::irradiance, constant({0.5})}, {InitialValues::i, constant({5.0})}};
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
