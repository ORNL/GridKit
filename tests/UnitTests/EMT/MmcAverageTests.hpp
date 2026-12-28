/**
 * @file MmcAverageTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT modular multilevel converter with constant cell voltages.
 */

#pragma once

#include <cmath>
#include <numbers>
#include <utility>
#include <vector>

#include <GridKit/Model/EMT/Component/Converter/MmcAverage/MmcAverage.hpp>

#include "ControllerTestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class MmcAverageTests
    {
      using ModelT          = EMT::MmcAverage<double, size_t>;
      using MmcAverageDataT = ModelT::ModelDataT;
      using Parameters      = MmcAverageDataT::Parameters;
      using Buses           = MmcAverageDataT::Buses;
      using Outputs         = MmcAverageDataT::SignalOutputs;
      using InitialValues   = MmcAverageDataT::InitialValues;

    public:
      /// Each documented condition on the parameters and the bus ports is enforced.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto v         = constant({0.0, 0.0, 0.0});
        const auto converter = makeMmcAverageData();

        success *= !rejects(makeMmcAverageSystem(converter, v, 0.0, 0.0));
        success *= rejects(makeMmcAverageSystem(converter, constant({0.0}), 0.0, 0.0));
        for (const auto& [parameter, value] : std::vector<std::pair<Parameters, double>>{{Parameters::Varm, 0.0}, {Parameters::Ls, -0.125}, {Parameters::Lo, -0.75}, {Parameters::Rs, -0.75}, {Parameters::Ro, -1.0}})
        {
          auto invalid                   = converter;
          invalid.parameters[parameter]  = value;
          success                       *= rejects(makeMmcAverageSystem(invalid, v, 0.0, 0.0));
        }
        for (const auto bus : {Buses::bus, Buses::vpos, Buses::vneg})
        {
          auto invalid = converter;
          invalid.buses.erase(bus);
          success *= rejects(makeMmcAverageSystem(invalid, v, 0.0, 0.0));
        }

        return success.report(__func__);
      }

      /// The power of the legs sets the rail current.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        const auto converter = makeMmcAverageData();

        SystemT system(makeLoadedSystem(converter));
        success *= system.allocate() == 0;
        system.yp().setToConst(1.0);
        success *= system.initialize() == 0;

        std::vector<double> y;
        std::vector<double> yp;
        for (const auto& [re, im] : converter.initial_values.at(InitialValues::i).values)
        {
          y.push_back(re);
          yp.push_back(-OMEGA * im);
        }
        y.insert(y.end(), {-7373.5, 3.0, 1.0, 251.75, 112.25}); // (1.5 * (50 * 1 + 275 * 3) + 0.25 * 3 - 5000) / 0.5
        yp.resize(y.size(), 0.0);

        const auto* component  = system.getComponent("MmcAverage_MMC1");
        success               *= matches("y", component->y(), y);
        success               *= matches("yp", component->yp(), yp);

        // Each value must agree with the others.
        for (const auto& [value, wrong] : std::vector<std::pair<InitialValues, InitialValue>>{{InitialValues::theta, constant({0.5})},
                                                                                              {InitialValues::mdq, constant({0.25, 0.25})},
                                                                                              {InitialValues::mdq, constant({0.5, 0.5})},
                                                                                              {InitialValues::ppv, constant({0.004})},
                                                                                              {InitialValues::pess, constant({0.004})},
                                                                                              {InitialValues::i, balanced(OMEGA, 1.0, 3.0)},
                                                                                              {InitialValues::idq, constant({3.5, 1.0})},
                                                                                              {InitialValues::idq, constant({3.0, 1.5})},
                                                                                              {InitialValues::vdq, constant({252.0, 112.25})},
                                                                                              {InitialValues::vdq, constant({251.75, 112.5})}})
        {
          auto invalid                   = converter;
          invalid.initial_values[value]  = wrong;
          success                       *= !initializes(makeLoadedSystem(invalid));
        }

        // The DC link needs a voltage.
        for (const double vneg : {0.0, 4.0})
        {
          SystemT unpowered(makeMmcAverageSystem(converter, constant({0.0, 0.0, 0.0}), 0.0, vneg));
          success *= unpowered.allocate() == 0;
          success *= unpowered.getComponent("MmcAverage_MMC1")->initialize() != 0;
        }

        return success.report(__func__);
      }

      /// Every documented equation, output, bus current and monitor, evaluated by hand, and the derivatives.
      TestOutcome equations()
      {
        TestStatus success = true;

        auto converter = makeMmcAverageData();
        monitorAll(converter);
        success *= outputsMatch<ModelT>(converter, {{Outputs::i, {0, 1, 2}}, {Outputs::idq, {4, 5}}, {Outputs::vdq, {6, 7}}});

        SystemT system(makeMmcAverageSystem(converter, constant({0.0, 0.0, 0.0}), 0.0, 0.0));
        success *= system.allocate() == 0;

        // The voltages of the legs are 50 on alpha and 275 on beta, about a midpoint of 2.
        constexpr double          SQRT3 = std::numbers::sqrt3;
        const std::vector<double> y{1.0, -2.0, 4.0, 2.0, 0.5, -0.5, 1.5, 2.5};
        success *= matches("f", evaluateController(system, "MmcAverage_MMC1", {3.0, -5.0, 7.0, 6.0, -2.0, THETA, 0.5, 0.25, 0.002, 0.003}, y, {1.0, 2.0, 3.0, 0.0, 0.0, 0.0, 0.0, 0.0}, 3), {
                                                                                                                                                                                                95.5,                                                  // -1 + 2 * (2 + 50 - 3 - 0.75)
                                                                                                                                                                                                -35.0 + 275.0 * SQRT3,                                 // -2 + 2 * (2 - 25 + 137.5 * sqrt(3) + 5 + 1.5)
                                                                                                                                                                                                -69.0 - 275.0 * SQRT3,                                 // -3 + 2 * (2 - 25 - 137.5 * sqrt(3) - 7 - 3)
                                                                                                                                                                                                (-8.0 * 2.0 + 12.0 - 825.0 * SQRT3 - 5000.0) / 1000.0, // 4 * 3 + 50 + 2 * (25 - 137.5 * sqrt(3)) - 4 * (25 + 137.5 * sqrt(3))
                                                                                                                                                                                                -0.5 - 1.6 * SQRT3,                                    // currents 0 on alpha and -2 sqrt(3) on beta
                                                                                                                                                                                                0.5 - 1.2 * SQRT3,
                                                                                                                                                                                                -0.7 - 3.2 * SQRT3, // voltages 4 / 3 on alpha and -4 sqrt(3) on beta
                                                                                                                                                                                                -2.5 - 2.4 * SQRT3 - 3.2 / 3.0,
                                                                                                                                                                                            },
                           ROUNDING);
        success *= matches("bus", system.getBus(2)->getResidual(), {1.0, -2.0, 4.0});
        success *= matches("positive rail", system.getBus(3)->getResidual(), {-2.0});
        success *= matches("negative rail", system.getBus(4)->getResidual(), {-1.0});
        std::vector<double> sample{0.0};
        sample.insert(sample.end(), y.begin(), y.end());
        success *= monitorsMatch(system, 0.0, "t,MmcAverage_MMC1_i[1],MmcAverage_MMC1_i[2],MmcAverage_MMC1_i[3],MmcAverage_MMC1_idc,MmcAverage_MMC1_idq[1],MmcAverage_MMC1_idq[2],MmcAverage_MMC1_vdq[1],MmcAverage_MMC1_vdq[2]", sample);

        success *= jacobianMatchesResidual(system);

        return success.report(__func__);
      }

      /// The phase currents are differential, and the tolerances are those of the bases, that of the rail current over the arm voltage.
      TestOutcome solverSettings()
      {
        TestStatus success = true;

        auto converter                         = makeMmcAverageData();
        converter.parameters[Parameters::Varm] = 4000.0;

        auto data                                                   = makeMmcAverageSystem(converter, constant({0.0, 0.0, 0.0}), 0.0, 0.0);
        data.bus[1].parameters[EMT::BusParameters::base_voltage_kv] = 2.0;
        SystemT system(data);
        success *= system.allocate() == 0;

        success *= system.tagDifferentiable() == 0;
        success *= controllerTags(system, "MmcAverage_MMC1") == std::vector<bool>{true, true, true, false, false, false, false, false};

        // 1 kVA over 2 kV and over 4 kV, and 2 V of 2 kV
        success *= system.setAbsoluteTolerance(0.001) == 0;
        success *= matches("tolerance", system.getComponent("MmcAverage_MMC1")->absoluteTolerance(), {0.5, 0.5, 0.5, 0.25, 0.5, 0.5, 2.0, 2.0});

        return success.report(__func__);
      }

    private:
      /// Rounding of the phase values, at most 3.0e-16
      static constexpr double ROUNDING = 1.0e-15;

      static constexpr double OMEGA = 8.0;

      /// Angle whose cosine is 0.6
      static inline const double THETA = std::atan2(0.8, 0.6);

      /// Converter at bus 2 between the rails 3 and 4 with the given voltages, and the signals of `makeControllerSystem`
      static SystemDataT makeMmcAverageSystem(const MmcAverageDataT& converter, const InitialValue& v, double vpos, double vneg)
      {
        auto data = makeControllerSystem<ModelT>(converter);
        data.bus.push_back(makeBusData(2, v));
        data.bus.push_back(makeBusData(3, constant({vpos})));
        data.bus.push_back(makeBusData(4, constant({vneg})));
        return data;
      }

      /// Phasors with `re + j im` added to each phase
      static InitialValue withCommon(InitialValue value, double re, double im)
      {
        for (auto& entry : value.values)
        {
          entry[0] += re;
          entry[1] += im;
        }
        return value;
      }

      /// Converter without its signals, a load that takes its phase currents, and loads that take the rail currents 7373.5 and -7376.5 A
      static SystemDataT makeLoadedSystem(const MmcAverageDataT& converter)
      {
        auto data = makeMmcAverageSystem(converter, withCommon(balanced(OMEGA, 61.25, 268.75), 27.25, 615.75), 0.25, -0.25);
        data.device.back().signal_inputs.clear();

        auto load  = makeLoadData("LD1", makeImpedance(86.75, 8.5 / OMEGA, 3), withCommon(balanced(OMEGA, -1.0, -3.0), -1.0, -7.0));
        load.buses = {{EMT::LoadZBuses::bus, {2, {}}}};
        data.device.push_back(EMT::deviceData(EMT::LOADZ_MANIFEST, load));
        data.device.push_back(makeRailLoad("POS", 3, 0.25, 7373.5));
        data.device.push_back(makeRailLoad("NEG", 4, -0.25, -7376.5));
        return data;
      }

      /// Converter with 0.5 H and 0.75 ohm in each phase
      static MmcAverageDataT makeMmcAverageData()
      {
        MmcAverageDataT data;
        data.device_class          = "MmcAverage";
        data.disambiguation_string = "MMC1";
        data.parameters            = {{Parameters::Varm, 1000.0}, {Parameters::Ls, 0.375}, {Parameters::Rs, 0.125}, {Parameters::Lo, 0.25}, {Parameters::Ro, 1.25}};
        data.buses                 = {{Buses::bus, {2, {}}}, {Buses::vpos, {3, {}}}, {Buses::vneg, {4, {}}}};
        data.initial_values        = {{InitialValues::theta, constant({THETA})}, {InitialValues::mdq, constant({0.5, 0.25})}, {InitialValues::ppv, constant({0.002})}, {InitialValues::pess, constant({0.003})}, {InitialValues::i, withCommon(balanced(OMEGA, 1.0, 3.0), 1.0, 7.0)}, {InitialValues::idq, constant({3.0, 1.0})}, {InitialValues::vdq, constant({251.75, 112.25})}};
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
