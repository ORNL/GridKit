/**
 * @file BridgeTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT two-level converter.
 */

#pragma once

#include <cmath>
#include <numbers>
#include <tuple>
#include <utility>
#include <vector>

#include <GridKit/Model/EMT/Component/Converter/Bridge/Bridge.hpp>

#include "ControllerTestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class BridgeTests
    {
      using ModelT        = EMT::Bridge<double, size_t>;
      using BridgeDataT   = ModelT::ModelDataT;
      using Parameters    = BridgeDataT::Parameters;
      using Buses         = BridgeDataT::Buses;
      using Outputs       = BridgeDataT::SignalOutputs;
      using InitialValues = BridgeDataT::InitialValues;

    public:
      /// Each documented condition on the parameters and the bus ports is enforced.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto v         = constant({0.0, 0.0, 0.0});
        const auto converter = makeBridgeData();

        success *= !rejects(makeBridgeSystem(converter, v, 0.0, 0.0));
        success *= rejects(makeBridgeSystem(converter, constant({0.0}), 0.0, 0.0));
        for (const auto& [parameter, value] : std::vector<std::pair<Parameters, double>>{{Parameters::Rs, -0.5}, {Parameters::Ls, 0.0}, {Parameters::C, 0.0}, {Parameters::G, -0.5}, {Parameters::Rd, -0.5}, {Parameters::Rg, -0.5}, {Parameters::Lg, 0.0}, {Parameters::fc, 0.0}, {Parameters::mu, 0.0}, {Parameters::alignment, -0.5}, {Parameters::k0, 1.5}})
        {
          auto invalid                   = converter;
          invalid.parameters[parameter]  = value;
          success                       *= rejects(makeBridgeSystem(invalid, v, 0.0, 0.0));
        }

        // The rotating-frame commands and measurements are real pairs.
        for (const auto signal : {InitialValues::mdq, InitialValues::idq, InitialValues::vodq})
        {
          auto phasor                          = converter;
          phasor.initial_values[signal].omega  = OMEGA;
          success                             *= rejects(makeLoadedSystem(phasor));
        }

        auto invalid                        = converter;
        invalid.parameters[Parameters::Np]  = size_t{0};
        success                            *= rejects(makeBridgeSystem(invalid, v, 0.0, 0.0));
        for (const auto bus : {Buses::bus, Buses::vpos, Buses::vneg})
        {
          invalid = converter;
          invalid.buses.erase(bus);
          success *= rejects(makeBridgeSystem(invalid, v, 0.0, 0.0));
        }

        return success.report(__func__);
      }

      /// The filter starts at its phasors, and the switched poles set the slopes of the converter-side currents.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        const auto converter = makeBridgeData();

        SystemT system(makeLoadedSystem(converter));
        success *= system.allocate() == 0;
        system.yp().setToConst(1.0);
        success *= system.initialize() == 0;

        const auto          i  = converter.initial_values.at(InitialValues::i).values;
        const auto          vo = converter.initial_values.at(InitialValues::vo).values;
        const auto          ig = converter.initial_values.at(InitialValues::ig).values;
        const auto          m  = balanced(0.0, 0.1, 0.55).values;
        std::vector<double> y(16, 0.0);
        std::vector<double> yp(16, 0.0);
        for (size_t phase = 0; phase < 3; ++phase)
        {
          const double s  = 0.5 * (1.0 + m[phase][0]);
          const double vf = vo[phase][0] + 1.5 * (i[phase][0] - ig[phase][0]);

          y[phase]      = i[phase][0];
          y[3 + phase]  = vo[phase][0];
          y[6 + phase]  = ig[phase][0];
          y[9 + phase]  = s;
          yp[phase]     = 4.0 * (-2.0 + 8.0 * s - vf - 0.5 * i[phase][0]);
          yp[3 + phase] = -OMEGA * vo[phase][1];
          yp[6 + phase] = -OMEGA * ig[phase][1];
        }
        y[12] = 5.4; // 0.6 + 0.8 * 6
        y[13] = 2.8; // 0.6 * 6 - 0.8
        y[14] = 5.6;
        y[15] = -0.8;

        const auto* component  = system.getComponent("Bridge_INV1");
        success               *= matches("y", component->y(), y);
        success               *= matches("yp", component->yp(), yp);

        // Each value must agree with the others.
        for (const auto& [value, wrong] : std::vector<std::pair<InitialValues, InitialValue>>{{InitialValues::theta, constant({0.5})},
                                                                                              {InitialValues::mdq, constant({0.25, 0.25})},
                                                                                              {InitialValues::mdq, constant({0.5, 0.5})},
                                                                                              {InitialValues::i, balanced(OMEGA, 1.5, 6.0)},
                                                                                              {InitialValues::vo, balanced(OMEGA, 4.0, 4.5)},
                                                                                              {InitialValues::ig, balanced(OMEGA, 2.0, -1.5)},
                                                                                              {InitialValues::idq, constant({5.5, 2.8})},
                                                                                              {InitialValues::idq, constant({5.4, 3.0})},
                                                                                              {InitialValues::vodq, constant({5.5, -0.8})},
                                                                                              {InitialValues::vodq, constant({5.6, -1.0})}})
        {
          auto invalid                   = converter;
          invalid.initial_values[value]  = wrong;
          success                       *= !initializes(makeLoadedSystem(invalid));
        }

        return success.report(__func__);
      }

      /// Every documented equation, output, bus current and monitor, evaluated by hand, and the derivatives for each series of the modulation.
      TestOutcome equations()
      {
        TestStatus success = true;

        const auto v         = constant({0.0, 0.0, 0.0});
        auto       converter = makeBridgeData();
        monitorAll(converter);
        success *= outputsMatch<ModelT>(converter, {{Outputs::ig, {6, 7, 8}}, {Outputs::idq, {12, 13}}, {Outputs::vodq, {14, 15}}});

        // Phases a, b and c: bus voltages 3, -5 and 7, poles 0, 2 and 4, filter branches 5.75, 1.5 and 2.75
        constexpr double          SQRT3 = std::numbers::sqrt3;
        const std::vector<double> w{3.0, -5.0, 7.0, 6.0, -2.0, THETA, 0.5, 0.25};
        const std::vector<double> y{3.0, -2.0, 4.0, 2.0, 3.0, -1.0, 0.5, -1.0, 1.5, 0.25, 0.5, 0.75, 0.5, -0.5, 1.5, 2.5};
        const std::vector<double> yp{1.0, 2.0, 3.0, -1.0, 0.5, 2.0, 0.25, -0.75, 1.25, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        std::vector<double>       f{
            -30.0,   // -1 + 4 * (0 - 5.75 - 1.5)
            4.0,     // -2 + 4 * (2 - 1.5 + 1)
            -6.0,    // -3 + 4 * (4 - 2.75 - 2)
            9.0,     // 1 + 8 * (3 - 0.5 - 1.5)
            -26.5,   // -0.5 + 8 * (-2 + 1 - 2.25)
            24.0,    // -2 + 8 * (4 - 1.5 + 0.75)
            4.875,   // -0.25 + 2 * (5.75 - 3 - 0.375 * 0.5)
            14.5,    // 0.75 + 2 * (1.5 + 5 + 0.375)
            -10.875, // -1.25 + 2 * (2.75 - 7 - 0.375 * 1.5)
            0.0,
            0.0,
            0.0,
            0.3 - 1.6 * SQRT3, // currents 4 / 3 on alpha and -2 sqrt(3) on beta
            0.5 - 3.2 / 3.0 - 1.2 * SQRT3,
            -1.1 + 3.2 / SQRT3, // voltages 2 / 3 on alpha and 4 / sqrt(3) on beta
            -2.5 + 2.4 / SQRT3 - 1.6 / 3.0,
        };

        // The modulation signals are 0.1 on alpha and 0.55 on beta. The zero-sequence signal has a quarter of the zero state on the upper switches.
        const auto   m    = balanced(0.0, 0.1, 0.55).values;
        const double zero = -(0.5 + 0.25 * m[1][0] + 0.75 * m[2][0]);
        for (const auto& [injection, m0] : std::vector<std::pair<bool, double>>{{false, 0.0}, {true, zero}})
        {
          converter.parameters[Parameters::injection] = injection;
          SystemT system(makeBridgeSystem(converter, v, 0.0, 0.0));
          success *= system.allocate() == 0;
          for (size_t phase = 0; phase < 3; ++phase)
          {
            f[9 + phase] = 0.5 * (1.0 + m[phase][0] + m0) - y[9 + phase];
          }
          success *= matches("f", evaluateController(system, "Bridge_INV1", w, y, yp, 3), f, ROUNDING);
          success *= matches("bus", system.getBus(2)->getResidual(), {1.0, -2.0, 3.0});
          success *= matches("positive rail", system.getBus(3)->getResidual(), {-2.75}); // -(0.75 - 1 + 3)
          success *= matches("negative rail", system.getBus(4)->getResidual(), {-2.25}); // -(2.25 - 1 + 1)
          std::vector<double> sample{0.0};
          sample.insert(sample.end(), y.begin(), y.end());
          success *= monitorsMatch(system, 0.0, "t,Bridge_INV1_i[1],Bridge_INV1_i[2],Bridge_INV1_i[3],Bridge_INV1_vo[1],Bridge_INV1_vo[2],Bridge_INV1_vo[3],Bridge_INV1_ig[1],Bridge_INV1_ig[2],Bridge_INV1_ig[3],Bridge_INV1_s[1],Bridge_INV1_s[2],Bridge_INV1_s[3],Bridge_INV1_idq[1],Bridge_INV1_idq[2],Bridge_INV1_vodq[1],Bridge_INV1_vodq[2]", sample);

          // Pulses, harmonics and the duty ratios
          for (const auto& [fc, mu] : std::vector<std::pair<double, double>>{{0.5, 4.0}, {0.5, 1.0}, {1000.0, 200.0}})
          {
            auto switched                       = converter;
            switched.parameters[Parameters::fc] = fc;
            switched.parameters[Parameters::mu] = mu;
            SystemT changed(makeBridgeSystem(switched, v, 0.0, 0.0));
            success *= changed.allocate() == 0;
            success *= jacobianMatchesResidual(changed);
          }
        }

        return success.report(__func__);
      }

      /// The filter is differential, and tolerances are those of the bases or relative.
      TestOutcome solverSettings()
      {
        TestStatus success = true;

        auto data                                                   = makeBridgeSystem(makeBridgeData(), constant({0.0, 0.0, 0.0}), 0.0, 0.0);
        data.bus[1].parameters[EMT::BusParameters::base_voltage_kv] = 2.0;
        SystemT system(data);
        success *= system.allocate() == 0;

        std::vector<bool> tag(16, false);
        std::fill_n(tag.begin(), 9, true);
        success *= system.tagDifferentiable() == 0;
        success *= controllerTags(system, "Bridge_INV1") == tag;

        // 1 kVA over 2 kV, and 2 V of 2 kV
        success *= system.setAbsoluteTolerance(0.001) == 0;
        success *= matches("tolerance", system.getComponent("Bridge_INV1")->absoluteTolerance(), {0.5, 0.5, 0.5, 2.0, 2.0, 2.0, 0.5, 0.5, 0.5, 0.001, 0.001, 0.001, 0.5, 0.5, 2.0, 2.0});

        return success.report(__func__);
      }

    private:
      /// Rounding of the phase values, at most 2.6e-16
      static constexpr double ROUNDING = 1.0e-15;

      static constexpr double OMEGA = 8.0;

      /// Angle whose cosine is 0.6
      static inline const double THETA = std::atan2(0.8, 0.6);

      /// Converters at bus 2 between the rails 3 and 4 with the given voltages, and the signals of `makeControllerSystem`
      static SystemDataT makeBridgeSystem(const BridgeDataT& converter, const InitialValue& v, double vpos, double vneg)
      {
        auto data = makeControllerSystem<ModelT>(converter);
        data.bus.push_back(makeBusData(2, v));
        data.bus.push_back(makeBusData(3, constant({vpos})));
        data.bus.push_back(makeBusData(4, constant({vneg})));
        return data;
      }

      /// Converters without their signals, and loads that take 4 - 2j A from the bus and 2.55 A from one rail to the other
      static SystemDataT makeLoadedSystem(const BridgeDataT& converter)
      {
        auto data = makeBridgeSystem(converter, balanced(OMEGA, -2.25, 6.875), 6.0, -2.0);
        data.device.back().signal_inputs.clear();

        auto load  = makeLoadData("LD1", makeImpedance(-22.75 / 20.0, 23.0 / 20.0 / OMEGA, 3), balanced(OMEGA, -4.0, 2.0));
        load.buses = {{EMT::LoadZBuses::bus, {2, {}}}};
        data.device.push_back(EMT::deviceData(EMT::LOADZ_MANIFEST, load));
        data.device.push_back(makeRailLoad("POS", 3, 6.0, -2.55));
        data.device.push_back(makeRailLoad("NEG", 4, -2.0, 2.55));
        return data;
      }

      /// Two converters whose carrier is faster than the smoothing, so the switching functions are the duty ratios
      static BridgeDataT makeBridgeData()
      {
        BridgeDataT data;
        data.device_class          = "Bridge";
        data.disambiguation_string = "INV1";
        data.parameters            = {{Parameters::Np, size_t{2}}, {Parameters::Rs, 0.5}, {Parameters::Ls, 0.25}, {Parameters::C, 0.125}, {Parameters::G, 0.75}, {Parameters::Rd, 1.5}, {Parameters::Rg, 0.375}, {Parameters::Lg, 0.5}, {Parameters::fc, 1000.0}, {Parameters::alignment, 0.25}, {Parameters::injection, false}, {Parameters::k0, 0.25}, {Parameters::mu, 200.0}};
        data.buses                 = {{Buses::bus, {2, {}}}, {Buses::vpos, {3, {}}}, {Buses::vneg, {4, {}}}};
        data.initial_values        = {{InitialValues::theta, constant({THETA})}, {InitialValues::mdq, constant({0.5, 0.25})}, {InitialValues::i, balanced(OMEGA, 1.0, 6.0)}, {InitialValues::vo, balanced(OMEGA, 4.0, 4.0)}, {InitialValues::ig, balanced(OMEGA, 2.0, -1.0)}, {InitialValues::idq, constant({5.4, 2.8})}, {InitialValues::vodq, constant({5.6, -0.8})}};
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
