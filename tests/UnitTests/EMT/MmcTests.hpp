/**
 * @file MmcTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT modular multilevel converter with the voltage of each cell.
 */

#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <numeric>
#include <utility>
#include <vector>

#include <GridKit/Model/EMT/Component/Converter/Mmc/Mmc.hpp>

#include "ControllerTestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class MmcTests
    {
      using ModelT        = EMT::Mmc<double, size_t>;
      using MmcDataT      = ModelT::ModelDataT;
      using Parameters    = MmcDataT::Parameters;
      using Buses         = MmcDataT::Buses;
      using Outputs       = MmcDataT::SignalOutputs;
      using InitialValues = MmcDataT::InitialValues;

    public:
      /// Each documented condition on the parameters and the bus ports is enforced.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto v         = constant({0.0, 0.0, 0.0});
        const auto converter = makeMmcData();

        success *= !rejects(makeMmcSystem(converter, v, 0.0, 0.0));
        success *= rejects(makeMmcSystem(converter, constant({0.0}), 0.0, 0.0));
        for (const auto parameter : {Parameters::Nnormal, Parameters::Npv, Parameters::Ness})
        {
          auto invalid                   = converter;
          invalid.parameters[parameter]  = size_t{0};
          success                       *= rejects(makeMmcSystem(invalid, v, 0.0, 0.0));
        }
        for (const auto& [parameter, value] : std::vector<std::pair<Parameters, double>>{{Parameters::Vsm, 0.0}, {Parameters::Csm, 0.0}, {Parameters::Ls, -0.125}, {Parameters::Lo, 0.0}, {Parameters::Rs, -0.75}, {Parameters::Ro, -1.0}, {Parameters::Kcirc, 0.0}, {Parameters::Ke, 0.0}, {Parameters::Kb, 0.0}, {Parameters::Kbal, -0.5}, {Parameters::Vpv, 0.0}, {Parameters::Vpv, 16.0}, {Parameters::Vess, 0.0}, {Parameters::Vess, 16.0}, {Parameters::Ress, 0.0}, {Parameters::Ldc, 0.0}, {Parameters::Cdc, 0.0}, {Parameters::Kdc, 0.0}, {Parameters::Kpv, 0.0}, {Parameters::Ti, 0.0}, {Parameters::Tv, 0.0}, {Parameters::fc, 0.0}})
        {
          auto invalid                   = converter;
          invalid.parameters[parameter]  = value;
          success                       *= rejects(makeMmcSystem(invalid, v, 0.0, 0.0));
        }
        for (const auto bus : {Buses::bus, Buses::vpos, Buses::vneg})
        {
          auto invalid = converter;
          invalid.buses.erase(bus);
          success *= rejects(makeMmcSystem(invalid, v, 0.0, 0.0));
        }

        return success.report(__func__);
      }

      /// Each cell starts at its rated voltage, and only the arm currents and the supplies move it.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        const auto converter = makeMmcData();

        SystemT system(makeLoadedSystem(converter));
        success *= system.allocate() == 0;
        system.yp().setToConst(1.0);
        success *= system.initialize() == 0;

        // A circulating current of (96 * (0.5 * 4 - 0.25 * 2) - 384) / 384 inserts half of the cells and the modulation signals.
        constexpr double SQRT3   = std::numbers::sqrt3;
        constexpr double CURRENT = -0.625;
        const std::array M{0.1, -0.05 + 0.275 * SQRT3, -0.05 - 0.275 * SQRT3};

        std::vector<double> y;
        std::vector<double> yp;
        for (const auto& [re, im] : converter.initial_values.at(InitialValues::i).values)
        {
          y.push_back(re);
          yp.push_back(-OMEGA * im);
        }
        y.insert(y.end(), {3.0 * CURRENT, 4.0, -2.0, 15.0, 4.5});
        for (const double m : M)
        {
          y.insert(y.end(), {0.5 - 0.5 * m, 0.5 + 0.5 * m});
        }
        y.insert(y.end(), 3, CURRENT);
        y.insert(y.end(), 6, 16.0);
        y.push_back(0.0);
        yp.resize(y.size(), 0.0);
        for (size_t arm = 0; arm < 6; ++arm)
        {
          // The supplies add 12 W and 40 W to their cells.
          const double charge = y[8 + arm] * (CURRENT + (0.5 - static_cast<double>(arm % 2)) * y[arm / 2]);
          y.insert(y.end(), 3, 16.0);
          yp.insert(yp.end(), {(charge + 0.75) / 8.0, (charge + 2.5) / 8.0, charge / 8.0});
        }
        for (const std::array<double, 2>& supply : {std::array{8.0, 10.0}, std::array{1.5, 4.0}, std::array{1.5, 4.0}, std::array{0.0, 0.0}})
        {
          for (size_t arm = 0; arm < 6; ++arm)
          {
            y.insert(y.end(), supply.begin(), supply.end());
          }
        }
        yp.resize(y.size(), 0.0);

        const auto* component  = system.getComponent("Mmc_MMC1");
        success               *= matches("y", component->y(), y);
        success               *= matches("yp", component->yp(), yp, SLOPE_ROUNDING);

        // Each value must agree with the others.
        for (const auto& [value, wrong] : std::vector<std::pair<InitialValues, InitialValue>>{{InitialValues::theta, constant({0.5})},
                                                                                              {InitialValues::mdq, constant({0.25, 0.25})},
                                                                                              {InitialValues::mdq, constant({0.5, 0.5})},
                                                                                              {InitialValues::ppv, constant({0.25})},
                                                                                              {InitialValues::pess, constant({0.5})},
                                                                                              {InitialValues::i, balanced(OMEGA, 4.0, 2.5)},
                                                                                              {InitialValues::idq, constant({4.5, -2.0})},
                                                                                              {InitialValues::idq, constant({4.0, -2.5})},
                                                                                              {InitialValues::vdq, constant({15.5, 4.5})},
                                                                                              {InitialValues::vdq, constant({15.0, 4.0})}})
        {
          auto invalid                   = converter;
          invalid.initial_values[value]  = wrong;
          success                       *= !initializes(makeLoadedSystem(invalid));
        }

        // The DC link needs a voltage.
        for (const double vneg : {0.0, 4.0})
        {
          SystemT unpowered(makeMmcSystem(converter, constant({0.0, 0.0, 0.0}), 0.0, vneg));
          success *= unpowered.allocate() == 0;
          success *= unpowered.getComponent("Mmc_MMC1")->initialize() != 0;
        }

        return success.report(__func__);
      }

      /// An arm that inserts none or all of its cells changes the circulating current, and a storage cell gives at most 72 W.
      TestOutcome limits()
      {
        TestStatus success = true;

        auto       converter = makeMmcData();
        const auto start     = [&converter](double m, double pess)
        {
          converter.initial_values[InitialValues::mdq]  = constant({0.6 * m, -0.8 * m});
          converter.initial_values[InitialValues::pess] = constant({pess});
          return makeLoadedSystem(converter);
        };

        for (const auto& [m, upper, lower] : std::vector<std::array<double, 3>>{{1.5, 0.0, 1.0}, {-1.5, 1.0, 0.0}})
        {
          SystemT system(start(m, 1.125));
          success         *= system.allocate() == 0;
          auto* component  = system.getComponent("Mmc_MMC1");
          success         *= component->initialize() == 0;

          // The circulating current takes 384 * (m - 1.5) W from the rails, and the arms share the voltage that it leaves.
          const double  current  = m - 1.5;
          const double  common   = 62.125 - 3.0 * current;
          const double  more     = (common + 32.0 * m) / 128.0;
          const double  less     = (common - 32.0 * m) / 128.0;
          const double* y        = component->y().getData();
          const double* yp       = component->yp().getData();
          success               *= matches("currents", std::vector<double>(y + 14, y + 17), {current, current, current});
          success               *= matches("insertion", std::vector<double>(y + 8, y + 14), {upper, lower, more, less, more, less});
          success               *= matches("slopes", std::vector<double>(yp + 14, yp + 17), {4.0 * (-1.875 - 3.0 * current), 0.0, 0.0}, SLOPE_ROUNDING);
          success               *= matches("storage cell", std::vector<double>{y[43], y[55]}, {6.0, 12.0});
        }

        SystemT system(start(1.5, 1.25));
        success *= system.allocate() == 0;
        success *= system.getComponent("Mmc_MMC1")->initialize() != 0;

        return success.report(__func__);
      }

      /// Every documented equation, output, bus current and monitor, evaluated by hand, and the derivatives.
      TestOutcome equations()
      {
        TestStatus success = true;

        auto converter = makeMmcData();
        monitorAll(converter);
        success *= outputsMatch<ModelT>(converter, {{Outputs::i, {0, 1, 2}}, {Outputs::idq, {4, 5}}, {Outputs::vdq, {6, 7}}});

        SystemT system(makeMmcSystem(converter, constant({0.0, 0.0, 0.0}), 0.0, 0.0));
        success *= system.allocate() == 0;

        const auto          y = makeState();
        std::vector<double> yp(y.size());
        std::iota(yp.begin(), yp.end(), 0.0);

        // Shares that the arms insert of their cells. The last arm current is small enough for the slope of its sign.
        const double shift = std::tanh(5.0 * std::tanh(20.0 * 128.0 / 384.0 * 0.125) * 0.25);
        const double once  = 0.5 + 0.25 * shift;
        const double last  = once + once * (1.0 - once) * shift;

        const std::vector<std::array<double, 3>> shares{{0.25, 0.25, 0.25}, {0.75 * 1.25, 0.25 * 0.25, 0.5}, {0.25 * 0.25, 0.25 * 0.25, 0.25 * 0.25}, {0.75, 0.75, 0.75}, {0.375, 0.375, 0.375}, {last, last, last}};
        const std::array                         currents{6.0, 4.0, -8.0, -4.0, 8.125, 0.125};

        // Voltage common to the arms of each leg, from the order of its circulating current
        constexpr double SQRT3    = std::numbers::sqrt3;
        constexpr double MEAN     = -0.5 - 0.55 * SQRT3;
        const double     reactive = 60.0 * std::numbers::pi * 0.25;
        const std::array m{0.1, -0.05 + 0.275 * SQRT3, -0.05 - 0.275 * SQRT3};
        const std::array order{MEAN + 0.275, MEAN - 0.5 * (0.275 + 0.05 * SQRT3) + 0.75 * (4.0 * m[1] - 2.0), MEAN - 0.5 * (0.275 - 0.05 * SQRT3) - 0.75 * (0.25 * m[2] + 0.125)};
        const std::array common{75.0 - 8.0 * order[0] - reactive * m[0], 20.0 - 8.0 * order[1] - reactive * m[1], 70.625 - 8.0 * order[2] - reactive * m[2]};

        std::vector<double> f{
            6.375,                                    // (4 + (64.5 - 32) / 2 - 3 - 2.25 * 2) / 2
            31.0,                                     // (4 + (96 - 8) / 2 + 5 + 2.25 * 4) / 2
            32.0 * last - 22.5,                       // (4 + (128 * last - 48) / 2 - 7 - 2.25 * 8) / 2
            4.125,                                    // -2 + 6 - 8 + 8.125
            -0.5 - 3.2 * SQRT3,                       // currents 0 on alpha and -4 sqrt(3) on beta
            0.5 - 2.4 * SQRT3,                        //
            -0.7 - 3.2 * SQRT3,                       // voltages 4 / 3 on alpha and -4 sqrt(3) on beta
            -2.5 - 2.4 * SQRT3 - 3.2 / 3.0,           //
            (common[0] - 64.0 * m[0] - 32.0) / 128.0, // arms of the first leg
            (common[0] + 64.0 * m[0] - 64.5) / 128.0, //
            -8.0 / 128.0,                             // no cell of the upper arm
            (common[1] + 64.0 * m[1] - 96.0) / 128.0, //
            (128.0 - 48.0) / 128.0,                   // every cell of the upper arm
            (common[2] + 64.0 * m[2]) / 128.0 - last, //
            -53.0,                                    // 4 * ((100 - 32 - 64.5) / 2 - 3 * 5)
            64.0,                                     // 4 * ((100 - 8 - 96) / 2 + 3 * 6)
            54.5 - 256.0 * last,                      // 4 * ((100 - 48 - 128 * last) / 2 - 3 * 4.125)
            0.0,                                      // mean voltages
            1.0,                                      // (2 * 12 + 32 + 5 * 16) / 8 - 16
            -4.0,                                     //
            0.0,                                      //
            0.0,                                      //
            -0.25,                                    //
            60.0 * (3.0 * std::tanh(0.875 / 3.0 * (std::sqrt(416.5 / 48.0 + 0.016 * 0.016) - 0.016)) - 0.5),
        };
        for (size_t arm = 0; arm < 6; ++arm)
        {
          // The poles of the supplies are at 8 - q and 2 + q.
          const double q = static_cast<double>(arm + 1);
          const auto   s = shares[arm];
          f.insert(f.end(), {(s[0] * currents[arm] + (8.0 - q) * q / y[24 + 3 * arm]) / 8.0, (s[1] * currents[arm] + (2.0 + q) * q / y[25 + 3 * arm]) / 8.0, s[2] * currents[arm] / 8.0});
        }
        for (double q = 1.0; q < 7.0; ++q)
        {
          f.insert(f.end(), {(0.5 - q) / 4.0, (12.0 - q) / 4.0});
        }
        for (double q = 1.0; q < 7.0; ++q)
        {
          f.insert(f.end(), {24.0 * q, 8.0 * (4.0 - q)});
        }
        for (double q = 1.0; q < 7.0; ++q)
        {
          f.insert(f.end(), {q / 64.0, (2.0 - 0.5 * q) / 64.0});
        }
        for (double q = 1.0; q < 7.0; ++q)
        {
          f.insert(f.end(), {q / 16.0, (2.0 - q) / 16.0});
        }
        for (size_t row = 0; row < f.size(); ++row)
        {
          if (isDifferential(row))
          {
            f[row] -= yp[row];
          }
        }

        success *= matches("f", evaluateController(system, "Mmc_MMC1", makeInputs(), y, yp, 3), f, ROUNDING);
        success *= matches("bus", system.getBus(2)->getResidual(), {2.0, -4.0, 8.0});
        success *= matches("positive rail", system.getBus(3)->getResidual(), {-2.0});
        success *= matches("negative rail", system.getBus(4)->getResidual(), {-4.0});
        std::vector<double> sample{0.0};
        sample.insert(sample.end(), y.begin(), y.begin() + 66);
        std::string columns = "t,Mmc_MMC1_i[1],Mmc_MMC1_i[2],Mmc_MMC1_i[3],Mmc_MMC1_idc,Mmc_MMC1_idq[1],Mmc_MMC1_idq[2],Mmc_MMC1_vdq[1],Mmc_MMC1_vdq[2]";
        const auto  append  = [&columns](const std::string& name, size_t count)
        {
          for (size_t j = 1; j <= count; ++j)
          {
            columns += ",Mmc_MMC1_" + name + "[" + std::to_string(j) + "]";
          }
        };
        append("n", 6);
        append("ic", 3);
        append("vavg", 6);
        columns += ",Mmc_MMC1_ibal";
        append("vc", 18);
        append("vlow", 12);
        append("il", 12);
        success *= monitorsMatch(system, 0.0, columns, sample);

        // An arm with cells of 0.5 V, whose supplies have their poles at 0 and at 1 V
        auto low = y;
        for (const size_t variable : std::vector<size_t>{17, 24, 25, 26})
        {
          low[variable] = 0.5;
        }
        low[78] = 100.0;
        low[79] = -100.0;

        const auto limited  = evaluateController(system, "Mmc_MMC1", makeInputs(), low, std::vector<double>(y.size(), 0.0), 3);
        success            *= matches("limits", std::vector<double>{limited[8], limited[24], limited[25], limited[54], limited[55], limited[78], limited[79]}, {7.0 / 128.0, 1.5 / 8.0, 2.5 / 8.0, 80.0, 44.0, -90.0 / 32.0, 105.0 / 32.0});

        // Pulses, harmonics and the duty ratio
        for (const auto& [fc, mu] : std::vector<std::pair<double, double>>{{0.5, 4.0}, {0.5, 1.0}, {1000.0, 200.0}})
        {
          converter.parameters[Parameters::fc] = fc;
          converter.parameters[Parameters::mu] = mu;
          SystemT switched(makeMmcSystem(converter, constant({0.0, 0.0, 0.0}), 0.0, 0.0));
          success *= switched.allocate() == 0;
          success *= jacobianMatchesResidual(switched, 1.0e-6);
        }

        // At a duty ratio of 7 / 16 the pulse is from 9 / 64 to 37 / 64 of the carrier period.
        converter.parameters[Parameters::fc] = 1.0;
        SystemT pulses(makeMmcSystem(converter, constant({0.0, 0.0, 0.0}), 0.0, 0.0));
        success *= pulses.allocate() == 0;
        for (const auto& [time, s] : std::vector<std::array<double, 2>>{{0.375, 1.0}, {0.875, 0.0}, {3.375, 1.0}})
        {
          pulses.updateTime(time, 0.0);
          success *= isEqual(evaluateController(pulses, "Mmc_MMC1", makeInputs(), y, yp, 3)[54], 8.0 * (10.0 - 16.0 * s) - 54.0);
        }

        return success.report(__func__);
      }

      /// A set of variables for each cell gives the same equations as one for the equal cells of an arm.
      TestOutcome cells()
      {
        TestStatus success = true;

        auto       converter = makeMmcData();
        const auto v         = constant({0.0, 0.0, 0.0});

        SystemT grouped(makeMmcSystem(converter, v, 0.0, 0.0));
        converter.parameters[Parameters::grouped] = false;
        SystemT separate(makeMmcSystem(converter, v, 0.0, 0.0));
        success *= grouped.allocate() == 0;
        success *= separate.allocate() == 0;

        // Two photovoltaic cells, one storage cell and five others in each arm
        const auto repeat = [](const std::vector<double>& values)
        {
          std::vector<double> result(values.begin(), values.begin() + 24);
          for (size_t cell = 24; cell < 42; cell += 3)
          {
            result.insert(result.end(), {values[cell], values[cell], values[cell + 1]});
            result.insert(result.end(), 5, values[cell + 2]);
          }
          for (size_t supply = 42; supply < 90; supply += 2)
          {
            result.insert(result.end(), {values[supply], values[supply], values[supply + 1]});
          }
          return result;
        };

        const auto                y = makeState();
        const std::vector<double> yp(y.size(), 0.5);
        const auto                f  = evaluateController(grouped, "Mmc_MMC1", makeInputs(), y, yp, 3);
        success                     *= matches("f", evaluateController(separate, "Mmc_MMC1", makeInputs(), repeat(y), repeat(yp), 3), repeat(f), ROUNDING);
        success                     *= jacobianMatchesResidual(separate, 1.0e-6);

        return success.report(__func__);
      }

      /// The currents and voltages of the converter are differential except the sums, and the tolerances are those of the bases.
      TestOutcome solverSettings()
      {
        TestStatus success = true;

        auto data    = makeMmcSystem(makeMmcData(), constant({0.0, 0.0, 0.0}), 0.0, 0.0);
        data.va_base = 1.536e6;
        SystemT system(data);
        success *= system.allocate() == 0;

        success         *= system.tagDifferentiable() == 0;
        const auto tags  = controllerTags(system, "Mmc_MMC1");
        for (size_t variable = 0; variable < 90; ++variable)
        {
          success *= tags[variable] == isDifferential(variable);
        }

        // 1.536 kVA over 1 kV and over 128 V, and 1 V of 1 kV
        success *= system.setAbsoluteTolerance(0.001) == 0;
        std::vector<double> tolerance{1.536, 1.536, 1.536, 12.0, 1.536, 1.536, 1.0, 1.0};
        tolerance.insert(tolerance.end(), 6, 0.001);
        tolerance.insert(tolerance.end(), 3, 4.0);
        tolerance.insert(tolerance.end(), 6, 0.016);
        tolerance.push_back(12.0);
        tolerance.insert(tolerance.end(), 30, 0.016);
        tolerance.insert(tolerance.end(), 24, 2.0);
        tolerance.insert(tolerance.end(), 12, 0.016);
        success *= matches("tolerance", system.getComponent("Mmc_MMC1")->absoluteTolerance(), tolerance);

        return success.report(__func__);
      }

    private:
      /// Rounding of the equations, in which the voltages of the cells cancel, at most 1.3e-15
      static constexpr double ROUNDING = 2.0e-15;

      /// Rounding of the slope of a circulating current, in which the rail voltages cancel, at most 2.9e-14
      static constexpr double SLOPE_ROUNDING = 1.0e-13;

      static constexpr double OMEGA = 2.0;

      /// Angle whose cosine is 0.6
      static inline const double THETA = std::atan2(0.8, 0.6);

      /// Whether a variable of the converter with one set of variables for equal cells has a derivative
      static bool isDifferential(size_t variable)
      {
        return variable < 3 || (variable > 13 && variable < 17) || variable > 22;
      }

      /// Bus, rail and signal inputs of the converter
      static std::vector<double> makeInputs()
      {
        return {3.0, -5.0, 7.0, 54.0, -46.0, THETA, 0.5, 0.25, 0.125, 0.375};
      }

      /// Variables of the converter with one set of variables for equal cells, in which each arm has its own values
      static std::vector<double> makeState()
      {
        std::vector<double> y{2.0, -4.0, 8.0, 2.0, 0.5, -0.5, 1.5, 2.5};
        y.insert(y.end(), {0.25, 0.5, 0.5, 0.75, 0.375, 0.5});
        y.insert(y.end(), {5.0, -6.0, 4.125});
        y.insert(y.end(), {16.0, 16.0, 20.0, 16.0, 16.0, 16.25});
        y.push_back(0.5);
        y.insert(y.end(), {16.0, 16.0, 16.0, 12.0, 32.0, 16.0});
        y.insert(y.end(), 12, 16.0);
        for (double q = 1.0; q < 7.0; ++q)
        {
          y.insert(y.end(), {8.0 + 2.0 * q, 6.0});
        }
        for (double q = 1.0; q < 7.0; ++q)
        {
          y.insert(y.end(), {q, q});
        }
        for (double q = 1.0; q < 7.0; ++q)
        {
          y.insert(y.end(), {q, 0.5 * q});
        }
        for (double q = 1.0; q < 7.0; ++q)
        {
          y.insert(y.end(), {q, q});
        }
        return y;
      }

      /// Converter at bus 2 between the rails 3 and 4 with the given voltages, and the signals of `makeControllerSystem`
      static SystemDataT makeMmcSystem(const MmcDataT& converter, const InitialValue& v, double vpos, double vneg)
      {
        auto data    = makeControllerSystem<ModelT>(converter);
        data.va_base = 384.0;
        data.bus.push_back(makeBusData(2, v));
        data.bus.push_back(makeBusData(3, constant({vpos})));
        data.bus.push_back(makeBusData(4, constant({vneg})));
        return data;
      }

      /// Converter without its signals, and loads that take 4 + 2j A from the bus and 1.875 A from one rail to the other
      static SystemDataT makeLoadedSystem(const MmcDataT& converter)
      {
        auto data = makeMmcSystem(converter, balanced(OMEGA, 5.4, 14.7), 62.125, -62.125);
        data.device.back().signal_inputs.clear();

        auto load  = makeLoadData("LD1", makeImpedance(2.55, 1.2, 3), balanced(OMEGA, -4.0, -2.0));
        load.buses = {{EMT::LoadZBuses::bus, {2, {}}}};
        data.device.push_back(EMT::deviceData(EMT::LOADZ_MANIFEST, load));
        data.device.push_back(makeRailLoad("POS", 3, 62.125, 1.875));
        data.device.push_back(makeRailLoad("NEG", 4, -62.125, -1.875));
        return data;
      }

      /// Converter with eight cells in each arm, and 2 H and 2.25 ohm in each phase
      static MmcDataT makeMmcData()
      {
        MmcDataT data;
        data.device_class          = "Mmc";
        data.disambiguation_string = "MMC1";
        data.parameters            = {{Parameters::Nnormal, size_t{5}}, {Parameters::Npv, size_t{2}}, {Parameters::Ness, size_t{1}}, {Parameters::Vsm, 16.0}, {Parameters::Csm, 8.0}, {Parameters::Ls, 1.875}, {Parameters::Rs, 0.75}, {Parameters::Lo, 0.25}, {Parameters::Ro, 3.0}, {Parameters::Kcirc, 5.0}, {Parameters::Ke, 0.75}, {Parameters::Kb, 80.0}, {Parameters::Kbal, 0.875}, {Parameters::Vpv, 8.0}, {Parameters::Vess, 12.0}, {Parameters::Ress, 0.5}, {Parameters::Ldc, 0.125}, {Parameters::Cdc, 4.0}, {Parameters::Kdc, 2.0}, {Parameters::Kpv, 0.5}, {Parameters::Ti, 32.0}, {Parameters::Tv, 64.0}, {Parameters::fc, 1000.0}, {Parameters::alignment, 0.25}};
        data.buses                 = {{Buses::bus, {2, {}}}, {Buses::vpos, {3, {}}}, {Buses::vneg, {4, {}}}};
        data.initial_values        = {{InitialValues::theta, constant({THETA})}, {InitialValues::mdq, constant({0.5, 0.25})}, {InitialValues::ppv, constant({0.375})}, {InitialValues::pess, constant({0.625})}, {InitialValues::i, balanced(OMEGA, 4.0, 2.0)}, {InitialValues::idq, constant({4.0, -2.0})}, {InitialValues::vdq, constant({15.0, 4.5})}};
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
