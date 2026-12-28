/**
 * @file RegcaTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT renewable energy generator/converter.
 */

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <span>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include <GridKit/Model/EMT/Component/Converter/Regca/Regca.hpp>

#include "ControllerTestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class RegcaTests
    {
      using ModelT        = EMT::Regca<double, size_t>;
      using RegcaDataT    = ModelT::ModelDataT;
      using Parameters    = RegcaDataT::Parameters;
      using Outputs       = RegcaDataT::SignalOutputs;
      using InitialValues = RegcaDataT::InitialValues;

    public:
      /// Each documented condition on the parameters, the bus port and the signals is enforced.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto v         = constant({0.0, 0.0, 0.0});
        const auto converter = makeRegcaData();

        success *= !rejects(makeRegcaSystem(converter, v));
        success *= rejects(makeRegcaSystem(converter, constant({0.0, 0.0})));

        auto invalid = converter;
        invalid.buses.clear();
        success *= rejects(makeRegcaSystem(invalid, v));

        for (const auto& [parameter, value] : std::vector<std::pair<Parameters, double>>{{Parameters::mva, 0.0},
                                                                                         {Parameters::Tg, 0.0},
                                                                                         {Parameters::TM, 0.0},
                                                                                         {Parameters::Rqmax, -0.5},
                                                                                         {Parameters::Rqmin, 0.5},
                                                                                         {Parameters::Rpmax, 0.0},
                                                                                         {Parameters::IL1, 0.0},
                                                                                         {Parameters::VL0, -0.5},
                                                                                         {Parameters::VL1, 0.5},
                                                                                         {Parameters::VA0, -0.5},
                                                                                         {Parameters::VA1, 1.0},
                                                                                         {Parameters::Vhvmax, 0.0},
                                                                                         {Parameters::Khv, -0.5},
                                                                                         {Parameters::Qmin, 0.5}})
        {
          invalid                        = converter;
          invalid.parameters[parameter]  = value;
          success                       *= rejects(makeRegcaSystem(invalid, v));
        }

        auto data = makeRegcaSystem(converter, v);
        data.device.back().signal_inputs.erase("theta");
        success *= rejects(data);

        return success.report(__func__);
      }

      /// The phase currents set the active and reactive currents, and the ceiling starts at its target.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        // Currents of 0.125 and -0.25 at the angle of the voltage
        const auto i         = balanced(OMEGA_BASE, -0.125 * PEAK, 0.25 * PEAK);
        const auto converter = makeRegcaData();

        SystemT system(makeLoadedSystem(converter, i));
        success *= system.allocate() == 0;
        system.yp().setToConst(1.0);
        success *= system.initialize() == 0;

        const auto*         component = system.getComponent("Regca_GEN1");
        std::vector<double> y{1.5, 0.125, -0.25};
        std::vector<double> yp(3, 0.0);
        for (const auto& [re, im] : i.values)
        {
          y.push_back(re);
          yp.push_back(-OMEGA_BASE * im);
        }
        success *= matches("y", component->y(), y);
        success *= matches("yp", component->yp(), yp);

        auto unbalanced          = i;
        unbalanced.values[1][1] += 1.0;
        success                 *= !initializes(makeLoadedSystem(converter, unbalanced));

        // Inputs that the case leaves out keep their initial values, and each value must agree with the others.
        auto  data           = makeLoadedSystem(converter, i);
        auto& regca          = data.device.back();
        regca.signal_inputs  = {{"theta", 1}};
        success             *= initializes(data);
        const auto initial   = regca.initial_values;
        for (const auto& [value, wrong] : std::vector<std::pair<InitialValues, InitialValue>>{{InitialValues::vt, constant({0.75})},
                                                                                              {InitialValues::theta, constant({0.5})},
                                                                                              {InitialValues::ipcmd, constant({1.0})},
                                                                                              {InitialValues::iqcmd, constant({1.0})},
                                                                                              {InitialValues::i, balanced(OMEGA_BASE, 0.25 * PEAK, 0.25 * PEAK)}})
        {
          regca.initial_values[std::string(Utilities::enum_name(value))]  = wrong;
          success                                                        *= value == InitialValues::theta ? rejects(data) : !initializes(data);
          regca.initial_values                                            = initial;
        }

        // A low voltage limits the active current, and a high one absorbs reactive current.
        for (const auto& [vt, ipcmd, iqcmd, ip, iq] : std::vector<std::array<double, 5>>{{1.5, 8.0, -1.0, 0.75, -0.25}, {4.75, 0.5, 1.0, 0.125, -0.375}})
        {
          auto limited                                  = converter;
          limited.initial_values[InitialValues::vt]     = constant({vt});
          limited.initial_values[InitialValues::ipcmd]  = constant({ipcmd});
          limited.initial_values[InitialValues::iqcmd]  = constant({iqcmd});
          success                                      *= initializes(makeLoadedSystem(limited, balanced(OMEGA_BASE, (0.6 * ip + 0.8 * iq) * PEAK, (0.8 * ip - 0.6 * iq) * PEAK)));
        }

        return success.report(__func__);
      }

      /// A 1 ohm load at 1.5 kV draws 2.25 MW. Each controller and the converter have different ratings.
      TestOutcome closedLoop()
      {
        TestStatus success = true;

        const auto   zero    = constant({0.0});
        const auto   one     = constant({1.0});
        const auto   vt      = constant({1.5});
        const auto   power   = constant({2.25});
        const double peak    = 1000.0 * std::sqrt(1.5);
        const auto   current = balanced(OMEGA_BASE, peak, 0.0);

        VectorFitData resistance;
        resistance.D    = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
        const auto load = makeLoadData("LD1", resistance, balanced(OMEGA_BASE, -peak, 0.0));

        for (const auto* name : {"Reeca", "Reecb"})
        {
          auto data = makeSystemData(balanced(OMEGA_BASE, peak, 0.0), {load});

          auto& converter          = data.device.emplace_back(EMT::deviceData(ModelT::MANIFEST, makeRegcaData()));
          converter.buses          = {{"bus", {1, {}}}};
          converter.signal_inputs  = {{"vt", 1}, {"theta", 2}, {"ipcmd", 8}, {"iqcmd", 9}};
          converter.signal_outputs = {{"i", 10}};
          converter.initial_values = {{"vt", vt}, {"theta", zero}, {"ipcmd", constant({1.5})}, {"iqcmd", zero}, {"i", current}};

          auto& electrical                 = data.device.emplace_back();
          electrical.device_class          = name;
          electrical.disambiguation_string = "EC1";
          electrical.parameters            = {{"mva", 3.0}, {"Tp", 0.02}, {"Vup", 1.75}};
          electrical.signal_inputs         = {{"vt", 1}, {"pe", 3}, {"qgen", 4}, {"qext", 6}, {"pref", 7}};
          electrical.signal_outputs        = {{"ipcmd", 8}, {"iqcmd", 9}};
          electrical.initial_values        = {{"vt", vt}, {"pe", power}, {"qgen", zero}, {"qext", zero}, {"pfaref", zero}, {"pref", power}, {"ipcmd", constant({1.5})}, {"iqcmd", zero}};
          if (electrical.device_class == "Reeca")
          {
            electrical.initial_values["speed"] = zero;
          }

          auto& plant                 = data.device.emplace_back();
          plant.device_class          = "Repca";
          plant.disambiguation_string = "PPC1";
          plant.parameters            = {{"mva", 5.0}, {"Tp", 0.02}, {"Freqflag", true}};
          plant.signal_inputs         = {{"v", 1}, {"p", 3}, {"q", 4}, {"freq", 5}};
          plant.signal_outputs        = {{"qext", 6}, {"pext", 7}};
          plant.initial_values        = {{"v", vt}, {"p", power}, {"q", zero}, {"freq", one}, {"vref", vt}, {"pref", power}, {"qref", zero}, {"freqref", one}, {"qext", zero}, {"pext", power}};

          auto& pmu                 = data.device.emplace_back();
          pmu.device_class          = "Pmu";
          pmu.disambiguation_string = "PMU1";
          pmu.parameters            = {{"Kp", 0.75}, {"Ki", 0.375}};
          pmu.buses                 = {{"bus", {1, {}}}};
          pmu.signal_inputs         = {{"i", 10}};
          pmu.signal_outputs        = {{"vrms", 1}, {"theta", 2}, {"p", 3}, {"q", 4}, {"freq", 5}};
          pmu.initial_values        = {{"i", current}, {"vrms", vt}, {"theta", zero}, {"omega", constant({OMEGA_BASE})}, {"freq", one}, {"p", power}, {"q", zero}};

          success *= initializes(data);
          std::ranges::reverse(data.device);
          success *= initializes(data);
        }

        return success.report(__func__);
      }

      /// Every documented equation, output and monitor, evaluated by hand at one state and at the limits, and the derivatives.
      TestOutcome equations()
      {
        TestStatus success = true;

        const auto v         = constant({0.0, 0.0, 0.0});
        auto       converter = makeRegcaData();
        monitorAll(converter);
        success *= outputsMatch<ModelT>(converter, {{Outputs::i, {3, 4, 5}}});

        SystemT system(makeRegcaSystem(converter, v));
        success *= system.allocate() == 0;

        // The voltage halves the ceiling target 3 and the available part of the ceiling. The orders are 0.125 and 0.25 on the
        // rating, and at the angle pi/2 the phases have the active current on beta and the reactive current on alpha.
        constexpr double SQRT3     = std::numbers::sqrt3;
        const auto       residual  = evaluateController(system, "Regca_GEN1", {1.5, HALF<double> * std::numbers::pi, 0.5, 1.0}, {1.375, 0.75, 0.375, 100.0, -200.0, 300.0}, {0.5, 1.5, -0.75});
        success                   *= matches("f", residual, {
                                              0.5,  // -0.5 + 8 * (1.5 - 1.375)
                                              -4.0, // -1.5 + 4 * (0.125 - 0.75)
                                              0.25, // 0.75 + 4 * (0.25 - 0.375)
                                              0.375 * PEAK - 100.0,
                                              (0.75 * SQRT3 - 0.375) / 2.0 * PEAK + 200.0,
                                              (-0.75 * SQRT3 - 0.375) / 2.0 * PEAK - 300.0,
                                          },
                           ROUNDING);
        success                   *= matches("bus", system.getBus(2)->getResidual(), {100.0, -200.0, 300.0});
        success                   *= monitorsMatch(system, 0.0, "t,Regca_GEN1_il,Regca_GEN1_ip,Regca_GEN1_iq,Regca_GEN1_i[1],Regca_GEN1_i[2],Regca_GEN1_i[3]", {0.0, 5.5, 3.0, 1.5, 100.0, -200.0, 300.0});

        // Voltage, orders, ceiling and reactive current, and the rates of the ceiling, of the active and of the reactive current
        for (const auto& [vt, ipcmd, iqcmd, il, iq, il_rate, ip_rate, iq_rate] : std::vector<std::array<double, 8>>{
                 {3.0, 8.0, 4.0, 1.0, 0.0, 1.75, 4.0, 0.5},      // full voltage, every rise limited
                 {0.0, 8.0, -2.0, 1.0, 0.0, -8.0, 0.0, -1.25},   // no voltage and no active current
                 {4.75, 2.0, 1.0, 3.0, -0.25, 0.0, 2.0, -0.5},   // 0.625 p.u. absorbed
                 {6.75, 2.0, 1.0, 3.0, -0.75, 0.0, 2.0, -0.5},   // absorption stops at -0.875 p.u.
                 {4.75, 2.0, -6.0, 3.0, -1.375, 0.0, 2.0, -0.5}, // no absorption below it
             })
        {
          const auto rates  = evaluateController(system, "Regca_GEN1", {vt, 0.0, ipcmd, iqcmd}, {il, 0.0, iq, 0.0, 0.0, 0.0}, {});
          success          *= matches("rates", std::span(rates.data(), 3), {il_rate, ip_rate, iq_rate});
        }

        success *= jacobianMatchesResidual(system, 1.0e-6);

        // A rate limit of zero is none.
        for (const auto& [limit, iqcmd, iq_rate] : std::vector<std::tuple<Parameters, double, double>>{{Parameters::Rqmax, 4.0, 4.0}, {Parameters::Rqmax, -2.0, -1.25}, {Parameters::Rqmin, 4.0, 0.5}, {Parameters::Rqmin, -2.0, -2.0}})
        {
          auto one_sided              = converter;
          one_sided.parameters[limit] = 0.0;
          SystemT changed(makeRegcaSystem(one_sided, v));
          success          *= changed.allocate() == 0;
          const auto rates  = evaluateController(changed, "Regca_GEN1", {1.5, 0.0, 0.0, iqcmd}, std::vector<double>(6, 0.0), {});
          success          *= isEqual(rates[2], iq_rate);
          success          *= jacobianMatchesResidual(changed);
        }

        return success.report(__func__);
      }

      /// The ceiling and the currents on the rating are differential, and tolerances are per unit or follow the system base.
      TestOutcome solverSettings()
      {
        TestStatus success = true;

        SystemT system(makeRegcaSystem(makeRegcaData(), constant({0.0, 0.0, 0.0})));
        success *= system.allocate() == 0;

        success *= system.tagDifferentiable() == 0;
        success *= controllerTags(system, "Regca_GEN1") == std::vector<bool>{true, true, true, false, false, false};

        // 1 kVA over 1 kV
        success *= system.setAbsoluteTolerance(0.001) == 0;
        success *= matches("tolerance", system.getComponent("Regca_GEN1")->absoluteTolerance(), {0.001, 0.001, 0.001, 1.0, 1.0, 1.0});

        return success.report(__func__);
      }

    private:
      /// Rounding of the phase currents, at most 4.0e-16
      static constexpr double ROUNDING = 1.0e-15;

      static constexpr double OMEGA_BASE = 120.0 * std::numbers::pi;

      /// Peak phase current of 4 MVA at 1 kV
      static inline const double PEAK = 4000.0 * std::sqrt(2.0 / 3.0);

      /// Converter on bus 2 with the voltage `v`, and the signals of `makeControllerSystem`
      static SystemDataT makeRegcaSystem(const RegcaDataT& converter, const InitialValue& v)
      {
        auto data = makeControllerSystem<ModelT>(converter);
        data.bus.push_back(makeBusData(2, v));
        return data;
      }

      /// Converter with the currents `i`, which flow through a resistance of 1 ohm
      static SystemDataT makeLoadedSystem(RegcaDataT converter, const InitialValue& i)
      {
        VectorFitData resistance;
        resistance.D = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};

        auto load  = makeLoadData("LD1", resistance, balanced(OMEGA_BASE, -i.values[0][0], -i.values[0][1]));
        load.buses = {{EMT::LoadZBuses::bus, {2, {}}}};

        converter.initial_values[InitialValues::i] = i;
        auto data                                  = makeRegcaSystem(converter, i);
        data.device.insert(data.device.begin(), EMT::deviceData(EMT::LOADZ_MANIFEST, load));
        return data;
      }

      /// Converter on a rating of four times the system base, without currents, at an angle whose cosine is 0.6
      static RegcaDataT makeRegcaData()
      {
        RegcaDataT data;
        data.device_class          = "Regca";
        data.disambiguation_string = "GEN1";
        data.parameters            = {{Parameters::mva, 4.0},
                                      {Parameters::Tg, 0.25},
                                      {Parameters::TM, 0.125},
                                      {Parameters::Rqmax, 0.5},
                                      {Parameters::Rqmin, -1.25},
                                      {Parameters::Rpmax, 1.75},
                                      {Parameters::IL1, 3.0},
                                      {Parameters::VL0, 0.5},
                                      {Parameters::VL1, 2.5},
                                      {Parameters::VA0, 1.0},
                                      {Parameters::VA1, 2.0},
                                      {Parameters::Vhvmax, 3.75},
                                      {Parameters::Khv, 0.625},
                                      {Parameters::Qmin, -0.875}};
        data.buses                 = {{RegcaDataT::Buses::bus, {2, {}}}};
        data.initial_values        = {{InitialValues::vt, constant({1.5})},
                                      {InitialValues::theta, constant({std::atan2(0.8, 0.6)})},
                                      {InitialValues::ipcmd, constant({0.5})},
                                      {InitialValues::iqcmd, constant({-1.0})},
                                      {InitialValues::i, constant({0.0, 0.0, 0.0})}};
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
