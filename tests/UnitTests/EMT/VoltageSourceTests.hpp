/**
 * @file VoltageSourceTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT voltage source.
 */

#pragma once

#include <cmath>
#include <limits>
#include <numbers>
#include <utility>
#include <vector>

#include <GridKit/Model/EMT/Component/Source/VoltageSource/VoltageSourceData.hpp>

#include "TestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class VoltageSourceTests
    {
      using VoltageSourceDataT = EMT::VoltageSourceData<double, size_t>;
      using ParametersT        = VoltageSourceDataT::Parameters;
      using ParameterValueT    = EMT::ParameterValue<double, size_t>;

    public:
      /// Each documented condition on the parameters and the bus port is enforced.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto v      = constant({0.0, 0.0});
        const auto source = makeSourceData(constant({0.0, 0.0}));

        success *= !rejects(makeSourceSystem(v, source));
        success *= rejects(makeSourceSystem(constant({0.0}), source));

        const std::vector<std::pair<ParametersT, ParameterValueT>> invalid_values{
            {ParametersT::E, std::vector{1.0}},
            {ParametersT::E, std::vector{1.0, -1.0}},
            {ParametersT::phi, std::vector{0.0}},
            {ParametersT::phi, std::vector{0.0, std::numeric_limits<double>::infinity()}},
            {ParametersT::omega, -4.0},
            {ParametersT::Y, makeImpedance(2.0)},
        };
        for (const auto& [parameter, value] : invalid_values)
        {
          auto invalid                   = source;
          invalid.parameters[parameter]  = value;
          success                       *= rejects(makeSourceSystem(v, invalid));
        }
        for (const auto parameter : {ParametersT::num_phases, ParametersT::E, ParametersT::Y})
        {
          auto invalid = source;
          invalid.parameters.erase(parameter);
          success *= rejects(makeSourceSystem(v, invalid));
        }

        auto invalid = source;
        invalid.buses.clear();
        success *= rejects(makeSourceSystem(v, invalid));

        return success.report(__func__);
      }

      /// The voltages set the voltage across the admittance and the memory states, and the current must agree with them.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        // At 4 rad/s the admittance is [0.75 - 0.25j, 0; j, 0.75 - 0.25j] and the voltage across it [4, 4j].
        const InitialValue v{.omega = 4.0, .values = {{-2.0, 0.0}, {0.0, -3.0}}};
        const InitialValue i{.omega = 4.0, .values = {{3.0, -1.0}, {1.0, 7.0}}};
        SystemT            system(makeSourceSystem(v, makeSourceData(i)));
        success         *= system.allocate() == 0;
        auto* component  = system.getComponent("VoltageSource_VS1");
        success         *= system.getBus(1)->initialize() == 0;
        success         *= component->initialize() == 0;
        success         *= matches("y", component->y(), {4.0, 0.0, 3.0, 1.0, 0.5, 0.5});
        success         *= matches("yp", component->yp(), {0.0, -16.0, 4.0, -28.0, 2.0, -2.0});
        success         *= system.evaluateResidual() == 0;
        success         *= matches("f", component->getResidual(), {0.0, 0.0, 0.0, 0.0, 0.0, 0.0});

        // The real part alone does not determine the current waveform.
        auto wrong          = i;
        wrong.values[1][1] += 1.0;
        SystemT inconsistent(makeSourceSystem(v, makeSourceData(wrong)));
        success *= inconsistent.allocate() == 0;
        success *= inconsistent.getComponent("VoltageSource_VS1")->initialize() < 0;

        // Without a current the bus has the voltage of the source.
        const InitialValue e{.omega = 4.0, .values = {{2.0, 0.0}, {0.0, 1.0}}};
        const InitialValue zero{.omega = 4.0, .values = {{0.0, 0.0}, {0.0, 0.0}}};
        success *= initializes(makeSourceSystem(e, makeSourceData(zero)));
        success *= !initializes(makeSourceSystem(v, makeSourceData(zero)));

        auto other   = e;
        other.omega  = std::nextafter(e.omega, 5.0);
        success     *= initializes(makeSourceSystem(other, makeSourceData(zero)));

        other.omega  = 5.0;
        success     *= !initializes(makeSourceSystem(other, makeSourceData(zero)));

        // A source of zero voltage is an admittance to ground at any frequency.
        auto source                           = makeSourceData(i);
        source.parameters[ParametersT::E]     = std::vector{0.0, 0.0};
        source.parameters[ParametersT::omega] = 0.0;
        SystemT ground(makeSourceSystem({.omega = 4.0, .values = {{-4.0, 0.0}, {0.0, -4.0}}}, source));
        success   *= ground.allocate() == 0;
        component  = ground.getComponent("VoltageSource_VS1");
        success   *= ground.getBus(1)->initialize() == 0;
        success   *= component->initialize() == 0;
        success   *= ground.evaluateResidual() == 0;
        success   *= matches("f", component->getResidual(), {0.0, 0.0, 0.0, 0.0, 0.0, 0.0});

        return success.report(__func__);
      }

      /// Every documented equation, evaluated by hand at one state, and its derivatives.
      TestOutcome equations()
      {
        TestStatus success = true;

        auto data                                       = makeSourceData(constant({0.0, 0.0}));
        data.buses[EMT::VoltageSourceBuses::bus].phases = {3, 1};
        SystemT system(makeSourceSystem(constant({0.0, 0.0, 0.0}), data));
        success *= system.allocate() == 0;

        // At a quarter period the source voltages are 0 and -1 in terminal order.
        auto& bus    = *system.getBus(1);
        auto& source = *system.getComponent("VoltageSource_VS1");
        system.updateTime(0.125 * std::numbers::pi, 0.0);
        assign(bus.y(), {2.0, 7.0, 1.0});
        assign(source.y(), {-0.5, 3.0, 0.25, 0.5, 1.0, 2.0});
        assign(source.yp(), {4.0, 0.0, 0.0, 0.0, 0.5, 0.25});

        success *= system.evaluateResidual() == 0;
        success *= matches("bus", bus.getResidual(), {0.5, 0.0, 0.25});
        success *= matches("source", source.getResidual(), {-0.5, -6.0, 1.5, 6.0, -5.0, -5.25});
        success *= jacobianMatchesResidual(system);

        return success.report(__func__);
      }

      /// Check derivative columns and the voltage and current bases.
      TestOutcome solverSettings()
      {
        TestStatus success = true;

        const auto zero = constant({0.0, 0.0});
        SystemT    system(makeSourceSystem(zero, makeSourceData(zero)));
        success *= system.allocate() == 0;

        auto& bus        = *system.getBus(1);
        auto& source     = *system.getComponent("VoltageSource_VS1");
        success         *= system.tagDifferentiable() == 0;
        const auto& tag  = system.tag();
        const auto* y    = source.getVariableIndices().getData();
        success         *= !tag[bus.getVariableIndex(0)] && !tag[bus.getVariableIndex(1)];
        success         *= tag[y[0]] && !tag[y[1]];
        success         *= !tag[y[2]] && !tag[y[3]];
        success         *= tag[y[4]] && tag[y[5]];

        system.setSystemBase(60.0, 2.0e6);
        success *= system.setAbsoluteTolerance(0.001) == 0;
        success *= matches("bus tolerance", bus.absoluteTolerance(), {1.0, 1.0});
        success *= matches("source tolerance", source.absoluteTolerance(), {1.0, 1.0, 2.0, 2.0, 0.25, 0.25});

        return success.report(__func__);
      }

    private:
      static SystemDataT makeSourceSystem(const InitialValue& v, const VoltageSourceDataT& source)
      {
        auto data = makeSystemData(v);
        data.device.push_back(EMT::deviceData(EMT::VOLTAGESOURCE_MANIFEST, source));
        return data;
      }

      /// Source of 2 V and 1 V peak, a quarter period apart, at 4 rad/s that injects `i` into bus 1. Its admittance is
      /// 0.5 + 2/(s + 4) in each phase, with a mutual capacitance from the first phase to the second.
      static VoltageSourceDataT makeSourceData(const InitialValue& i)
      {
        const VectorFitData admittance{
            .D        = {{0.5, 0.0}, {0.0, 0.5}},
            .E        = {{0.0, 0.0}, {0.25, 0.0}},
            .poles    = {{-4.0, 0.0}},
            .residues = {{{{2.0, 0.0}}, {{0.0, 0.0}}}, {{{0.0, 0.0}}, {{2.0, 0.0}}}}};

        VoltageSourceDataT data;
        data.device_class          = "VoltageSource";
        data.disambiguation_string = "VS1";
        data.parameters            = {{ParametersT::num_phases, i.values.size()},
                                      {ParametersT::E, std::vector{2.0 / std::numbers::sqrt2, 1.0 / std::numbers::sqrt2}},
                                      {ParametersT::phi, std::vector{0.0, 0.5 * std::numbers::pi}},
                                      {ParametersT::omega, 4.0},
                                      {ParametersT::Y, admittance}};
        data.buses                 = {{EMT::VoltageSourceBuses::bus, {1, {}}}};
        data.initial_values        = {{EMT::VoltageSourceInitialValues::i, i}};
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
