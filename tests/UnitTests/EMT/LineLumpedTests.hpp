/**
 * @file LineLumpedTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT lumped line.
 */

#pragma once

#include <cmath>
#include <utility>
#include <vector>

#include <GridKit/Model/EMT/Component/Line/LineLumped/LineLumpedData.hpp>

#include "TestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class LineLumpedTests
    {
      using LineLumpedDataT = EMT::LineLumpedData<double, size_t>;
      using ParametersT     = LineLumpedDataT::Parameters;
      using ParameterValueT = EMT::ParameterValue<double, size_t>;

    public:
      /// Each documented condition on the parameters and the bus ports is enforced.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto line = makeLineData();

        success *= !rejects(makeLineSystem(2, 2, line));
        success *= rejects(makeLineSystem(2, 1, line));

        const std::vector<std::pair<ParametersT, ParameterValueT>> invalid_values{
            {ParametersT::conductors, std::vector<size_t>{2, 1}},
            {ParametersT::conductors, std::vector<size_t>{2, 1, 3}},
            {ParametersT::conductors, std::vector<size_t>{2, 1, 0}},
            {ParametersT::conductors, std::vector<double>{2.0, 1.0, 1.5}},
            {ParametersT::conductors, std::vector<size_t>{2, 2, 2}},
            {ParametersT::dx, 0.0},
            {ParametersT::Zp, makeImpedance(2.0)},
            {ParametersT::Yp, makeImpedance(2.0)},
            {ParametersT::Yp, VectorFitData{}},
        };
        for (const auto& [parameter, value] : invalid_values)
        {
          auto invalid                   = line;
          invalid.parameters[parameter]  = value;
          success                       *= rejects(makeLineSystem(2, 2, invalid));
        }

        for (const auto parameter : {ParametersT::num_phases,
                                     ParametersT::num_conductors,
                                     ParametersT::conductors,
                                     ParametersT::dx,
                                     ParametersT::Zp})
        {
          auto invalid = line;
          invalid.parameters.erase(parameter);
          success *= rejects(makeLineSystem(2, 2, invalid));
        }
        for (const auto bus : {EMT::LineLumpedBuses::bus1, EMT::LineLumpedBuses::bus2})
        {
          auto invalid = line;
          invalid.buses.erase(bus);
          success *= rejects(makeLineSystem(2, 2, invalid));
        }

        // A line can have no shunt admittance.
        auto series = line;
        series.parameters.erase(ParametersT::Yp);
        success *= !rejects(makeLineSystem(2, 2, series));

        return success.report(__func__);
      }

      /// The series current and the voltages set the memory states, and must agree with each other.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        // At 4 rad/s each conductor has the impedance 1.5 - 0.5j, and the first one induces j in the second.
        const InitialValue i12{.omega = 4.0, .values = {{1.0, 0.0}, {0.0, 1.0}, {1.0, 0.0}}};
        const InitialValue v1{.omega = 4.0, .values = {{1.5, 2.5}, {1.5, 1.5}}};
        const InitialValue v2{.omega = 4.0, .values = {{1.0, 0.0}, {0.0, 2.0}}};
        auto               terminal2 = v2;
        terminal2.omega              = std::nextafter(v2.omega, 5.0);
        SystemT system(makeLineSystem(2, 2, makeLineData()));
        system.applyState(makeLineState(v1, terminal2, i12));
        success *= system.allocate() == 0;

        // The line reads saved voltages even when initialized before the buses.
        auto& line  = *system.getComponent("LineLumped_L1");
        success    *= line.initialize() == 0;
        success    *= system.getBus(1)->initialize() == 0;
        success    *= system.getBus(2)->initialize() == 0;
        success    *= matches("y", line.y(), {1.0, 0.0, 1.0, 0.125, 0.125, 0.125, 0.375, 0.5, 0.375, 0.25, 0.125, 0.25});
        success    *= matches("yp", line.yp(), {0.0, -4.0, 0.0, 0.5, -0.5, 0.5, 0.0, -0.5, 0.0, -1.0, 0.5, -1.0});
        success    *= system.evaluateResidual() == 0;
        success    *= matches("line", line.getResidual(), std::vector<double>(12, 0.0));

        terminal2.omega = 5.0;
        SystemT different(makeLineSystem(2, 2, makeLineData()));
        different.applyState(makeLineState(v1, terminal2, i12));
        success *= different.allocate() == 0;
        success *= different.getComponent("LineLumped_L1")->initialize() < 0;

        // An incorrect imaginary part leaves the instantaneous voltage unchanged.
        auto wrong          = v1;
        wrong.values[1][1] += 1.0;
        SystemT inconsistent(makeLineSystem(2, 2, makeLineData()));
        inconsistent.applyState(makeLineState(wrong, v2, i12));
        success *= inconsistent.allocate() == 0;
        success *= inconsistent.getComponent("LineLumped_L1")->initialize() < 0;

        // With zero series current the AC voltages must match in local phase order.
        auto series = makeLineData();
        series.parameters.erase(ParametersT::Yp);
        series.buses[EMT::LineLumpedBuses::bus2].phases = {2, 1};
        auto reversed                                   = v1;
        std::swap(reversed.values[0], reversed.values[1]);
        const auto no_current  = constant({0.0, 0.0, 0.0});
        const auto pair        = makeLineSystem(2, 2, series);
        success               *= initializes(pair, makeLineState(v1, reversed, no_current));
        success               *= !initializes(pair, makeLineState(v1, v1, no_current));

        // A circulating current requires a voltage drop.
        const auto dc    = constant({0.0, 0.0});
        const auto data  = makeLineSystem(2, 2, makeLineData());
        success         *= initializes(data, makeLineState(dc, dc, no_current));
        success         *= !initializes(data, makeLineState(dc, dc, constant({1.0, 0.0, -1.0})));

        return success.report(__func__);
      }

      /// Every documented equation, evaluated by hand at one state, and its derivatives.
      TestOutcome equations()
      {
        TestStatus success = true;

        // Local phases [2, 1, 2] select [1, 3, 1] and [3, 2, 3] at the two buses.
        auto data                                     = makeLineData();
        data.buses[EMT::LineLumpedBuses::bus1].phases = {3, 1};
        data.buses[EMT::LineLumpedBuses::bus2].phases = {2, 3};
        SystemT system(makeLineSystem(3, 3, data));
        success *= system.allocate() == 0;

        auto& bus1 = *system.getBus(1);
        auto& bus2 = *system.getBus(2);
        auto& line = *system.getComponent("LineLumped_L1");
        assign(bus1.y(), {2.0, 9.0, 1.0});
        assign(bus2.y(), {8.0, 0.5, -1.0});
        assign(bus1.yp(), {4.0, 7.0, 0.0});
        assign(bus2.yp(), {6.0, 0.0, -2.0});

        // Series currents, impedance memory, then shunt memory at each end.
        assign(line.y(), {1.0, -0.5, 0.25, 0.25, 0.5, -1.0, 1.0, 2.0, 3.0, -1.0, 0.5, 0.25});
        assign(line.yp(), {4.0, 0.0, 0.0, 1.0, 2.0, 0.0, 0.5, 0.0, 1.0, 0.0, 1.0, 0.0});

        success *= system.evaluateResidual() == 0;
        success *= matches("bus 1", bus1.getResidual(), {-6.75, 0.0, -1.75});
        success *= matches("bus 2", bus2.getResidual(), {0.0, -1.125, 2.75});
        success *= matches("line", line.getResidual(), {1.0, -2.0, 6.75, -1.0, -4.5, 4.25, -2.5, -7.0, -11.0, 3.0, -2.5, -2.0});
        success *= jacobianMatchesResidual(system);

        return success.report(__func__);
      }

      /// Check derivative columns and the two terminal voltage bases.
      TestOutcome solverSettings()
      {
        TestStatus success = true;

        auto data                                                   = makeLineSystem(2, 2, makeLineData());
        data.bus[1].parameters[EMT::BusParameters::base_voltage_kv] = 2.0;
        data.va_base                                                = 2.0e6;
        SystemT system(data);
        success *= system.allocate() == 0;

        auto& bus1       = *system.getBus(1);
        auto& bus2       = *system.getBus(2);
        auto& line       = *system.getComponent("LineLumped_L1");
        success         *= system.tagDifferentiable() == 0;
        const auto& tag  = system.tag();
        success         *= !tag[bus1.getVariableIndex(0)] && tag[bus1.getVariableIndex(1)];
        success         *= !tag[bus2.getVariableIndex(0)] && tag[bus2.getVariableIndex(1)];
        success         *= tag[line.getVariableIndex(0)];
        success         *= !tag[line.getVariableIndex(1)] && !tag[line.getVariableIndex(2)];
        for (size_t j = 3; j < line.size(); ++j)
        {
          success *= tag[line.getVariableIndex(j)];
        }

        // The first terminal sets the current base. Each shunt uses its own voltage base.
        success *= system.setAbsoluteTolerance(0.001) == 0;
        success *= matches("bus 1 tolerance", bus1.absoluteTolerance(), {1.0, 1.0});
        success *= matches("bus 2 tolerance", bus2.absoluteTolerance(), {2.0, 2.0});
        success *= matches("line tolerance", line.absoluteTolerance(), {2.0, 2.0, 2.0, 0.5, 0.5, 0.5, 0.25, 0.25, 0.25, 0.5, 0.5, 0.5});

        return success.report(__func__);
      }

    private:
      static SystemDataT makeLineSystem(size_t phases1, size_t phases2, const LineLumpedDataT& line)
      {
        auto data = makeSystemData(phases1);
        data.bus.push_back(makeBusData(2, phases2));
        data.device.push_back(EMT::deviceData(EMT::LINELUMPED_MANIFEST, line));
        return data;
      }

      static StateDataT makeLineState(const InitialValue& v1, const InitialValue& v2, const InitialValue& i12)
      {
        auto state       = makeState(v1, {{"L1", {{"i12", i12}}}});
        state.buses[2].v = v2;
        return state;
      }

      /// Line of 2 m from bus 1 to bus 2 with the series current `i12`. Its three conductors are on phases 2, 1 and 2. Over the
      /// length, each has the impedance 1 + 4/(s + 4) and at each terminal the admittance 0.25 + 1/(s + 4). The first one has a
      /// mutual inductance of 0.25 H to the second and a capacitance of 0.125 F at each terminal.
      static LineLumpedDataT makeLineData()
      {
        const VectorFitData impedance{
            .D        = {{0.5, 0.0, 0.0}, {0.0, 0.5, 0.0}, {0.0, 0.0, 0.5}},
            .E        = {{0.0, 0.0, 0.0}, {0.125, 0.0, 0.0}, {0.0, 0.0, 0.0}},
            .poles    = {{-4.0, 0.0}},
            .residues = {{{{2.0, 0.0}}, {{0.0, 0.0}}, {{0.0, 0.0}}}, {{{0.0, 0.0}}, {{2.0, 0.0}}, {{0.0, 0.0}}}, {{{0.0, 0.0}}, {{0.0, 0.0}}, {{2.0, 0.0}}}}};

        const VectorFitData admittance{
            .D        = {{0.25, 0.0, 0.0}, {0.0, 0.25, 0.0}, {0.0, 0.0, 0.25}},
            .E        = {{0.125, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}},
            .poles    = {{-4.0, 0.0}},
            .residues = {{{{1.0, 0.0}}, {{0.0, 0.0}}, {{0.0, 0.0}}}, {{{0.0, 0.0}}, {{1.0, 0.0}}, {{0.0, 0.0}}}, {{{0.0, 0.0}}, {{0.0, 0.0}}, {{1.0, 0.0}}}}};

        LineLumpedDataT data;
        data.device_class          = "LineLumped";
        data.disambiguation_string = "L1";
        data.parameters            = {{ParametersT::num_phases, size_t{2}},
                                      {ParametersT::num_conductors, size_t{3}},
                                      {ParametersT::conductors, std::vector<size_t>{2, 1, 2}},
                                      {ParametersT::dx, 2.0},
                                      {ParametersT::Zp, impedance},
                                      {ParametersT::Yp, admittance}};
        data.buses                 = {{EMT::LineLumpedBuses::bus1, {1, {}}}, {EMT::LineLumpedBuses::bus2, {2, {}}}};
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
