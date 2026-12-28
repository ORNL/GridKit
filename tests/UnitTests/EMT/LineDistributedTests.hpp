/**
 * @file LineDistributedTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT distributed line.
 */

#pragma once

#include <cmath>
#include <cstddef>
#include <numbers>
#include <numeric>
#include <utility>
#include <vector>

#include <GridKit/Model/EMT/Component/Line/LineDistributed/LineDistributed.hpp>

#include "TestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class LineDistributedTests
    {
      using ModelT               = EMT::LineDistributed<double, size_t>;
      using LineDistributedDataT = ModelT::ModelDataT;
      using Parameters           = LineDistributedDataT::Parameters;
      using Buses                = LineDistributedDataT::Buses;
      using InitialValues        = LineDistributedDataT::InitialValues;
      using ParameterValue       = decltype(LineDistributedDataT::parameters)::mapped_type;

    public:
      /// Each documented condition on the parameters and the bus ports is enforced.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto v    = constant({0.0, 0.0});
        const auto zero = constant({0.0, 0.0, 0.0});
        const auto line = makeLineData(zero, zero);

        success *= !rejects(makeLineSystem(v, v, line));
        success *= rejects(makeLineSystem(v, constant({0.0}), line));

        const auto identity = makeImpedance(1.0, 0.0, 3);
        const auto unstable = makeUniformTransfer(0.0);
        const auto improper = makeImpedance(1.0, 1.0, 3);

        const std::vector<std::pair<Parameters, ParameterValue>> invalid_values{
            {Parameters::conductors, std::vector<size_t>{2, 1}},
            {Parameters::conductors, std::vector<size_t>{2, 1, 3}},
            {Parameters::conductors, std::vector<size_t>{2, 2, 2}},
            {Parameters::Yc, makeImpedance(1.0)},
            {Parameters::Yc, unstable},
            {Parameters::Yc, improper},
            {Parameters::tau, std::vector{0.5}},
            {Parameters::tau, std::vector{0.5, 0.0}},
            {Parameters::H, std::vector{identity}},
            {Parameters::H, std::vector{identity, makeImpedance(1.0)}},
            {Parameters::H, std::vector{identity, unstable}},
            {Parameters::H, std::vector{identity, improper}},
        };
        for (const auto& [parameter, value] : invalid_values)
        {
          auto invalid                   = line;
          invalid.parameters[parameter]  = value;
          success                       *= rejects(makeLineSystem(v, v, invalid));
        }

        for (const auto parameter : {Parameters::num_phases, Parameters::num_conductors, Parameters::conductors, Parameters::Yc, Parameters::tau, Parameters::H})
        {
          auto invalid = line;
          invalid.parameters.erase(parameter);
          success *= rejects(makeLineSystem(v, v, invalid));
        }
        for (const auto bus : {Buses::bus1, Buses::bus2})
        {
          auto invalid = line;
          invalid.buses.erase(bus);
          success *= rejects(makeLineSystem(v, v, invalid));
        }

        auto none = line;
        none.parameters.erase(Parameters::tau);
        none.parameters.erase(Parameters::H);
        success *= rejects(makeLineSystem(v, v, none));

        return success.report(__func__);
      }

      /// The reflected currents and the voltages set the incident currents and the memory states, and must agree with each other.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        // At 4 rad/s the travel times turn the modes by a quarter and by half a period, and a pole gives (1 - j) / 8.
        const InitialValue i_ref1{.omega = 4.0, .values = {{0.5, -2.75}, {2.25, 0.125}, {3.5, 3.25}}};
        const InitialValue i_ref2{.omega = 4.0, .values = {{-0.25, 7.0}, {-1.375, 1.0}, {1.0, 3.25}}};
        // Each terminal selects two phases. The conductors use local phases 2, 1 and 2.
        const InitialValue v1{.omega = 4.0, .values = {{3.0, 1.0}, {7.0, 4.0}, {6.0, 2.0}}};
        const InitialValue v2{.omega = 4.0, .values = {{-1.0, 3.0}, {-3.0, -1.0}, {8.0, -5.0}}};
        auto               line        = makeLineData(i_ref1, i_ref2);
        line.buses[Buses::bus1].phases = {3, 1};
        line.buses[Buses::bus2].phases = {2, 1};
        SystemT system(makeLineSystem(v1, v2, line));
        success         *= system.allocate() == 0;
        auto* component  = system.getComponent("LineDistributed_L1");
        success         *= system.getBus(1)->initialize() == 0;
        success         *= system.getBus(2)->initialize() == 0;
        success         *= component->initialize() == 0;
        success         *= matches("y", component->y(), {0.5, 2.25, 3.5, -0.25, -1.375, 1.0, 2.0, 3.5, -1.0, 0.25, -1.375, -1.0, 0.5, 1.0, 0.5, 0.25, -0.5, 0.25, 6.75 / 8.0, -0.375 / 8.0, 4.25 / 8.0, 6.75 / 8.0, -0.375 / 8.0, 4.25 / 8.0, -2.25 / 8.0, 2.375 / 8.0, 6.75 / 8.0, -2.25 / 8.0, 2.375 / 8.0, 6.75 / 8.0}, ROUNDING);
        success         *= matches("yp", component->yp(), {11.0, -0.5, -13.0, -28.0, -4.0, -13.0, -11.0, -0.5, 13.0, 18.0, 1.0, 3.0, 1.0, 2.0, 1.0, -2.0, -1.0, -2.0, -3.625, -2.375 / 2.0, -1.125, -3.625, -2.375 / 2.0, -1.125, 1.625, 2.125 / 2.0, 0.125, 1.625, 2.125 / 2.0, 0.125}, ROUNDING);
        success         *= system.evaluateResidual() == 0;
        success         *= matches("f", component->getResidual(), std::vector<double>(30, 0.0), ROUNDING);

        success *= matches("bus 1", system.getBus(1)->getResidual(), {-1.5, 0.0, 0.625}, ROUNDING);
        success *= matches("bus 2", system.getBus(2)->getResidual(), {-0.75, 0.0, 0.0}, ROUNDING);

        // A wave needs a voltage, also one that is zero at the initial time.
        const auto v     = constant({0.0, 0.0});
        const auto zero  = constant({0.0, 0.0, 0.0});
        success         *= initializes(makeLineSystem(v, v, makeLineData(zero, zero)));
        success         *= !initializes(makeLineSystem(v, v, makeLineData(constant({1.0, 0.0, 0.0}), zero)));
        success         *= !initializes(makeLineSystem(v, v, makeLineData({.omega = 4.0, .values = {{0.0, 1.0}, {0.0, 0.0}, {0.0, 0.0}}}, zero)));

        return success.report(__func__);
      }

      /// Every documented equation, bus current and monitor, evaluated by hand at one state, and the derivatives.
      TestOutcome equations()
      {
        TestStatus success = true;

        auto line = makeLineData(constant({2.0, 1.0, -1.0}), constant({3.0, -2.0, 4.0}));
        monitorAll(line);
        SystemT system(makeLineSystem(constant({0.0, 0.0}), constant({0.0, 0.0}), line));
        success         *= system.allocate() == 0;
        auto* component  = system.getComponent("LineDistributed_L1");
        success         *= component->initialize() == 0;

        // The initial currents arrive as -4, 1.5 and -1 at terminal 1, and as 2, 1 and 4 at terminal 2.
        setState(system);
        success *= system.evaluateResidual() == 0;
        success *= matches("f", component->getResidual(), {
                                                              2.0,    // -(1 + 2) / 2 + 0.25 * 2 + 3
                                                              0.5,    // -(2 - 1) / 2 + 0.25 * 1 + 0.125 * 2 + 0.5
                                                              -1.5,   // -(0.5 + 1.5) / 2 + 0.25 * 2 - 1
                                                              2.0,    // -(-1 + 0.5) / 2 - 0.25 * 1 + 2
                                                              -1.625, // -(0.5 + 3) / 2 + 0.25 * 3 - 0.125 * 1 - 0.5
                                                              -1.0,   // -(4 - 2) / 2 - 0.25 * 1 + 0.25
                                                              -6.0,   // -2 - 4
                                                              2.5,    // 1 + 1.5
                                                              -2.5,   // -1.5 - 1
                                                              1.5,    // -0.5 + 2
                                                              -2.0,   // -3 + 1
                                                              6.0,    // 2 + 4
                                                              -22.0,  // -12 - 4 * 3 + 2
                                                              -14.0,  // -13 - 4 * 0.5 + 1
                                                              -8.0,   // -14 + 4 * 1 + 2
                                                              -24.0,  // -15 - 4 * 2 - 1
                                                              -11.0,  // -16 + 4 * 0.5 + 3
                                                              -19.0,  // -17 - 4 * 0.25 - 1
                                                              -11.0,  // -18 + 4 * 2 - 1
                                                              -19.5,  // -19 - 4 * 0.25 + 0.5
                                                              -19.0,  // -20 - 4 * 0.75 + 4
                                                              -24.0,  // -21 - 4 * 0.5 - 1
                                                              -25.5,  // -22 - 4 * 1 + 0.5
                                                              -27.0,  // -23 - 4 * 2 + 4
                                                              -22.0,  // -24 + 4 * 0.25 + 1
                                                              -21.0,  // -25 + 4 * 0.5 + 2
                                                              -19.5,  // -26 + 4 * 1.5 + 0.5
                                                              -38.0,  // -27 - 4 * 3 + 1
                                                              -22.0,  // -28 + 4 * 1 + 2
                                                              -29.5,  // -29 - 4 * 0.25 + 0.5
                                                          });

        // Half of the difference of the waves, of the conductors 2 and then 1 and 3
        success *= matches("bus 1", system.getBus(1)->getResidual(), {-1.5, 1.0});
        success *= matches("bus 2", system.getBus(2)->getResidual(), {1.25, -2.25});
        std::vector<double> sample{0.0};
        sample.insert(sample.end(), component->y().getData(), component->y().getData() + 12);
        success *= monitorsMatch(system, 0.0, "t,LineDistributed_L1_i_ref1[1],LineDistributed_L1_i_ref1[2],LineDistributed_L1_i_ref1[3],LineDistributed_L1_i_ref2[1],LineDistributed_L1_i_ref2[2],LineDistributed_L1_i_ref2[3],LineDistributed_L1_i_inc1[1],LineDistributed_L1_i_inc1[2],LineDistributed_L1_i_inc1[3],LineDistributed_L1_i_inc2[1],LineDistributed_L1_i_inc2[2],LineDistributed_L1_i_inc2[3]", sample);

        success *= jacobianMatchesResidual(system);

        return success.report(__func__);
      }

      /// The currents of the accepted steps arrive after their travel time. A step longer than that reads the present ones, too.
      TestOutcome history()
      {
        TestStatus success = true;

        SystemT system(makeLineSystem(constant({0.0, 0.0}), constant({0.0, 0.0}), makeLineData(constant({2.0, 1.0, -1.0}), constant({3.0, -2.0, 4.0}))));
        success         *= system.allocate() == 0;
        auto* component  = system.getComponent("LineDistributed_L1");
        success         *= component->initialize() == 0;

        // A restart at the initial time sends 1, -0.5 and 2 in the first mode and 0, 0 and 2 in the second toward terminal 1,
        // and 4, 0.5 and -4, and 0, 0 and 12 toward terminal 2.
        setState(system);
        success *= system.hasHistory();
        success *= std::isinf(system.nextArrival());
        system.acceptStep(0.0, true);
        success *= isEqual(system.nextArrival(), TAU1);
        success *= system.applyArrival(TAU1);
        success *= isEqual(system.nextArrival(), TAU2);
        success *= system.applyArrival(TAU2);
        success *= std::isinf(system.nextArrival());

        // At twice the longer travel time the weights of the present currents are 0.75 and 0.5.
        auto*      y        = component->y().getData();
        const auto incident = [&](double t)
        {
          system.updateTime(t, 0.0);
          system.evaluateResidual();
          const auto* f = component->getResidual().getData();
          return std::vector<double>(f + 6, f + 12);
        };
        for (const auto& [variable, value] : std::vector<std::pair<size_t, double>>{{0, -2.0}, {1, 1.0}, {3, 2.0}, {4, -3.0}, {19, -1.25}, {21, 0.75}, {25, 0.75}, {27, -1.0}})
        {
          y[variable] = value;
        }
        success *= matches("line", incident(2.0 * TAU2), {
                                                             -6.25,  // -2 + 0.25 * 1 - 0.75 * 6
                                                             1.625,  // 1 - 0.25 * 0.5 + 0.75 * 1
                                                             -6.0,   // -1.5 + 0.25 * 2 - 0.75 * 10 + 0.5 * 2 + 0.5 * 3
                                                             2.0,    // -0.5 + 0.25 * 4 + 0.75 * 2
                                                             -3.625, // -3 + 0.25 * 0.5 - 0.75 * 1
                                                             9.5,    // 2 - 0.25 * 4 + 0.75 * 6 + 0.5 * 12 - 0.5 * 4
                                                         });

        // Holding the same inputs for another step gives their full contribution in both modes.
        system.acceptStep(2.0 * TAU2, false);
        success *= matches("held", incident(4.0 * TAU2), {-8.0, 2.0, -8.5, 1.5, -4.0, 4.0});

        // The partials contain the weights of both modes, of the first one and of none.
        for (const double t : {4.0 * TAU2, 2.75 * TAU2, 2.25 * TAU2})
        {
          success *= jacobianMatchesResidual(system, 1.0e-4, t);
        }

        return success.report(__func__);
      }

      /// The memory states are differential, and the tolerances follow the bases of their terminal.
      TestOutcome solverSettings()
      {
        TestStatus success = true;

        const auto v                                                    = constant({0.0, 0.0});
        const auto zero                                                 = constant({0.0, 0.0, 0.0});
        auto       data                                                 = makeLineSystem(v, v, makeLineData(zero, zero));
        data.bus.back().parameters[EMT::BusParameters::base_voltage_kv] = 2.0;
        SystemT system(data);
        success *= system.allocate() == 0;

        std::vector<bool> tag(12, false);
        tag.insert(tag.end(), 18, true);
        tag.insert(tag.end(), 4, false);
        success *= system.tagDifferentiable() == 0;
        success *= system.tag() == tag;

        // 1 MVA over 1 kV and 2 kV, and these voltages and currents over the pole magnitude
        success *= system.setAbsoluteTolerance(0.001) == 0;
        success *= matches("tolerance", system.getComponent("LineDistributed_L1")->absoluteTolerance(), {1.0, 1.0, 1.0, 0.5, 0.5, 0.5, 1.0, 1.0, 1.0, 0.5, 0.5, 0.5, 0.25, 0.25, 0.25, 0.5, 0.5, 0.5, 0.125, 0.125, 0.125, 0.125, 0.125, 0.125, 0.25, 0.25, 0.25, 0.25, 0.25, 0.25});

        // Mode 1 doubles the second current. A change of 0.75 A exceeds only terminal 2's tolerance.
        auto* component  = system.getComponent("LineDistributed_L1");
        success         *= component->initialize() == 0;
        auto* y          = component->y().getData();
        y[1]             = 0.375;
        system.acceptStep(0.0, true);
        success *= std::isinf(system.nextArrival());
        y[4]     = 0.375;
        system.acceptStep(0.0, true);
        success *= isEqual(system.nextArrival(), TAU1);

        // A scalar override applies to both directions, even after reinitialization.
        system.setHistoryTolerance(0.001, 0.8);
        success *= component->initialize() == 0;
        y[1] = y[4] = 0.375;
        system.acceptStep(0.0, true);
        success *= std::isinf(system.nextArrival());
        y[1]     = 0.875;
        system.acceptStep(0.0, true);
        success *= isEqual(system.nextArrival(), TAU1);

        return success.report(__func__);
      }

    private:
      static SystemDataT makeLineSystem(const InitialValue& v1, const InitialValue& v2, const LineDistributedDataT& line)
      {
        auto data = makeSystemData(v1);
        data.bus.push_back(makeBusData(2, v2));
        data.device.push_back(EMT::deviceData(ModelT::MANIFEST, line));
        return data;
      }

      /// Rounding of the phasors that the travel times turn, at most 6.0e-16
      static constexpr double ROUNDING = 1.0e-15;

      static constexpr double TAU1 = std::numbers::pi / 8.0;
      static constexpr double TAU2 = std::numbers::pi / 4.0;

      /// Bus voltages, waves and memory states of `equations`, whose derivatives are their indices
      static void setState(SystemT& system)
      {
        assign(system.getBus(1)->y(), {1.0, 2.0});
        assign(system.getBus(2)->y(), {3.0, -1.0});
        assign(system.getComponent("LineDistributed_L1")->y(), {1.0, 2.0, 0.5, -1.0, 0.5, 4.0, 2.0, -1.0, 1.5, 0.5, 3.0, -2.0, 3.0, 0.5, -1.0, 2.0, -0.5, 0.25, -2.0, 0.25, 0.75, 0.5, 1.0, 2.0, -0.25, -0.5, -1.5, 3.0, -1.0, 0.25});
        auto& yp = system.getComponent("LineDistributed_L1")->yp();
        std::iota(yp.getData(), yp.getData() + yp.getSize(), 0.0);
      }

      /// Transfer function 1 / (s - pole) of each of three conductors
      static VectorFitData makeUniformTransfer(double pole)
      {
        VectorFitData data;
        data.poles = {{pole, 0.0}};
        data.residues.assign(3, std::vector(3, std::vector<EMT::Pair<double>>(1)));
        for (size_t conductor = 0; conductor < 3; ++conductor)
        {
          data.residues[conductor][conductor][0][0] = 1.0;
        }
        return data;
      }

      /// Line from bus 1 to bus 2 with the given reflected currents. Its three conductors are on phases 2, 1 and 2. Each has the
      /// characteristic admittance 0.25 + 1/(s + 4), and the first one a mutual admittance of 0.125 S to the second. The first
      /// mode exchanges the currents of the first two conductors with the gains 2 and 0.5 and takes that of the second one to
      /// the third with 8/(s + 4). The second mode takes that of the first conductor to the third with 4/(s + 4).
      static LineDistributedDataT makeLineData(const InitialValue& i_ref1, const InitialValue& i_ref2)
      {
        auto admittance = makeUniformTransfer(-4.0);
        admittance.D    = {{0.25, 0.0, 0.0}, {0.125, 0.25, 0.0}, {0.0, 0.0, 0.25}};
        admittance.E.assign(3, std::vector(3, 0.0));

        VectorFitData first;
        first.D     = {{0.0, 2.0, 0.0}, {0.5, 0.0, 0.0}, {0.0, 0.0, 0.0}};
        first.poles = {{-4.0, 0.0}};
        first.residues.assign(3, std::vector(3, std::vector<EMT::Pair<double>>(1)));
        first.residues[2][1][0][0] = 8.0;

        VectorFitData second;
        second.poles = {{-4.0, 0.0}};
        second.residues.assign(3, std::vector(3, std::vector<EMT::Pair<double>>(1)));
        second.residues[2][0][0][0] = 4.0;

        LineDistributedDataT data;
        data.device_class          = "LineDistributed";
        data.disambiguation_string = "L1";
        data.parameters            = {{Parameters::num_phases, size_t{2}},
                                      {Parameters::num_conductors, size_t{3}},
                                      {Parameters::conductors, std::vector<size_t>{2, 1, 2}},
                                      {Parameters::Yc, admittance},
                                      {Parameters::tau, std::vector{TAU1, TAU2}},
                                      {Parameters::H, std::vector{first, second}}};
        data.buses                 = {{Buses::bus1, {1, {}}}, {Buses::bus2, {2, {}}}};
        data.initial_values        = {{InitialValues::i_ref1, i_ref1}, {InitialValues::i_ref2, i_ref2}};
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
