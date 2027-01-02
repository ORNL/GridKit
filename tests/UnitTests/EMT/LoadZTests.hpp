/**
 * @file LoadZTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT impedance load.
 */

#pragma once

#include "TestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class LoadZTests
    {
    public:
      /// Each documented condition on the parameters and the bus port is enforced.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto load = makeLoadData("LD1", IMPEDANCE, 2);

        success *= !rejects(makeSystemData(2, {load}));
        success *= rejects(makeSystemData(1, {load}));

        auto invalid = load;
        invalid.buses.clear();
        success *= rejects(makeSystemData(2, {invalid}));

        invalid = load;
        invalid.parameters.erase(EMT::LoadZParameters::num_phases);
        success *= rejects(makeSystemData(2, {invalid}));

        invalid = load;
        invalid.parameters.erase(EMT::LoadZParameters::Z);
        success *= rejects(makeSystemData(2, {invalid}));

        // The impedance is N by N, and its own data are checked.
        invalid.parameters[EMT::LoadZParameters::Z]  = makeImpedance(2.0);
        success                                     *= rejects(makeSystemData(2, {invalid}));
        auto misshaped                               = IMPEDANCE;
        misshaped.E                                  = {{0.25}};
        invalid.parameters[EMT::LoadZParameters::Z]  = misshaped;
        success                                     *= rejects(makeSystemData(2, {invalid}));

        return success.report(__func__);
      }

      /// The current sets the memory states, and must agree with the bus voltage.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        // At 4 rad/s the impedance is [3 - j, 0; j, 3 - j].
        const auto         load = makeLoadData("LD1", IMPEDANCE, 2);
        const InitialValue i{.omega = 4.0, .values = {{1.0, 0.0}, {0.0, 1.0}}};
        const InitialValue v{.omega = 4.0, .values = {{-3.0, 1.0}, {-1.0, -4.0}}};
        SystemT            system(makeSystemData(2, {load}));
        system.applyState(makeState(v, {{"LD1", {{"i", i}}}}));
        success         *= system.allocate() == 0;
        auto* component  = system.getComponent("LoadZ_LD1");
        success         *= system.getBus(1)->initialize() == 0;
        success         *= component->initialize() == 0;
        success         *= matches("y", component->y(), {1.0, 0.0, 0.125, 0.125});
        success         *= matches("yp", component->yp(), {0.0, -4.0, 0.5, -0.5});
        success         *= system.evaluateResidual() == 0;
        success         *= matches("f", component->getResidual(), {0.0, 0.0, 0.0, 0.0});

        // The first and second phase of the load connect to phases 3 and 1 of the bus.
        auto reversed = load;

        reversed.buses[EMT::LoadZBuses::bus].phases = {3, 1};

        const auto accepts = [&reversed, &i](const InitialValue& voltage)
        {
          SystemT mapped(makeSystemData(3, {reversed}));
          mapped.applyState(makeState(voltage, {{"LD1", {{"i", i}}}}));
          return mapped.allocate() == 0
                 && mapped.getComponent("LoadZ_LD1")->initialize() == 0;
        };
        const InitialValue swapped{.omega  = 4.0,
                                   .values = {{-1.0, -4.0}, {0.0, 0.0}, {-3.0, 1.0}}};
        const InitialValue wrong{.omega  = 4.0,
                                 .values = {{-1.0, -3.0}, {0.0, 0.0}, {-3.0, 1.0}}};
        success *= accepts(swapped);
        success *= !accepts(wrong);

        // The instantaneous voltages and currents all vanish, but the phasors disagree.
        const InitialValue imaginary{.omega = 4.0, .values = {{0.0, 1.0}}};
        const DeviceStateT no_current{{"i", constant({0.0})}};
        const auto         load_r   = makeLoadData("LD1", makeImpedance(2.0));
        const auto         resistor = makeSystemData(1, {load_r});

        success *= !initializes(resistor, makeState(imaginary, {{"LD1", no_current}}));

        // A capacitor of 0.25 F at 1 V has no current and a charge of -0.25 C.
        const auto         load_c    = makeLoadData("C1", makePoleImpedance(4.0, 0.0));
        const auto         capacitor = makeSystemData(1, {load_c});
        const auto         v1        = constant({1.0});
        const auto         v2        = constant({2.0});
        const DeviceStateT charged{{"i", constant({0.0})}, {"q", constant({-0.25})}};
        success *= !initializes(capacitor, makeState(v1, {{"C1", no_current}}));
        success *= initializes(capacitor, makeState(v1, {{"C1", charged}}));
        success *= !initializes(capacitor, makeState(v2, {{"C1", charged}}));

        // A state replaces every value of the previous one, including those it omits.
        SystemT replaced(capacitor);
        replaced.applyState(makeState(v1, {{"C1", charged}}));
        replaced.applyState(makeState(v1, {{"C1", no_current}}));
        success *= replaced.allocate() == 0 && replaced.initialize() != 0;

        return success.report(__func__);
      }

      /// Every documented equation and its derivatives, evaluated by hand at one state.
      TestOutcome equations()
      {
        TestStatus success = true;

        SystemT system(makeSystemData(2, {makeLoadData("LD1", IMPEDANCE, 2)}));
        success *= system.allocate() == 0;

        auto& bus  = *system.getBus(1);
        auto& load = *system.getComponent("LoadZ_LD1");
        assign(bus.y(), {1.0, 2.0});
        assign(load.y(), {-0.5, 3.0, 0.25, 0.5});
        assign(load.yp(), {4.0, 0.0, 1.0, 2.0});

        success *= system.evaluateResidual() == 0;
        success *= matches("balance", bus.getResidual(), {-0.5, 3.0});
        success *= matches("load", load.getResidual(), {-2.0, -13.0, -2.5, -1.0});

        // Local voltage, current and memory blocks are in phase order.
        const auto* v        = bus.getVariableIndices().getData();
        const auto* y        = load.getVariableIndices().getData();
        const auto  jacobian = evaluateJacobian(system);

        success *= isEqual(jacobian[v[0]], {{y[0], 1.0}});
        success *= isEqual(jacobian[v[1]], {{y[1], 1.0}});
        success *= isEqual(jacobian[y[0]],
                           {{v[0], -1.0}, {y[0], -2.0}, {y[1], 0.0}, {y[2], -8.0}, {y[3], 0.0}});
        success *= isEqual(jacobian[y[1]],
                           {{v[1], -1.0}, {y[0], -0.125}, {y[1], -2.0}, {y[2], 0.0}, {y[3], -8.0}});
        success *= isEqual(jacobian[y[2]], {{y[0], 1.0}, {y[2], -4.5}});
        success *= isEqual(jacobian[y[3]], {{y[1], 1.0}, {y[3], -4.5}});

        const auto unweighted = evaluateJacobian(system, 0.0);

        success *= isEqual(unweighted[y[1]],
                           {{v[1], -1.0}, {y[0], 0.0}, {y[1], -2.0}, {y[2], 0.0}, {y[3], -8.0}});
        success *= isEqual(unweighted[y[3]], {{y[1], 1.0}, {y[3], -4.0}});

        return success.report(__func__);
      }

      /// The memory states and the current of the first phase are differential, and tolerances follow the system base.
      TestOutcome solverSettings()
      {
        TestStatus success = true;

        SystemT system(makeSystemData(2, {makeLoadData("LD1", IMPEDANCE, 2)}));
        success *= system.allocate() == 0;

        auto& bus        = *system.getBus(1);
        auto& load       = *system.getComponent("LoadZ_LD1");
        success         *= system.tagDifferentiable() == 0;
        const auto& tag  = system.tag();
        success         *= !tag[bus.getVariableIndex(0)] && !tag[bus.getVariableIndex(1)];
        success         *= tag[load.getVariableIndex(0)] && !tag[load.getVariableIndex(1)];
        success         *= tag[load.getVariableIndex(2)] && tag[load.getVariableIndex(3)];

        // 1 kV, 1 MVA over 1 kV, and that current over the pole magnitude
        success *= system.setAbsoluteTolerance(0.001) == 0;
        success *= matches("voltage tolerance", bus.absoluteTolerance(), {1.0, 1.0});
        success *= matches("load tolerance", load.absoluteTolerance(), {1.0, 1.0, 0.25, 0.25});

        system.setSystemBase(50.0, 2.0e6);
        success *= system.setAbsoluteTolerance(0.001) == 0;
        success *= matches("voltage tolerance", bus.absoluteTolerance(), {1.0, 1.0});
        success *= matches("load tolerance", load.absoluteTolerance(), {2.0, 2.0, 0.5, 0.5});

        return success.report(__func__);
      }

    private:
      /// 2 + 8/(s + 4) in each phase, with a mutual inductance from the first phase to the second
      inline static const VectorFitData IMPEDANCE{
          .D        = {{2.0, 0.0}, {0.0, 2.0}},
          .E        = {{0.0, 0.0}, {0.25, 0.0}},
          .poles    = {{-4.0, 0.0}},
          .residues = {{{{8.0, 0.0}}, {{0.0, 0.0}}}, {{{0.0, 0.0}}, {{8.0, 0.0}}}}};
    };
  } // namespace Testing
} // namespace GridKit
