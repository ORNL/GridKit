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

        const auto v    = constant({1.0, 2.0});
        const auto load = makeLoadData("LD1", IMPEDANCE, constant({0.0, 0.0}));

        success *= !rejects(makeSystemData(v, {load}));
        success *= rejects(makeSystemData(constant({1.0}), {load}));

        auto invalid = load;
        invalid.buses.clear();
        success *= rejects(makeSystemData(v, {invalid}));

        invalid = load;
        invalid.parameters.erase(EMT::LoadZParameters::num_phases);
        success *= rejects(makeSystemData(v, {invalid}));

        invalid = load;
        invalid.parameters.erase(EMT::LoadZParameters::Z);
        success *= rejects(makeSystemData(v, {invalid}));

        // The impedance is N by N, and its own data are checked.
        invalid.parameters[EMT::LoadZParameters::Z]  = makeImpedance(2.0);
        success                                     *= rejects(makeSystemData(v, {invalid}));
        auto misshaped                               = IMPEDANCE;
        misshaped.E                                  = {{0.25}};
        invalid.parameters[EMT::LoadZParameters::Z]  = misshaped;
        success                                     *= rejects(makeSystemData(v, {invalid}));

        return success.report(__func__);
      }

      /// The current sets the memory states, and must agree with the bus voltage.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        // At 4 rad/s the impedance in terminal order is [3 - j, 0; j, 3 - j].
        auto load                               = makeLoadData("LD1", IMPEDANCE, {.omega = 4.0, .values = {{1.0, 0.0}, {0.0, 1.0}}});
        load.buses[EMT::LoadZBuses::bus].phases = {3, 1};
        const InitialValue v{.omega = 4.0, .values = {{-1.0, -4.0}, {0.0, 0.0}, {-3.0, 1.0}}};
        SystemT            system(makeSystemData(v, {load}));
        success         *= system.allocate() == 0;
        auto* component  = system.getComponent("LoadZ_LD1");
        success         *= system.getBus(1)->initialize() == 0;
        success         *= component->initialize() == 0;
        success         *= matches("y", component->y(), {1.0, 0.0, 0.125, 0.125});
        success         *= matches("yp", component->yp(), {0.0, -4.0, 0.5, -0.5});
        success         *= system.evaluateResidual() == 0;
        success         *= matches("f", component->getResidual(), {0.0, 0.0, 0.0, 0.0});

        // Bus phase 1 feeds the second load phase. Only its imaginary part changes.
        auto wrong          = v;
        wrong.values[0][1] += 1.0;
        SystemT inconsistent(makeSystemData(wrong, {load}));
        success *= inconsistent.allocate() == 0;
        success *= inconsistent.getComponent("LoadZ_LD1")->initialize() < 0;

        // The instantaneous voltages and currents all vanish, but the phasors disagree.
        const InitialValue imaginary{.omega = 4.0, .values = {{0.0, 1.0}}};
        const auto         resistor  = makeLoadData("LD1", makeImpedance(2.0), constant({0.0}));
        success                     *= !initializes(makeSystemData(imaginary, {resistor}));

        // A capacitor of 0.25 F at 1 V has no current and a charge of -0.25 C.
        auto capacitor                                        = makeLoadData("C1", makePoleImpedance(4.0, 0.0), constant({0.0}));
        success                                              *= !initializes(makeSystemData(constant({1.0}), {capacitor}));
        capacitor.initial_values[EMT::LoadZInitialValues::q]  = constant({-0.25});
        success                                              *= initializes(makeSystemData(constant({1.0}), {capacitor}));
        success                                              *= !initializes(makeSystemData(constant({2.0}), {capacitor}));

        return success.report(__func__);
      }

      /// Every documented equation and its derivatives, evaluated by hand at one state.
      TestOutcome equations()
      {
        TestStatus success = true;

        SystemT system(makeSystemData(constant({0.0, 0.0}), {makeLoadData("LD1", IMPEDANCE, constant({0.0, 0.0}))}));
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

        SystemT system(makeSystemData(constant({0.0, 0.0}), {makeLoadData("LD1", IMPEDANCE, constant({0.0, 0.0}))}));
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
