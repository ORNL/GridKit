/**
 * @file PllTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT phase-locked loop.
 */

#pragma once

#include <numbers>

#include <GridKit/Model/EMT/Operators/Reference/Pll/Pll.hpp>

#include "TestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class PllTests
    {
      using PllT     = EMT::Pll<double, size_t>;
      using PllDataT = PllT::ModelDataT;

    public:
      /// Require positive gains, three terminal phases and real scalar outputs.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto v   = constant({0.0, 0.0, 0.0});
        const auto pll = makePllData(0.0, OMEGA_BASE);

        success *= !rejects(makePllSystem(v, pll));
        success *= rejects(makePllSystem(constant({0.0, 0.0}), pll));

        auto invalid = pll;
        invalid.buses.clear();
        success *= rejects(makePllSystem(v, invalid));

        invalid                                     = pll;
        invalid.parameters[EMT::PllParameters::Kp]  = 0.0;
        success                                    *= rejects(makePllSystem(v, invalid));

        invalid                                     = pll;
        invalid.parameters[EMT::PllParameters::Ki]  = 0.0;
        success                                    *= rejects(makePllSystem(v, invalid));

        invalid = pll;
        invalid.initial_values[EMT::PllInitialValues::omega] =
            {.omega = OMEGA_BASE, .values = {{OMEGA_BASE, 0.0}}};
        success *= rejects(makePllSystem(v, invalid));

        invalid.initial_values.clear();
        success *= !initializes(makePllSystem(v, invalid));

        return success.report(__func__);
      }

      /// Track phase a at a frequency different from the system base.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        // Phase a peaks at 2 V at the initial time.
        constexpr double OMEGA = OMEGA_BASE - 1.0;
        const auto       v     = balanced(OMEGA, 2.0, 0.0);

        SystemT system(makePllSystem(v, makePllData(0.0, OMEGA)));
        success *= system.allocate() == 0;
        system.yp().setToConst(1.0);
        success *= system.initialize() == 0;

        const auto* component = system.getComponent("Pll_PLL1");

        success *= matches("y", component->y(), {0.0, -1.0, OMEGA});
        success *= matches("yp", component->yp(), {OMEGA, 0.0, 0.0});

        success *= !initializes(makePllSystem(v, makePllData(0.25, OMEGA)));

        return success.report(__func__);
      }

      /// Check the equations and their partials with reordered voltage inputs.
      TestOutcome equations()
      {
        TestStatus success = true;

        auto pll                             = makePllData(0.0, OMEGA_BASE);
        pll.buses[EMT::PllBuses::bus].phases = {3, 1, 4};
        monitorAll(pll);

        using OutputT  = EMT::PllSignalOutputs;
        success       *= outputsMatch<PllT>(pll, {{OutputT::theta, {0}}, {OutputT::omega, {2}}});

        SystemT system(makePllSystem(constant({0.0, 0.0, 0.0, 0.0}), pll));
        success    *= system.allocate() == 0;
        auto& bus   = *system.getBus(1);
        auto& loop  = *system.getComponent("Pll_PLL1");

        // Local abc voltages give d = 2 and q = -2 at pi/2.
        constexpr double ANGLE = 0.5 * std::numbers::pi;
        assign(bus.y(), {SQRT3, 42.0, 3.0, -SQRT3});
        assign(loop.y(), {ANGLE, 0.5, OMEGA_BASE + 3.0});
        assign(loop.yp(), {2.0, 0.5, 0.0});

        success *= system.evaluateResidual() == 0;
        success *= matches("balance", bus.getResidual(), {0.0, 0.0, 0.0, 0.0});
        success *= matches("Pll", loop.getResidual(), {OMEGA_BASE + 1.0, -1.25, -4.0});
        success *= monitorsMatch(system,
                                 0.0,
                                 "t,Pll_PLL1_theta,Pll_PLL1_x,Pll_PLL1_omega",
                                 {0.0, ANGLE, 0.5, OMEGA_BASE + 3.0});

        const auto jacobian = evaluateJacobian(system);
        const auto va       = bus.getVariableIndex(2);
        const auto vb       = bus.getVariableIndex(0);
        const auto vc       = bus.getVariableIndex(3);
        const auto theta    = loop.getVariableIndex(0);
        const auto x        = loop.getVariableIndex(1);
        const auto omega    = loop.getVariableIndex(2);

        success *= isEqual(jacobian[theta], {{theta, -0.5}, {omega, 1.0}});
        success *= isEqual(jacobian[x],
                           {{va, -0.25}, {vb, 0.125}, {vc, 0.125}, {theta, -0.75}, {x, -0.5}});
        success *= isEqual(jacobian[omega],
                           {{va, -0.5}, {vb, 0.25}, {vc, 0.25}, {theta, -1.5}, {x, 1.0}, {omega, -1.0}});
        success *= jacobianMatchesResidual(system);

        return success.report(__func__);
      }

      /// Only the angle and the integrator state are differential.
      TestOutcome solverSettings()
      {
        TestStatus success = true;

        SystemT system(makePllSystem(constant({0.0, 0.0, 0.0}), makePllData(0.0, OMEGA_BASE)));
        success    *= system.allocate() == 0;
        auto& loop  = *system.getComponent("Pll_PLL1");

        success         *= system.tagDifferentiable() == 0;
        const auto& tag  = system.tag();
        success         *= tag[loop.getVariableIndex(0)] && tag[loop.getVariableIndex(1)];
        success         *= !tag[loop.getVariableIndex(2)];

        constexpr double RATE_TOL = 0.001 * OMEGA_BASE;

        success *= system.setAbsoluteTolerance(0.001) == 0;
        success *= matches("tolerance", loop.absoluteTolerance(), {0.001, RATE_TOL, RATE_TOL});

        return success.report(__func__);
      }

    private:
      static constexpr double SQRT3      = std::numbers::sqrt3;
      static constexpr double OMEGA_BASE = 120.0 * std::numbers::pi;

      static SystemDataT makePllSystem(const InitialValue& v, const PllDataT& pll)
      {
        auto data = makeSystemData(v);
        data.device.push_back(EMT::deviceData(PllT::MANIFEST, pll));
        return data;
      }

      /// Loop on bus 1 at the angle `theta` and the frequency `omega`
      static PllDataT makePllData(double theta, double omega)
      {
        PllDataT data;
        data.device_class          = "Pll";
        data.disambiguation_string = "PLL1";
        data.parameters            = {{EMT::PllParameters::Kp, 0.75},
                                      {EMT::PllParameters::Ki, 0.375}};
        data.buses                 = {{EMT::PllBuses::bus, {1, {}}}};
        data.initial_values        = {{EMT::PllInitialValues::theta, constant({theta})},
                                      {EMT::PllInitialValues::omega, constant({omega})}};
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
