/**
 * @file PmuTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT phasor measurement unit.
 */

#pragma once

#include <cmath>
#include <numbers>
#include <vector>

#include <GridKit/Model/EMT/Component/Source/VoltageSource/VoltageSourceData.hpp>
#include <GridKit/Model/EMT/Operators/Reference/Pmu/Pmu.hpp>

#include "TestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class PmuTests
    {
      using PmuT          = EMT::Pmu<double, size_t>;
      using PmuDataT      = PmuT::ModelDataT;
      using InitialValueT = PmuDataT::InitialValues;

    public:
      /// Require positive gains, three terminal phases and real scalar outputs.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto v   = constant({0.0, 0.0, 0.0});
        const auto pmu = makePmuData();

        success *= !rejects(makePmuSystem(v, pmu));
        success *= rejects(makePmuSystem(constant({0.0, 0.0}), pmu));

        auto invalid = pmu;
        invalid.buses.clear();
        success *= rejects(makePmuSystem(v, invalid));

        invalid                                     = pmu;
        invalid.parameters[EMT::PmuParameters::Kp]  = 0.0;
        success                                    *= rejects(makePmuSystem(v, invalid));

        invalid                                     = pmu;
        invalid.parameters[EMT::PmuParameters::Ki]  = 0.0;
        success                                    *= rejects(makePmuSystem(v, invalid));

        invalid = pmu;
        invalid.initial_values[InitialValueT::omega] =
            {.omega = OMEGA_BASE, .values = {{OMEGA_BASE, 0.0}}};
        success *= rejects(makePmuSystem(v, invalid));

        invalid                                   = pmu;
        invalid.initial_values[InitialValueT::i]  = constant({0.0, 0.0});
        success                                  *= rejects(makePmuSystem(v, invalid));

        invalid.initial_values.clear();
        success *= !initializes(makePmuSystem(v, invalid));

        return success.report(__func__);
      }

      /// The source supplies 1 kA peak to a load of 1 + 2j ohms per phase.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        const double angle                         = std::atan2(2.0, 1.0);
        const auto   i                             = balanced(OMEGA_BASE, 1000.0, 0.0);
        auto         pmu                           = makePmuData();
        pmu.signal_inputs[EMT::PmuSignalInputs::i] = 8;
        pmu.initial_values[InitialValueT::i]       = i;
        pmu.initial_values[InitialValueT::vrms]    = constant({std::sqrt(7.5)});
        pmu.initial_values[InitialValueT::theta]   = constant({angle});
        pmu.initial_values[InitialValueT::p]       = constant({1.5});
        pmu.initial_values[InitialValueT::q]       = constant({3.0});

        // Put the reader before its source in the case.
        auto data   = makePmuSystem(balanced(OMEGA_BASE, 1000.0, 2000.0), pmu);
        auto source = makeSourceData(i);

        source.signal_outputs[EMT::VoltageSourceSignalOutputs::i] = 8;
        data.device.push_back(EMT::deviceData(EMT::VOLTAGESOURCE_MANIFEST, source));

        constexpr double L = 2.0 / OMEGA_BASE;
        VectorFitData    impedance;
        impedance.D     = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
        impedance.E     = {{L, 0.0, 0.0}, {0.0, L, 0.0}, {0.0, 0.0, L}};
        const auto load = makeLoadData("LD1", impedance, balanced(OMEGA_BASE, -1000.0, 0.0));
        data.device.push_back(EMT::deviceData(EMT::LOADZ_MANIFEST, load));

        SystemT system(data);
        success *= system.allocate() == 0;
        system.yp().setToConst(1.0);
        success    *= system.initialize() == 0;
        auto& unit  = *system.getComponent("Pmu_PMU1");
        success    *= !unit.openInput("i");
        success    *= matches("y", unit.y(), {7.5, 1.5, 3.0, angle, 0.0, std::sqrt(7.5), OMEGA_BASE, 1.0}, 1e-12);
        success    *= matches("yp", unit.yp(), {0.0, 0.0, 0.0, OMEGA_BASE, 0.0, 0.0, 0.0, 0.0}, 1e-12);

        for (const auto* name : {"vrms", "theta", "freq", "p", "q"})
        {
          auto invalid                                    = data;
          invalid.device.front().initial_values.at(name)  = constant({-0.5});
          success                                        *= !initializes(invalid);
        }

        // The instantaneous currents still agree, but their derivatives differ.
        data.device.front().initial_values.at("i").values[0][1]  = 1.0;
        success                                                 *= rejects(data);

        return success.report(__func__);
      }

      /// Open inputs retain all three currents and add no Jacobian columns.
      TestOutcome openCurrent()
      {
        TestStatus success = true;

        const auto v                            = constant({2000.0, -1000.0, -1000.0});
        auto       pmu                          = makePmuData();
        pmu.initial_values[InitialValueT::i]    = constant({1000.0, -500.0, -500.0});
        pmu.initial_values[InitialValueT::vrms] = constant({std::sqrt(6.0)});
        pmu.initial_values[InitialValueT::p]    = constant({3.0});

        SystemT system(makePmuSystem(v, pmu));
        success            *= system.allocate() == 0;
        success            *= system.initialize() == 0;
        auto&      unit     = *system.getComponent("Pmu_PMU1");
        const auto current  = unit.openInput("i");
        success            *= current && current->size == 3;
        success            *= jacobianMatchesResidual(system);
        success            *= system.initialize() == 0;
        success            *= matches("balance", system.getBus(1)->getResidual(), {0.0, 0.0, 0.0});

        // A negative-sequence voltage leaves a twice-frequency ripple about the mean.
        auto voltage = balanced(OMEGA_BASE, 2000.0, 0.0);
        for (auto& phase : voltage.values)
        {
          phase[0] *= 1.1;
          phase[1] *= 0.9;
        }
        auto meter                                = makePmuData();
        meter.initial_values[InitialValueT::vrms] = constant({std::sqrt(6.06)});
        SystemT ripple(makePmuSystem(voltage, meter));
        success *= ripple.allocate() == 0;
        success *= ripple.initialize() == 0;
        success *= matches("ripple", ripple.getComponent("Pmu_PMU1")->yp(), {144.0, 0.0, 0.0, OMEGA_BASE, 0.0, 0.0, 0.0, 0.0}, 1e-12);

        auto off_nominal                                  = makePmuData();
        off_nominal.initial_values[InitialValueT::omega]  = constant({1.25 * OMEGA_BASE});
        off_nominal.initial_values[InitialValueT::freq]   = constant({1.25});
        success                                          *= initializes(makePmuSystem(constant({0.0, 0.0, 0.0}), off_nominal));

        // The same real parts cannot supply a sinusoid without a source.
        pmu.initial_values[InitialValueT::i]  = balanced(OMEGA_BASE, 1000.0, 0.0);
        success                              *= !initializes(makePmuSystem(v, pmu));

        return success.report(__func__);
      }

      /// Check the equations at a nonzero common-mode voltage and at zero voltage.
      TestOutcome equations()
      {
        TestStatus success = true;

        VectorFitData resistance;
        resistance.D = {{2.0, 0.0, 0.0}, {0.0, 2.0, 0.0}, {0.0, 0.0, 2.0}};
        auto load    = makeLoadData("LD1", resistance, constant({0.0, 0.0, 0.0}));
        auto pmu     = makePmuData();
        monitorAll(pmu);

        using OutputT  = EMT::PmuSignalOutputs;
        success       *= outputsMatch<PmuT>(pmu,
                                            {{OutputT::vrms, {5}},
                                             {OutputT::theta, {3}},
                                             {OutputT::omega, {6}},
                                             {OutputT::freq, {7}},
                                             {OutputT::p, {1}},
                                             {OutputT::q, {2}}});

        load.signal_outputs[EMT::LoadZSignalOutputs::i] = 8;
        pmu.signal_inputs[EMT::PmuSignalInputs::i]      = 8;
        pmu.initial_values[InitialValueT::theta]        = constant({0.25});

        auto data = makeSystemData(constant({0.0, 0.0, 0.0}), {load});
        data.device.push_back(EMT::deviceData(PmuT::MANIFEST, pmu));
        SystemT system(data);
        success *= system.allocate() == 0;
        success *= system.initialize() == 0;

        // Removing the mean gives 2, -1 and -1 kV, with vq = -2 kV.
        constexpr double ANGLE = 0.5 * std::numbers::pi;
        auto&            unit  = *system.getComponent("Pmu_PMU1");
        assign(system.getBus(1)->y(), {3000.0, 0.0, 0.0});
        assign(system.getComponent("LoadZ_LD1")->y(), {1000.0, 0.0, 500.0});
        assign(unit.y(), {4.0, 1.0, 0.0, ANGLE, 0.5, 0.5, 0.25, 1.75});
        assign(unit.yp(), {1.0, 2.0, 0.0, 2.0, 0.5, 0.0, 0.0, 0.0});

        success *= system.evaluateResidual() == 0;

        const double reactive  = 60.0 * std::numbers::sqrt3;
        const double frequency = OMEGA_BASE - 1500.0 + 0.25;

        success *= matches("Pmu",
                           unit.getResidual(),
                           {239.0, 58.0, reactive, -1.75, -750.5, 1.5, frequency, 0.25 / OMEGA_BASE - 1.75});
        success *= monitorsMatch(system,
                                 0.0,
                                 "t,Pmu_PMU1_vms,Pmu_PMU1_p,Pmu_PMU1_q,Pmu_PMU1_theta,"
                                 "Pmu_PMU1_x,Pmu_PMU1_vrms,Pmu_PMU1_omega,Pmu_PMU1_freq",
                                 {0.0, 4.0, 1.0, 0.0, ANGLE, 0.5, 0.5, 0.25, 1.75});
        success *= jacobianMatchesResidual(system);

        // The square root keeps its column when its derivative goes to zero.
        const auto vms  = unit.getVariableIndex(0);
        const auto vrms = unit.getVariableIndex(5);
        system.y().setToZero();
        const auto jacobian  = evaluateJacobian(system);
        success             *= isEqual(jacobian[vrms], {{vms, 0.0}, {vrms, -1.0}});

        return success.report(__func__);
      }

      /// The three filtered quantities, angle and integrator are differential.
      TestOutcome solverSettings()
      {
        TestStatus success = true;

        SystemT system(makePmuSystem(constant({0.0, 0.0, 0.0}), makePmuData()));
        success    *= system.allocate() == 0;
        auto& unit  = *system.getComponent("Pmu_PMU1");
        success    *= system.tagDifferentiable() == 0;
        for (size_t j = 0; j < unit.size(); ++j)
        {
          success *= system.tag()[unit.getVariableIndex(j)] == (j < 5);
        }

        success                   *= system.setAbsoluteTolerance(0.001) == 0;
        constexpr double RATE_TOL  = 0.001 * OMEGA_BASE;
        success                   *= matches("tolerance",
                           unit.absoluteTolerance(),
                                             {1.0e-6, 0.001, 0.001, 0.001, RATE_TOL, 0.001, RATE_TOL, 0.001});

        return success.report(__func__);
      }

    private:
      static constexpr double OMEGA_BASE = 120.0 * std::numbers::pi;

      static SystemDataT makePmuSystem(const InitialValue& v, const PmuDataT& pmu)
      {
        auto data = makeSystemData(v);
        data.device.push_back(EMT::deviceData(PmuT::MANIFEST, pmu));
        return data;
      }

      /// A 2 kV RMS source behind a 1 ohm resistance per phase.
      static EMT::VoltageSourceData<double, size_t> makeSourceData(const InitialValue& i)
      {
        using ParameterT       = EMT::VoltageSourceParameters;
        constexpr double SHIFT = 2.0 * std::numbers::pi / 3.0;
        constexpr double PHI   = std::numbers::pi / 4.0;
        VectorFitData    admittance;
        admittance.D = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};

        EMT::VoltageSourceData<double, size_t> source;
        source.device_class          = "VoltageSource";
        source.disambiguation_string = "VS1";
        source.parameters            = {{ParameterT::num_phases, i.values.size()},
                                        {ParameterT::E, std::vector{2000.0, 2000.0, 2000.0}},
                                        {ParameterT::phi, std::vector{PHI, PHI - SHIFT, PHI + SHIFT}},
                                        {ParameterT::omega, OMEGA_BASE},
                                        {ParameterT::Y, admittance}};
        source.buses                 = {{EMT::VoltageSourceBuses::bus, {1, {}}}};
        source.initial_values        = {{EMT::VoltageSourceInitialValues::i, i}};
        return source;
      }

      /// Unit on bus 1 without a voltage or a current
      static PmuDataT makePmuData()
      {
        PmuDataT data;
        data.device_class          = "Pmu";
        data.disambiguation_string = "PMU1";
        data.parameters            = {{EMT::PmuParameters::Kp, 0.75},
                                      {EMT::PmuParameters::Ki, 0.375}};
        data.buses                 = {{EMT::PmuBuses::bus, {1, {}}}};
        data.initial_values        = {{InitialValueT::i, constant({0.0, 0.0, 0.0})},
                                      {InitialValueT::vrms, constant({0.0})},
                                      {InitialValueT::theta, constant({0.0})},
                                      {InitialValueT::omega, constant({OMEGA_BASE})},
                                      {InitialValueT::freq, constant({1.0})},
                                      {InitialValueT::p, constant({0.0})},
                                      {InitialValueT::q, constant({0.0})}};
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
