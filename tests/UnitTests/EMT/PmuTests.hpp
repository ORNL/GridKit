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
      using PmuT     = EMT::Pmu<double, size_t>;
      using PmuDataT = PmuT::ModelDataT;

    public:
      /// Require positive gains, three terminal phases and real scalar outputs.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto pmu   = makePmuData();
        const auto data  = makePmuSystem(3, pmu);
        success         *= !rejects(data);
        success         *= rejects(makePmuSystem(2, pmu));
        auto invalid     = pmu;
        invalid.buses.clear();
        success *= rejects(makePmuSystem(3, invalid));

        for (const auto key : {EMT::PmuParameters::Kp, EMT::PmuParameters::Ki})
        {
          invalid                  = pmu;
          invalid.parameters[key]  = 0.0;
          success                 *= rejects(makePmuSystem(3, invalid));
        }

        const auto v      = constant({0.0, 0.0, 0.0});
        auto       state  = makeState(v, {{"PMU1", measurements(0.0, 0.0, 0.0, 0.0)}});
        success          *= initializes(data, state);
        SystemT system(data);
        auto&   values  = state.devices.at("PMU1");
        values["i"]     = v;
        success        *= throws<std::invalid_argument>([&]
                                                 { system.applyState(state); });
        values.erase("i");
        values["omega"]  = {.omega = OMEGA_BASE, .values = {{OMEGA_BASE, 0.0}}};
        success         *= throws<std::invalid_argument>([&]
                                                 { system.applyState(state); });
        values.erase("omega");
        success *= throws<std::invalid_argument>([&]
                                                 { system.applyState(state); });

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

        // Put the reader before its source in the case.
        auto data                                                 = makePmuSystem(3, pmu);
        auto source                                               = makeSourceData();
        source.signal_outputs[EMT::VoltageSourceSignalOutputs::i] = 8;
        data.device.push_back(EMT::deviceData(EMT::VOLTAGESOURCE_MANIFEST, source));

        constexpr double L = 2.0 / OMEGA_BASE;
        VectorFitData    impedance;
        impedance.D     = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
        impedance.E     = {{L, 0.0, 0.0}, {0.0, L, 0.0}, {0.0, 0.0, L}};
        const auto load = makeLoadData("LD1", impedance, 3);
        data.device.push_back(EMT::deviceData(EMT::LOADZ_MANIFEST, load));

        const auto v     = balanced(OMEGA_BASE, 1000.0, 2000.0);
        const auto state = makeState(v, {{"PMU1", measurements(std::sqrt(7.5), angle, 1.5, 3.0)}, {"VS1", {{"i", i}}}, {"LD1", {{"i", balanced(OMEGA_BASE, -1000.0, 0.0)}}}});
        SystemT    system(data);
        system.applyState(state);
        success *= system.allocate() == 0;
        success *= throws<std::invalid_argument>([&]
                                                 { system.set("Pmu_PMU1", "i", {0.0, 0.0, 0.0}); });
        system.yp().setToConst(1.0);
        success    *= system.initialize() == 0;
        auto& unit  = *system.getComponent("Pmu_PMU1");
        success    *= !unit.openInput("i");
        success    *= matches("y", unit.y(), {7.5, 1.5, 3.0, angle, 0.0, std::sqrt(7.5), OMEGA_BASE});
        success    *= matches("yp", unit.yp(), {0.0, 0.0, 0.0, OMEGA_BASE, 0.0, 0.0, 0.0});

        for (const auto* name : {"vrms", "theta", "p", "q"})
        {
          auto invalid                         = state;
          invalid.devices.at("PMU1").at(name)  = constant({-0.5});
          success                             *= !initializes(data, invalid);
        }
        // Current is read directly from the source. Check its contribution to both filters.
        const auto jacobian  = evaluateJacobian(system);
        const auto ia        = system.getComponent("VoltageSource_VS1")->getVariableIndex(3);
        success             *= isEqual(jacobian[unit.getVariableIndex(1)].at(ia), 0.12);
        success             *= isEqual(jacobian[unit.getVariableIndex(2)].at(ia), 0.24);
        success             *= isEqual(jacobian[unit.getVariableIndex(5)].at(unit.getVariableIndex(0)), 0.5 / std::sqrt(7.5));

        return success.report(__func__);
      }

      /// Open inputs retain all three currents and add no Jacobian columns.
      TestOutcome openCurrent()
      {
        TestStatus success = true;

        const auto v = constant({2000.0, -1000.0, -1000.0});
        SystemT    system(makePmuSystem(3, makePmuData()));
        system.applyState(makeState(v, {{"PMU1", measurements(std::sqrt(6.0), 0.0, 3.0, 0.0)}}));
        success *= system.allocate() == 0;
        success *= throws<std::invalid_argument>([&]
                                                 { system.set("Pmu_PMU1", "i", {1.0, 2.0}); });
        success *= system.set("Pmu_PMU1", "i", {1000.0, -500.0, -500.0});
        success *= system.initialize() == 0;
        success *= jacobianMatchesResidual(system);

        // A common-mode current leaves the measured powers unchanged.
        const std::vector<double> command{1100.0, -400.0, -400.0};
        success *= system.set("Pmu_PMU1", "i", command);
        success *= system.initialize() == 0;
        success *= !system.set("Pmu_PMU1", "i", command);
        success *= matches("balance", system.getBus(1)->getResidual(), {0.0, 0.0, 0.0});

        return success.report(__func__);
      }

      /// Check the equations at a nonzero common-mode voltage and at zero voltage.
      TestOutcome equations()
      {
        TestStatus success = true;

        VectorFitData resistance;
        resistance.D = {{2.0, 0.0, 0.0}, {0.0, 2.0, 0.0}, {0.0, 0.0, 2.0}};
        auto load    = makeLoadData("LD1", resistance, 3);
        auto pmu     = makePmuData();

        using OutputT  = EMT::PmuSignalOutputs;
        success       *= outputsMatch<PmuT>(pmu,
                                            {{OutputT::vrms, 5},
                                             {OutputT::theta, 3},
                                             {OutputT::omega, 6},
                                             {OutputT::p, 1},
                                             {OutputT::q, 2}});

        load.signal_outputs[EMT::LoadZSignalOutputs::i] = 8;
        pmu.signal_inputs[EMT::PmuSignalInputs::i]      = 8;
        auto data                                       = makeSystemData(3, {load});
        data.device.push_back(EMT::deviceData(PmuT::MANIFEST, pmu));
        Model::MonitorSpec selection;
        selection.monitors["Pmu"]["*"] = {"vms", "p", "q", "theta", "x", "vrms", "omega"};
        std::ostringstream output;
        SystemT            system(data);
        success         *= system.addMonitorSink(selection, output) == 0;
        const auto zero  = constant({0.0, 0.0, 0.0});
        system.applyState(makeState(zero, {{"PMU1", measurements(0.0, 0.25, 0.0, 0.0)}, {"LD1", {{"i", zero}}}}));
        success *= system.allocate() == 0;
        success *= system.initialize() == 0;

        // Removing the mean gives 2, -1 and -1 kV, with vq = -2 kV.
        constexpr double ANGLE = 0.5 * std::numbers::pi;
        auto&            unit  = *system.getComponent("Pmu_PMU1");
        assign(system.getBus(1)->y(), {3000.0, 0.0, 0.0});
        assign(system.getComponent("LoadZ_LD1")->y(), {1000.0, 0.0, 500.0});
        assign(unit.y(), {4.0, 1.0, 0.0, ANGLE, 0.5, 0.5, 0.25});
        assign(unit.yp(), {1.0, 2.0, 0.0, 2.0, 0.5, 0.0, 0.0});

        success *= system.evaluateResidual() == 0;

        const double reactive  = 60.0 * std::numbers::sqrt3;
        const double frequency = OMEGA_BASE - 1500.0 + 0.25;

        success *= matches("Pmu",
                           unit.getResidual(),
                           {239.0, 58.0, reactive, -1.75, -750.5, 1.5, frequency});
        system.printMonitoredVariables();
        system.stopMonitor();
        success *= monitorsMatch(output,
                                 "t,Pmu_PMU1_vms,Pmu_PMU1_p,Pmu_PMU1_q,Pmu_PMU1_theta,"
                                 "Pmu_PMU1_x,Pmu_PMU1_vrms,Pmu_PMU1_omega",
                                 {0.0, 4.0, 1.0, 0.0, ANGLE, 0.5, 0.5, 0.25});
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

        SystemT system(makePmuSystem(3, makePmuData()));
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
                                             {1.0e-6, 0.001, 0.001, 0.001, RATE_TOL, 0.001, RATE_TOL});

        return success.report(__func__);
      }

    private:
      static constexpr double OMEGA_BASE = 120.0 * std::numbers::pi;

      static SystemDataT makePmuSystem(size_t num_phases, const PmuDataT& pmu)
      {
        auto data = makeSystemData(num_phases);
        data.device.push_back(EMT::deviceData(PmuT::MANIFEST, pmu));
        return data;
      }

      /// A 2 kV RMS source behind a 1 ohm resistance per phase.
      static EMT::VoltageSourceData<double, size_t> makeSourceData()
      {
        using ParameterT       = EMT::VoltageSourceParameters;
        constexpr double SHIFT = 2.0 * std::numbers::pi / 3.0;
        constexpr double PHI   = std::numbers::pi / 4.0;
        VectorFitData    admittance;
        admittance.D = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};

        EMT::VoltageSourceData<double, size_t> source;
        source.device_class          = "VoltageSource";
        source.disambiguation_string = "VS1";
        source.parameters            = {{ParameterT::num_phases, size_t{3}},
                                        {ParameterT::E, std::vector{2000.0, 2000.0, 2000.0}},
                                        {ParameterT::phi, std::vector{PHI, PHI - SHIFT, PHI + SHIFT}},
                                        {ParameterT::omega, OMEGA_BASE},
                                        {ParameterT::Y, admittance}};
        source.buses                 = {{EMT::VoltageSourceBuses::bus, {1, {}}}};
        return source;
      }

      static DeviceStateT measurements(double vrms, double theta, double p, double q)
      {
        return {{"vrms", constant({vrms})}, {"theta", constant({theta})}, {"omega", constant({OMEGA_BASE})}, {"p", constant({p})}, {"q", constant({q})}};
      }

      static PmuDataT makePmuData()
      {
        PmuDataT data;
        data.device_class          = "Pmu";
        data.disambiguation_string = "PMU1";
        data.parameters            = {{EMT::PmuParameters::Kp, 0.75},
                                      {EMT::PmuParameters::Ki, 0.375}};
        data.buses                 = {{EMT::PmuBuses::bus, {1, {}}}};
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
