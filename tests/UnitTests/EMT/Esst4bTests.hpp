/**
 * @file Esst4bTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT ESST4B exciter.
 */

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <tuple>
#include <utility>
#include <vector>

#include <GridKit/Model/EMT/Component/Controller/Esst4b/Esst4b.hpp>

#include "ControllerTestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class Esst4bTests
    {
      using ModelT        = EMT::Esst4b<double, size_t>;
      using Esst4bDataT   = ModelT::ModelDataT;
      using Parameters    = Esst4bDataT::Parameters;
      using Outputs       = Esst4bDataT::SignalOutputs;
      using InitialValues = Esst4bDataT::InitialValues;

    public:
      /// Each documented condition on the parameters and the signals is enforced.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto exciter  = makeEsst4bData();
        success            *= !rejects(makeControllerSystem<ModelT>(exciter));

        for (const auto& [parameter, value] : std::vector<std::pair<Parameters, double>>{{Parameters::mva, 0.0},
                                                                                         {Parameters::Kpr, -0.5},
                                                                                         {Parameters::Kir, -0.5},
                                                                                         {Parameters::Vrmin, 4.5},
                                                                                         {Parameters::Kpm, -0.5},
                                                                                         {Parameters::Kim, -0.5},
                                                                                         {Parameters::Vmmin, 5.0},
                                                                                         {Parameters::Kg, -0.5},
                                                                                         {Parameters::Vbmax, 0.0},
                                                                                         {Parameters::Kc, -0.5},
                                                                                         {Parameters::Vgmax, -0.5}})
        {
          auto invalid                   = exciter;
          invalid.parameters[parameter]  = value;
          success                       *= rejects(makeControllerSystem<ModelT>(invalid));
        }

        // Zero is raised to the floor of the time constants.
        for (const auto parameter : {Parameters::Tr, Parameters::Ta})
        {
          auto changed                   = exciter;
          changed.parameters[parameter]  = 0.0;
          success                       *= initializes(makeControllerSystem<ModelT>(changed));
          changed.parameters[parameter]  = -0.5;
          success                       *= rejects(makeControllerSystem<ModelT>(changed));
        }

        // The field regulator needs a gain.
        auto open                         = exciter;
        open.parameters[Parameters::Kpm]  = 0.0;
        open.parameters[Parameters::Kim]  = 0.0;
        success                          *= rejects(makeControllerSystem<ModelT>(open));

        auto invalid = exciter;
        invalid.signal_outputs.clear();
        success *= rejects(makeControllerSystem<ModelT>(invalid));

        return success.report(__func__);
      }

      /// The power of the machine sets the source voltage, and the field voltage the regulators.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        const auto exciter = makeEsst4bData();

        SystemT system(makeControllerSystem<ModelT>(exciter));
        success *= system.allocate() == 0;
        system.y().setToConst(1.0);
        system.yp().setToConst(1.0);
        success *= system.initialize() == 0;

        const auto* component  = system.getComponent("Esst4b_EXC1");
        success               *= matches("y", component->y(), {0.5, 1.375, 1.375, 1.25, 4.25, 4.25 - 1.125 / std::numbers::sqrt3, 1.25 * (4.25 - 1.125 / std::numbers::sqrt3)}, ROUNDING);
        success               *= matches("yp", component->yp(), std::vector<double>(7, 0.0));

        // Inputs that the case leaves out keep their initial values.
        auto data                         = makeControllerSystem<ModelT>(exciter);
        data.device.back().signal_inputs  = {};
        success                          *= initializes(data);

        auto unpowered                                = data;
        unpowered.device.back().initial_values["ec"]  = constant({0.0});
        unpowered.device.back().initial_values["p"]   = constant({0.0});
        unpowered.device.back().initial_values["q"]   = constant({0.0});
        success                                      *= !initializes(unpowered);

        // Each value must agree with the others.
        for (const auto& [value, wrong] : std::vector<std::pair<InitialValues, double>>{{InitialValues::ec, 1.5}, {InitialValues::vref, 1.125}, {InitialValues::vs, 0.625}, {InitialValues::vuel, 1.75}, {InitialValues::voel, 0.75}, {InitialValues::efd, 200.0}})
        {
          auto invalid                                                                    = data;
          invalid.device.back().initial_values[std::string(Utilities::enum_name(value))]  = constant({wrong});
          success                                                                        *= !initializes(invalid);
        }

        // Each regulator may rest close to its limits, not outside them.
        for (const auto& [limit, value, valid] : std::vector<std::tuple<Parameters, double, bool>>{{Parameters::Vrmax, 1.125, false}, {Parameters::Vrmax, 1.385, true}, {Parameters::Vrmin, 1.365, true}, {Parameters::Vrmin, 1.625, false}, {Parameters::Vmmax, 1.0, false}, {Parameters::Vmmax, 1.26, true}, {Parameters::Vmmin, 1.24, true}, {Parameters::Vmmin, 1.5, false}})
        {
          auto changed               = exciter;
          changed.parameters[limit]  = value;
          success                   *= initializes(makeControllerSystem<ModelT>(changed)) == valid;
        }

        // Without the integral gain the voltage may differ from its reference.
        auto proportional                                 = exciter;
        proportional.parameters[Parameters::Kir]          = 0.0;
        proportional.initial_values[InitialValues::vref]  = constant({0.625});
        success                                          *= initializes(makeControllerSystem<ModelT>(proportional));

        // Below its ceiling the feedback follows the field voltage.
        auto unlimited                           = exciter;
        unlimited.parameters[Parameters::Vgmax]  = 8.0;
        unlimited.parameters[Parameters::Vrmax]  = 9.0;
        success                                 *= initializes(makeControllerSystem<ModelT>(unlimited));

        // The over-excitation limiter may be close to the output of the field regulator.
        auto limited                                  = data;
        limited.device.back().initial_values["voel"]  = constant({1.26});
        success                                      *= initializes(limited);

        // A field regulator without its integral gain needs an error, and its integrator rests at zero.
        auto gain                        = exciter;
        gain.parameters[Parameters::Kpm] = 2.5;
        gain.parameters[Parameters::Kim] = 0.0;

        SystemT droop(makeControllerSystem<ModelT>(gain));
        success *= droop.allocate() == 0;
        success *= droop.initialize() == 0;
        success *= matches("y", droop.getComponent("Esst4b_EXC1")->y(), {0.5, 1.875, 1.875, 0.0, 4.25, 4.25 - 1.125 / std::numbers::sqrt3, 1.25 * (4.25 - 1.125 / std::numbers::sqrt3)}, ROUNDING);

        return success.report(__func__);
      }

      /// Every documented equation, output and monitor, evaluated by hand at one state and at the limits, and the derivatives.
      TestOutcome equations()
      {
        TestStatus success = true;

        auto exciter = makeEsst4bData();
        monitorAll(exciter);
        success *= outputsMatch<ModelT>(exciter, {{Outputs::efd, {6}}});

        SystemT system(makeControllerSystem<ModelT>(exciter));
        success *= system.allocate() == 0;

        // The outputs of the regulators are -1.5 and 3.25, and the source is 2 + j 1.5. The field current is on the first line of the rectifier.
        const std::vector<double> f{
            -6.25,                            // -3.25 + (0.5 - 2.75) / 0.75
            -7.5,                             // -4 + 1.75 * -2
            -1.125,                           // -0.75 + (-1.5 - 0.75) / 6
            -0.875,                           // -2.75 + 1.25 * 1.5
            -2.5,                             // -5 + 2.5
            1.5 - 1.25 / std::numbers::sqrt3, // -3.5 + 5 - 0.5 * 2.5 / std::numbers::sqrt3
            11.875,                           // 0.5 + 3.5 * 3.25
        };
        success *= matches("f", evaluateController(system, "Esst4b_EXC1", {0.5, -0.75, 1.75, 2.5, 0.25, -1.5, 2.0, 4.0}, {2.75, 3.0, 0.75, -1.25, 5.0, 3.5, -0.5}, {3.25, 4.0, 0.75, 2.75}), f, ROUNDING);
        success *= monitorsMatch(system, 0.0, "t,Esst4b_EXC1_efd,Esst4b_EXC1_vc,Esst4b_EXC1_xr,"
                                              "Esst4b_EXC1_va,Esst4b_EXC1_xm,Esst4b_EXC1_vb",
                                 {0.0, -0.5, 2.75, 3.0, 0.75, -1.25, 3.5});

        // The integrator of the voltage regulator moves up to the limits of its output and not beyond them.
        for (const auto& [vref, xr, expected] : std::vector<std::array<double, 3>>{{2.0, -1.5, 3.5}, {2.0, -0.5, 0.0}, {-2.0, 3.0, -3.5}, {-2.0, 2.0, 0.0}})
        {
          success *= isEqual(evaluateController(system, "Esst4b_EXC1", {0.5, 0.0, 0.0, 0.0, vref, 0.0, 0.0, 0.0}, {0.0, xr, 0.0, 0.0, 0.0, 0.0, 0.0}, {})[1], expected);
        }

        // The output of the voltage regulator is limited.
        for (const auto& [xr, va, expected] : std::vector<std::array<double, 3>>{{3.0, 0.0, 0.5}, {4.0, 0.5, 0.5}, {-1.5, 0.0, -0.25}, {-2.5, 0.25, -0.375}})
        {
          success *= isEqual(evaluateController(system, "Esst4b_EXC1", {0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0}, {0.0, xr, va, 0.0, 0.0, 0.0, 0.0}, {})[2], expected);
        }

        // With the feedback at its ceiling, the same holds for the field regulator.
        for (const auto& [va, xm, expected] : std::vector<std::array<double, 3>>{{3.375, -2.5, 2.5}, {3.375, -1.5, 0.0}, {-0.625, 5.0, -2.5}, {-0.625, 4.0, 0.0}})
        {
          success *= isEqual(evaluateController(system, "Esst4b_EXC1", {0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, va, xm, 0.0, 0.0, 10.0}, {})[3], expected);
        }

        // The source voltage has a ceiling.
        for (const auto& [ve, expected] : std::vector<std::pair<double, double>>{{8.5, 8.5}, {9.5, 9.0}})
        {
          success *= isEqual(evaluateController(system, "Esst4b_EXC1", {0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0, ve, 0.0, 0.0}, {})[5], expected);
        }

        // The limits of the field regulator and the over-excitation limiter bound the field voltage.
        for (const auto& [xm, voel, expected] : std::vector<std::array<double, 3>>{{3.5, 9.0, 7.0}, {4.5, 9.0, 8.0}, {-1.0, 9.0, -2.0}, {-2.0, 9.0, -3.0}, {2.5, 1.5, 3.0}})
        {
          success *= isEqual(evaluateController(system, "Esst4b_EXC1", {0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, voel}, {0.0, 0.0, 0.0, xm, 0.0, 2.0, 0.0}, {})[6], expected);
        }

        success *= jacobianMatchesResidual(system, 1.0e-6);

        return success.report(__func__);
      }

      /// The rectifier regulation has three ranges and ends at the source voltage.
      TestOutcome rectifier()
      {
        TestStatus success = true;

        SystemT system(makeControllerSystem<ModelT>(makeEsst4bData()));
        success *= system.allocate() == 0;

        // At a source voltage of 4 the loading currents are 2.5 on the arc, 3.5 on the second line and 5 beyond it.
        const std::vector<double> y{0.0, 0.0, 0.0, 0.0, 4.0, 0.0, 0.0};
        for (const auto& [ifd, vb] : std::vector<std::pair<double, double>>{{5.0, std::sqrt(5.75)}, {7.0, 0.5 * std::numbers::sqrt3}, {10.0, 0.0}})
        {
          success *= isEqual(evaluateController(system, "Esst4b_EXC1", {2.0, 0.0, 0.0, ifd, 0.0, 0.0, 0.0, 0.0}, y, {})[5], vb, ROUNDING);
        }

        // A floor of 0.01 of the terminal voltage limits the source current.
        success *= isEqual(evaluateController(system, "Esst4b_EXC1", {-0.5, 0.04, 0.04, 0.0, 0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0}, {})[4], 1.25, ROUNDING);

        // The square roots have no derivative without a source.
        system.y().setToZero();
        const auto jacobian  = evaluateJacobian(system);
        success             *= std::ranges::all_of(jacobian, [](const auto& row)
                                       { return std::ranges::all_of(row, [](const auto& entry)
                                                                    { return std::isfinite(entry.second); }); });

        return success.report(__func__);
      }

      /// The states are differential, and tolerances are per unit.
      TestOutcome solverSettings()
      {
        TestStatus success = true;

        SystemT system(makeControllerSystem<ModelT>(makeEsst4bData()));
        success *= system.allocate() == 0;

        success *= system.tagDifferentiable() == 0;
        success *= controllerTags(system, "Esst4b_EXC1") == std::vector<bool>{true, true, true, true, false, false, false};

        success *= system.setAbsoluteTolerance(0.001) == 0;
        success *= matches("tolerance", system.getComponent("Esst4b_EXC1")->absoluteTolerance(), std::vector<double>(7, 0.001));

        return success.report(__func__);
      }

    private:
      /// The square roots of three leave 2 epsilon.
      static constexpr double ROUNDING = 1.0e-15;

      /// Exciter with a field regulator output of 1.25 and a source of 2 + j 3.75. The machine has twice the system base, and the potential source gain is 1.5 + j 2.
      static Esst4bDataT makeEsst4bData()
      {
        Esst4bDataT data;
        data.device_class          = "Esst4b";
        data.disambiguation_string = "EXC1";
        data.parameters            = {{Parameters::mva, 2.0},
                                      {Parameters::Tr, 0.75},
                                      {Parameters::Kpr, 2.25},
                                      {Parameters::Kir, 1.75},
                                      {Parameters::Vrmax, 3.5},
                                      {Parameters::Vrmin, -2.0},
                                      {Parameters::Ta, 6.0},
                                      {Parameters::Kpm, 3.0},
                                      {Parameters::Kim, 1.25},
                                      {Parameters::Vmmax, 4.0},
                                      {Parameters::Vmmin, -1.5},
                                      {Parameters::Kg, 1.5},
                                      {Parameters::Kp, 2.5},
                                      {Parameters::Ki, 0.125},
                                      {Parameters::Vbmax, 9.0},
                                      {Parameters::Kc, 0.5},
                                      {Parameters::Xl, 0.25},
                                      {Parameters::ThetaP, std::atan2(4.0, 3.0) * 180.0 * std::numbers::inv_pi},
                                      {Parameters::Vgmax, 1.375}};
        data.signal_outputs        = {{Outputs::efd, 8}};
        data.initial_values        = {{InitialValues::ec, constant({0.5})},
                                      {InitialValues::p, constant({1.5})},
                                      {InitialValues::q, constant({4.0})},
                                      {InitialValues::ifd, constant({2.25})},
                                      {InitialValues::vref, constant({0.125})},
                                      {InitialValues::vs, constant({-0.375})},
                                      {InitialValues::vuel, constant({0.75})},
                                      {InitialValues::voel, constant({3.0})},
                                      {InitialValues::efd, constant({1.25 * (4.25 - 1.125 / std::numbers::sqrt3)})}};
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
