/**
 * @file Esst1aTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT ESST1A exciter.
 */

#pragma once

#include <array>
#include <tuple>
#include <utility>
#include <vector>

#include <GridKit/Model/EMT/Component/Controller/Esst1a/Esst1a.hpp>

#include "ControllerTestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class Esst1aTests
    {
      using ModelT        = EMT::Esst1a<double, size_t>;
      using Esst1aDataT   = ModelT::ModelDataT;
      using Parameters    = Esst1aDataT::Parameters;
      using Outputs       = Esst1aDataT::SignalOutputs;
      using InitialValues = Esst1aDataT::InitialValues;

    public:
      /// Each documented condition on the parameters and the signals is enforced.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto exciter  = makeEsst1aData();
        success            *= !rejects(makeControllerSystem<ModelT>(exciter));

        for (const auto& [parameter, value] : std::vector<std::pair<Parameters, double>>{{Parameters::Vimin, 3.25},
                                                                                         {Parameters::Tc, -0.5},
                                                                                         {Parameters::Tc1, -0.5},
                                                                                         {Parameters::Ka, 0.0},
                                                                                         {Parameters::Vamin, 10.0},
                                                                                         {Parameters::Vrmin, 5.5},
                                                                                         {Parameters::Kc, -0.5},
                                                                                         {Parameters::Kf, -0.5},
                                                                                         {Parameters::Klr, -0.5}})
        {
          auto invalid                   = exciter;
          invalid.parameters[parameter]  = value;
          success                       *= rejects(makeControllerSystem<ModelT>(invalid));
        }

        // Zero is raised to the floor of the time constants.
        for (const auto parameter : {Parameters::Tr, Parameters::Tb, Parameters::Tb1, Parameters::Ta, Parameters::Tf})
        {
          auto changed                   = exciter;
          changed.parameters[parameter]  = 0.0;
          success                       *= initializes(makeControllerSystem<ModelT>(changed));
          changed.parameters[parameter]  = -0.5;
          success                       *= rejects(makeControllerSystem<ModelT>(changed));
        }

        // The limiter input is one of 0 to 3 and the stabilizer input one of 1 and 2.
        auto changed                         = exciter;
        changed.parameters[Parameters::UEL]  = size_t{4};
        success                             *= rejects(makeControllerSystem<ModelT>(changed));
        changed                              = exciter;
        changed.parameters[Parameters::VOS]  = size_t{0};
        success                             *= rejects(makeControllerSystem<ModelT>(changed));

        auto invalid = exciter;
        invalid.signal_outputs.clear();
        success *= rejects(makeControllerSystem<ModelT>(invalid));

        return success.report(__func__);
      }

      /// The voltage error sets the regulator, whose output is the field voltage.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        const auto exciter = makeEsst1aData();

        SystemT system(makeControllerSystem<ModelT>(exciter));
        success *= system.allocate() == 0;
        system.y().setToConst(1.0);
        system.yp().setToConst(1.0);
        success *= system.initialize() == 0;

        const auto* component  = system.getComponent("Esst1a_EXC1");
        success               *= matches("y", component->y(), {1.25, 0.5, 0.5, 2.5, 2.125, 0.5, 0.5, 2.125, 2.125});
        success               *= matches("yp", component->yp(), std::vector<double>(9, 0.0));

        // Inputs that the case leaves out keep their initial values.
        auto data                         = makeControllerSystem<ModelT>(exciter);
        data.device.back().signal_inputs  = {};
        success                          *= initializes(data);

        // Each value must agree with the others.
        for (const auto& [value, wrong] : std::vector<std::pair<InitialValues, double>>{{InitialValues::ec, 2.25}, {InitialValues::ifd, 2.875}, {InitialValues::vref, 1.75}, {InitialValues::vs, 1.375}, {InitialValues::vuel, 1.625}, {InitialValues::voel, 1.625}, {InitialValues::efd, 3.125}})
        {
          auto invalid                                                                    = data;
          invalid.device.back().initial_values[std::string(Utilities::enum_name(value))]  = constant({wrong});
          success                                                                        *= !initializes(invalid);
        }

        // The regulator output may rest at its limits, not outside them.
        for (const auto& [limit, value, valid] : std::vector<std::tuple<Parameters, double, bool>>{{Parameters::Vamax, 2.25, false}, {Parameters::Vamax, 2.5, true}, {Parameters::Vamin, 2.5, true}, {Parameters::Vamin, 2.75, false}})
        {
          auto changed               = exciter;
          changed.parameters[limit]  = value;
          success                   *= initializes(makeControllerSystem<ModelT>(changed)) == valid;
        }

        // The other selections rest at other values.
        for (const auto& [parameter, selection, vref, vuel, efd] : std::vector<std::tuple<Parameters, size_t, double, double, double>>{{Parameters::VOS, 2, 1.125, 0.625, 2.5}, {Parameters::UEL, 1, -2.25, 3.625, 2.125}, {Parameters::UEL, 2, 0.625, 0.5, 2.125}, {Parameters::UEL, 2, 1.375, -0.5, 2.125}, {Parameters::UEL, 3, 1.375, 3.625, 3.625}, {Parameters::UEL, 3, 1.375, -0.5, 2.125}})
        {
          auto changed                                 = exciter;
          changed.parameters[parameter]                = selection;
          changed.initial_values[InitialValues::vref]  = constant({vref});
          changed.initial_values[InitialValues::vuel]  = constant({vuel});
          changed.initial_values[InitialValues::efd]   = constant({efd});
          success                                     *= initializes(makeControllerSystem<ModelT>(changed));
        }

        // Below its limit the field current has no effect.
        auto unloaded                                = exciter;
        unloaded.parameters[Parameters::Ilr]         = 2.375;
        unloaded.initial_values[InitialValues::efd]  = constant({2.5});
        success                                     *= initializes(makeControllerSystem<ModelT>(unloaded));

        // At a large gain the rounding of the voltage error may exceed the limit.
        auto limited                                 = exciter;
        limited.parameters[Parameters::Ka]           = 40.0;
        limited.parameters[Parameters::Vamax]        = 2.0;
        limited.initial_values[InitialValues::vref]  = constant({0.3});
        limited.initial_values[InitialValues::efd]   = constant({1.625});
        success                                     *= initializes(makeControllerSystem<ModelT>(limited));

        return success.report(__func__);
      }

      /// Every documented equation, output and monitor, evaluated by hand at one state and at the limits, and the derivatives.
      TestOutcome equations()
      {
        TestStatus success = true;

        auto exciter = makeEsst1aData();
        monitorAll(exciter);
        success *= outputsMatch<ModelT>(exciter, {{Outputs::efd, {8}}});

        SystemT system(makeControllerSystem<ModelT>(exciter));
        success *= system.allocate() == 0;

        // The stabilizing feedback is -3.
        const std::vector<double> f{
            -1.125, // -1.25 + (3.5 - 2.5) / 8
            -2.25,  // -2 + (-1.25 - 1.75) / 12
            -3.5,   // -3.75 + (2 - 0.5) / 6
            0.375,  // -0.25 + (5 * (0.5 + 0.5 * (2 - 0.5)) - 3.75) / 4
            -11.0,  // -3 + (-0.75 - 3.25) / 0.5
            2.5,    // 1.25 + 0.75 - 2.5 + 3 + 0.25 - 0.25
            -0.625, // -2 + 1.75 + 0.125 * (-1.25 - 1.75)
            4.5,    // 0.75 + 3.75
            -3.5,   // -2.75 - 0.75
        };
        success *= matches("f", evaluateController(system, "Esst1a_EXC1", INPUTS, Y, YP), f);
        success *= monitorsMatch(system, 0.0, "t,Esst1a_EXC1_efd,Esst1a_EXC1_vc,Esst1a_EXC1_xll,"
                                              "Esst1a_EXC1_xll1,Esst1a_EXC1_va,Esst1a_EXC1_xf,Esst1a_EXC1_vi,"
                                              "Esst1a_EXC1_vg",
                                 {0.0, 2.75, 2.5, 1.75, 0.5, 3.75, 3.25, -1.25, -0.75});

        // The regulator output moves up to its limits and not beyond them.
        for (const auto& [vll, va, expected] : std::vector<std::array<double, 3>>{{8.0, 8.5, 7.875}, {8.0, 9.5, 0.0}, {-8.0, -3.5, -9.125}, {-8.0, -4.5, 0.0}})
        {
          success *= isEqual(evaluateController(system, "Esst1a_EXC1", {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, vll, va, 0.0, 0.0, vll, 0.0, 0.0}, {})[3], expected);
        }

        // The voltage error is limited.
        for (const auto& [vref, expected] : std::vector<std::pair<double, double>>{{1.75, 1.75}, {2.75, 2.25}, {-0.75, -0.75}, {-1.75, -1.25}})
        {
          success *= isEqual(evaluateController(system, "Esst1a_EXC1", {0.0, 0.0, vref, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0}, {})[5], expected);
        }

        // The over-excitation limiter takes the gate.
        for (const auto& [va, voel, expected] : std::vector<std::array<double, 3>>{{1.5, 2.5, 1.5}, {2.5, 1.5, 1.5}})
        {
          success *= isEqual(evaluateController(system, "Esst1a_EXC1", {0.0, 0.0, 0.0, 0.0, 0.0, voel}, {0.0, 0.0, 0.0, va, 0.0, 0.0, 0.0, 0.0, 0.0}, {})[7], expected);
        }

        // The terminal voltage and the field current limit the field voltage.
        for (const auto& [vg, expected] : std::vector<std::pair<double, double>>{{7.5, 7.5}, {8.5, 8.0}, {-4.5, -4.5}, {-5.5, -5.0}})
        {
          success *= isEqual(evaluateController(system, "Esst1a_EXC1", {2.0, 4.0, 0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, vg, 0.0}, {})[8], expected);
        }

        success *= jacobianMatchesResidual(system, 1.0e-6);

        return success.report(__func__);
      }

      /// The limiter and stabilizer signals enter at the selected points.
      TestOutcome selections()
      {
        TestStatus success = true;

        SystemT original(makeControllerSystem<ModelT>(makeEsst1aData()));
        success *= original.allocate() == 0;

        // Only the rows below differ from those of the original.
        const auto f = evaluateController(original, "Esst1a_EXC1", INPUTS, Y, YP);

        // The stabilizer signal is added to the regulator output, and the limiter signal is not used.
        {
          auto exciter                        = makeEsst1aData();
          exciter.parameters[Parameters::UEL] = size_t{0};
          exciter.parameters[Parameters::VOS] = size_t{2};
          SystemT system(makeControllerSystem<ModelT>(exciter));
          success *= system.allocate() == 0;

          auto expected  = f;
          expected[7]    = 4.75; // 0.75 + 3.75 + 0.25
          success       *= matches("f", evaluateController(system, "Esst1a_EXC1", INPUTS, Y, YP), expected);
          success       *= jacobianMatchesResidual(system, 1.0e-6);
        }

        // The limiter signal gates the voltage error, first below it and then above it.
        {
          auto exciter                        = makeEsst1aData();
          exciter.parameters[Parameters::UEL] = size_t{2};
          SystemT system(makeControllerSystem<ModelT>(exciter));
          success *= system.allocate() == 0;

          auto inputs    = INPUTS;
          inputs[4]      = -2.5;
          auto expected  = f;
          expected[5]    = 2.75; // 1.25 + 0.75 - 2.5 + 3 + 0.25
          success       *= matches("f", evaluateController(system, "Esst1a_EXC1", inputs, Y, YP), expected);
          success       *= jacobianMatchesResidual(system, 1.0e-6);
        }

        {
          auto exciter                        = makeEsst1aData();
          exciter.parameters[Parameters::UEL] = size_t{2};
          SystemT system(makeControllerSystem<ModelT>(exciter));
          success *= system.allocate() == 0;

          auto inputs    = INPUTS;
          inputs[4]      = 4.25;
          auto expected  = f;
          expected[5]    = 5.5; // 1.25 + 4.25
          success       *= matches("f", evaluateController(system, "Esst1a_EXC1", inputs, Y, YP), expected);
          success       *= jacobianMatchesResidual(system, 1.0e-6);
        }

        // The limiter signal gates the regulator output, first below it and then above it.
        {
          auto exciter                        = makeEsst1aData();
          exciter.parameters[Parameters::UEL] = size_t{3};
          SystemT system(makeControllerSystem<ModelT>(exciter));
          success *= system.allocate() == 0;

          auto inputs    = INPUTS;
          inputs[4]      = -2.5;
          auto expected  = f;
          expected[5]    = 2.75; // 1.25 + 0.75 - 2.5 + 3 + 0.25
          success       *= matches("f", evaluateController(system, "Esst1a_EXC1", inputs, Y, YP), expected);
          success       *= jacobianMatchesResidual(system, 1.0e-6);
        }

        {
          auto exciter                        = makeEsst1aData();
          exciter.parameters[Parameters::UEL] = size_t{3};
          SystemT system(makeControllerSystem<ModelT>(exciter));
          success *= system.allocate() == 0;

          auto inputs    = INPUTS;
          inputs[4]      = 4.25;
          auto expected  = f;
          expected[5]    = 2.75; // 1.25 + 0.75 - 2.5 + 3 + 0.25
          expected[7]    = 5.0;  // 0.75 + 4.25
          success       *= matches("f", evaluateController(system, "Esst1a_EXC1", inputs, Y, YP), expected);
          success       *= jacobianMatchesResidual(system, 1.0e-6);
        }

        return success.report(__func__);
      }

      /// The states are differential, and tolerances are per unit.
      TestOutcome solverSettings()
      {
        TestStatus success = true;

        SystemT system(makeControllerSystem<ModelT>(makeEsst1aData()));
        success *= system.allocate() == 0;

        success *= system.tagDifferentiable() == 0;
        success *= controllerTags(system, "Esst1a_EXC1") == std::vector<bool>{true, true, true, true, true, false, false, false, false};

        success *= system.setAbsoluteTolerance(0.001) == 0;
        success *= matches("tolerance", system.getComponent("Esst1a_EXC1")->absoluteTolerance(), std::vector<double>(9, 0.001));

        return success.report(__func__);
      }

    private:
      /// State at which the equations are evaluated
      static inline const std::vector<double> INPUTS{3.5, -0.5, 0.75, 0.25, -0.25, 5.5};
      static inline const std::vector<double> Y{2.5, 1.75, 0.5, 3.75, 3.25, -1.25, 2.0, -0.75, 2.75};
      static inline const std::vector<double> YP{1.25, 2.0, 3.75, 0.25, 3.0};

      /// Exciter at a field voltage of 2.125 with a voltage error of 0.5 and a field current of 0.5 above its limit
      static Esst1aDataT makeEsst1aData()
      {
        Esst1aDataT data;
        data.device_class          = "Esst1a";
        data.disambiguation_string = "EXC1";
        data.parameters            = {{Parameters::UEL, size_t{1}},
                                      {Parameters::VOS, size_t{1}},
                                      {Parameters::Tr, 8.0},
                                      {Parameters::Vimax, 2.25},
                                      {Parameters::Vimin, -1.25},
                                      {Parameters::Tc, 1.5},
                                      {Parameters::Tb, 12.0},
                                      {Parameters::Tc1, 3.0},
                                      {Parameters::Tb1, 6.0},
                                      {Parameters::Ka, 5.0},
                                      {Parameters::Ta, 4.0},
                                      {Parameters::Vamax, 9.0},
                                      {Parameters::Vamin, -4.0},
                                      {Parameters::Vrmax, 4.5},
                                      {Parameters::Vrmin, -2.5},
                                      {Parameters::Kc, 0.25},
                                      {Parameters::Kf, 0.375},
                                      {Parameters::Tf, 0.5},
                                      {Parameters::Klr, 0.75},
                                      {Parameters::Ilr, 1.375}};
        data.signal_outputs        = {{Outputs::efd, 6}};
        data.initial_values        = {{InitialValues::ec, constant({1.25})},
                                      {InitialValues::ifd, constant({1.875})},
                                      {InitialValues::vref, constant({0.75})},
                                      {InitialValues::vs, constant({0.375})},
                                      {InitialValues::vuel, constant({0.625})},
                                      {InitialValues::voel, constant({7.5})},
                                      {InitialValues::efd, constant({2.125})}};
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
