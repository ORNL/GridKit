/**
 * @file Exst1PtiTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT EXST1-PTI exciter.
 */

#pragma once

#include <utility>
#include <vector>

#include <GridKit/Model/EMT/Component/Controller/Exst1Pti/Exst1Pti.hpp>

#include "ControllerTestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class Exst1PtiTests
    {
      using ModelT        = EMT::Exst1Pti<double, size_t>;
      using Exst1PtiDataT = ModelT::ModelDataT;
      using Parameters    = Exst1PtiDataT::Parameters;
      using Outputs       = Exst1PtiDataT::SignalOutputs;
      using InitialValues = Exst1PtiDataT::InitialValues;

    public:
      /// Each documented condition on the parameters and the signals is enforced.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto exciter  = makeExst1PtiData();
        success            *= !rejects(makeControllerSystem<ModelT>(exciter));

        for (const auto& [parameter, value] : std::vector<std::pair<Parameters, double>>{{Parameters::Vimin, 2.25},
                                                                                         {Parameters::Tc, -0.5},
                                                                                         {Parameters::Ka, 0.0},
                                                                                         {Parameters::Vrmin, 4.5},
                                                                                         {Parameters::Kc, -0.5},
                                                                                         {Parameters::Kf, -0.5}})
        {
          auto invalid                   = exciter;
          invalid.parameters[parameter]  = value;
          success                       *= rejects(makeControllerSystem<ModelT>(invalid));
        }

        // Zero is raised to the floor of the time constants.
        for (const auto parameter : {Parameters::Tr, Parameters::Tb, Parameters::Ta, Parameters::Tf})
        {
          auto changed                   = exciter;
          changed.parameters[parameter]  = 0.0;
          success                       *= initializes(makeControllerSystem<ModelT>(changed));
          changed.parameters[parameter]  = -0.5;
          success                       *= rejects(makeControllerSystem<ModelT>(changed));
        }

        auto invalid = exciter;
        invalid.signal_outputs.clear();
        success *= rejects(makeControllerSystem<ModelT>(invalid));

        return success.report(__func__);
      }

      /// The voltage error sets the regulator, whose output is the field voltage.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        const auto exciter = makeExst1PtiData();

        SystemT system(makeControllerSystem<ModelT>(exciter));
        success *= system.allocate() == 0;
        system.y().setToConst(1.0);
        system.yp().setToConst(1.0);
        success *= system.initialize() == 0;

        const auto* component  = system.getComponent("Exst1Pti_EXC1");
        success               *= matches("y", component->y(), {1.5, 0.75, 3.0, 3.0, 0.75, 3.0});
        success               *= matches("yp", component->yp(), std::vector<double>(6, 0.0));

        // Inputs that the case leaves out keep their initial values.
        auto data                         = makeControllerSystem<ModelT>(exciter);
        data.device.back().signal_inputs  = {};
        success                          *= initializes(data);

        // Each value must agree with the others.
        for (const auto& [value, wrong] : std::vector<std::pair<InitialValues, double>>{{InitialValues::ec, 2.5}, {InitialValues::ifd, 14.5}, {InitialValues::vref, 2.75}, {InitialValues::vs, 1.5}, {InitialValues::vuel, 1.25}, {InitialValues::voel, 0.75}, {InitialValues::efd, 4.0}})
        {
          auto invalid                                                                    = data;
          invalid.device.back().initial_values[std::string(Utilities::enum_name(value))]  = constant({wrong});
          success                                                                        *= !initializes(invalid);
        }

        return success.report(__func__);
      }

      /// Every documented equation, output and monitor, evaluated by hand at one state and at the limits, and the derivatives.
      TestOutcome equations()
      {
        TestStatus success = true;

        auto exciter = makeExst1PtiData();
        monitorAll(exciter);
        success *= outputsMatch<ModelT>(exciter, {{Outputs::efd, {5}}});

        SystemT system(makeControllerSystem<ModelT>(exciter));
        success *= system.allocate() == 0;

        // The stabilizing feedback is -0.75.
        const std::vector<double> f{
            -2.0,   // -2.5 + (3.5 - 2.25) / 2.5
            -1.875, // -1.5 + (1.25 - 2) / 2
            1.0,    // -0.25 + (4 * (2 + 0.75 * (1.25 - 2)) + 0.5) / 5
            -4.25,  // -3.25 + (-0.5 - 2.5) / 3
            -0.75,  // -1.25 + 0.5 + 1.5 - 0.25 + 0.25 - 2.25 + 0.75
            -2.25,  // -1.75 - 0.5
        };
        success *= matches("f", evaluateController(system, "Exst1Pti_EXC1", {3.5, 2.75, 0.5, 1.5, -0.25, 0.25}, {2.25, 2.0, -0.5, 2.5, 1.25, 1.75}, {2.5, 1.5, 0.25, 3.25}), f);
        success *= monitorsMatch(system, 0.0, "t,Exst1Pti_EXC1_efd,Exst1Pti_EXC1_vc,Exst1Pti_EXC1_xll,"
                                              "Exst1Pti_EXC1_va,Exst1Pti_EXC1_xf,Exst1Pti_EXC1_vi",
                                 {0.0, 1.75, 2.25, 2.0, -0.5, 2.5, 1.25});

        // The voltage error is limited.
        for (const auto& [vref, expected] : std::vector<std::pair<double, double>>{{0.75, 0.75}, {1.75, 1.25}, {-0.75, -0.75}, {-1.75, -1.25}})
        {
          success *= isEqual(evaluateController(system, "Exst1Pti_EXC1", {0.0, 0.0, vref, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}, {})[4], expected);
        }

        // The terminal voltage and the field current limit the field voltage.
        for (const auto& [va, expected] : std::vector<std::pair<double, double>>{{4.5, 4.5}, {5.5, 5.0}, {-5.5, -5.5}, {-6.5, -6.0}})
        {
          success *= isEqual(evaluateController(system, "Exst1Pti_EXC1", {2.0, 4.0, 0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, va, 0.0, 0.0, 0.0}, {})[5], expected);
        }

        success *= jacobianMatchesResidual(system, 1.0e-6);

        return success.report(__func__);
      }

      /// The states are differential, and tolerances are per unit.
      TestOutcome solverSettings()
      {
        TestStatus success = true;

        SystemT system(makeControllerSystem<ModelT>(makeExst1PtiData()));
        success *= system.allocate() == 0;

        success *= system.tagDifferentiable() == 0;
        success *= controllerTags(system, "Exst1Pti_EXC1") == std::vector<bool>{true, true, true, true, false, false};

        success *= system.setAbsoluteTolerance(0.001) == 0;
        success *= matches("tolerance", system.getComponent("Exst1Pti_EXC1")->absoluteTolerance(), std::vector<double>(6, 0.001));

        return success.report(__func__);
      }

    private:
      /// Exciter at a field voltage of 3 with a voltage error of 0.75
      static Exst1PtiDataT makeExst1PtiData()
      {
        Exst1PtiDataT data;
        data.device_class          = "Exst1Pti";
        data.disambiguation_string = "EXC1";
        data.parameters            = {{Parameters::Tr, 2.5},
                                      {Parameters::Vimax, 1.25},
                                      {Parameters::Vimin, -1.25},
                                      {Parameters::Tc, 1.5},
                                      {Parameters::Tb, 2.0},
                                      {Parameters::Ka, 4.0},
                                      {Parameters::Ta, 5.0},
                                      {Parameters::Vrmax, 3.5},
                                      {Parameters::Vrmin, -2.0},
                                      {Parameters::Kc, 0.5},
                                      {Parameters::Kf, 0.75},
                                      {Parameters::Tf, 3.0}};
        data.signal_outputs        = {{Outputs::efd, 6}};
        data.initial_values        = {{InitialValues::ec, constant({1.5})},
                                      {InitialValues::ifd, constant({2.5})},
                                      {InitialValues::vref, constant({1.75})},
                                      {InitialValues::vs, constant({0.5})},
                                      {InitialValues::vuel, constant({0.25})},
                                      {InitialValues::voel, constant({-0.25})},
                                      {InitialValues::efd, constant({3.0})}};
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
