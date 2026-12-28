/**
 * @file IeeestTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT IEEEST stabilizer.
 */

#pragma once

#include <utility>
#include <vector>

#include <GridKit/Model/EMT/Component/Controller/Ieeest/Ieeest.hpp>

#include "ControllerTestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class IeeestTests
    {
      using ModelT        = EMT::Ieeest<double, size_t>;
      using IeeestDataT   = ModelT::ModelDataT;
      using Parameters    = IeeestDataT::Parameters;
      using Outputs       = IeeestDataT::SignalOutputs;
      using InitialValues = IeeestDataT::InitialValues;

    public:
      /// Each documented condition on the parameters and the signals is enforced.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto stabilizer  = makeIeeestData();
        success               *= !rejects(makeControllerSystem<ModelT>(stabilizer));

        for (const auto& [parameter, value] : std::vector<std::pair<Parameters, double>>{{Parameters::Lsmin, 3.5},
                                                                                         {Parameters::Vcl, 0.5},
                                                                                         {Parameters::Vcu, 0.5},
                                                                                         {Parameters::Tdelay, 0.5}})
        {
          auto invalid                   = stabilizer;
          invalid.parameters[parameter]  = value;
          success                       *= rejects(makeControllerSystem<ModelT>(invalid));
        }

        // The input is required, and the notch filter has no first order.
        auto open = makeControllerSystem<ModelT>(stabilizer);
        open.device.back().signal_inputs.clear();
        success *= rejects(open);

        auto invalid = stabilizer;
        for (const auto parameter : {Parameters::A2, Parameters::A3, Parameters::A4})
        {
          invalid.parameters[parameter] = 0.0;
        }
        success *= rejects(makeControllerSystem<ModelT>(invalid));

        return success.report(__func__);
      }

      /// The filter and the lead-lag blocks rest at the input, and the washout removes it.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        const auto stabilizer = makeIeeestData();

        SystemT system(makeControllerSystem<ModelT>(stabilizer));
        success *= system.allocate() == 0;
        system.y().setToConst(1.0);
        system.yp().setToConst(1.0);
        success *= system.initialize() == 0;

        const auto* component  = system.getComponent("Ieeest_PSS1");
        success               *= matches("y", component->y(), {1.25, 0.0, 0.0, 0.0, 1.25, 1.25, 1.25, 1.25, 1.25, 1.25, 0.0, 0.0});
        success               *= matches("yp", component->yp(), std::vector<double>(12, 0.0));

        const auto data = makeControllerSystem<ModelT>(stabilizer);

        // The value must agree with the others.
        auto invalid                                    = data;
        invalid.device.back().initial_values["output"]  = constant({0.25});
        success                                        *= !initializes(invalid);

        // Without a washout the gain applies to the input.
        auto direct                                   = stabilizer;
        direct.parameters[Parameters::T6]             = 0.0;
        direct.parameters[Parameters::Lsmax]          = 2.875;
        direct.initial_values[InitialValues::output]  = constant({1.875});
        success                                      *= initializes(makeControllerSystem<ModelT>(direct));

        return success.report(__func__);
      }

      /// Every documented equation, output and monitor, evaluated by hand at one state and at the limits, and the derivatives.
      TestOutcome equations()
      {
        TestStatus success = true;

        auto stabilizer = makeIeeestData();
        monitorAll(stabilizer);
        success *= outputsMatch<ModelT>(stabilizer, {{Outputs::output, {11}}});

        SystemT system(makeControllerSystem<ModelT>(stabilizer));
        success *= system.allocate() == 0;

        const std::vector<double> f{
            -0.5,  // -2.5 + 2
            -4.0,  // -3.5 - 0.5
            0.5,   // -2 + 2.5
            -9.75, // -0.75 + (2.25 - 1.5 - 1.25 * 2 - 2.625 * -0.5 - 1.625 * 2.5) / 0.5
            -1.0,  // -1.25 + (2.75 - 0.75) / 8
            0.25,  // -0.25 + (1.25 + 1.25) / 5
            -2.75, // -2.25 + (-1.5 - 0.5) / 4
            -2.25, // -2.75 + 1.5 + 0.375 * 2 + 3.5 * -0.5
            0.25,  // -1.25 + 0.75 + 0.375 * (2.75 - 0.75)
            0.875, // 1.5 - 1.25 + 0.25 * (1.25 + 1.25)
            -12.5, // -4 * -0.25 + 6.75 * (-1.5 - 0.5)
            0.5,   // 0.75 - 0.25
        };
        success *= matches("f", evaluateController(system, "Ieeest_PSS1", INPUTS, Y, YP), f);
        success *= monitorsMatch(system, 0.0, "t,Ieeest_PSS1_vss", {0.0, -0.75});

        // The output is limited.
        for (const auto& [v7, expected] : std::vector<std::pair<double, double>>{{2.0, 2.0}, {3.0, 2.5}, {-1.5, -1.5}, {-2.5, -2.0}})
        {
          std::vector<double> y(12, 0.0);
          y[10]    = v7;
          success *= isEqual(evaluateController(system, "Ieeest_PSS1", {0.0}, y, {})[11], expected);
        }

        success *= jacobianMatchesResidual(system, 1.0e-6);

        return success.report(__func__);
      }

      /// The notch filter has the order of its denominator, and a block with a time constant of zero passes its input.
      TestOutcome orders()
      {
        TestStatus success = true;

        SystemT original(makeControllerSystem<ModelT>(makeIeeestData()));
        success *= original.allocate() == 0;

        // Only the rows below differ from those of the original.
        const auto f = evaluateController(original, "Ieeest_PSS1", INPUTS, Y, YP);

        // Third order, 1 + 1.25 s + 2.375 s^2 + 1.5 s^3
        {
          auto stabilizer                       = makeIeeestData();
          stabilizer.parameters[Parameters::A2] = 0.0;
          SystemT system(makeControllerSystem<ModelT>(stabilizer));
          success *= system.allocate() == 0;

          auto expected  = f;
          expected[2]    = -2.375; // -2 + (2.25 - 1.5 - 1.25 * 2 - 2.375 * -0.5) / 1.5
          expected[3]    = -0.75;
          success       *= matches("f", evaluateController(system, "Ieeest_PSS1", INPUTS, Y, YP), expected);
          success       *= jacobianMatchesResidual(system, 1.0e-6);
        }

        // Second order, 1 + 0.75 s + 0.25 s^2
        {
          auto stabilizer                       = makeIeeestData();
          stabilizer.parameters[Parameters::A3] = 0.0;
          stabilizer.parameters[Parameters::A4] = 0.0;
          SystemT system(makeControllerSystem<ModelT>(stabilizer));
          success *= system.allocate() == 0;

          auto expected  = f;
          expected[1]    = -6.5; // -3.5 + (2.25 - 1.5 - 0.75 * 2) / 0.25
          expected[2]    = -2.0;
          expected[3]    = -0.75;
          expected[7]    = -11.0; // -2.75 + 1.5 + 0.375 * 2 + 3.5 * -3
          success       *= matches("f", evaluateController(system, "Ieeest_PSS1", INPUTS, Y, YP), expected);
          success       *= jacobianMatchesResidual(system, 1.0e-6);
        }

        // No filter, no lead-lag and no washout
        {
          auto stabilizer                       = makeIeeestData();
          stabilizer.parameters[Parameters::A1] = 0.0;
          stabilizer.parameters[Parameters::A2] = 0.0;
          stabilizer.parameters[Parameters::A3] = 0.0;
          stabilizer.parameters[Parameters::A4] = 0.0;
          stabilizer.parameters[Parameters::T2] = 0.0;
          stabilizer.parameters[Parameters::T4] = 0.0;
          stabilizer.parameters[Parameters::T6] = 0.0;
          SystemT system(makeControllerSystem<ModelT>(stabilizer));
          success *= system.allocate() == 0;

          auto expected  = f;
          expected[0]    = -2.5;
          expected[1]    = -3.5;
          expected[2]    = -2.0;
          expected[3]    = -0.75;
          expected[4]    = 2.0;  // -0.75 + 2.75
          expected[5]    = 2.5;  // 1.25 + 1.25
          expected[6]    = -2.0; // -0.5 - 1.5
          expected[7]    = -0.5; // -2.75 + 2.25
          expected[8]    = 1.5;  // -1.25 + 2.75
          expected[9]    = 2.75; // 1.5 + 1.25
          expected[10]   = -2.0; // 0.25 + 1.5 * -1.5
          success       *= matches("f", evaluateController(system, "Ieeest_PSS1", INPUTS, Y, YP), expected);
          success       *= system.tagDifferentiable() == 0;
          success       *= controllerTags(system, "Ieeest_PSS1") == std::vector<bool>{true, true, true, true, false, false, false, false, false, false, false, false};
          success       *= jacobianMatchesResidual(system, 1.0e-6);
        }

        return success.report(__func__);
      }

      /// The states are differential, and tolerances are per unit.
      TestOutcome solverSettings()
      {
        TestStatus success = true;

        SystemT system(makeControllerSystem<ModelT>(makeIeeestData()));
        success *= system.allocate() == 0;

        success *= system.tagDifferentiable() == 0;
        success *= controllerTags(system, "Ieeest_PSS1") == std::vector<bool>{true, true, true, true, true, true, true, false, false, false, false, false};

        success *= system.setAbsoluteTolerance(0.001) == 0;
        success *= matches("tolerance", system.getComponent("Ieeest_PSS1")->absoluteTolerance(), std::vector<double>(12, 0.001));

        return success.report(__func__);
      }

    private:
      /// State at which the equations are evaluated
      static inline const std::vector<double> INPUTS{2.25};
      static inline const std::vector<double> Y{1.5, 2.0, -0.5, 2.5, 0.75, -1.25, 0.5, 2.75, 1.25, -1.5, -0.25, -0.75};
      static inline const std::vector<double> YP{2.5, 3.5, 2.0, 0.75, 1.25, 0.25, 2.25};

      /// Stabilizer with a notch filter of fourth order, whose denominator is 1 + 1.25 s + 2.625 s^2 + 1.625 s^3 + 0.5 s^4
      static IeeestDataT makeIeeestData()
      {
        IeeestDataT data;
        data.device_class          = "Ieeest";
        data.disambiguation_string = "PSS1";
        data.parameters            = {{Parameters::A1, 0.75},
                                      {Parameters::A2, 0.25},
                                      {Parameters::A3, 0.5},
                                      {Parameters::A4, 2.0},
                                      {Parameters::A5, 0.375},
                                      {Parameters::A6, 3.5},
                                      {Parameters::T1, 3.0},
                                      {Parameters::T2, 8.0},
                                      {Parameters::T3, 1.25},
                                      {Parameters::T4, 5.0},
                                      {Parameters::T5, 4.5},
                                      {Parameters::T6, 4.0},
                                      {Parameters::Ks, 1.5},
                                      {Parameters::Lsmin, -2.0},
                                      {Parameters::Lsmax, 2.5}};
        data.signal_outputs        = {{Outputs::output, 1}};
        data.initial_values        = {{InitialValues::input, constant({1.25})},
                                      {InitialValues::output, constant({0.0})}};
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
