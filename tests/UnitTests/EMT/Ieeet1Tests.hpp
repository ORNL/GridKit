/**
 * @file Ieeet1Tests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT IEEET1 exciter.
 */

#pragma once

#include <array>
#include <tuple>
#include <utility>
#include <vector>

#include <GridKit/Model/EMT/Component/Controller/Ieeet1/Ieeet1.hpp>

#include "ControllerTestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class Ieeet1Tests
    {
      using ModelT        = EMT::Ieeet1<double, size_t>;
      using Ieeet1DataT   = ModelT::ModelDataT;
      using Parameters    = Ieeet1DataT::Parameters;
      using Outputs       = Ieeet1DataT::SignalOutputs;
      using InitialValues = Ieeet1DataT::InitialValues;

    public:
      /// Each documented condition on the parameters and the signals is enforced.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto exciter  = makeIeeet1Data();
        success            *= !rejects(makeControllerSystem<ModelT>(exciter));

        for (const auto& [parameter, value] : std::vector<std::pair<Parameters, double>>{{Parameters::Ka, 0.0},
                                                                                         {Parameters::Vrmin, 16.0},
                                                                                         {Parameters::Ispdlim, 0.5},
                                                                                         {Parameters::E1, 0.0},
                                                                                         {Parameters::E2, 0.0},
                                                                                         {Parameters::Se1, -0.5},
                                                                                         {Parameters::Se2, -0.5},
                                                                                         {Parameters::E1, 4.0},
                                                                                         {Parameters::E1, 5.0},
                                                                                         {Parameters::Se1, 1.125},
                                                                                         {Parameters::Se1, 2.0}})
        {
          auto invalid                   = exciter;
          invalid.parameters[parameter]  = value;
          success                       *= rejects(makeControllerSystem<ModelT>(invalid));
        }

        // Zero is raised to the floor of the time constants.
        for (const auto parameter : {Parameters::Tr, Parameters::Ta, Parameters::Te, Parameters::Tf})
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

      /// The field voltage sets the regulator output and the voltage error.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        const auto exciter = makeIeeet1Data();

        SystemT system(makeControllerSystem<ModelT>(exciter));
        success *= system.allocate() == 0;
        system.y().setToConst(1.0);
        system.yp().setToConst(1.0);
        success *= system.initialize() == 0;

        const auto* component  = system.getComponent("Ieeet1_EXC1");
        success               *= matches("y", component->y(), {1.5, 4.875, 2.5, 0.625, 1.625, 0.0, 1.125, 1.125, 3.75});
        success               *= matches("yp", component->yp(), std::vector<double>(9, 0.0));

        // Inputs that the case leaves out keep their initial values.
        auto data                         = makeControllerSystem<ModelT>(exciter);
        data.device.back().signal_inputs  = {};
        success                          *= initializes(data);

        // Each value must agree with the others.
        for (const auto& [value, wrong] : std::vector<std::pair<InitialValues, double>>{{InitialValues::ec, 2.5}, {InitialValues::speed, 1.5}, {InitialValues::vref, 5.125}, {InitialValues::vs, 0.625}, {InitialValues::vuel, 0.25}, {InitialValues::voel, 1.125}, {InitialValues::efd, 4.75}})
        {
          auto invalid                                                                    = data;
          invalid.device.back().initial_values[std::string(Utilities::enum_name(value))]  = constant({wrong});
          success                                                                        *= !initializes(invalid);
        }

        // The regulator output may rest at its limits, not outside them.
        for (const auto& [limit, value, valid] : std::vector<std::tuple<Parameters, double, bool>>{{Parameters::Vrmax, 4.625, false}, {Parameters::Vrmax, 4.875, true}, {Parameters::Vrmin, 4.875, true}, {Parameters::Vrmin, 5.125, false}})
        {
          auto changed               = exciter;
          changed.parameters[limit]  = value;
          success                   *= initializes(makeControllerSystem<ModelT>(changed)) == valid;
        }

        // Without Ke the regulator output is a tenth of its upper limit, which needs a field voltage.
        auto automatic                                 = exciter;
        automatic.parameters[Parameters::Ke]           = 0.0;
        automatic.initial_values[InitialValues::vref]  = constant({3.0});
        success                                       *= initializes(makeControllerSystem<ModelT>(automatic));
        automatic.initial_values[InitialValues::efd]   = constant({0.0});
        success                                       *= !initializes(makeControllerSystem<ModelT>(automatic));

        return success.report(__func__);
      }

      /// Every documented equation, output and monitor, evaluated by hand at one state and at the limits, and the derivatives.
      TestOutcome equations()
      {
        TestStatus success = true;

        auto exciter = makeIeeet1Data();
        monitorAll(exciter);
        success *= outputsMatch<ModelT>(exciter, {{Outputs::efd, {8}}});

        SystemT system(makeControllerSystem<ModelT>(exciter));
        success *= system.allocate() == 0;

        const std::vector<double> f{
            1.5,    // -2.5 + (1.75 + 1.25) / 0.75
            -1.375, // -1.25 + (-2.25 + 3 * 0.25) / 12
            -4.125, // -3.25 + (2.25 - 4 - 1.5 * 3.5) / 8
            -3.0,   // -3.5 + 2.5 / 5
            4.25,   // -0.25 + 1.25 + 1.5 + 2.75 + 3 - 1.5 - 2.5
            -3.625, // -2.5 - 2 + 0.25 * 3.5
            -0.75,  // -4 + 3.25
            -0.125, // -3.25 + 0.5 * 2.5 * 2.5
            4.5,    // -0.75 + 1.5 * 3.5
        };
        success *= matches("f", evaluateController(system, "Ieeet1_EXC1", {1.75, 0.5, 1.5, 2.75, 3.0, -1.5}, {-1.25, 2.25, 3.5, 2.0, 0.25, 2.5, 4.0, 3.25, 0.75}, {2.5, 1.25, 3.25, 3.5}), f);
        success *= monitorsMatch(system, 0.0, "t,Ieeet1_EXC1_efd,Ieeet1_EXC1_ksat", {0.0, 0.75, 3.25});

        // The regulator output moves up to its limits and not beyond them.
        for (const auto& [vtr, vr, expected] : std::vector<std::array<double, 3>>{{12.0, 13.5, 1.875}, {12.0, 15.5, 0.0}, {-12.0, -3.0, -2.75}, {-12.0, -4.5, 0.0}})
        {
          success *= isEqual(evaluateController(system, "Ieeet1_EXC1", {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}, {0.0, vr, 0.0, 0.0, vtr, 0.0, 0.0, 0.0, 0.0}, {})[1], expected);
        }

        success *= jacobianMatchesResidual(system, 1.0e-6);

        return success.report(__func__);
      }

      /// The saturation has the given values at its two points.
      TestOutcome saturation()
      {
        TestStatus success = true;

        // One coefficient of zero puts the onset at its voltage, and without coefficients there is no saturation.
        for (const auto& [E1, E2, Se1, Se2, saturation] : std::vector<std::array<double, 5>>{{2.0, 4.0, 0.0, 1.5, 1.5}, {4.0, 2.0, 1.5, 0.0, 1.5}, {4.0, 2.0, 1.125, 0.25, 2.0}, {2.0, 4.0, 0.0, 0.0, 0.0}})
        {
          auto exciter                        = makeIeeet1Data();
          exciter.parameters[Parameters::E1]  = E1;
          exciter.parameters[Parameters::E2]  = E2;
          exciter.parameters[Parameters::Se1] = Se1;
          exciter.parameters[Parameters::Se2] = Se2;

          SystemT system(makeControllerSystem<ModelT>(exciter));
          success *= system.allocate() == 0;

          std::vector<double> y(9, 0.0);
          y[2]     = 3.0;
          success *= isEqual(evaluateController(system, "Ieeet1_EXC1", std::vector<double>(6, 0.0), y, {})[7], saturation);
          success *= jacobianMatchesResidual(system, 1.0e-6);
        }

        return success.report(__func__);
      }

      /// The states are differential, and tolerances are per unit.
      TestOutcome solverSettings()
      {
        TestStatus success = true;

        SystemT system(makeControllerSystem<ModelT>(makeIeeet1Data()));
        success *= system.allocate() == 0;

        success *= system.tagDifferentiable() == 0;
        success *= controllerTags(system, "Ieeet1_EXC1") == std::vector<bool>{true, true, true, true, false, false, false, false, false};

        success *= system.setAbsoluteTolerance(0.001) == 0;
        success *= matches("tolerance", system.getComponent("Ieeet1_EXC1")->absoluteTolerance(), std::vector<double>(9, 0.001));

        return success.report(__func__);
      }

    private:
      /// Exciter at a field voltage of 2.5 before the speed multiplier of 1.5. The saturation is 0.5 (E - 1)^2.
      static Ieeet1DataT makeIeeet1Data()
      {
        Ieeet1DataT data;
        data.device_class          = "Ieeet1";
        data.disambiguation_string = "EXC1";
        data.parameters            = {{Parameters::Tr, 0.75},
                                      {Parameters::Ka, 3.0},
                                      {Parameters::Ta, 12.0},
                                      {Parameters::Ke, 1.5},
                                      {Parameters::Te, 8.0},
                                      {Parameters::Kf, 1.25},
                                      {Parameters::Tf, 5.0},
                                      {Parameters::Vrmin, -4.0},
                                      {Parameters::Vrmax, 15.0},
                                      {Parameters::E1, 2.0},
                                      {Parameters::E2, 4.0},
                                      {Parameters::Se1, 0.25},
                                      {Parameters::Se2, 1.125},
                                      {Parameters::Ispdlim, 1.0}};
        data.signal_outputs        = {{Outputs::efd, 6}};
        data.initial_values        = {{InitialValues::ec, constant({1.5})},
                                      {InitialValues::speed, constant({0.5})},
                                      {InitialValues::vref, constant({4.125})},
                                      {InitialValues::vs, constant({-0.375})},
                                      {InitialValues::vuel, constant({-0.75})},
                                      {InitialValues::voel, constant({0.125})},
                                      {InitialValues::efd, constant({3.75})}};
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
