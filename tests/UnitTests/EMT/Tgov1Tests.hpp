/**
 * @file Tgov1Tests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT TGOV1 turbine governor.
 */

#pragma once

#include <array>
#include <tuple>
#include <utility>
#include <vector>

#include <GridKit/Model/EMT/Component/Controller/Tgov1/Tgov1.hpp>

#include "ControllerTestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class Tgov1Tests
    {
      using ModelT        = EMT::Tgov1<double, size_t>;
      using Tgov1DataT    = ModelT::ModelDataT;
      using Parameters    = Tgov1DataT::Parameters;
      using Outputs       = Tgov1DataT::SignalOutputs;
      using InitialValues = Tgov1DataT::InitialValues;

    public:
      /// Each documented condition on the parameters and the signals is enforced.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto governor  = makeTgov1Data();
        success             *= !rejects(makeControllerSystem<ModelT>(governor));

        for (const auto& [parameter, value] : std::vector<std::pair<Parameters, double>>{{Parameters::Trate, 0.0},
                                                                                         {Parameters::R, 0.0},
                                                                                         {Parameters::Pvmin, 3.5}})
        {
          auto invalid                   = governor;
          invalid.parameters[parameter]  = value;
          success                       *= rejects(makeControllerSystem<ModelT>(invalid));
        }

        // Zero is raised to the floor of the time constants.
        for (const auto parameter : {Parameters::T1, Parameters::T3})
        {
          auto changed                   = governor;
          changed.parameters[parameter]  = 0.0;
          success                       *= initializes(makeControllerSystem<ModelT>(changed));
          changed.parameters[parameter]  = -0.5;
          success                       *= rejects(makeControllerSystem<ModelT>(changed));
        }

        auto invalid = governor;
        invalid.signal_outputs.clear();
        success *= rejects(makeControllerSystem<ModelT>(invalid));

        return success.report(__func__);
      }

      /// The mechanical power sets the valve and the turbine.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        const auto governor = makeTgov1Data();

        SystemT system(makeControllerSystem<ModelT>(governor));
        success *= system.allocate() == 0;
        system.y().setToConst(1.0);
        system.yp().setToConst(1.0);
        success *= system.initialize() == 0;

        const auto* component  = system.getComponent("Tgov1_GOV1");
        success               *= matches("y", component->y(), {1.25, 1.25, 2.125});
        success               *= matches("yp", component->yp(), std::vector<double>(3, 0.0));

        // Inputs that the case leaves out keep their initial values.
        auto data                         = makeControllerSystem<ModelT>(governor);
        data.device.back().signal_inputs  = {};
        success                          *= initializes(data);

        auto missing = data;
        missing.device.back().initial_values.clear();
        success *= !initializes(missing);

        // Each value must agree with the others.
        for (const auto& [value, wrong] : std::vector<std::pair<InitialValues, double>>{{InitialValues::speed, 1.25}, {InitialValues::pref, 2.75}, {InitialValues::pmech, 3.125}})
        {
          auto invalid                                                                    = data;
          invalid.device.back().initial_values[std::string(Utilities::enum_name(value))]  = constant({wrong});
          success                                                                        *= !initializes(invalid);
        }

        // The valve may rest at its limits, not outside them.
        for (const auto& [limit, value, valid] : std::vector<std::tuple<Parameters, double, bool>>{{Parameters::Pvmax, 1.0, false}, {Parameters::Pvmax, 1.25, true}, {Parameters::Pvmin, 1.25, true}, {Parameters::Pvmin, 1.5, false}})
        {
          auto changed               = governor;
          changed.parameters[limit]  = value;
          success                   *= initializes(makeControllerSystem<ModelT>(changed)) == valid;
        }

        return success.report(__func__);
      }

      /// Every documented equation, output and monitor, evaluated by hand at one state and at the limits, and the derivatives.
      TestOutcome equations()
      {
        TestStatus success = true;

        auto governor = makeTgov1Data();
        monitorAll(governor);
        success *= outputsMatch<ModelT>(governor, {{Outputs::pmech, {2}}});

        SystemT system(makeControllerSystem<ModelT>(governor));
        success *= system.allocate() == 0;

        const std::vector<double> f{
            -0.875, // -0.25 + (0.75 - 3.25) / 4
            -3.75,  // -4 + (-0.75 + (1.125 + 0.25) / 0.5) / 8
            1.125,  // 0.5 + 2 * (3.25 + 1.25 * (0.75 - 3.25) - 0.75 * -0.25)
        };
        success *= matches("f", evaluateController(system, "Tgov1_GOV1", {-0.25, 2.25}, {3.25, 0.75, -0.5}, {0.25, 4.0}), f);
        success *= monitorsMatch(system, 0.0, "t,Tgov1_GOV1_pmech", {0.0, -0.5});

        // The valve moves up to its limits and not beyond them.
        for (const auto& [pref, pv, expected] : std::vector<std::array<double, 3>>{{8.0, 2.0, 0.75}, {8.0, 3.0, 0.0}, {-8.0, 0.0, -1.0}, {-8.0, -1.0, 0.0}})
        {
          success *= isEqual(evaluateController(system, "Tgov1_GOV1", {0.0, pref}, {0.0, pv, 0.0}, {})[1], expected);
        }

        success *= jacobianMatchesResidual(system, 1.0e-6);

        return success.report(__func__);
      }

      /// The states are differential, and tolerances are per unit.
      TestOutcome solverSettings()
      {
        TestStatus success = true;

        SystemT system(makeControllerSystem<ModelT>(makeTgov1Data()));
        success *= system.allocate() == 0;

        success *= system.tagDifferentiable() == 0;
        success *= controllerTags(system, "Tgov1_GOV1") == std::vector<bool>{true, true, false};

        success *= system.setAbsoluteTolerance(0.001) == 0;
        success *= matches("tolerance", system.getComponent("Tgov1_GOV1")->absoluteTolerance(), std::vector<double>(3, 0.001));

        return success.report(__func__);
      }

    private:
      /// Governor at a valve position of 1.25 and a speed deviation of 0.25, on a rating of twice the system base
      static Tgov1DataT makeTgov1Data()
      {
        Tgov1DataT data;
        data.device_class          = "Tgov1";
        data.disambiguation_string = "GOV1";
        data.parameters            = {{Parameters::Trate, 2.0},
                                      {Parameters::R, 0.5},
                                      {Parameters::T1, 8.0},
                                      {Parameters::T2, 5.0},
                                      {Parameters::T3, 4.0},
                                      {Parameters::Pvmax, 2.5},
                                      {Parameters::Pvmin, -0.5},
                                      {Parameters::Dt, 0.75}};
        data.signal_outputs        = {{Outputs::pmech, 2}};
        data.initial_values        = {{InitialValues::speed, constant({0.25})},
                                      {InitialValues::pref, constant({1.75})},
                                      {InitialValues::pmech, constant({2.125})}};
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
