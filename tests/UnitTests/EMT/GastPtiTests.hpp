/**
 * @file GastPtiTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT GASTPTI turbine governor.
 */

#pragma once

#include <array>
#include <tuple>
#include <utility>
#include <vector>

#include <GridKit/Model/EMT/Component/Controller/GastPti/GastPti.hpp>

#include "ControllerTestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class GastPtiTests
    {
      using ModelT        = EMT::GastPti<double, size_t>;
      using GastPtiDataT  = ModelT::ModelDataT;
      using Parameters    = GastPtiDataT::Parameters;
      using Outputs       = GastPtiDataT::SignalOutputs;
      using InitialValues = GastPtiDataT::InitialValues;

    public:
      /// Each documented condition on the parameters and the signals is enforced.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto governor  = makeGastPtiData();
        success             *= !rejects(makeControllerSystem<ModelT>(governor));

        for (const auto& [parameter, value] : std::vector<std::pair<Parameters, double>>{{Parameters::R, 0.0},
                                                                                         {Parameters::At, -0.5},
                                                                                         {Parameters::Kt, -0.5},
                                                                                         {Parameters::Vmin, 3.5},
                                                                                         {Parameters::Dturb, -0.5},
                                                                                         {Parameters::Trate, 0.0}})
        {
          auto invalid                   = governor;
          invalid.parameters[parameter]  = value;
          success                       *= rejects(makeControllerSystem<ModelT>(invalid));
        }

        // Zero is raised to the floor of the time constants.
        for (const auto parameter : {Parameters::T1, Parameters::T2, Parameters::T3})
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

      /// The mechanical power sets the flows and the exhaust temperature, and the reference meets the valve.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        const auto governor = makeGastPtiData();

        SystemT system(makeControllerSystem<ModelT>(governor));
        success *= system.allocate() == 0;
        system.y().setToConst(1.0);
        system.yp().setToConst(1.0);
        success *= system.initialize() == 0;

        const auto* component  = system.getComponent("GastPti_GOV1");
        success               *= matches("y", component->y(), {0.5, 0.5, 0.5, 0.5, 3.5, 0.5, -1.25});
        success               *= matches("yp", component->yp(), std::vector<double>(7, 0.0));

        // Inputs that the case leaves out keep their initial values.
        auto data                         = makeControllerSystem<ModelT>(governor);
        data.device.back().signal_inputs  = {};
        success                          *= initializes(data);

        // Each value must agree with the others.
        for (const auto& [value, wrong] : std::vector<std::pair<InitialValues, double>>{{InitialValues::speed, 1.75}, {InitialValues::pref, 8.0}, {InitialValues::pmech, -0.25}})
        {
          auto invalid                                                                    = data;
          invalid.device.back().initial_values[std::string(Utilities::enum_name(value))]  = constant({wrong});
          success                                                                        *= !initializes(invalid);
        }

        // The valve may rest at its limits, not outside them.
        for (const auto& [limit, value, valid] : std::vector<std::tuple<Parameters, double, bool>>{{Parameters::Vmax, 0.25, false}, {Parameters::Vmax, 0.5, true}, {Parameters::Vmin, 0.5, true}, {Parameters::Vmin, 0.75, false}})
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

        auto governor = makeGastPtiData();
        monitorAll(governor);
        success *= outputsMatch<ModelT>(governor, {{Outputs::pmech, {6}}});

        SystemT system(makeControllerSystem<ModelT>(governor));
        success *= system.allocate() == 0;

        const std::vector<double> f{
            -0.5,   // -0.25 + (-0.75 - 1.25) / 8
            -2.875, // -2.25 + (1.25 - 3.75) / 4
            -1.75,  // -1.25 + (3.75 - 4) / 0.5
            -12.25, // -3 + 1.75 - 2.75 / 0.25
            -7.25,  // -0.25 + 1.25 + 3 * (1.25 - 4)
            1.0,    // 0.75 + 0.25
            -0.25,  // 0.5 + 2 * (3.75 - 1.5 * 2.75)
        };
        success *= matches("f", evaluateController(system, "GastPti_GOV1", {2.75, 3.5}, {1.25, 3.75, 4.0, 3.0, 0.25, -0.75, -0.5}, {0.25, 2.25, 1.25}), f);
        success *= monitorsMatch(system, 0.0, "t,GastPti_GOV1_pmech,GastPti_GOV1_xvalve,GastPti_GOV1_xflow,"
                                              "GastPti_GOV1_xtemp,GastPti_GOV1_vload,GastPti_GOV1_vtemp",
                                 {0.0, -0.5, 1.25, 3.75, 4.0, 3.0, 0.25});

        // The valve moves up to its limits and not beyond them.
        for (const auto& [vlv, xvalve, expected] : std::vector<std::array<double, 3>>{{8.0, 2.0, 0.75}, {8.0, 3.0, 0.0}, {-8.0, 1.0, -1.125}, {-8.0, -0.75, 0.0}})
        {
          success *= isEqual(evaluateController(system, "GastPti_GOV1", {0.0, 0.0}, {xvalve, 0.0, 0.0, 0.0, 0.0, vlv, 0.0}, {})[0], expected);
        }

        // The lower demand sets the valve.
        for (const auto& [vload, vtemp, expected] : std::vector<std::array<double, 3>>{{1.5, 2.5, 1.5}, {2.5, 1.5, 1.5}})
        {
          success *= isEqual(evaluateController(system, "GastPti_GOV1", {0.0, 0.0}, {0.0, 0.0, 0.0, vload, vtemp, 0.0, 0.0}, {})[5], expected);
        }

        success *= jacobianMatchesResidual(system, 1.0e-6);

        return success.report(__func__);
      }

      /// Equal limits fix the valve.
      TestOutcome fixedValve()
      {
        TestStatus success = true;

        auto governor                                 = makeGastPtiData();
        governor.parameters[Parameters::Vmin]         = 2.0;
        governor.parameters[Parameters::Vmax]         = 2.0;
        governor.initial_values[InitialValues::pref]  = constant({10.0});
        governor.initial_values[InitialValues::pmech] = constant({1.75});

        SystemT system(makeControllerSystem<ModelT>(governor));
        success *= system.allocate() == 0;
        success *= system.initialize() == 0;
        success *= isEqual(evaluateController(system, "GastPti_GOV1", {0.0, 0.0}, {2.0, 0.0, 0.0, 0.0, 0.0, 4.0, 0.0}, {0.25})[0], -0.25);
        success *= jacobianMatchesResidual(system, 1.0e-6);

        return success.report(__func__);
      }

      /// The states are differential, and tolerances are per unit.
      TestOutcome solverSettings()
      {
        TestStatus success = true;

        SystemT system(makeControllerSystem<ModelT>(makeGastPtiData()));
        success *= system.allocate() == 0;

        success *= system.tagDifferentiable() == 0;
        success *= controllerTags(system, "GastPti_GOV1") == std::vector<bool>{true, true, true, false, false, false, false};

        success *= system.setAbsoluteTolerance(0.001) == 0;
        success *= matches("tolerance", system.getComponent("GastPti_GOV1")->absoluteTolerance(), std::vector<double>(7, 0.001));

        return success.report(__func__);
      }

    private:
      /// Turbine at a valve position of 0.5 and a speed deviation of 0.75, on a rating of twice the system base
      static GastPtiDataT makeGastPtiData()
      {
        GastPtiDataT data;
        data.device_class          = "GastPti";
        data.disambiguation_string = "GOV1";
        data.parameters            = {{Parameters::R, 0.25},
                                      {Parameters::T1, 8.0},
                                      {Parameters::T2, 4.0},
                                      {Parameters::T3, 0.5},
                                      {Parameters::At, 1.25},
                                      {Parameters::Kt, 3.0},
                                      {Parameters::Vmax, 2.5},
                                      {Parameters::Vmin, -0.25},
                                      {Parameters::Dturb, 1.5},
                                      {Parameters::Trate, 2.0}};
        data.signal_outputs        = {{Outputs::pmech, 2}};
        data.initial_values        = {{InitialValues::speed, constant({0.75})},
                                      {InitialValues::pref, constant({7.0})},
                                      {InitialValues::pmech, constant({-1.25})}};
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
