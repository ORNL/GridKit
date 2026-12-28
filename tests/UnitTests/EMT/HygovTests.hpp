/**
 * @file HygovTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT HYGOV turbine governor.
 */

#pragma once

#include <array>
#include <tuple>
#include <utility>
#include <vector>

#include <GridKit/Model/EMT/Component/Controller/Hygov/Hygov.hpp>

#include "ControllerTestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class HygovTests
    {
      using ModelT        = EMT::Hygov<double, size_t>;
      using HygovDataT    = ModelT::ModelDataT;
      using Parameters    = HygovDataT::Parameters;
      using Outputs       = HygovDataT::SignalOutputs;
      using InitialValues = HygovDataT::InitialValues;

    public:
      /// Each documented condition on the parameters and the signals is enforced.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto governor  = makeHygovData();
        success             *= !rejects(makeControllerSystem<ModelT>(governor));

        for (const auto& [parameter, value] : std::vector<std::pair<Parameters, double>>{{Parameters::Trate, 0.0},
                                                                                         {Parameters::Rtemp, 0.0},
                                                                                         {Parameters::Velm, -0.5},
                                                                                         {Parameters::Gmin, 4.5},
                                                                                         {Parameters::At, 0.0},
                                                                                         {Parameters::Dturb, -0.5},
                                                                                         {Parameters::Tn, -0.5},
                                                                                         {Parameters::db1, -0.5},
                                                                                         {Parameters::db2, 0.5},
                                                                                         {Parameters::Hdam, 0.0},
                                                                                         {Parameters::Gv1, 3.0},
                                                                                         {Parameters::Pgv1, 4.0},
                                                                                         {Parameters::Gmin, -1.5},
                                                                                         {Parameters::Gmax, 8.5}})
        {
          auto invalid                   = governor;
          invalid.parameters[parameter]  = value;
          success                       *= rejects(makeControllerSystem<ModelT>(invalid));
        }

        // Zero is raised to the floor of the time constants.
        for (const auto parameter : {Parameters::Tr, Parameters::Tf, Parameters::Tg, Parameters::Tw, Parameters::Tnp})
        {
          auto changed                   = governor;
          changed.parameters[parameter]  = 0.0;
          success                       *= initializes(makeControllerSystem<ModelT>(changed));
          changed.parameters[parameter]  = -0.5;
          success                       *= rejects(makeControllerSystem<ModelT>(changed));
        }

        // The curve must rise from its first point to its last.
        auto flat = governor;
        for (const auto parameter : {Parameters::Pgv0, Parameters::Pgv1, Parameters::Pgv2, Parameters::Pgv3, Parameters::Pgv4, Parameters::Pgv5})
        {
          flat.parameters[parameter] = 0.5;
        }
        success *= rejects(makeControllerSystem<ModelT>(flat));

        auto invalid = governor;
        invalid.signal_outputs.clear();
        success *= rejects(makeControllerSystem<ModelT>(invalid));

        return success.report(__func__);
      }

      /// The references set the gate, and its flow at the dam head the mechanical power.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        const auto governor = makeHygovData();

        SystemT system(makeControllerSystem<ModelT>(governor));
        success *= system.allocate() == 0;
        system.y().setToConst(1.0);
        system.yp().setToConst(1.0);
        success *= system.initialize() == 0;

        const auto* component  = system.getComponent("Hygov_GOV1");
        success               *= matches("y", component->y(), {2.0, 0.0, 2.5, 2.5, 5.5, 2.0, 0.0, 0.0, 0.0, 2.75, 4.0, 20.0});
        success               *= matches("yp", component->yp(), std::vector<double>(12, 0.0));

        // Inputs that the case leaves out keep their initial values.
        auto data                         = makeControllerSystem<ModelT>(governor);
        data.device.back().signal_inputs  = {};
        success                          *= initializes(data);

        // Each value must agree with the others.
        for (const auto& [value, wrong] : std::vector<std::pair<InitialValues, double>>{{InitialValues::speed, 3.0}, {InitialValues::pref, 6.5}, {InitialValues::paux, 3.25}, {InitialValues::pmech, 21.0}, {InitialValues::gate, 2.0}})
        {
          auto invalid                                                                    = data;
          invalid.device.back().initial_values[std::string(Utilities::enum_name(value))]  = constant({wrong});
          success                                                                        *= !initializes(invalid);
        }

        // The gate may rest at its limits, not outside them.
        for (const auto& [limit, value, valid] : std::vector<std::tuple<Parameters, double, bool>>{{Parameters::Gmax, 2.25, false}, {Parameters::Gmax, 2.5, true}, {Parameters::Gmin, 2.5, true}, {Parameters::Gmin, 2.75, false}})
        {
          auto changed               = governor;
          changed.parameters[limit]  = value;
          success                   *= initializes(makeControllerSystem<ModelT>(changed)) == valid;
        }

        // On the descending part of the power curve, use the supplied gate.
        auto damped                                  = governor;
        damped.initial_values[InitialValues::gate]   = constant({4.0});
        damped.initial_values[InitialValues::pref]   = constant({7.75});
        damped.initial_values[InitialValues::pmech]  = constant({29.0});
        success                                     *= initializes(makeControllerSystem<ModelT>(damped));

        // The gate remains explicit with zero permanent droop.
        auto isochronous                                 = governor;
        isochronous.parameters[Parameters::Rperm]        = 0.0;
        isochronous.initial_values[InitialValues::pref]  = constant({1.75});
        success                                         *= initializes(makeControllerSystem<ModelT>(isochronous));
        isochronous.initial_values[InitialValues::gate]  = constant({2.0});
        success                                         *= !initializes(makeControllerSystem<ModelT>(isochronous));
        isochronous.initial_values.erase(InitialValues::gate);
        success *= rejects(makeControllerSystem<ModelT>(isochronous));

        // Without points the power of the gate is its position.
        auto direct = governor;
        for (const auto parameter : {Parameters::Gv0, Parameters::Gv1, Parameters::Gv2, Parameters::Gv3, Parameters::Gv4, Parameters::Gv5, Parameters::Pgv0, Parameters::Pgv1, Parameters::Pgv2, Parameters::Pgv3, Parameters::Pgv4, Parameters::Pgv5})
        {
          direct.parameters.erase(parameter);
        }
        direct.parameters[Parameters::Gmax]          = 1.0;
        direct.initial_values[InitialValues::gate]   = constant({0.75});
        direct.initial_values[InitialValues::pref]   = constant({2.875});
        direct.initial_values[InitialValues::pmech]  = constant({-10.5});
        success                                     *= initializes(makeControllerSystem<ModelT>(direct));

        // A speed deviation inside the deadband only damps the turbine.
        for (const auto& [speed, pmech] : std::vector<std::pair<double, double>>{{0.25, 41.875}, {-0.25, 48.125}})
        {
          auto quiet                                  = governor;
          quiet.initial_values[InitialValues::speed]  = constant({speed});
          quiet.initial_values[InitialValues::pref]   = constant({1.5});
          quiet.initial_values[InitialValues::pmech]  = constant({pmech});
          success                                    *= initializes(makeControllerSystem<ModelT>(quiet));
        }

        return success.report(__func__);
      }

      /// Every documented equation, output and monitor, evaluated by hand at one state and at the limits, and the derivatives.
      TestOutcome equations()
      {
        TestStatus success = true;

        auto governor = makeHygovData();
        monitorAll(governor);
        success *= outputsMatch<ModelT>(governor, {{Outputs::pmech, {11}}});

        SystemT system(makeControllerSystem<ModelT>(governor));
        success *= system.allocate() == 0;

        const std::vector<double> f{
            -2.75,   // -2.25 + (-1.5 - 3.5) / 10
            -3.5,    // -2 + (0.5 - 1.25) / 0.5
            1.75,    // -1.5 + 3.25
            -2.25,   // -2.75 + (3 - 1.5) / 3
            -1.5,    // -1.75 + (4 - 2.5) / 6
            3.5,     // 1.5 + 2
            -6.625,  // -0.5 - 0.625 - 0.375 - (3.5 + 0.125 * (-1.5 - 3.5)) - 0.75 * 3
            -5.125,  // 0.25 + (1.25 / 8 + (0.5 - 1.25) / 0.5) / 0.25
            -3.5,    // -3.25 - 0.25
            1.75,    // 0.5 + 0.5 + 1.5 * 0.5
            -15.375, // -4 * 4 + 2.5 * -0.5 * -0.5
            1.625,   // -0.25 + 2 * (1.5 * 2.5 * (4 - 1.75) - 2.5 * 2 * 1.5)
        };
        success *= matches("f", evaluateController(system, "Hygov_GOV1", {2.0, -1.25, -0.75}, {3.5, 1.25, 3.0, 1.5, 4.0, -1.5, 0.5, -0.25, 3.25, -0.5, 2.5, 0.25}, {2.25, 2.0, 1.5, 2.75, 1.75}), f);
        success *= monitorsMatch(system, 0.0, "t,Hygov_GOV1_pmech,Hygov_GOV1_filter,Hygov_GOV1_desiredgate,"
                                              "Hygov_GOV1_gate,Hygov_GOV1_flow,Hygov_GOV1_head",
                                 {0.0, 0.25, 1.25, 3.0, 1.5, 4.0, 2.5});

        // The gate moves up to its limits and not beyond them.
        for (const auto& [rc, c, expected] : std::vector<std::array<double, 3>>{{2.0, 4.0, 2.0}, {2.0, 5.0, 0.0}, {-2.0, 0.875, -2.0}, {-2.0, -0.125, 0.0}})
        {
          std::vector<double> y(12, 0.0);
          y[2]     = c;
          y[8]     = rc;
          success *= isEqual(evaluateController(system, "Hygov_GOV1", {0.0, 0.0, 0.0}, y, {})[2], expected);
        }

        // A speed deviation inside the deadband has no effect.
        for (const auto& [speed, expected] : std::vector<std::pair<double, double>>{{1.875, 1.875}, {0.875, 0.0}, {-0.875, 0.0}, {-1.875, -1.875}})
        {
          success *= isEqual(evaluateController(system, "Hygov_GOV1", {speed, 0.0, 0.0}, std::vector<double>(12, 0.0), {})[5], expected);
        }

        // The velocity of the gate is limited.
        for (const auto& [fc, expected] : std::vector<std::pair<double, double>>{{0.375, 0.375}, {1.375, 0.875}, {-0.375, -0.375}, {-1.375, -0.875}})
        {
          std::vector<double> y(12, 0.0);
          y[7]     = fc;
          success *= isEqual(evaluateController(system, "Hygov_GOV1", {0.0, 0.0, 0.0}, y, {})[8], expected);
        }

        success *= jacobianMatchesResidual(system, 1.0e-6);

        return success.report(__func__);
      }

      /// The states are differential, and tolerances are per unit.
      TestOutcome solverSettings()
      {
        TestStatus success = true;

        SystemT system(makeControllerSystem<ModelT>(makeHygovData()));
        success *= system.allocate() == 0;

        success *= system.tagDifferentiable() == 0;
        success *= controllerTags(system, "Hygov_GOV1") == std::vector<bool>{true, true, true, true, true, false, false, false, false, false, false, false};

        success *= system.setAbsoluteTolerance(0.001) == 0;
        success *= matches("tolerance", system.getComponent("Hygov_GOV1")->absoluteTolerance(), std::vector<double>(12, 0.001));

        return success.report(__func__);
      }

    private:
      /// Turbine with a gate of 2.5 on a curve through (1, 0.5) and (3, 3.5), a head of 4 and a speed deviation of 2, on a rating of twice the system base
      static HygovDataT makeHygovData()
      {
        HygovDataT data;
        data.device_class          = "Hygov";
        data.disambiguation_string = "GOV1";
        data.parameters            = {{Parameters::Trate, 2.0},
                                      {Parameters::Rperm, 0.75},
                                      {Parameters::Rtemp, 0.25},
                                      {Parameters::Tr, 8.0},
                                      {Parameters::Tf, 0.5},
                                      {Parameters::Tg, 3.0},
                                      {Parameters::Velm, 0.875},
                                      {Parameters::Gmax, 4.5},
                                      {Parameters::Gmin, 0.375},
                                      {Parameters::Tw, 6.0},
                                      {Parameters::At, 1.5},
                                      {Parameters::Dturb, 2.5},
                                      {Parameters::Qnl, 1.75},
                                      {Parameters::Tn, 1.25},
                                      {Parameters::Tnp, 10.0},
                                      {Parameters::db1, 1.375},
                                      {Parameters::Hdam, 4.0},
                                      {Parameters::Gv0, -1.0},
                                      {Parameters::Gv1, 1.0},
                                      {Parameters::Gv2, 3.0},
                                      {Parameters::Gv3, 5.0},
                                      {Parameters::Gv4, 6.0},
                                      {Parameters::Gv5, 8.0},
                                      {Parameters::Pgv0, 0.25},
                                      {Parameters::Pgv1, 0.5},
                                      {Parameters::Pgv2, 3.5},
                                      {Parameters::Pgv3, 4.0},
                                      {Parameters::Pgv4, 4.5},
                                      {Parameters::Pgv5, 5.5}};
        data.signal_outputs        = {{Outputs::pmech, 3}};
        data.initial_values        = {{InitialValues::speed, constant({2.0})},
                                      {InitialValues::pref, constant({5.5})},
                                      {InitialValues::paux, constant({2.25})},
                                      {InitialValues::pmech, constant({20.0})},
                                      {InitialValues::gate, constant({2.5})}};
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
