/**
 * @file Ieeeg1Tests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT IEEEG1 turbine governor.
 */

#pragma once

#include <array>
#include <tuple>
#include <utility>
#include <vector>

#include <GridKit/Model/EMT/Component/Controller/Ieeeg1/Ieeeg1.hpp>

#include "ControllerTestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class Ieeeg1Tests
    {
      using ModelT        = EMT::Ieeeg1<double, size_t>;
      using Ieeeg1DataT   = ModelT::ModelDataT;
      using Parameters    = Ieeeg1DataT::Parameters;
      using Outputs       = Ieeeg1DataT::SignalOutputs;
      using InitialValues = Ieeeg1DataT::InitialValues;

    public:
      /// Each documented condition on the parameters and the signals is enforced.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto governor  = makeIeeeg1Data();
        success             *= !rejects(makeControllerSystem<ModelT>(governor));

        for (const auto& [parameter, value] : std::vector<std::pair<Parameters, double>>{{Parameters::Trate, 0.0},
                                                                                         {Parameters::T2, -0.5},
                                                                                         {Parameters::Uo, 0.0},
                                                                                         {Parameters::Uc, 0.0},
                                                                                         {Parameters::Pmin, 4.5},
                                                                                         {Parameters::db1, -0.5},
                                                                                         {Parameters::Eps, 0.5},
                                                                                         {Parameters::db2, 0.5},
                                                                                         {Parameters::Gv2, 3.0},
                                                                                         {Parameters::Pgv2, 4.0},
                                                                                         {Parameters::Pgv1, -0.5}})
        {
          auto invalid                   = governor;
          invalid.parameters[parameter]  = value;
          success                       *= rejects(makeControllerSystem<ModelT>(invalid));
        }

        // Zero is raised to the floor of the time constants.
        for (const auto parameter : {Parameters::T1, Parameters::T3, Parameters::T4, Parameters::T5, Parameters::T6, Parameters::T7})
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

      /// The references and the speed set the governor output, whose flow is in every stage.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        const auto governor = makeIeeeg1Data();

        SystemT system(makeControllerSystem<ModelT>(governor));
        success *= system.allocate() == 0;
        system.y().setToConst(1.0);
        system.yp().setToConst(1.0);
        success *= system.initialize() == 0;

        const auto* component  = system.getComponent("Ieeeg1_GOV1");
        success               *= matches("y", component->y(), {1.5, 6.0, 1.25, 1.25, 1.25, 1.25, 2.0, 6.0, 0.0, 0.0, 1.25, 5.0, 7.5});
        success               *= matches("yp", component->yp(), std::vector<double>(13, 0.0));

        // Inputs that the case leaves out keep their initial values.
        auto data                         = makeControllerSystem<ModelT>(governor);
        data.device.back().signal_inputs  = {};
        success                          *= initializes(data);

        // Each value must agree with the others.
        for (const auto& [value, wrong] : std::vector<std::pair<InitialValues, double>>{{InitialValues::speed, 3.0}, {InitialValues::pref, 14.75}, {InitialValues::paux, 2.25}, {InitialValues::pmech_hp, 6.0}, {InitialValues::pmech_lp, 8.5}})
        {
          auto invalid                                                                    = data;
          invalid.device.back().initial_values[std::string(Utilities::enum_name(value))]  = constant({wrong});
          success                                                                        *= !initializes(invalid);
        }

        // The governor output may rest at its limits, not outside them.
        for (const auto& [limit, value, valid] : std::vector<std::tuple<Parameters, double, bool>>{{Parameters::Pmax, 1.25, false}, {Parameters::Pmax, 1.5, true}, {Parameters::Pmin, 1.5, true}, {Parameters::Pmin, 1.75, false}})
        {
          auto changed               = governor;
          changed.parameters[limit]  = value;
          success                   *= initializes(makeControllerSystem<ModelT>(changed)) == valid;
        }

        // Without points the governor output is the flow.
        auto direct = governor;
        for (const auto parameter : {Parameters::Gv1, Parameters::Gv2, Parameters::Gv3, Parameters::Gv4, Parameters::Gv5, Parameters::Gv6, Parameters::Pgv1, Parameters::Pgv2, Parameters::Pgv3, Parameters::Pgv4, Parameters::Pgv5, Parameters::Pgv6})
        {
          direct.parameters.erase(parameter);
        }
        direct.initial_values[InitialValues::pmech_hp]  = constant({6.0});
        direct.initial_values[InitialValues::pmech_lp]  = constant({9.0});
        success                                        *= initializes(makeControllerSystem<ModelT>(direct));

        // A speed deviation inside the deadband has no effect.
        for (const double speed : {0.25, -0.25})
        {
          auto quiet                                  = governor;
          quiet.initial_values[InitialValues::speed]  = constant({speed});
          quiet.initial_values[InitialValues::pref]   = constant({1.75});
          success                                    *= initializes(makeControllerSystem<ModelT>(quiet));
        }

        // Small unequal rate limits leave an error at rest, which does not reach the flow on a flat part of the curve.
        auto slow                                     = governor;
        slow.parameters[Parameters::Uo]               = 0.05;
        slow.parameters[Parameters::Uc]               = -0.1;
        slow.parameters[Parameters::Pgv3]             = 0.5;
        slow.initial_values[InitialValues::pmech_hp]  = constant({2.0});
        slow.initial_values[InitialValues::pmech_lp]  = constant({3.0});
        success                                      *= initializes(makeControllerSystem<ModelT>(slow));

        return success.report(__func__);
      }

      /// Every documented equation, output and monitor, evaluated by hand at one state and at the limits, and the derivatives.
      TestOutcome equations()
      {
        TestStatus success = true;

        auto governor = makeIeeeg1Data();
        monitorAll(governor);
        success *= outputsMatch<ModelT>(governor, {{Outputs::pmech_hp, {11}}, {Outputs::pmech_lp, {12}}});

        SystemT system(makeControllerSystem<ModelT>(governor));
        success *= system.allocate() == 0;

        const std::vector<double> f{
            -1.5,   // -2 + 0.5
            -1.0,   // -1.5 + (3 * 1.5 + 0.5) / 10
            -2.5,   // -2.75 + (2.75 - 0.75) / 8
            -4.25,  // -2.25 + (0.75 - 3.75) / 1.5
            -1.25,  // -3.25 + (3.75 + 1.25) / 2.5
            -4.75,  // -4 + (-1.25 - 3.25) / 6
            1.0,    // -1.5 + 2.5
            2.75,   // 0.75 - 0.5 + 0.5 * (3 * 1.5 + 0.5)
            -3.25,  // -3.5 - 0.75 + 2 + 0.75 - 1.75
            0.375,  // -0.5 + 3.5 / 4
            -1.125, // -2.75 + 0.5 + 1.5 * 0.75
            11.625, // -0.25 + 2 * (0.25 * 0.75 + 1.25 * 3.75 + 0.125 * -1.25 + 0.375 * 3.25)
            7.75,   // -1.25 + 2 * (1.125 * 0.75 + 0.75 * 3.75 + 0.625 * -1.25 + 0.5 * 3.25)
        };
        success *= matches("f", evaluateController(system, "Ieeeg1_GOV1", {2.5, -1.5, 4.0}, {1.75, -0.5, 0.75, 3.75, -1.25, 3.25, 1.5, -0.75, 3.5, 0.5, 2.75, 0.25, 1.25}, {2.0, 1.5, 2.75, 2.25, 3.25, 4.0}), f);
        success *= monitorsMatch(system, 0.0, "t,Ieeeg1_GOV1_pmech_hp,Ieeeg1_GOV1_pmech_lp,Ieeeg1_GOV1_pgv,"
                                              "Ieeeg1_GOV1_leadlag,Ieeeg1_GOV1_bowl,Ieeeg1_GOV1_reheater,Ieeeg1_GOV1_crossover,"
                                              "Ieeeg1_GOV1_double_reheat",
                                 {0.0, 0.25, 1.25, 1.75, -0.5, 0.75, 3.75, -1.25, 3.25});

        // The governor output moves up to its limits and not beyond them.
        for (const auto& [rg, pgv, expected] : std::vector<std::array<double, 3>>{{2.0, 3.0, 2.0}, {2.0, 4.0, 0.0}, {-2.0, 0.0, -2.0}, {-2.0, -1.0, 0.0}})
        {
          std::vector<double> y(13, 0.0);
          y[0]     = pgv;
          y[9]     = rg;
          success *= isEqual(evaluateController(system, "Ieeeg1_GOV1", {0.0, 0.0, 0.0}, y, {})[0], expected);
        }

        // A speed deviation inside the deadband has no effect.
        for (const auto& [speed, expected] : std::vector<std::pair<double, double>>{{1.375, 1.375}, {0.375, 0.0}, {-0.375, 0.0}, {-1.375, -1.375}})
        {
          success *= isEqual(evaluateController(system, "Ieeeg1_GOV1", {speed, 0.0, 0.0}, std::vector<double>(13, 0.0), {})[6], expected);
        }

        // The rate of the governor output is limited.
        for (const auto& [eg, expected] : std::vector<std::pair<double, double>>{{5.0, 1.25}, {9.0, 1.75}, {1.0, 0.25}, {-3.0, -0.25}})
        {
          std::vector<double> y(13, 0.0);
          y[8]     = eg;
          success *= isEqual(evaluateController(system, "Ieeeg1_GOV1", {0.0, 0.0, 0.0}, y, {})[9], expected);
        }

        success *= jacobianMatchesResidual(system, 1.0e-6);

        return success.report(__func__);
      }

      /// Without points of the curve the flow is the governor output.
      TestOutcome directFlow()
      {
        TestStatus success = true;

        auto governor = makeIeeeg1Data();
        for (const auto parameter : {Parameters::Gv1, Parameters::Gv2, Parameters::Gv3, Parameters::Gv4, Parameters::Gv5, Parameters::Gv6, Parameters::Pgv1, Parameters::Pgv2, Parameters::Pgv3, Parameters::Pgv4, Parameters::Pgv5, Parameters::Pgv6})
        {
          governor.parameters.erase(parameter);
        }

        SystemT system(makeControllerSystem<ModelT>(governor));
        success *= system.allocate() == 0;

        std::vector<double> y(13, 0.0);
        y[0]     = 2.5;
        success *= isEqual(evaluateController(system, "Ieeeg1_GOV1", {0.0, 0.0, 0.0}, y, {})[10], 2.5);
        success *= jacobianMatchesResidual(system, 1.0e-6);

        return success.report(__func__);
      }

      /// The states are differential, and tolerances are per unit.
      TestOutcome solverSettings()
      {
        TestStatus success = true;

        SystemT system(makeControllerSystem<ModelT>(makeIeeeg1Data()));
        success *= system.allocate() == 0;

        success *= system.tagDifferentiable() == 0;
        success *= controllerTags(system, "Ieeeg1_GOV1") == std::vector<bool>{true, true, true, true, true, true, false, false, false, false, false, false, false};

        success *= system.setAbsoluteTolerance(0.001) == 0;
        success *= matches("tolerance", system.getComponent("Ieeeg1_GOV1")->absoluteTolerance(), std::vector<double>(13, 0.001));

        return success.report(__func__);
      }

    private:
      /// Turbine with a governor output of 1.5 on a curve through (1, 0.5) and (3, 3.5), and a speed deviation of 2, on a rating of twice the system base
      static Ieeeg1DataT makeIeeeg1Data()
      {
        Ieeeg1DataT data;
        data.device_class          = "Ieeeg1";
        data.disambiguation_string = "GOV1";
        data.parameters            = {{Parameters::Trate, 2.0},
                                      {Parameters::K, 3.0},
                                      {Parameters::T1, 10.0},
                                      {Parameters::T2, 5.0},
                                      {Parameters::T3, 4.0},
                                      {Parameters::Uo, 1.75},
                                      {Parameters::Uc, -0.25},
                                      {Parameters::Pmax, 3.5},
                                      {Parameters::Pmin, -0.5},
                                      {Parameters::T4, 8.0},
                                      {Parameters::K1, 0.25},
                                      {Parameters::K2, 1.125},
                                      {Parameters::T5, 1.5},
                                      {Parameters::K3, 1.25},
                                      {Parameters::K4, 0.75},
                                      {Parameters::T6, 2.5},
                                      {Parameters::K5, 0.125},
                                      {Parameters::K6, 0.625},
                                      {Parameters::T7, 6.0},
                                      {Parameters::K7, 0.375},
                                      {Parameters::K8, 0.5},
                                      {Parameters::db1, 0.875},
                                      {Parameters::Gv1, -1.0},
                                      {Parameters::Gv2, 1.0},
                                      {Parameters::Gv3, 3.0},
                                      {Parameters::Gv4, 5.0},
                                      {Parameters::Gv5, 6.0},
                                      {Parameters::Gv6, 8.0},
                                      {Parameters::Pgv1, 0.25},
                                      {Parameters::Pgv2, 0.5},
                                      {Parameters::Pgv3, 3.5},
                                      {Parameters::Pgv4, 4.0},
                                      {Parameters::Pgv5, 4.5},
                                      {Parameters::Pgv6, 5.5}};
        data.signal_outputs        = {{Outputs::pmech_hp, 3}, {Outputs::pmech_lp, 4}};
        data.initial_values        = {{InitialValues::speed, constant({2.0})},
                                      {InitialValues::pref, constant({13.75})},
                                      {InitialValues::paux, constant({1.25})},
                                      {InitialValues::pmech_hp, constant({5.0})},
                                      {InitialValues::pmech_lp, constant({7.5})}};
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
