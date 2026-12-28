/**
 * @file ReecaTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT REECA electrical controller.
 */

#pragma once

#include <cmath>
#include <limits>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include <GridKit/Model/EMT/Component/Controller/Reeca/Reeca.hpp>

#include "ControllerTestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class ReecaTests
    {
      using ModelT        = EMT::Reeca<double, size_t>;
      using ReecaDataT    = ModelT::ModelDataT;
      using Parameters    = ReecaDataT::Parameters;
      using Outputs       = ReecaDataT::SignalOutputs;
      using InitialValues = ReecaDataT::InitialValues;

    public:
      /// Each documented condition on the parameters and the signals is enforced.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto controller  = makeReecaData();
        success               *= !rejects(makeControllerSystem<ModelT>(controller));

        for (const auto& [parameter, value] : std::vector<std::pair<Parameters, double>>{{Parameters::mva, 0.0},
                                                                                         {Parameters::Vref0, 0.0},
                                                                                         {Parameters::Vdip, 3.75},
                                                                                         {Parameters::dbd1, 0.5},
                                                                                         {Parameters::dbd2, -0.5},
                                                                                         {Parameters::kqv, -0.5},
                                                                                         {Parameters::Iql1, 3.5},
                                                                                         {Parameters::Qmin, 4.5},
                                                                                         {Parameters::Kqp, -0.5},
                                                                                         {Parameters::Kqi, -0.5},
                                                                                         {Parameters::Vmin, 5.25},
                                                                                         {Parameters::Kvp, -0.5},
                                                                                         {Parameters::Kvi, -0.5},
                                                                                         {Parameters::dPmax, 0.0},
                                                                                         {Parameters::dPmin, 0.0},
                                                                                         {Parameters::Pmin, 9.0},
                                                                                         {Parameters::Imax, 0.0},
                                                                                         {Parameters::Thld, 0.5},
                                                                                         {Parameters::Thld2, 0.5},
                                                                                         {Parameters::Vq2, 0.5},
                                                                                         {Parameters::Vq3, 2.5},
                                                                                         {Parameters::Vq4, 4.75},
                                                                                         {Parameters::Vp2, 0.25},
                                                                                         {Parameters::Vp3, 4.25},
                                                                                         {Parameters::Vp4, 5.5},
                                                                                         {Parameters::Iq1, -0.5},
                                                                                         {Parameters::Ip4, -0.5}})
        {
          auto invalid                   = controller;
          invalid.parameters[parameter]  = value;
          success                       *= rejects(makeControllerSystem<ModelT>(invalid));
        }

        // Zero is raised to the floor of the time constants.
        for (const auto parameter : {Parameters::Trv, Parameters::Tp, Parameters::Tiq, Parameters::Tpord})
        {
          auto changed                   = controller;
          changed.parameters[parameter]  = 0.0;
          success                       *= initializes(makeControllerSystem<ModelT>(changed));
          changed.parameters[parameter]  = -0.5;
          success                       *= rejects(makeControllerSystem<ModelT>(changed));
        }

        // The terminal voltage is required.
        auto invalid = makeControllerSystem<ModelT>(controller);
        invalid.device.back().signal_inputs.erase("vt");
        success *= rejects(invalid);

        return success.report(__func__);
      }

      /// The current commands set the integrators and the current limits, and the errors are zero.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        const auto controller = makeReecaData();

        SystemT system(makeControllerSystem<ModelT>(controller));
        success *= system.allocate() == 0;
        system.y().setToConst(1.0);
        system.yp().setToConst(1.0);
        success *= system.initialize() == 0;

        const auto* component  = system.getComponent("Reeca_EC1");
        success               *= matches("y", component->y(), {1.75, 2.0, 1.75, -4.0, 0.0, 4.375, 1.75, 1.0, 1.5, 2.25, 0.0, 1.75, 0.0, 0.0, CAPACITY, 4.625, 4.0, -4.0, -2.5, -5.0, 5.0});
        success               *= matches("yp", component->yp(), std::vector<double>(21, 0.0));

        // Inputs that the case leaves out keep their initial values.
        auto data                         = makeControllerSystem<ModelT>(controller);
        data.device.back().signal_inputs  = {{"vt", 0}};
        success                          *= initializes(data);

        // Each value must agree with the others.
        for (const auto& [value, wrong] : std::vector<std::pair<InitialValues, double>>{{InitialValues::vt, 2.75}, {InitialValues::qgen, 5.5}, {InitialValues::qext, 5.5}, {InitialValues::pref, 9.0}, {InitialValues::speed, 1.25}, {InitialValues::iqcmd, 15.0}, {InitialValues::ipcmd, 6.0}})
        {
          auto              invalid = data;
          auto&             device  = invalid.device.back();
          const std::string key(Utilities::enum_name(value));
          device.initial_values[key]  = constant({wrong});
          success                    *= device.signal_inputs.contains(key) ? rejects(invalid) : !initializes(invalid);
        }

        // The voltage and the active-power order may rest at their limits, not outside them, and the reactive power between its limits.
        for (const auto& [limit, value, valid] : std::vector<std::tuple<Parameters, double, bool>>{{Parameters::Vmax, 1.5, false}, {Parameters::Vmax, 1.75, true}, {Parameters::Vmax, 1.753, true}, {Parameters::Vmin, 1.75, true}, {Parameters::Vmin, 2.0, false}, {Parameters::Pmax, 4.125, false}, {Parameters::Pmax, 4.375, true}, {Parameters::Pmin, 4.375, true}, {Parameters::Pmin, 4.625, false}, {Parameters::Qmax, 2.0, false}, {Parameters::Qmin, 2.5, false}})
        {
          auto changed               = controller;
          changed.parameters[limit]  = value;
          success                   *= initializes(makeControllerSystem<ModelT>(changed)) == valid;
        }

        // The other selections take a voltage, a reactive power or the other priority.
        for (const auto& [selection, enabled, qext] : std::vector<std::tuple<Parameters, bool, double>>{{Parameters::VFlag, false, 0.5}, {Parameters::QFlag, false, -14.0}, {Parameters::Pqflag, true, 4.5}})
        {
          auto changed                                 = controller;
          changed.parameters[selection]                = enabled;
          changed.initial_values[InitialValues::qext]  = constant({qext});
          success                                     *= initializes(makeControllerSystem<ModelT>(changed));
        }

        // The power-factor angle gives the reactive power, also where the case leaves it out.
        auto changed                                   = controller;
        changed.parameters[Parameters::QFlag]          = false;
        changed.parameters[Parameters::PfFlag]         = true;
        changed.initial_values[InitialValues::pfaref]  = constant({std::atan(-3.5)});
        changed.initial_values[InitialValues::qgen]    = constant({5.5});
        data                                           = makeControllerSystem<ModelT>(changed);
        data.device.back().signal_inputs               = {{"vt", 0}};
        success                                       *= initializes(data);

        // Without a voltage reference there is no injection.
        changed                               = controller;
        changed.parameters[Parameters::QFlag] = false;
        changed.parameters.erase(Parameters::Vref0);
        changed.initial_values[InitialValues::qext]  = constant({-8.75});
        success                                     *= initializes(makeControllerSystem<ModelT>(changed));

        // The injection may be at its limit.
        changed                                       = controller;
        changed.parameters[Parameters::Vref0]         = 10.0;
        changed.initial_values[InitialValues::iqcmd]  = constant({-2.0});
        success                                      *= initializes(makeControllerSystem<ModelT>(changed));

        // Without the speed, the active-power order is its reference.
        changed                                       = controller;
        changed.parameters[Parameters::Pflag]         = false;
        changed.initial_values[InitialValues::ipcmd]  = constant({4.0});
        success                                      *= initializes(makeControllerSystem<ModelT>(changed));

        // At its limit the reactive current needs an injection.
        changed                                       = controller;
        changed.initial_values[InitialValues::iqcmd]  = constant({9.25});
        success                                      *= initializes(makeControllerSystem<ModelT>(changed));

        // During a voltage dip an error of the reactive power or of the voltage may remain.
        for (const auto& [selection, qext, error] : std::vector<std::tuple<bool, double, double>>{{true, 5.5, 0.0}, {false, 1.0, 0.5}})
        {
          changed                                     = controller;
          changed.parameters[Parameters::Vdip]        = 2.25;
          changed.parameters[Parameters::VFlag]       = selection;
          changed.initial_values[InitialValues::qext] = constant({qext});

          SystemT dip(makeControllerSystem<ModelT>(changed));
          success *= dip.allocate() == 0 && dip.initialize() == 0;
          success *= isEqual(dip.getComponent("Reeca_EC1")->y().getData()[12], error);
        }

        return success.report(__func__);
      }

      /// Every documented equation, output and monitor, evaluated by hand at one state and at the limits, and the derivatives.
      TestOutcome equations()
      {
        TestStatus success = true;

        auto controller = makeReecaData();
        monitorAll(controller);
        success *= outputsMatch<ModelT>(controller, {{Outputs::iqcmd, {19}}, {Outputs::ipcmd, {20}}});

        SystemT system(makeControllerSystem<ModelT>(controller));
        success *= system.allocate() == 0;

        // The integrators act on 1.25 and -1.
        const std::vector<double> f{
            -0.625, // -0.75 + (3 - 1.75) / 10
            -2.0,   // -2.25 + (1.25 + 2.75) / 16
            -8.75,  // -2 - 2 * 4.5 * 0.75
            8.5,    // -3.5 - 2 * 4 * -1.5
            -2.5,
            -12.5,  // -1.5 - 2 * 5.5
            1.25,   // -0.5 + 1.75
            3.0,    // 2 + 1
            6.25,   // 4.75 + 2 * (3.25 - 1.75 - 0.75)
            0.375,  // -1.5 + 1.875
            2.5,    // -0.75 + 1.5 + 1.75
            2.5,    // 1.25 + 1.25
            -1.5,   // 1.5 - 1.25 - 1.75
            -6.125, // -5.5 - 0.625
            36.0 / std::sqrt(36.0 + 1.0 / (MU * MU)) + 2.25,
            0.375, // -4.25 + 2.75 + 1.5 * 1.25
            -7.0,  // -4.75 - 2.25
            4.0,   // 5 - 1
            -13.0, // -3.25 - 5 - 4.75
            0.75,  // -2.5 + 3.25
            2.0,   // 1.5 + 0.25 / 0.5
        };
        success *= matches("f", evaluateController(system, "Reeca_EC1", INPUTS, Y, YP), f);
        success *= monitorsMatch(system, 0.0, "t,Reeca_EC1_iqcmd,Reeca_EC1_ipcmd,Reeca_EC1_vmeas,"
                                              "Reeca_EC1_pmeas",
                                 {0.0, 5.0, -3.0, 1.75, -2.75});

        // Each row that one internal variable drives into its limits or its deadband
        for (const auto& [row, variable, value, expected] : std::vector<std::tuple<size_t, size_t, double, double>>{{8, 0, 3.0, 0.0},
                                                                                                                    {8, 0, 3.5, 0.0},
                                                                                                                    {8, 0, 1.5, 2.0},
                                                                                                                    {8, 0, 1.0, 2.5},
                                                                                                                    {8, 0, 4.75, -1.5},
                                                                                                                    {8, 0, 5.25, -2.0},
                                                                                                                    {10, 9, 3.0, 3.0},
                                                                                                                    {10, 9, 4.0, 3.5},
                                                                                                                    {10, 9, -1.25, -1.25},
                                                                                                                    {10, 9, -2.25, -1.75},
                                                                                                                    {11, 2, 3.75, 3.75},
                                                                                                                    {11, 2, 4.75, 4.25},
                                                                                                                    {11, 2, 0.25, 0.25},
                                                                                                                    {11, 2, -0.75, -0.25},
                                                                                                                    {13, 5, -1.375, 2.75},
                                                                                                                    {13, 5, -4.125, 5.5},
                                                                                                                    {13, 5, 0.875, -1.75},
                                                                                                                    {13, 5, 2.625, -3.5},
                                                                                                                    {17, 3, 3.5, 3.5},
                                                                                                                    {17, 3, 4.5, 4.0},
                                                                                                                    {17, 3, -3.5, -3.5},
                                                                                                                    {17, 3, -4.5, -4.0},
                                                                                                                    {19, 18, 3.5, 3.5},
                                                                                                                    {19, 18, 4.5, 4.0},
                                                                                                                    {19, 18, -3.5, -3.5},
                                                                                                                    {19, 18, -4.5, -4.0},
                                                                                                                    {20, 5, 5.0, 2.5},
                                                                                                                    {20, 5, 7.0, 3.0},
                                                                                                                    {20, 5, 1.0, 0.5},
                                                                                                                    {20, 5, -1.0, 0.0},
                                                                                                                    {15, 0, 0.0, -1.25},
                                                                                                                    {15, 0, 1.5, 0.25},
                                                                                                                    {15, 0, 3.625, 1.875},
                                                                                                                    {15, 0, 5.875, -0.125},
                                                                                                                    {15, 0, 7.5, -2.25},
                                                                                                                    {16, 0, -0.25, 0.25},
                                                                                                                    {16, 0, 2.25, 1.25},
                                                                                                                    {16, 0, 4.875, 1.375},
                                                                                                                    {16, 0, 6.375, -0.125},
                                                                                                                    {16, 0, 7.75, -0.75}})
        {
          std::vector<double> y(21, 0.0);
          y[6]         = 2.0;
          y[7]         = 1.0;
          y[14]        = 7.0;
          y[15]        = 4.0;
          y[16]        = 3.0;
          y[variable]  = value;
          success     *= isEqual(evaluateController(system, "Reeca_EC1", std::vector<double>(7, 0.0), y, {})[row], expected);
        }

        // The integrators and the active-power order move up to their limits and not beyond them.
        for (const auto& [row, error, value, state, expected] : std::vector<std::tuple<size_t, size_t, double, double, double>>{{2, 10, 2.0, -8.25, 9.0},
                                                                                                                                {2, 10, 2.0, -7.25, 0.0},
                                                                                                                                {2, 10, -2.0, 12.25, -9.0},
                                                                                                                                {2, 10, -2.0, 11.25, 0.0},
                                                                                                                                {3, 12, 2.0, 0.5, 8.0},
                                                                                                                                {3, 12, 2.0, 1.5, 0.0},
                                                                                                                                {3, 12, -2.0, -0.5, -8.0},
                                                                                                                                {3, 12, -2.0, -1.5, 0.0},
                                                                                                                                {5, 13, 2.0, 7.5, 2.0},
                                                                                                                                {5, 13, 2.0, 8.5, 0.0},
                                                                                                                                {5, 13, -2.0, -0.5, -2.0},
                                                                                                                                {5, 13, -2.0, -1.5, 0.0}})
        {
          std::vector<double> y(21, 0.0);
          y[7]      = 1.0;
          y[15]     = 4.0;
          y[error]  = value;
          y[row]    = state;
          success  *= isEqual(evaluateController(system, "Reeca_EC1", std::vector<double>(7, 0.0), y, {})[row], expected);
        }

        // A current limit may be small, a negative trial value of it leaves no current, and the measured voltage has a floor.
        for (const auto& [row, variable, value, expected] : std::vector<std::tuple<size_t, size_t, double, double>>{{17, 15, 0.5, 0.5},
                                                                                                                    {17, 15, -0.5, 0.0},
                                                                                                                    {19, 15, 0.5, 0.5},
                                                                                                                    {19, 15, -0.5, 0.0},
                                                                                                                    {20, 16, 0.5, 0.5},
                                                                                                                    {20, 16, -0.5, 0.0},
                                                                                                                    {6, 0, -0.5, -1.99}})
        {
          std::vector<double> y(21, 0.0);
          y[3]         = 1.5;
          y[5]         = 3.0;
          y[6]         = 2.0;
          y[18]        = 1.5;
          y[variable]  = value;
          success     *= isEqual(evaluateController(system, "Reeca_EC1", std::vector<double>(7, 0.0), y, {})[row], expected);
        }

        // On the current circle, the smooth square root leaves 50 epsilon.
        std::vector<double> circle(21, 0.0);
        circle[19]  = 13.0;
        success    *= isEqual(evaluateController(system, "Reeca_EC1", std::vector<double>(7, 0.0), circle, {})[14], 50.0 * std::numeric_limits<double>::epsilon());

        // The voltage leaves its band.
        for (const auto& [row, input, value, expected] : std::vector<std::tuple<size_t, size_t, double, double>>{{7, 0, -0.25, 0.0},
                                                                                                                 {7, 0, 0.75, 1.0},
                                                                                                                 {7, 0, 3.25, 1.0},
                                                                                                                 {7, 0, 4.25, 0.0}})
        {
          std::vector<double> inputs(7, 0.0);
          inputs[input]  = value;
          success       *= isEqual(evaluateController(system, "Reeca_EC1", inputs, std::vector<double>(21, 0.0), {})[row], expected);
        }

        success *= jacobianMatchesResidual(system, 1.0e-6);

        return success.report(__func__);
      }

      /// The flags select the reactive path, its reference, the speed and the priority of the currents.
      TestOutcome selections()
      {
        TestStatus success = true;

        SystemT original(makeControllerSystem<ModelT>(makeReecaData()));
        success *= original.allocate() == 0;

        // Only the rows below differ from those of the original.
        const auto f = evaluateController(original, "Reeca_EC1", INPUTS, Y, YP);

        // Voltage reference, inside and outside its limits
        {
          auto controller                          = makeReecaData();
          controller.parameters[Parameters::VFlag] = false;
          SystemT system(makeControllerSystem<ModelT>(controller));
          success *= system.allocate() == 0;

          auto expected  = f;
          expected[2]    = -2.0;
          expected[9]    = -1.5;
          expected[12]   = 4.0; // 1.5 + 4.25 - 1.75
          success       *= matches("f", evaluateController(system, "Reeca_EC1", INPUTS, Y, YP), expected);
          success       *= jacobianMatchesResidual(system, 1.0e-6);
        }

        {
          auto controller                          = makeReecaData();
          controller.parameters[Parameters::VFlag] = false;
          SystemT system(makeControllerSystem<ModelT>(controller));
          success *= system.allocate() == 0;

          auto inputs    = INPUTS;
          inputs[3]      = 2.0;
          auto expected  = f;
          expected[2]    = -2.0;
          expected[9]    = -1.5;
          expected[12]   = 3.0; // 1.5 + 2.0 + 1.25 - 1.75
          success       *= matches("f", evaluateController(system, "Reeca_EC1", inputs, Y, YP), expected);
          success       *= jacobianMatchesResidual(system, 1.0e-6);
        }

        {
          auto controller                          = makeReecaData();
          controller.parameters[Parameters::VFlag] = false;
          SystemT system(makeControllerSystem<ModelT>(controller));
          success *= system.allocate() == 0;

          auto inputs    = INPUTS;
          inputs[3]      = -2.0;
          auto expected  = f;
          expected[2]    = -2.0;
          expected[9]    = -1.5;
          expected[12]   = -0.5; // 1.5 - 0.25 - 1.75
          success       *= matches("f", evaluateController(system, "Reeca_EC1", inputs, Y, YP), expected);
          success       *= jacobianMatchesResidual(system, 1.0e-6);
        }

        // Reactive-current lag at a power-factor angle, whose tangent is 0.5, and no speed
        {
          auto controller                           = makeReecaData();
          controller.parameters[Parameters::QFlag]  = false;
          controller.parameters[Parameters::PfFlag] = true;
          controller.parameters[Parameters::Pflag]  = false;
          SystemT system(makeControllerSystem<ModelT>(controller));
          success *= system.allocate() == 0;

          auto inputs    = INPUTS;
          inputs[4]      = std::atan(0.5);
          auto expected  = f;
          expected[2]    = -2.0;
          expected[3]    = -3.5;
          expected[4]    = -1.0;   // -2.5 - 2 * (1.5 / 0.5 - 5.25) / 3
          expected[9]    = -2.875; // -1.5 - 2.75 * 0.5
          expected[12]   = 1.5;
          expected[13]   = -6.5;  // -5.5 - 1
          expected[18]   = -2.75; // -3.25 + 5.25 - 4.75
          success       *= matches("f", evaluateController(system, "Reeca_EC1", inputs, Y, YP), expected);
          success       *= jacobianMatchesResidual(system, 1.0e-6);
        }

        // Priority of the active current
        {
          auto controller                           = makeReecaData();
          controller.parameters[Parameters::Pqflag] = true;
          SystemT system(makeControllerSystem<ModelT>(controller));
          success *= system.allocate() == 0;

          auto expected  = f;
          expected[14]   = 40.0 / std::sqrt(40.0 + 1.0 / (MU * MU)) + 2.25;
          expected[15]   = -6.5;  // -4.25 - 2.25
          expected[16]   = -0.75; // -4.75 + 3.25 + 0.5 * 1.5
          success       *= matches("f", evaluateController(system, "Reeca_EC1", INPUTS, Y, YP), expected);
          success       *= jacobianMatchesResidual(system, 1.0e-6);
        }

        return success.report(__func__);
      }

      /// Without points of its limit only the circle limits a current.
      TestOutcome withoutPoints()
      {
        TestStatus success = true;

        for (const auto& [points, row, limit] : std::vector<std::tuple<std::vector<Parameters>, size_t, double>>{{{Parameters::Vq1, Parameters::Vq2, Parameters::Vq3, Parameters::Vq4, Parameters::Iq1, Parameters::Iq2, Parameters::Iq3, Parameters::Iq4}, 15, 6.5}, {{Parameters::Vp1, Parameters::Vp2, Parameters::Vp3, Parameters::Vp4, Parameters::Ip1, Parameters::Ip2, Parameters::Ip3, Parameters::Ip4}, 16, 6.0}})
        {
          auto controller = makeReecaData();
          for (const auto point : points)
          {
            controller.parameters.erase(point);
          }
          SystemT system(makeControllerSystem<ModelT>(controller));
          success *= system.allocate() == 0;

          std::vector<double> y(21, 0.0);
          y[14]    = 6.0;
          success *= isEqual(evaluateController(system, "Reeca_EC1", std::vector<double>(7, 0.0), y, {})[row], limit);
          success *= jacobianMatchesResidual(system, 1.0e-6);
        }

        return success.report(__func__);
      }

      /// The states are differential, and tolerances are per unit.
      TestOutcome solverSettings()
      {
        TestStatus success = true;

        SystemT system(makeControllerSystem<ModelT>(makeReecaData()));
        success *= system.allocate() == 0;

        success *= system.tagDifferentiable() == 0;
        success *= controllerTags(system, "Reeca_EC1") == std::vector<bool>{true, true, true, true, true, true, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false};

        success *= system.setAbsoluteTolerance(0.001) == 0;
        success *= matches("tolerance", system.getComponent("Reeca_EC1")->absoluteTolerance(), std::vector<double>(21, 0.001));

        return success.report(__func__);
      }

    private:
      static constexpr double MU = Math::MU<double>;

      /// Current beside one of 2.5 on a circle of 6.5, by the documented smooth square root
      static inline const double CAPACITY = 36.0 / std::sqrt(36.0 + 1.0 / (MU * MU));

      /// State at which the equations are evaluated
      static inline const std::vector<double> INPUTS{3.0, 2.5, -3.5, 3.75, 2.25, -0.5, -0.75};
      static inline const std::vector<double> Y{1.75, -2.75, -3.25, 1.25, 5.25, 0.25, 0.5, -2.0, -4.75, 1.5, 0.75, -1.25, -1.5, 5.5, -2.25, 4.25, 4.75, -5.0, 3.25, 5.0, -3.0};
      static inline const std::vector<double> YP{0.75, 2.25, 2.0, 3.5, 2.5, 1.5};

      /// Controller at a voltage of 1.75 with current commands of -2.5 and 2.5 and an injection of 1.5, on a rating of twice the system base
      static ReecaDataT makeReecaData()
      {
        ReecaDataT data;
        data.device_class          = "Reeca";
        data.disambiguation_string = "EC1";
        data.parameters            = {{Parameters::mva, 2.0},
                                      {Parameters::PfFlag, false},
                                      {Parameters::VFlag, true},
                                      {Parameters::QFlag, true},
                                      {Parameters::Pflag, true},
                                      {Parameters::Pqflag, false},
                                      {Parameters::Trv, 10.0},
                                      {Parameters::Tp, 16.0},
                                      {Parameters::Vref0, 3.25},
                                      {Parameters::Vref1, 1.25},
                                      {Parameters::Vdip, 0.25},
                                      {Parameters::Vup, 3.75},
                                      {Parameters::dbd1, -0.75},
                                      {Parameters::dbd2, 0.75},
                                      {Parameters::kqv, 2.0},
                                      {Parameters::Iql1, -2.0},
                                      {Parameters::Iqh1, 2.5},
                                      {Parameters::Qmax, 3.5},
                                      {Parameters::Qmin, -1.75},
                                      {Parameters::Kqp, 6.0},
                                      {Parameters::Kqi, 4.5},
                                      {Parameters::Vmax, 4.25},
                                      {Parameters::Vmin, -0.25},
                                      {Parameters::Kvp, 1.5},
                                      {Parameters::Kvi, 4.0},
                                      {Parameters::Tiq, 3.0},
                                      {Parameters::Tpord, 0.5},
                                      {Parameters::dPmax, 5.5},
                                      {Parameters::dPmin, -3.5},
                                      {Parameters::Pmax, 8.0},
                                      {Parameters::Pmin, -1.0},
                                      {Parameters::Imax, 6.5},
                                      {Parameters::Vq1, 0.5},
                                      {Parameters::Iq1, 2.75},
                                      {Parameters::Vq2, 2.5},
                                      {Parameters::Iq2, 5.75},
                                      {Parameters::Vq3, 4.75},
                                      {Parameters::Iq3, 6.0},
                                      {Parameters::Vq4, 7.0},
                                      {Parameters::Iq4, 1.75},
                                      {Parameters::Vp1, 0.25},
                                      {Parameters::Ip1, 3.25},
                                      {Parameters::Vp2, 4.25},
                                      {Parameters::Ip2, 5.25},
                                      {Parameters::Vp3, 5.5},
                                      {Parameters::Ip3, 3.5},
                                      {Parameters::Vp4, 7.25},
                                      {Parameters::Ip4, 2.25}};
        data.signal_outputs        = {{Outputs::iqcmd, 7}, {Outputs::ipcmd, 8}};
        data.initial_values        = {{InitialValues::vt, constant({1.75})},
                                      {InitialValues::pe, constant({4.0})},
                                      {InitialValues::qgen, constant({4.5})},
                                      {InitialValues::qext, constant({4.5})},
                                      {InitialValues::pfaref, constant({0.5})},
                                      {InitialValues::pref, constant({7.0})},
                                      {InitialValues::speed, constant({0.25})},
                                      {InitialValues::iqcmd, constant({-5.0})},
                                      {InitialValues::ipcmd, constant({5.0})}};
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
