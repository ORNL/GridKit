/**
 * @file ReecbTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT REECB electrical controller.
 */

#pragma once

#include <cmath>
#include <limits>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include <GridKit/Model/EMT/Component/Controller/Reecb/Reecb.hpp>

#include "ControllerTestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class ReecbTests
    {
      using ModelT        = EMT::Reecb<double, size_t>;
      using ReecbDataT    = ModelT::ModelDataT;
      using Parameters    = ReecbDataT::Parameters;
      using Outputs       = ReecbDataT::SignalOutputs;
      using InitialValues = ReecbDataT::InitialValues;

    public:
      /// Each documented condition on the parameters and the signals is enforced.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto controller  = makeReecbData();
        success               *= !rejects(makeControllerSystem<ModelT>(controller));

        for (const auto& [parameter, value] : std::vector<std::pair<Parameters, double>>{{Parameters::mva, 0.0},
                                                                                         {Parameters::Vref0, 0.0},
                                                                                         {Parameters::Vdip, 2.75},
                                                                                         {Parameters::dbd1, 0.5},
                                                                                         {Parameters::dbd2, -0.5},
                                                                                         {Parameters::kqv, -0.5},
                                                                                         {Parameters::Iql1, 2.5},
                                                                                         {Parameters::Qmin, 3.5},
                                                                                         {Parameters::Kqp, -0.5},
                                                                                         {Parameters::Kqi, -0.5},
                                                                                         {Parameters::Vmin, 4.75},
                                                                                         {Parameters::Kvp, -0.5},
                                                                                         {Parameters::Kvi, -0.5},
                                                                                         {Parameters::dPmax, 0.0},
                                                                                         {Parameters::dPmin, 0.0},
                                                                                         {Parameters::Pmin, 8.0},
                                                                                         {Parameters::Imax, 0.0}})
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

        const auto controller = makeReecbData();

        SystemT system(makeControllerSystem<ModelT>(controller));
        success *= system.allocate() == 0;
        system.y().setToConst(1.0);
        system.yp().setToConst(1.0);
        success *= system.initialize() == 0;

        const auto* component  = system.getComponent("Reecb_EC1");
        success               *= matches("y", component->y(), {2.0, 1.25, 2.0, -3.125, 0.0, 5.0, 2.0, 1.0, 0.625, 1.75, 0.0, 2.0, 0.0, 0.0, CAPACITY, 6.5, CAPACITY, -3.125, -2.5, -5.0, 5.0});
        success               *= matches("yp", component->yp(), std::vector<double>(21, 0.0));

        // Inputs that the case leaves out keep their initial values.
        auto data                         = makeControllerSystem<ModelT>(controller);
        data.device.back().signal_inputs  = {{"vt", 0}};
        success                          *= initializes(data);

        // Each value must agree with the others.
        for (const auto& [value, wrong] : std::vector<std::pair<InitialValues, double>>{{InitialValues::vt, 3.0}, {InitialValues::qgen, 4.5}, {InitialValues::qext, 4.5}, {InitialValues::pref, 12.0}, {InitialValues::iqcmd, 15.0}, {InitialValues::ipcmd, 6.0}})
        {
          auto              invalid = data;
          auto&             device  = invalid.device.back();
          const std::string key(Utilities::enum_name(value));
          device.initial_values[key]  = constant({wrong});
          success                    *= device.signal_inputs.contains(key) ? rejects(invalid) : !initializes(invalid);
        }

        // The voltage and the active-power order may rest at their limits, not outside them, and the reactive power between its limits.
        for (const auto& [limit, value, valid] : std::vector<std::tuple<Parameters, double, bool>>{{Parameters::Vmax, 1.75, false}, {Parameters::Vmax, 2.0, true}, {Parameters::Vmax, 2.003, true}, {Parameters::Vmin, 2.0, true}, {Parameters::Vmin, 2.25, false}, {Parameters::Pmax, 4.75, false}, {Parameters::Pmax, 5.0, true}, {Parameters::Pmin, 5.0, true}, {Parameters::Pmin, 5.25, false}, {Parameters::Qmax, 1.5, false}, {Parameters::Qmin, 2.0, false}})
        {
          auto changed               = controller;
          changed.parameters[limit]  = value;
          success                   *= initializes(makeControllerSystem<ModelT>(changed)) == valid;
        }

        // The other selections take a voltage, a reactive power or the other priority.
        for (const auto& [selection, enabled, qext] : std::vector<std::tuple<Parameters, bool, double>>{{Parameters::VFlag, false, 2.0}, {Parameters::QFlag, false, -12.5}, {Parameters::Pqflag, true, 3.5}})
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
        changed.initial_values[InitialValues::pfaref]  = constant({std::atan(-5.0)});
        changed.initial_values[InitialValues::qgen]    = constant({4.5});
        data                                           = makeControllerSystem<ModelT>(changed);
        data.device.back().signal_inputs               = {{"vt", 0}};
        success                                       *= initializes(data);

        // Without a voltage reference there is no injection.
        changed                               = controller;
        changed.parameters[Parameters::QFlag] = false;
        changed.parameters.erase(Parameters::Vref0);
        changed.initial_values[InitialValues::qext]  = constant({-10.0});
        success                                     *= initializes(makeControllerSystem<ModelT>(changed));

        // The injection may be at its limit.
        changed                                = controller;
        changed.parameters[Parameters::Vref0]  = 10.0;
        success                               *= initializes(makeControllerSystem<ModelT>(changed));

        // At its limit the reactive current needs an injection.
        changed                                       = controller;
        changed.parameters[Parameters::Pqflag]        = true;
        changed.initial_values[InitialValues::iqcmd]  = constant({2.0 * CAPACITY});
        success                                      *= initializes(makeControllerSystem<ModelT>(changed));

        // During a voltage dip an error of the reactive power or of the voltage may remain.
        for (const auto& [selection, qext, error] : std::vector<std::tuple<bool, double, double>>{{true, 4.5, 0.0}, {false, 2.5, 0.5}})
        {
          changed                                     = controller;
          changed.parameters[Parameters::Vdip]        = 2.5;
          changed.parameters[Parameters::VFlag]       = selection;
          changed.initial_values[InitialValues::qext] = constant({qext});

          SystemT dip(makeControllerSystem<ModelT>(changed));
          success *= dip.allocate() == 0 && dip.initialize() == 0;
          success *= isEqual(dip.getComponent("Reecb_EC1")->y().getData()[12], error);
        }

        return success.report(__func__);
      }

      /// Every documented equation, output and monitor, evaluated by hand at one state and at the limits, and the derivatives.
      TestOutcome equations()
      {
        TestStatus success = true;

        auto controller = makeReecbData();
        monitorAll(controller);
        success *= outputsMatch<ModelT>(controller, {{Outputs::iqcmd, {19}}, {Outputs::ipcmd, {20}}});

        SystemT system(makeControllerSystem<ModelT>(controller));
        success *= system.allocate() == 0;

        // The integrators act on 0.75 and -3.625.
        const std::vector<double> f{
            -4.375, // -4 + (2.25 - 6) / 10
            -3.625, // -3.5 + (2.5 - 4) / 12
            -7.25,  // -2 - 4 * 1.75 * 0.75
            4.0,    // -3 - 4 * 3.5 * -0.5
            -1.5,
            -19.25, // -2.25 - 4 * 4.25
            5.5,    // -0.5 + 6
            5.0,    // 4 + 1
            1.25,   // 2 + 0.5 * (4 - 6 + 0.5)
            1.125,  // -0.25 + 1.375
            -0.125, // -0.75 + 0.25 + 0.375
            4.25,   // 3.5 + 0.75
            -9.0,   // 0.5 - 3.5 - 6
            -4.375, // -4.25 - 0.125
            36.0 / std::sqrt(36.0 + 1.0 / (MU * MU)) + 1.25,
            2.0,    // -4.5 + 6.5
            -7.0,   // -5.75 - 1.25
            -0.375, // 3.25 - 3.625
            -2.5,   // 2.75 - 3.25 - 2
            -0.25,  // 2.5 - 2.75
            1.5,    // -1.5 + 1.5 / 0.5
        };
        success *= matches("f", evaluateController(system, "Reecb_EC1", INPUTS, Y, YP), f);
        success *= monitorsMatch(system, 0.0, "t,Reecb_EC1_iqcmd,Reecb_EC1_ipcmd,Reecb_EC1_vmeas,"
                                              "Reecb_EC1_pmeas",
                                 {0.0, -5.0, 3.0, 6.0, 4.0});

        // Each row that one internal variable drives into its limits or its deadband
        for (const auto& [row, variable, value, expected] : std::vector<std::tuple<size_t, size_t, double, double>>{{8, 0, 3.75, 0.0},
                                                                                                                    {8, 0, 4.0, 0.0},
                                                                                                                    {8, 0, 1.25, 1.0},
                                                                                                                    {8, 0, -0.75, 1.5},
                                                                                                                    {8, 0, 8.5, -2.0},
                                                                                                                    {8, 0, 10.5, -2.5},
                                                                                                                    {10, 9, 2.0, 2.0},
                                                                                                                    {10, 9, 3.0, 2.5},
                                                                                                                    {10, 9, -1.25, -1.25},
                                                                                                                    {10, 9, -2.25, -1.75},
                                                                                                                    {11, 2, 3.25, 3.25},
                                                                                                                    {11, 2, 4.25, 3.75},
                                                                                                                    {11, 2, 0.25, 0.25},
                                                                                                                    {11, 2, -0.75, -0.25},
                                                                                                                    {13, 5, -7.5, 1.5},
                                                                                                                    {13, 5, -22.5, 3.0},
                                                                                                                    {13, 5, 8.75, -1.75},
                                                                                                                    {13, 5, 26.25, -3.5},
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
                                                                                                                    {20, 5, -1.0, 0.0}})
        {
          std::vector<double> y(21, 0.0);
          y[6]         = 2.0;
          y[7]         = 1.0;
          y[15]        = 4.0;
          y[16]        = 3.0;
          y[variable]  = value;
          success     *= isEqual(evaluateController(system, "Reecb_EC1", std::vector<double>(6, 0.0), y, {})[row], expected);
        }

        // The integrators and the active-power order move up to their limits and not beyond them.
        for (const auto& [row, error, value, state, expected] : std::vector<std::tuple<size_t, size_t, double, double, double>>{{2, 10, 2.0, -8.75, 3.5},
                                                                                                                                {2, 10, 2.0, -7.75, 0.0},
                                                                                                                                {2, 10, -2.0, 12.25, -3.5},
                                                                                                                                {2, 10, -2.0, 11.25, 0.0},
                                                                                                                                {3, 12, 2.0, -1.0, 7.0},
                                                                                                                                {3, 12, 2.0, 0.0, 0.0},
                                                                                                                                {3, 12, -2.0, 1.0, -7.0},
                                                                                                                                {3, 12, -2.0, 0.0, 0.0},
                                                                                                                                {5, 13, 2.0, 6.5, 2.0},
                                                                                                                                {5, 13, 2.0, 7.5, 0.0},
                                                                                                                                {5, 13, -2.0, -0.5, -2.0},
                                                                                                                                {5, 13, -2.0, -1.5, 0.0}})
        {
          std::vector<double> y(21, 0.0);
          y[7]      = 1.0;
          y[15]     = 4.0;
          y[error]  = value;
          y[row]    = state;
          success  *= isEqual(evaluateController(system, "Reecb_EC1", std::vector<double>(6, 0.0), y, {})[row], expected);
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
          success     *= isEqual(evaluateController(system, "Reecb_EC1", std::vector<double>(6, 0.0), y, {})[row], expected);
        }

        // On the current circle, the smooth square root leaves 50 epsilon.
        std::vector<double> circle(21, 0.0);
        circle[19]  = 13.0;
        success    *= isEqual(evaluateController(system, "Reecb_EC1", std::vector<double>(6, 0.0), circle, {})[14], 50.0 * std::numeric_limits<double>::epsilon());

        // The voltage leaves its band.
        for (const auto& [row, input, value, expected] : std::vector<std::tuple<size_t, size_t, double, double>>{{7, 0, -0.25, 0.0},
                                                                                                                 {7, 0, 0.75, 1.0},
                                                                                                                 {7, 0, 2.25, 1.0},
                                                                                                                 {7, 0, 3.25, 0.0}})
        {
          std::vector<double> inputs(6, 0.0);
          inputs[input]  = value;
          success       *= isEqual(evaluateController(system, "Reecb_EC1", inputs, std::vector<double>(21, 0.0), {})[row], expected);
        }

        success *= jacobianMatchesResidual(system, 1.0e-6);

        return success.report(__func__);
      }

      /// The flags select the reactive path, its reference and the priority of the currents.
      TestOutcome selections()
      {
        TestStatus success = true;

        SystemT original(makeControllerSystem<ModelT>(makeReecbData()));
        success *= original.allocate() == 0;

        // Only the rows below differ from those of the original.
        const auto f = evaluateController(original, "Reecb_EC1", INPUTS, Y, YP);

        // Voltage reference, inside and outside its limits
        {
          auto controller                          = makeReecbData();
          controller.parameters[Parameters::VFlag] = false;
          SystemT system(makeControllerSystem<ModelT>(controller));
          success *= system.allocate() == 0;

          auto expected  = f;
          expected[2]    = -2.0;
          expected[9]    = -0.25;
          expected[12]   = -2.75; // 0.5 + 2.75 - 6
          success       *= matches("f", evaluateController(system, "Reecb_EC1", INPUTS, Y, YP), expected);
          success       *= jacobianMatchesResidual(system, 1.0e-6);
        }

        {
          auto controller                          = makeReecbData();
          controller.parameters[Parameters::VFlag] = false;
          SystemT system(makeControllerSystem<ModelT>(controller));
          success *= system.allocate() == 0;

          auto inputs    = INPUTS;
          inputs[3]      = 4.25;
          auto expected  = f;
          expected[2]    = -2.0;
          expected[9]    = -0.25;
          expected[12]   = -1.75; // 0.5 + 3.75 - 6
          success       *= matches("f", evaluateController(system, "Reecb_EC1", inputs, Y, YP), expected);
          success       *= jacobianMatchesResidual(system, 1.0e-6);
        }

        {
          auto controller                          = makeReecbData();
          controller.parameters[Parameters::VFlag] = false;
          SystemT system(makeControllerSystem<ModelT>(controller));
          success *= system.allocate() == 0;

          auto inputs    = INPUTS;
          inputs[3]      = -0.75;
          auto expected  = f;
          expected[2]    = -2.0;
          expected[9]    = -0.25;
          expected[12]   = -5.75; // 0.5 - 0.25 - 6
          success       *= matches("f", evaluateController(system, "Reecb_EC1", inputs, Y, YP), expected);
          success       *= jacobianMatchesResidual(system, 1.0e-6);
        }

        // Reactive-current lag at a power-factor angle, whose tangent is 0.5
        {
          auto controller                           = makeReecbData();
          controller.parameters[Parameters::QFlag]  = false;
          controller.parameters[Parameters::PfFlag] = true;
          SystemT system(makeControllerSystem<ModelT>(controller));
          success *= system.allocate() == 0;

          auto inputs    = INPUTS;
          inputs[4]      = std::atan(0.5);
          auto expected  = f;
          expected[2]    = -2.0;
          expected[3]    = -3.0;
          expected[4]    = -2.5; // -1.5 - 4 * (0.25 / 0.5 + 1.5) / 8
          expected[9]    = 1.75; // -0.25 + 4 * 0.5
          expected[12]   = 0.5;
          expected[18]   = -0.75; // 2.75 - 1.5 - 2
          success       *= matches("f", evaluateController(system, "Reecb_EC1", inputs, Y, YP), expected);
          success       *= jacobianMatchesResidual(system, 1.0e-6);
        }

        // Priority of the active current
        {
          auto controller                           = makeReecbData();
          controller.parameters[Parameters::Pqflag] = true;
          SystemT system(makeControllerSystem<ModelT>(controller));
          success *= system.allocate() == 0;

          auto expected  = f;
          expected[14]   = 40.0 / std::sqrt(40.0 + 1.0 / (MU * MU)) + 1.25;
          expected[15]   = -5.75; // -4.5 - 1.25
          expected[16]   = 0.75;  // -5.75 + 6.5
          success       *= matches("f", evaluateController(system, "Reecb_EC1", INPUTS, Y, YP), expected);
          success       *= jacobianMatchesResidual(system, 1.0e-6);
        }

        return success.report(__func__);
      }

      /// The states are differential, and tolerances are per unit.
      TestOutcome solverSettings()
      {
        TestStatus success = true;

        SystemT system(makeControllerSystem<ModelT>(makeReecbData()));
        success *= system.allocate() == 0;

        success *= system.tagDifferentiable() == 0;
        success *= controllerTags(system, "Reecb_EC1") == std::vector<bool>{true, true, true, true, true, true, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false};

        success *= system.setAbsoluteTolerance(0.001) == 0;
        success *= matches("tolerance", system.getComponent("Reecb_EC1")->absoluteTolerance(), std::vector<double>(21, 0.001));

        return success.report(__func__);
      }

    private:
      static constexpr double MU = Math::MU<double>;

      /// Current beside one of 2.5 on a circle of 6.5, by the documented smooth square root
      static inline const double CAPACITY = 36.0 / std::sqrt(36.0 + 1.0 / (MU * MU));

      /// State at which the equations are evaluated
      static inline const std::vector<double> INPUTS{2.25, 5.0, -0.75, 2.75, 1.25, 1.75};
      static inline const std::vector<double> Y{6.0, 4.0, -3.75, -2.5, -1.5, 1.5, 0.5, -4.0, -2.0, 0.25, 0.75, -3.5, -0.5, 4.25, -1.25, 4.5, 5.75, -3.25, -2.75, -5.0, 3.0};
      static inline const std::vector<double> YP{4.0, 3.5, 2.0, 3.0, 1.5, 2.25};

      /// Controller at a voltage of 2 with current commands of -2.5 and 2.5 and an injection of 0.625, on a rating of twice the system base
      static ReecbDataT makeReecbData()
      {
        ReecbDataT data;
        data.device_class          = "Reecb";
        data.disambiguation_string = "EC1";
        data.parameters            = {{Parameters::mva, 2.0},
                                      {Parameters::PfFlag, false},
                                      {Parameters::VFlag, true},
                                      {Parameters::QFlag, true},
                                      {Parameters::Pqflag, false},
                                      {Parameters::Trv, 10.0},
                                      {Parameters::Tp, 12.0},
                                      {Parameters::Vref0, 4.0},
                                      {Parameters::Vdip, 0.25},
                                      {Parameters::Vup, 2.75},
                                      {Parameters::dbd1, -0.5},
                                      {Parameters::dbd2, 0.75},
                                      {Parameters::kqv, 0.5},
                                      {Parameters::Iql1, -2.5},
                                      {Parameters::Iqh1, 1.5},
                                      {Parameters::Qmax, 2.5},
                                      {Parameters::Qmin, -1.75},
                                      {Parameters::Kqp, 6.0},
                                      {Parameters::Kqi, 1.75},
                                      {Parameters::Vmax, 3.75},
                                      {Parameters::Vmin, -0.25},
                                      {Parameters::Kvp, 2.25},
                                      {Parameters::Kvi, 3.5},
                                      {Parameters::Tiq, 8.0},
                                      {Parameters::Tpord, 5.0},
                                      {Parameters::dPmax, 3.0},
                                      {Parameters::dPmin, -3.5},
                                      {Parameters::Pmax, 7.0},
                                      {Parameters::Pmin, -1.0},
                                      {Parameters::Imax, 6.5}};
        data.signal_outputs        = {{Outputs::iqcmd, 6}, {Outputs::ipcmd, 7}};
        data.initial_values        = {{InitialValues::vt, constant({2.0})},
                                      {InitialValues::pe, constant({2.5})},
                                      {InitialValues::qgen, constant({3.5})},
                                      {InitialValues::qext, constant({3.5})},
                                      {InitialValues::pfaref, constant({0.5})},
                                      {InitialValues::pref, constant({10.0})},
                                      {InitialValues::iqcmd, constant({-5.0})},
                                      {InitialValues::ipcmd, constant({5.0})}};
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
