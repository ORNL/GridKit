/**
 * @file RepcaTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT REPCA plant controller.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include <GridKit/Model/EMT/Component/Controller/Repca/Repca.hpp>

#include "ControllerTestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class RepcaTests
    {
      using ModelT        = EMT::Repca<double, size_t>;
      using RepcaDataT    = ModelT::ModelDataT;
      using Parameters    = RepcaDataT::Parameters;
      using Outputs       = RepcaDataT::SignalOutputs;
      using InitialValues = RepcaDataT::InitialValues;

    public:
      /// Each documented condition on the parameters and the signals is enforced.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto controller  = makeRepcaData();
        success               *= !rejects(makeControllerSystem<ModelT>(controller));

        for (const auto& [parameter, value] : std::vector<std::pair<Parameters, double>>{{Parameters::mva, 0.0},
                                                                                         {Parameters::dbdlow, 0.5},
                                                                                         {Parameters::dbdupper, -0.5},
                                                                                         {Parameters::emin, 0.5},
                                                                                         {Parameters::emax, -0.5},
                                                                                         {Parameters::Kp, -0.5},
                                                                                         {Parameters::Kpg, -0.5},
                                                                                         {Parameters::Qmin, 4.5},
                                                                                         {Parameters::Tft, -0.5},
                                                                                         {Parameters::fdbd1, 0.5},
                                                                                         {Parameters::fdbd2, -0.5},
                                                                                         {Parameters::Ddn, -0.5},
                                                                                         {Parameters::Dup, -0.5},
                                                                                         {Parameters::femin, 0.5},
                                                                                         {Parameters::femax, -0.5},
                                                                                         {Parameters::Pmin, 6.5}})
        {
          auto invalid                   = controller;
          invalid.parameters[parameter]  = value;
          success                       *= rejects(makeControllerSystem<ModelT>(invalid));
        }

        // Zero is raised to the floor of the time constants.
        for (const auto parameter : {Parameters::Tfltr, Parameters::Tfv, Parameters::Tp, Parameters::Tlag})
        {
          auto changed                   = controller;
          changed.parameters[parameter]  = 0.0;
          success                       *= initializes(makeControllerSystem<ModelT>(changed));
          changed.parameters[parameter]  = -0.5;
          success                       *= rejects(makeControllerSystem<ModelT>(changed));
        }

        // The voltage and the power are required.
        for (const auto input : {"v", "p", "q"})
        {
          auto invalid = makeControllerSystem<ModelT>(controller);
          invalid.device.back().signal_inputs.erase(input);
          success *= rejects(invalid);
        }

        return success.report(__func__);
      }

      /// The commands set the PI states, and the errors rest inside their deadbands.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        const auto controller = makeRepcaData();

        SystemT system(makeControllerSystem<ModelT>(controller));
        success *= system.allocate() == 0;
        system.y().setToConst(1.0);
        system.yp().setToConst(1.0);
        success *= system.initialize() == 0;

        const auto* component  = system.getComponent("Repca_PPC1");
        success               *= matches("y", component->y(), {0.625, 1.25, 2.5, 2.5, 1.75, 1.5, 1.5, 0.625, 4.5, 0.625, 1.0, -0.25, 0.0, 0.0, 2.5, 10.0, 0.5, 0.0, 0.0, 1.5, 6.0});
        success               *= matches("yp", component->yp(), std::vector<double>(21, 0.0));

        // Inputs that the case leaves out keep their initial values.
        auto data                         = makeControllerSystem<ModelT>(controller);
        data.device.back().signal_inputs  = {{"v", 0}, {"p", 1}, {"q", 2}};
        success                          *= initializes(data);

        // Each value must agree with the others.
        for (const auto& [value, wrong] : std::vector<std::pair<InitialValues, double>>{{InitialValues::v, 3.0}, {InitialValues::p, 8.0}, {InitialValues::q, 11.0}, {InitialValues::freq, 1.75}, {InitialValues::vref, 2.0}, {InitialValues::pref, 7.5}, {InitialValues::freqref, 2.875}, {InitialValues::qext, 18.0}, {InitialValues::pext, 26.0}})
        {
          auto              invalid = data;
          auto&             device  = invalid.device.back();
          const std::string key(Utilities::enum_name(value));
          device.initial_values[key]  = constant({wrong});
          success                    *= device.signal_inputs.contains(key) ? rejects(invalid) : !initializes(invalid);
        }

        // Each command may rest at its limits, not outside them.
        for (const auto& [limit, value, valid] : std::vector<std::tuple<Parameters, double, bool>>{{Parameters::Qmax, 2.25, false}, {Parameters::Qmax, 2.5, true}, {Parameters::Qmax, 2.503, true}, {Parameters::Qmin, 2.5, true}, {Parameters::Qmin, 2.75, false}, {Parameters::Pmax, 1.25, false}, {Parameters::Pmax, 1.5, true}, {Parameters::Pmin, 1.5, true}, {Parameters::Pmin, 1.75, false}})
        {
          auto changed               = controller;
          changed.parameters[limit]  = value;
          success                   *= initializes(makeControllerSystem<ModelT>(changed)) == valid;
        }

        // Without a selection the other reference, voltage or command applies, also where the case leaves it out.
        for (const auto& [selection, value, reference] : std::vector<std::tuple<Parameters, InitialValues, double>>{{Parameters::VcompFlag, InitialValues::vref, 4.25}, {Parameters::RefFlag, InitialValues::qref, 4.0}, {Parameters::Freqflag, InitialValues::pext, 0.0}})
        {
          auto  changed                                                   = data;
          auto& repca                                                     = changed.device.back();
          repca.parameters[std::string(Utilities::enum_name(selection))]  = false;
          repca.initial_values[std::string(Utilities::enum_name(value))]  = constant({reference});
          success                                                        *= initializes(changed);
        }

        // Without the frequency control, the measured power may be outside the limits.
        for (const auto& [limit, value] : std::vector<std::pair<Parameters, double>>{{Parameters::Pmax, 1.25}, {Parameters::Pmin, 2.25}})
        {
          auto changed                                 = controller;
          changed.parameters[Parameters::Freqflag]     = false;
          changed.parameters[limit]                    = value;
          changed.initial_values[InitialValues::pext]  = constant({0.0});
          success                                     *= initializes(makeControllerSystem<ModelT>(changed));
        }

        // Above its reference, the frequency takes power by the other droop.
        auto fast                                 = controller;
        fast.initial_values[InitialValues::freq]  = constant({3.0});
        fast.initial_values[InitialValues::pref]  = constant({21.0});
        success                                  *= initializes(makeControllerSystem<ModelT>(fast));

        // Without an integral gain or below the freezing voltage an error may remain.
        for (const auto& [parameter, value, reference, wrong] : std::vector<std::tuple<Parameters, double, InitialValues, double>>{{Parameters::Ki, 0.0, InitialValues::vref, 2.0}, {Parameters::Vfrz, 2.5, InitialValues::vref, 2.0}, {Parameters::Kig, 0.0, InitialValues::pref, 7.5}})
        {
          auto changed                       = controller;
          changed.parameters[parameter]      = value;
          changed.initial_values[reference]  = constant({wrong});
          success                           *= initializes(makeControllerSystem<ModelT>(changed));
        }

        return success.report(__func__);
      }

      /// Every documented equation, output and monitor, evaluated by hand at one state and at the limits, and the derivatives.
      TestOutcome equations()
      {
        TestStatus success = true;

        auto controller = makeRepcaData();
        monitorAll(controller);
        success *= outputsMatch<ModelT>(controller, {{Outputs::qext, {15}}, {Outputs::pext, {20}}});

        SystemT system(makeControllerSystem<ModelT>(controller));
        success *= system.allocate() == 0;

        // The compensated voltage is 1 + j -0.75.
        const std::vector<double> f{
            -2.375, // -2.25 + (2.25 - 4.25) / 16
            -1.875, // -1.5 + (-0.5 - 5.5) / 16
            -3.125, // -2.5 - 1.25 * 0.5
            0.25,   // -0.5 + (3.25 + 2.75) / 8
            -2.25,  // -2.75 + (1.5 + 4.5) / 12
            1.75,   // -1.75 + 2 * (5.75 - 4)
            -2.5,   // -3.25 + (5.75 + 1.75) / 10
            -3.5,   // -4.75 + 1.25
            0.25,   // -0.75 + 2 + 2 * -0.5
            2.5,    // -2.25 + 4.75
            2.25,   // 1.25 + 1
            1.25,   // 3 + 2.5 - 4.25
            -2.5,   // -0.25 - 3 + 0.75
            1.0,    // 0.75 + 0.25
            -2.5,   // -3.25 + 3 * -0.75 + 3
            1.875,  // 0.875 - 2.75 + 0.625 * (3.25 + 2.75)
            -4.625, // -1.25 - 4.25 + 0.25 + 0.625
            5.25,   // -0.5 + 3.75 / 4 + 4.5 + 0.25 * 1.25
            3.0,    // 2.5 + 0.5
            -4.875, // -5.75 + 1.25 * -2.5 + 4
            -1.625, // 0.125 - 1.75
        };
        success *= matches("f", evaluateController(system, "Repca_PPC1", INPUTS, Y, YP), f);
        success *= monitorsMatch(system, 0.0, "t,Repca_PPC1_qext,Repca_PPC1_pext,Repca_PPC1_vmeas,"
                                              "Repca_PPC1_qmeas,Repca_PPC1_pmeas",
                                 {0.0, -3.5, -0.5, 4.25, 5.5, -4.5});

        // Each row that one internal variable drives into its limits or its deadband, with the reactive power released
        for (const auto& [row, variable, value, expected] : std::vector<std::tuple<size_t, size_t, double, double>>{{2, 2, 3.0, -6.0},
                                                                                                                    {2, 2, 4.0, -7.0},
                                                                                                                    {2, 2, -2.0, 4.0},
                                                                                                                    {2, 2, -3.0, 5.0},
                                                                                                                    {5, 5, 5.0, -10.0},
                                                                                                                    {5, 5, 6.0, -11.0},
                                                                                                                    {5, 5, -1.5, 3.0},
                                                                                                                    {5, 5, -2.5, 4.0},
                                                                                                                    {12, 11, 1.375, 0.5},
                                                                                                                    {12, 11, 0.375, 0.0},
                                                                                                                    {12, 11, -0.25, 0.0},
                                                                                                                    {12, 11, -1.25, -0.5},
                                                                                                                    {13, 12, 1.75, 1.75},
                                                                                                                    {13, 12, 2.75, 2.25},
                                                                                                                    {13, 12, -1.75, -1.75},
                                                                                                                    {13, 12, -2.75, -2.25},
                                                                                                                    {14, 2, 3.0, 3.0},
                                                                                                                    {14, 2, 4.0, 3.5},
                                                                                                                    {14, 2, -2.0, -2.0},
                                                                                                                    {14, 2, -3.0, -2.5},
                                                                                                                    {17, 16, 0.5, 0.125},
                                                                                                                    {17, 16, -0.5, -3.5},
                                                                                                                    {18, 17, 1.25, 1.25},
                                                                                                                    {18, 17, 2.25, 1.75},
                                                                                                                    {18, 17, -1.0, -1.0},
                                                                                                                    {18, 17, -2.0, -1.5},
                                                                                                                    {19, 5, 5.0, 5.0},
                                                                                                                    {19, 5, 6.0, 5.5},
                                                                                                                    {19, 5, -1.5, -1.5},
                                                                                                                    {19, 5, -2.5, -2.0}})
        {
          std::vector<double> y(21, 0.0);
          y[10]        = 1.0;
          y[variable]  = value;
          success     *= isEqual(evaluateController(system, "Repca_PPC1", std::vector<double>(8, 0.0), y, {})[row], expected);
        }

        // The voltage releases the reactive power, and the frequency error has a deadband.
        for (const auto& [row, input, value, expected] : std::vector<std::tuple<size_t, size_t, double, double>>{{10, 0, 1.25, 1.0},
                                                                                                                 {10, 0, 0.25, 0.0},
                                                                                                                 {16, 7, 1.125, 0.5},
                                                                                                                 {16, 7, 0.125, 0.0},
                                                                                                                 {16, 7, -0.125, 0.0},
                                                                                                                 {16, 7, -1.125, -0.5}})
        {
          std::vector<double> inputs(8, 0.0);
          inputs[input]  = value;
          success       *= isEqual(evaluateController(system, "Repca_PPC1", inputs, std::vector<double>(21, 0.0), {})[row], expected);
        }

        success *= jacobianMatchesResidual(system, 1.0e-6);

        return success.report(__func__);
      }

      /// The flags select the reactive droop, the reactive-power reference and no active-power command, and a gain of zero leaves an integrator.
      TestOutcome selections()
      {
        TestStatus success = true;

        SystemT original(makeControllerSystem<ModelT>(makeRepcaData()));
        success *= original.allocate() == 0;

        // Only the rows below differ from those of the original.
        const auto f = evaluateController(original, "Repca_PPC1", INPUTS, Y, YP);

        // Reactive droop, reactive-power reference and no proportional gain
        {
          auto controller                              = makeRepcaData();
          controller.parameters[Parameters::VcompFlag] = false;
          controller.parameters[Parameters::RefFlag]   = false;
          controller.parameters[Parameters::Kp]        = 0.0;
          SystemT system(makeControllerSystem<ModelT>(controller));
          success *= system.allocate() == 0;

          auto expected  = f;
          expected[2]    = 3.125;  // -2.5 - 1.25 * -4.5
          expected[9]    = -1.5;   // -2.25 + 0.75
          expected[11]   = -1.625; // 3 + 0.875 - 5.5
          expected[14]   = -0.25;  // -3.25 + 3
          success       *= matches("f", evaluateController(system, "Repca_PPC1", INPUTS, Y, YP), expected);
          success       *= jacobianMatchesResidual(system, 1.0e-6);
        }

        // No active-power command and no proportional gain
        {
          auto controller                             = makeRepcaData();
          controller.parameters[Parameters::Freqflag] = false;
          controller.parameters[Parameters::Kpg]      = 0.0;
          SystemT system(makeControllerSystem<ModelT>(controller));
          success *= system.allocate() == 0;

          auto expected  = f;
          expected[5]    = -8.0; // -1.75 + 2.5 * -2.5
          expected[17]   = -0.5;
          expected[19]   = -1.75; // -5.75 + 4
          expected[20]   = 0.125;
          success       *= matches("f", evaluateController(system, "Repca_PPC1", INPUTS, Y, YP), expected);
          success       *= jacobianMatchesResidual(system, 1.0e-6);
        }

        return success.report(__func__);
      }

      /// Without proportional gains the integrators move up to the limits and not beyond them.
      TestOutcome integrators()
      {
        TestStatus success = true;

        auto controller                         = makeRepcaData();
        controller.parameters[Parameters::Kp]   = 0.0;
        controller.parameters[Parameters::Kpg]  = 0.0;
        success                                *= initializes(makeControllerSystem<ModelT>(controller));

        SystemT system(makeControllerSystem<ModelT>(controller));
        success *= system.allocate() == 0;

        for (const auto& [row, error, value, state, expected] : std::vector<std::tuple<size_t, size_t, double, double, double>>{{2, 13, 2.0, 3.0, 12.0},
                                                                                                                                {2, 13, 2.0, 4.0, 0.0},
                                                                                                                                {2, 13, -2.0, -2.0, -12.0},
                                                                                                                                {2, 13, -2.0, -3.0, 0.0},
                                                                                                                                {5, 18, 2.0, 5.0, 5.0},
                                                                                                                                {5, 18, 2.0, 6.0, 0.0},
                                                                                                                                {5, 18, -2.0, -1.5, -5.0},
                                                                                                                                {5, 18, -2.0, -2.5, 0.0}})
        {
          std::vector<double> y(21, 0.0);
          y[10]     = 1.0;
          y[error]  = value;
          y[row]    = state;
          success  *= isEqual(evaluateController(system, "Repca_PPC1", std::vector<double>(8, 0.0), y, {})[row], expected);
        }
        success *= jacobianMatchesResidual(system, 1.0e-6);

        return success.report(__func__);
      }

      /// A floor of the voltage divides the power, and the derivatives are finite without a voltage.
      TestOutcome voltageFloor()
      {
        TestStatus success = true;

        SystemT system(makeControllerSystem<ModelT>(makeRepcaData()));
        success *= system.allocate() == 0;

        // The reactive power over the floor is a current of one.
        success *= isEqual(evaluateController(system, "Repca_PPC1", {-0.5, 0.0, 0.04, 0.0, 0.0, 0.0, 0.0, 0.0}, std::vector<double>(21, 0.0), {})[7], std::hypot(1.0, 1.5));

        system.y().setToZero();
        const auto jacobian  = evaluateJacobian(system);
        success             *= std::ranges::all_of(jacobian, [](const auto& row)
                                       { return std::ranges::all_of(row, [](const auto& entry)
                                                                    { return std::isfinite(entry.second); }); });

        return success.report(__func__);
      }

      /// The states are differential, and tolerances are per unit.
      TestOutcome solverSettings()
      {
        TestStatus success = true;

        SystemT system(makeControllerSystem<ModelT>(makeRepcaData()));
        success *= system.allocate() == 0;

        success *= system.tagDifferentiable() == 0;
        success *= controllerTags(system, "Repca_PPC1") == std::vector<bool>{true, true, true, true, true, true, true, false, false, false, false, false, false, false, false, false, false, false, false, false, false};

        success *= system.setAbsoluteTolerance(0.001) == 0;
        success *= matches("tolerance", system.getComponent("Repca_PPC1")->absoluteTolerance(), std::vector<double>(21, 0.001));

        return success.report(__func__);
      }

    private:
      /// State at which the equations are evaluated
      static inline const std::vector<double> INPUTS{2.0, 6.0, -2.0, -0.25, 2.5, 3.75, 3.5, -4.25};
      static inline const std::vector<double> Y{4.25, 5.5, 3.0, -2.75, -4.5, 4.0, -1.75, 4.75, 0.75, 2.25, -1.25, -3.0, 0.25, -0.75, 3.25, -3.5, 1.25, 0.5, -2.5, 5.75, -0.5};
      static inline const std::vector<double> YP{2.25, 1.5, 2.5, 0.5, 2.75, 1.75, 3.25};

      /// Controller at a compensated voltage of 0.625, a reactive power of 2.5 and an active power of 1.5, on a rating of four times the system base
      static RepcaDataT makeRepcaData()
      {
        RepcaDataT data;
        data.device_class          = "Repca";
        data.disambiguation_string = "PPC1";
        data.parameters            = {{Parameters::mva, 4.0},
                                      {Parameters::VcompFlag, true},
                                      {Parameters::RefFlag, true},
                                      {Parameters::Freqflag, true},
                                      {Parameters::Tfltr, 16.0},
                                      {Parameters::Vfrz, 0.75},
                                      {Parameters::Rc, 1.5},
                                      {Parameters::Xc, 0.5},
                                      {Parameters::Kc, 2.0},
                                      {Parameters::dbdlow, -0.75},
                                      {Parameters::dbdupper, 0.875},
                                      {Parameters::emax, 2.25},
                                      {Parameters::emin, -2.25},
                                      {Parameters::Kp, 3.0},
                                      {Parameters::Ki, 6.0},
                                      {Parameters::Qmax, 3.5},
                                      {Parameters::Qmin, -2.5},
                                      {Parameters::Tft, 5.0},
                                      {Parameters::Tfv, 8.0},
                                      {Parameters::Tp, 12.0},
                                      {Parameters::fdbd1, -0.625},
                                      {Parameters::fdbd2, 0.625},
                                      {Parameters::Ddn, 7.0},
                                      {Parameters::Dup, 0.25},
                                      {Parameters::femax, 1.75},
                                      {Parameters::femin, -1.5},
                                      {Parameters::Kpg, 1.25},
                                      {Parameters::Kig, 2.5},
                                      {Parameters::Pmax, 5.5},
                                      {Parameters::Pmin, -2.0},
                                      {Parameters::Tlag, 10.0}};
        data.signal_outputs        = {{Outputs::qext, 8}, {Outputs::pext, 9}};
        data.initial_values        = {{InitialValues::v, constant({2.0})},
                                      {InitialValues::p, constant({7.0})},
                                      {InitialValues::q, constant({5.0})},
                                      {InitialValues::freq, constant({0.75})},
                                      {InitialValues::vref, constant({0.375})},
                                      {InitialValues::pref, constant({6.5})},
                                      {InitialValues::qref, constant({3.25})},
                                      {InitialValues::freqref, constant({1.875})},
                                      {InitialValues::qext, constant({10.0})},
                                      {InitialValues::pext, constant({6.0})}};
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
