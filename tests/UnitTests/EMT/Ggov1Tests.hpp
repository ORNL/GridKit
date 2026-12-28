/**
 * @file Ggov1Tests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT GGOV1 turbine governor.
 */

#pragma once

#include <array>
#include <tuple>
#include <utility>
#include <vector>

#include <GridKit/Model/EMT/Component/Controller/Ggov1/Ggov1.hpp>

#include "ControllerTestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class Ggov1Tests
    {
      using ModelT        = EMT::Ggov1<double, size_t>;
      using Ggov1DataT    = ModelT::ModelDataT;
      using Parameters    = Ggov1DataT::Parameters;
      using Outputs       = Ggov1DataT::SignalOutputs;
      using InitialValues = Ggov1DataT::InitialValues;

    public:
      /// Each documented condition on the parameters and the signals is enforced.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto governor  = makeGgov1Data();
        success             *= !rejects(makeControllerSystem<ModelT>(governor));

        for (const auto& [parameter, value] : std::vector<std::pair<Parameters, double>>{{Parameters::Trate, 0.0},
                                                                                         {Parameters::Rselect, 0.5},
                                                                                         {Parameters::R, -0.5},
                                                                                         {Parameters::Minerr, 3.25},
                                                                                         {Parameters::Kpgov, -0.5},
                                                                                         {Parameters::Kigov, -0.5},
                                                                                         {Parameters::Vmin, 4.75},
                                                                                         {Parameters::Kturb, 0.0},
                                                                                         {Parameters::Tc, -0.5},
                                                                                         {Parameters::Tsa, -0.5},
                                                                                         {Parameters::Teng, 0.5},
                                                                                         {Parameters::Kpload, -0.5},
                                                                                         {Parameters::Kiload, -0.5},
                                                                                         {Parameters::Ropen, 0.0},
                                                                                         {Parameters::Rclose, 0.0},
                                                                                         {Parameters::Ka, -0.5},
                                                                                         {Parameters::Db, -0.5}})
        {
          auto invalid                   = governor;
          invalid.parameters[parameter]  = value;
          success                       *= rejects(makeControllerSystem<ModelT>(invalid));
        }

        // Zero is raised to the floor of the time constants.
        for (const auto parameter : {Parameters::Tpelec, Parameters::Tdgov, Parameters::Tact, Parameters::Tb, Parameters::Tfload, Parameters::Ta, Parameters::Tsb})
        {
          auto changed                   = governor;
          changed.parameters[parameter]  = 0.0;
          success                       *= initializes(makeControllerSystem<ModelT>(changed));
          changed.parameters[parameter]  = -0.5;
          success                       *= rejects(makeControllerSystem<ModelT>(changed));
        }

        // The load limiter needs a gain.
        auto unlimited                            = governor;
        unlimited.parameters[Parameters::Kpload]  = 0.0;
        unlimited.parameters[Parameters::Kiload]  = 0.0;
        success                                  *= rejects(makeControllerSystem<ModelT>(unlimited));

        auto invalid = governor;
        invalid.signal_outputs.clear();
        success *= rejects(makeControllerSystem<ModelT>(invalid));

        return success.report(__func__);
      }

      /// The mechanical power sets the fuel flow and the valve, and the governor rests at its reference.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        const auto governor = makeGgov1Data();

        SystemT system(makeControllerSystem<ModelT>(governor));
        success *= system.allocate() == 0;
        system.y().setToConst(1.0);
        system.yp().setToConst(1.0);
        success *= system.initialize() == 0;

        const auto* component  = system.getComponent("Ggov1_GOV1");
        success               *= matches("y", component->y(), {1.25, 0.0, 0.75, 0.75, 1.125, 1.125, 1.125, 0.75, 0.0, 0.5, 0.75, 0.0, 0.75, 5.75, 0.75, 0.75, 3.0});
        success               *= matches("yp", component->yp(), std::vector<double>(17, 0.0));

        // Inputs that the case leaves out keep their initial values.
        auto data                         = makeControllerSystem<ModelT>(governor);
        data.device.back().signal_inputs  = {};
        success                          *= initializes(data);

        // Each value must agree with the others.
        for (const auto& [value, wrong] : std::vector<std::pair<InitialValues, double>>{{InitialValues::speed, 1.5}, {InitialValues::pelec, 3.5}, {InitialValues::pref, 7.0}, {InitialValues::paux, -18.5}, {InitialValues::pmwset, 3.5}, {InitialValues::pmech, 57.5}})
        {
          auto invalid                                                                    = data;
          invalid.device.back().initial_values[std::string(Utilities::enum_name(value))]  = constant({wrong});
          success                                                                        *= !initializes(invalid);
        }

        // The fuel command rests between its limits.
        for (const auto& [limit, value, valid] : std::vector<std::tuple<Parameters, double, bool>>{{Parameters::Vmax, 0.5, false}, {Parameters::Vmin, 1.0, false}})
        {
          auto changed               = governor;
          changed.parameters[limit]  = value;
          success                   *= initializes(makeControllerSystem<ModelT>(changed)) == valid;
        }

        // The other droops rest at other references, and the turbine may leave out the speed.
        for (const auto& [selection, pref] : std::vector<std::pair<double, double>>{{0.0, -0.5}, {-1.0, 1.75}, {-2.0, 1.75}})
        {
          auto changed                                 = governor;
          changed.parameters[Parameters::Rselect]      = selection;
          changed.initial_values[InitialValues::pref]  = constant({pref});
          success                                     *= initializes(makeControllerSystem<ModelT>(changed));
        }
        auto changed                                  = governor;
        changed.parameters[Parameters::Flag]          = false;
        changed.parameters[Parameters::Dm]            = -1.0;
        changed.initial_values[InitialValues::pmech]  = constant({1.875});
        success                                      *= initializes(makeControllerSystem<ModelT>(changed));

        // The load limiter may set the fuel while the governor asks for more.
        auto limited                                 = governor;
        limited.initial_values[InitialValues::pref]  = constant({12.25});
        limited.initial_values[InitialValues::paux]  = constant({-4.75});
        success                                     *= initializes(makeControllerSystem<ModelT>(limited));

        // Small unequal rate limits leave the fuel command off the valve stroke at rest.
        auto slow                            = governor;
        slow.parameters[Parameters::Ropen]   = 0.05;
        slow.parameters[Parameters::Rclose]  = -0.1;
        success                             *= initializes(makeControllerSystem<ModelT>(slow));

        return success.report(__func__);
      }

      /// Every documented equation, output and monitor, evaluated by hand at one state and at the limits, and the derivatives.
      TestOutcome equations()
      {
        TestStatus success = true;

        auto governor = makeGgov1Data();
        monitorAll(governor);
        success *= outputsMatch<ModelT>(governor, {{Outputs::pmech, {16}}});

        SystemT system(makeControllerSystem<ModelT>(governor));
        success *= system.allocate() == 0;

        // The droop signal is -1.5, the fuel flow -1, the flow of the exhaust temperature -1 and the error of the load limiter -0.625.
        const std::vector<double> f{
            -2.5,   // -2.75 + (1.5 + 1.5) / 12
            -2.5,   // -3 + (3.75 + 1.25) / 10
            2.875,  // -2 + 4.5 / 3 * (4 - 0.75)
            0.125,  // -0.25 + (4 + 2) / 16
            -1.625, // -1.25 + (-1 - 2) / 8
            -0.25,  // -3.25 + (-1 + 2.5) / 0.5
            -7.0,   // -1.5 + (-2.5 + 2.25 * (-1 + 2.5) - 2.25) / 0.25
            8.25,   // -4 + 7 / 4 * (4 + 3)
            6.125,  // -3.5 + 5.5 * (0.25 + 1.5)
            -1.0,   // -0.5 + (-0.5 - 2.5) / 6
            7.875,  // -2.25 + 5.625 - 1.5 * (-0.5 - 2.5)
            -3.125, // -3.75 + 0.125 - 1.125 - 0.25 + 0.5 - 1.5 * -1.5 - 0.875
            11.375, // -1.25 + 3 * 3.75 + 0.75 + 0.125 * (3.75 + 1.25)
            -8.25,  // -2.75 + 4 * -0.625 - 3
            -2.0,   // -3.25 + 1.25
            -2.5,   // -4 + 1.5
            0.25,   // 0.75 + 2 * (2.5 * (2 + 0.625 * (-1 - 2) - 0.375) - 0.75 * -0.5)
        };
        success *= matches("f", evaluateController(system, "Ggov1_GOV1", INPUTS, Y, YP), f);
        success *= monitorsMatch(system, 0.0, "t,Ggov1_GOV1_pmech,Ggov1_GOV1_pelec_meas,Ggov1_GOV1_xd,"
                                              "Ggov1_GOV1_xi,Ggov1_GOV1_valve,Ggov1_GOV1_turbine_ll,Ggov1_GOV1_load_limiter,"
                                              "Ggov1_GOV1_load_int,Ggov1_GOV1_mw_control,Ggov1_GOV1_accel_control,Ggov1_GOV1_temp_ll,"
                                              "Ggov1_GOV1_fsrn,Ggov1_GOV1_fsrt,Ggov1_GOV1_fsr",
                                 {0.0, -0.75, -1.5, -1.25, 0.75, -2.0, 2.0, 2.25, -3.0, -0.25, 2.5, -2.5, 1.25, 2.75, 4.0});

        // The valve rate is limited.
        for (const auto& [fsr, expected] : std::vector<std::pair<double, double>>{{20.0, 1.25}, {36.0, 1.75}, {-8.0, -0.5}, {-24.0, -1.0}})
        {
          std::vector<double> y(17, 0.0);
          y[15]    = fsr;
          success *= isEqual(evaluateController(system, "Ggov1_GOV1", {0.0, 0.0, 0.0, 0.0, 0.0}, y, {})[3], expected);
        }

        // The supervisory control moves up to 1.1 times the droop.
        for (const auto& [pmwset, xmw, expected] : std::vector<std::array<double, 3>>{{2.0, 1.0, 5.5}, {2.0, 2.25, 0.0}, {-2.0, -1.0, -5.5}, {-2.0, -2.25, 0.0}})
        {
          std::vector<double> y(17, 0.0);
          y[8]     = xmw;
          success *= isEqual(evaluateController(system, "Ggov1_GOV1", {0.0, 0.0, 0.0, 0.0, pmwset}, y, {})[8], expected);
        }

        // The acceleration limits the fuel command, which falls freely.
        for (const auto& [fsrd, expected] : std::vector<std::pair<double, double>>{{1.5, 5.625}, {-1.5, -1500.0}})
        {
          std::vector<double> y(17, 0.0);
          y[14]    = fsrd;
          success *= isEqual(evaluateController(system, "Ggov1_GOV1", {0.0, 0.0, 0.0, 0.0, 0.0}, y, {})[10], expected);
        }

        // The error of the governor has a deadband and limits.
        for (const auto& [pref, expected] : std::vector<std::pair<double, double>>{{7.25, 2.25}, {5.25, 1.75}, {0.75, 0.0}, {-0.75, 0.0}, {-3.25, -0.75}, {-5.25, -1.25}})
        {
          success *= isEqual(evaluateController(system, "Ggov1_GOV1", {0.0, 0.0, pref, 0.0, 0.0}, std::vector<double>(17, 0.0), {})[11], expected);
        }

        // The lower demand sets the fuel up to its limits.
        for (const auto& [fsrn, fsrt, expected] : std::vector<std::array<double, 3>>{{0.5, 1.5, 0.5}, {1.5, 0.5, 0.5}, {4.25, 5.25, 3.75}, {-1.75, -0.75, -0.25}})
        {
          std::vector<double> y(17, 0.0);
          y[12]    = fsrn;
          y[13]    = fsrt;
          success *= isEqual(evaluateController(system, "Ggov1_GOV1", {0.0, 0.0, 0.0, 0.0, 0.0}, y, {})[14], expected);
        }

        // The fuel command is limited.
        for (const auto& [xfsr, expected] : std::vector<std::pair<double, double>>{{3.25, 3.25}, {4.25, 3.75}, {0.25, 0.25}, {-0.75, -0.25}})
        {
          std::vector<double> y(17, 0.0);
          y[10]    = xfsr;
          success *= isEqual(evaluateController(system, "Ggov1_GOV1", {0.0, 0.0, 0.0, 0.0, 0.0}, y, {})[15], expected);
        }

        success *= jacobianMatchesResidual(system, 1.0e-6);

        return success.report(__func__);
      }

      /// A gain of zero leaves out its part, and speed enters the fuel flow, the exhaust temperature or the turbine.
      TestOutcome omittedParts()
      {
        TestStatus success = true;

        SystemT original(makeControllerSystem<ModelT>(makeGgov1Data()));
        success *= original.allocate() == 0;

        // Only the rows below differ from those of the original.
        const auto f = evaluateController(original, "Ggov1_GOV1", INPUTS, Y, YP);

        // No proportional gain of the governor, no supervisory control, no acceleration limiter and no measured power
        // The droop signal is -2, the fuel flow -1, the flow of the exhaust temperature -2 and the error of the load limiter -0.625.
        {
          auto governor                            = makeGgov1Data();
          governor.parameters[Parameters::Kpgov]   = 0.0;
          governor.parameters[Parameters::Kimw]    = 0.0;
          governor.parameters[Parameters::Ka]      = 0.0;
          governor.parameters[Parameters::Rselect] = -1.0;
          governor.parameters[Parameters::Dm]      = -1.0;
          SystemT system(makeControllerSystem<ModelT>(governor));
          success *= system.allocate() == 0;

          auto expected  = f;
          expected[0]    = -2.75;
          expected[2]    = 14.875; // -2 + 4.5 * 3.75
          expected[5]    = -2.25;  // -3.25 + (-2 + 2.5) / 0.5
          expected[6]    = -16.0;  // -1.5 + (-2.5 + 2.25 * (-2 + 2.5) - 2.25) / 0.25
          expected[8]    = -3.5;
          expected[9]    = -0.5;
          expected[10]   = -2.25;
          expected[11]   = -2.375; // -3.75 + 0.125 - 1.125 - 0.25 + 0.5 - 1.5 * -2 - 0.875
          expected[12]   = 0.125;  // -1.25 + 0.75 + 0.125 * (3.75 + 1.25)
          expected[15]   = -0.75;  // -4 + 3.25
          expected[16]   = -0.5;   // 0.75 + 2 * 2.5 * (2 + 0.625 * (-1 - 2) - 0.375)
          success       *= matches("f", evaluateController(system, "Ggov1_GOV1", INPUTS, Y, YP), expected);
          success       *= jacobianMatchesResidual(system, 1.0e-6);
        }

        // No proportional gain of the load limiter, no supervisory control, and a fuel flow without the speed
        // The droop signal is -1.5, the fuel flow -2, the flow of the exhaust temperature -2 and the error of the load limiter -0.625.
        {
          auto governor                           = makeGgov1Data();
          governor.parameters[Parameters::Kpload] = 0.0;
          governor.parameters[Parameters::Kimw]   = 0.0;
          governor.parameters[Parameters::Flag]   = false;
          SystemT system(makeControllerSystem<ModelT>(governor));
          success *= system.allocate() == 0;

          auto expected  = f;
          expected[4]    = -1.75;  // -1.25 + (-2 - 2) / 8
          expected[5]    = -2.25;  // -3.25 + (-2 + 2.5) / 0.5
          expected[6]    = -16.0;  // -1.5 + (-2.5 + 2.25 * (-2 + 2.5) - 2.25) / 0.25
          expected[7]    = -8.375; // -4 + 7 * -0.625
          expected[8]    = -3.5;
          expected[13]   = -5.75;  // -2.75 - 3
          expected[16]   = -2.875; // 0.75 + 2 * (2.5 * (2 + 0.625 * (-2 - 2) - 0.375) - 0.75 * -0.5)
          success       *= matches("f", evaluateController(system, "Ggov1_GOV1", INPUTS, Y, YP), expected);
          success       *= jacobianMatchesResidual(system, 1.0e-6);
        }

        return success.report(__func__);
      }

      /// The droop feeds back the selected signal.
      TestOutcome droop()
      {
        TestStatus success = true;

        auto governor                           = makeGgov1Data();
        governor.parameters[Parameters::Db]     = 0.0;
        governor.parameters[Parameters::Maxerr] = 20.0;
        governor.parameters[Parameters::Minerr] = -20.0;

        // The measured power is -1.5, the valve stroke -2 and the fuel command 4.
        for (const auto& [selection, signal] : std::vector<std::pair<double, double>>{{1.0, -1.5}, {0.0, 0.0}, {-1.0, -2.0}, {-2.0, 4.0}})
        {
          governor.parameters[Parameters::Rselect] = selection;
          SystemT system(makeControllerSystem<ModelT>(governor));
          success *= system.allocate() == 0;
          success *= isEqual(evaluateController(system, "Ggov1_GOV1", INPUTS, Y, YP)[11], -4.5 - 1.5 * signal);
          success *= jacobianMatchesResidual(system, 1.0e-6);
        }

        return success.report(__func__);
      }

      /// The states are differential, and tolerances are per unit.
      TestOutcome solverSettings()
      {
        TestStatus success = true;

        SystemT system(makeControllerSystem<ModelT>(makeGgov1Data()));
        success *= system.allocate() == 0;

        success *= system.tagDifferentiable() == 0;
        success *= controllerTags(system, "Ggov1_GOV1") == std::vector<bool>{true, true, true, true, true, true, true, true, true, true, true, false, false, false, false, false, false};

        success *= system.setAbsoluteTolerance(0.001) == 0;
        success *= matches("tolerance", system.getComponent("Ggov1_GOV1")->absoluteTolerance(), std::vector<double>(17, 0.001));

        return success.report(__func__);
      }

    private:
      /// State at which the equations are evaluated
      static inline const std::vector<double> INPUTS{-0.5, 3.0, 0.25, -2.25, 0.5};
      static inline const std::vector<double> Y{-1.5, -1.25, 0.75, -2.0, 2.0, -2.5, 2.25, -3.0, -0.25, 2.5, 1.5, 3.75, 1.25, 2.75, 3.25, 4.0, -0.75};
      static inline const std::vector<double> YP{2.75, 3.0, 2.0, 0.25, 1.25, 3.25, 1.5, 4.0, 3.5, 0.5, 2.25};

      /// Turbine at a valve stroke of 0.75 and a speed deviation of 0.5, on a rating of twice the system base
      static Ggov1DataT makeGgov1Data()
      {
        Ggov1DataT data;
        data.device_class          = "Ggov1";
        data.disambiguation_string = "GOV1";
        data.parameters            = {{Parameters::Trate, 2.0},
                                      {Parameters::Rselect, 1.0},
                                      {Parameters::Flag, true},
                                      {Parameters::R, 1.5},
                                      {Parameters::Tpelec, 12.0},
                                      {Parameters::Maxerr, 2.25},
                                      {Parameters::Minerr, -1.25},
                                      {Parameters::Kpgov, 3.0},
                                      {Parameters::Kigov, 4.5},
                                      {Parameters::Kdgov, 1.25},
                                      {Parameters::Tdgov, 10.0},
                                      {Parameters::Vmax, 3.75},
                                      {Parameters::Vmin, -0.25},
                                      {Parameters::Tact, 16.0},
                                      {Parameters::Kturb, 2.5},
                                      {Parameters::Wfnl, 0.375},
                                      {Parameters::Tb, 8.0},
                                      {Parameters::Tc, 5.0},
                                      {Parameters::Tfload, 0.25},
                                      {Parameters::Kpload, 4.0},
                                      {Parameters::Kiload, 7.0},
                                      {Parameters::Ldref, 4.25},
                                      {Parameters::Dm, 0.75},
                                      {Parameters::Ropen, 1.75},
                                      {Parameters::Rclose, -1.0},
                                      {Parameters::Kimw, 5.5},
                                      {Parameters::Aset, 0.625},
                                      {Parameters::Ka, 9.0},
                                      {Parameters::Ta, 6.0},
                                      {Parameters::Db, 0.875},
                                      {Parameters::Tsa, 1.125},
                                      {Parameters::Tsb, 0.5}};
        data.signal_outputs        = {{Outputs::pmech, 5}};
        data.initial_values        = {{InitialValues::speed, constant({0.5})},
                                      {InitialValues::pelec, constant({2.5})},
                                      {InitialValues::pref, constant({3.25})},
                                      {InitialValues::paux, constant({1.5})},
                                      {InitialValues::pmwset, constant({2.5})},
                                      {InitialValues::pmech, constant({3.0})}};
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
