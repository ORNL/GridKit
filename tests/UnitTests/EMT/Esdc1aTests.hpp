/**
 * @file Esdc1aTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT ESDC1A exciter.
 */

#pragma once

#include <array>
#include <tuple>
#include <utility>
#include <vector>

#include <GridKit/Model/EMT/Component/Controller/Esdc1a/Esdc1a.hpp>

#include "ControllerTestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class Esdc1aTests
    {
      using ModelT        = EMT::Esdc1a<double, size_t>;
      using Esdc1aDataT   = ModelT::ModelDataT;
      using Parameters    = Esdc1aDataT::Parameters;
      using Outputs       = Esdc1aDataT::SignalOutputs;
      using InitialValues = Esdc1aDataT::InitialValues;

    public:
      /// Each documented condition on the parameters and the signals is enforced.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto exciter  = makeEsdc1aData();
        success            *= !rejects(makeControllerSystem<ModelT>(exciter));

        for (const auto& [parameter, value] : std::vector<std::pair<Parameters, double>>{{Parameters::Ka, 0.0},
                                                                                         {Parameters::Vrmin, 16.0},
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
        for (const auto parameter : {Parameters::Tr, Parameters::Ta, Parameters::Tb, Parameters::Te, Parameters::Tf1})
        {
          auto changed                   = exciter;
          changed.parameters[parameter]  = 0.0;
          success                       *= initializes(makeControllerSystem<ModelT>(changed));
          changed.parameters[parameter]  = -0.5;
          success                       *= rejects(makeControllerSystem<ModelT>(changed));
        }

        // The limiter input is one of 0 to 3, and the speed multiplier needs the speed.
        auto changed                         = exciter;
        changed.parameters[Parameters::UEL]  = size_t{4};
        success                             *= rejects(makeControllerSystem<ModelT>(changed));
        auto open                            = makeControllerSystem<ModelT>(exciter);
        open.device.back().signal_inputs.clear();
        success *= rejects(open);

        auto invalid = exciter;
        invalid.signal_outputs.clear();
        success *= rejects(makeControllerSystem<ModelT>(invalid));

        return success.report(__func__);
      }

      /// The field voltage sets the regulator output and the voltage error.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        const auto exciter = makeEsdc1aData();

        SystemT system(makeControllerSystem<ModelT>(exciter));
        success *= system.allocate() == 0;
        system.y().setToConst(1.0);
        system.yp().setToConst(1.0);
        success *= system.initialize() == 0;

        const auto* component  = system.getComponent("Esdc1a_EXC1");
        success               *= matches("y", component->y(), {2.5, 1.25, 4.875, 0.0, 1.625, 1.625, 1.625, 1.625, 1.125, 4.875, 3.75});
        success               *= matches("yp", component->yp(), std::vector<double>(11, 0.0));

        // Inputs that the case leaves out keep their initial values.
        auto data                         = makeControllerSystem<ModelT>(exciter);
        data.device.back().signal_inputs  = {{"speed", 1}};
        success                          *= initializes(data);

        // The system checks connected endpoints before allocating the devices.
        auto mismatch                                   = data;
        mismatch.device.back().initial_values["speed"]  = constant({1.5});
        success                                        *= rejects(mismatch);

        // Each value must agree with the others.
        for (const auto& [value, wrong] : std::vector<std::pair<InitialValues, double>>{{InitialValues::ec, 2.25}, {InitialValues::vref, 3.125}, {InitialValues::vs, 1.75}, {InitialValues::vuel, 4.0}, {InitialValues::efd, 4.75}})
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

        // A negative field voltage needs an exciter without its lower limit.
        auto negative                                 = exciter;
        negative.initial_values[InitialValues::vref]  = constant({-0.25});
        negative.initial_values[InitialValues::efd]   = constant({-2.25});
        success                                      *= !initializes(makeControllerSystem<ModelT>(negative));
        negative.parameters[Parameters::exclim]       = false;
        success                                      *= initializes(makeControllerSystem<ModelT>(negative));

        // The limiter signal passes the gate or enters the voltage error.
        for (const auto& [selection, vref] : std::vector<std::pair<size_t, double>>{{1, 2.125}, {2, 3.375}, {3, 3.375}})
        {
          auto changed                                 = exciter;
          changed.parameters[Parameters::UEL]          = selection;
          changed.initial_values[InitialValues::vref]  = constant({vref});
          data                                         = makeControllerSystem<ModelT>(changed);
          success                                     *= initializes(data);

          data.device.back().signal_inputs  = {{"speed", 1}};
          success                          *= initializes(data);
        }

        // Without Ke the regulator output is a tenth of its upper limit, which needs a field voltage.
        auto automatic                                 = exciter;
        automatic.parameters[Parameters::Ke]           = 0.0;
        automatic.initial_values[InitialValues::vref]  = constant({1.0});
        success                                       *= initializes(makeControllerSystem<ModelT>(automatic));
        automatic.initial_values[InitialValues::efd]   = constant({0.0});
        success                                       *= !initializes(makeControllerSystem<ModelT>(automatic));

        return success.report(__func__);
      }

      /// Every documented equation, output and monitor, evaluated by hand at one state and at the limits, and the derivatives.
      TestOutcome equations()
      {
        TestStatus success = true;

        auto exciter = makeEsdc1aData();
        monitorAll(exciter);
        success *= outputsMatch<ModelT>(exciter, {{Outputs::efd, {10}}});

        SystemT system(makeControllerSystem<ModelT>(exciter));
        success *= system.allocate() == 0;

        // The rate of the field voltage is -3.
        const std::vector<double> f{
            -6.0,   // -3 + (-0.5 - 1.75) / 0.75
            0.25,   // -0.75 + (3.75 - 1.25) / 2.5
            -0.5,   // -1.5 + (0.5 + 3 * 2.5) / 8
            -7.0,   // -2 + (-2 + 0.375 * -3) / 0.625
            -2.25,  // -2.75 + (2.75 - 0.25) / 5
            1.5,    // -2.75 + 4 + 3.5 - 1.25 - 2
            -0.625, // -1.5 + 0.25 + 0.25 * (2.75 - 0.25)
            -0.25,  // -2.5 + 2.25
            3.5,    // 1.5 + 0.5 * 2 * 2
            1.25,   // -1.75 + 1.5 * 3 - 1.5
            2.0,    // -3.25 + 1.75 * 3
        };
        success *= matches("f", evaluateController(system, "Esdc1a_EXC1", INPUTS, Y, YP), f);
        success *= monitorsMatch(system, 0.0, "t,Esdc1a_EXC1_efd,Esdc1a_EXC1_vc,Esdc1a_EXC1_vr,"
                                              "Esdc1a_EXC1_vf,Esdc1a_EXC1_se,Esdc1a_EXC1_vfe",
                                 {0.0, 3.25, 1.25, -0.5, 2.0, -1.5, 1.75});

        // Below zero the field voltage only rises.
        for (const auto& [vr, efdp, expected] : std::vector<std::array<double, 3>>{{3.0, 0.5, 4.0}, {-3.0, 0.5, -4.0}, {3.0, -0.5, 4.0}, {-3.0, -0.5, 0.0}})
        {
          std::vector<double> y(11, 0.0);
          y[0]     = efdp;
          y[2]     = vr;
          success *= isEqual(evaluateController(system, "Esdc1a_EXC1", {0.0, 0.0, 0.0, 0.0, 0.0}, y, {})[0], expected);
        }

        // The regulator output moves up to its limits and not beyond them.
        for (const auto& [vhv, vr, expected] : std::vector<std::array<double, 3>>{{12.0, 14.0, 2.75}, {12.0, 15.5, 0.0}, {-12.0, -3.0, -4.125}, {-12.0, -4.5, 0.0}})
        {
          std::vector<double> y(11, 0.0);
          y[2]     = vr;
          y[7]     = vhv;
          success *= isEqual(evaluateController(system, "Esdc1a_EXC1", {0.0, 0.0, 0.0, 0.0, 0.0}, y, {})[2], expected);
        }

        // The higher signal passes the gate.
        for (const auto& [vll, vuel, expected] : std::vector<std::array<double, 3>>{{1.5, 0.5, 1.5}, {0.5, 1.5, 1.5}})
        {
          std::vector<double> y(11, 0.0);
          y[6]     = vll;
          success *= isEqual(evaluateController(system, "Esdc1a_EXC1", {0.0, 0.0, 0.0, 0.0, vuel}, y, {})[7], expected);
        }

        success *= jacobianMatchesResidual(system, 1.0e-6);

        return success.report(__func__);
      }

      /// The limiter signal enters the voltage error, and the flags leave out the speed multiplier and the lower limit.
      TestOutcome selections()
      {
        TestStatus success = true;

        SystemT original(makeControllerSystem<ModelT>(makeEsdc1aData()));
        success *= original.allocate() == 0;

        // Only the rows below differ from those of the original.
        const auto f = evaluateController(original, "Esdc1a_EXC1", INPUTS, Y, YP);

        // The rate of the field voltage is -3.
        {
          auto exciter                           = makeEsdc1aData();
          exciter.parameters[Parameters::UEL]    = size_t{2};
          exciter.parameters[Parameters::Spdmlt] = false;
          exciter.parameters[Parameters::exclim] = false;
          SystemT system(makeControllerSystem<ModelT>(exciter));
          success *= system.allocate() == 0;

          auto y         = Y;
          y[0]           = -1.5;
          auto expected  = f;
          expected[5]    = 3.75; // -2.75 + 4 + 3.5 + 2.25 - 1.25 - 2
          expected[7]    = -1.0; // -2.5 + 1.5
          expected[8]    = 1.5;
          expected[9]    = -5.5;  // -1.75 + 1.5 * -1.5 - 1.5
          expected[10]   = -4.75; // -3.25 - 1.5
          success       *= matches("f", evaluateController(system, "Esdc1a_EXC1", INPUTS, y, YP), expected);
          success       *= jacobianMatchesResidual(system, 1.0e-6);
        }

        return success.report(__func__);
      }

      /// The saturation has the given values at its two points.
      TestOutcome saturation()
      {
        TestStatus success = true;

        // One coefficient of zero puts the onset at its voltage, and without coefficients there is no saturation.
        for (const auto& [E1, E2, Se1, Se2, saturation] : std::vector<std::array<double, 5>>{{2.0, 4.0, 0.0, 1.5, 1.5}, {4.0, 2.0, 1.5, 0.0, 1.5}, {4.0, 2.0, 1.125, 0.25, 2.0}, {2.0, 4.0, 0.0, 0.0, 0.0}})
        {
          auto exciter                        = makeEsdc1aData();
          exciter.parameters[Parameters::E1]  = E1;
          exciter.parameters[Parameters::E2]  = E2;
          exciter.parameters[Parameters::Se1] = Se1;
          exciter.parameters[Parameters::Se2] = Se2;

          SystemT system(makeControllerSystem<ModelT>(exciter));
          success *= system.allocate() == 0;

          std::vector<double> y(11, 0.0);
          y[0]     = 3.0;
          success *= isEqual(evaluateController(system, "Esdc1a_EXC1", std::vector<double>(5, 0.0), y, {})[8], saturation);
          success *= jacobianMatchesResidual(system, 1.0e-6);
        }

        return success.report(__func__);
      }

      /// The states are differential, and tolerances are per unit.
      TestOutcome solverSettings()
      {
        TestStatus success = true;

        SystemT system(makeControllerSystem<ModelT>(makeEsdc1aData()));
        success *= system.allocate() == 0;

        success *= system.tagDifferentiable() == 0;
        success *= controllerTags(system, "Esdc1a_EXC1") == std::vector<bool>{true, true, true, true, true, false, false, false, false, false, false};

        success *= system.setAbsoluteTolerance(0.001) == 0;
        success *= matches("tolerance", system.getComponent("Esdc1a_EXC1")->absoluteTolerance(), std::vector<double>(11, 0.001));

        return success.report(__func__);
      }

    private:
      /// State at which the equations are evaluated
      static inline const std::vector<double> INPUTS{3.75, 0.75, 4.0, 3.5, 2.25};
      static inline const std::vector<double> Y{3.0, 1.25, -0.5, 2.0, 0.25, 2.75, 1.5, 2.5, -1.5, 1.75, 3.25};
      static inline const std::vector<double> YP{3.0, 0.75, 1.5, 2.0, 2.75};

      /// Exciter at a field voltage of 2.5 before the speed multiplier of 1.5. The saturation is 0.5 (E - 1)^2.
      static Esdc1aDataT makeEsdc1aData()
      {
        Esdc1aDataT data;
        data.device_class          = "Esdc1a";
        data.disambiguation_string = "EXC1";
        data.parameters            = {{Parameters::Tr, 2.5},
                                      {Parameters::Ka, 3.0},
                                      {Parameters::Ta, 8.0},
                                      {Parameters::Tb, 5.0},
                                      {Parameters::Tc, 1.25},
                                      {Parameters::Vrmax, 15.0},
                                      {Parameters::Vrmin, -4.0},
                                      {Parameters::Ke, 1.5},
                                      {Parameters::Te, 0.75},
                                      {Parameters::Kf, 0.375},
                                      {Parameters::Tf1, 0.625},
                                      {Parameters::Spdmlt, true},
                                      {Parameters::E1, 2.0},
                                      {Parameters::E2, 4.0},
                                      {Parameters::Se1, 0.25},
                                      {Parameters::Se2, 1.125},
                                      {Parameters::UEL, size_t{0}},
                                      {Parameters::exclim, true}};
        data.signal_outputs        = {{Outputs::efd, 5}};
        data.initial_values        = {{InitialValues::ec, constant({1.25})},
                                      {InitialValues::speed, constant({0.5})},
                                      {InitialValues::vref, constant({2.125})},
                                      {InitialValues::vs, constant({0.75})},
                                      {InitialValues::vuel, constant({-1.25})},
                                      {InitialValues::efd, constant({3.75})}};
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
