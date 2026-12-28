/**
 * @file SexsPtiTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT SEXS-PTI exciter.
 */

#pragma once

#include <array>
#include <tuple>
#include <utility>
#include <vector>

#include <GridKit/Model/EMT/Component/Controller/SexsPti/SexsPti.hpp>

#include "ControllerTestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class SexsPtiTests
    {
      using ModelT        = EMT::SexsPti<double, size_t>;
      using SexsPtiDataT  = ModelT::ModelDataT;
      using Parameters    = SexsPtiDataT::Parameters;
      using Outputs       = SexsPtiDataT::SignalOutputs;
      using InitialValues = SexsPtiDataT::InitialValues;

    public:
      /// Each documented condition on the parameters and the signals is enforced.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto exciter  = makeSexsPtiData();
        success            *= !rejects(makeControllerSystem<ModelT>(exciter));

        for (const auto& [parameter, value] : std::vector<std::pair<Parameters, double>>{{Parameters::Ta, -0.5},
                                                                                         {Parameters::Tb, 0.0},
                                                                                         {Parameters::Te, 0.0},
                                                                                         {Parameters::K, 0.0},
                                                                                         {Parameters::Efdmin, 4.0}})
        {
          auto invalid                   = exciter;
          invalid.parameters[parameter]  = value;
          success                       *= rejects(makeControllerSystem<ModelT>(invalid));
        }

        auto invalid = exciter;
        invalid.signal_outputs.clear();
        success *= rejects(makeControllerSystem<ModelT>(invalid));

        return success.report(__func__);
      }

      /// The field voltage sets the lead-lag state and the voltage error.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        const auto exciter = makeSexsPtiData();

        SystemT system(makeControllerSystem<ModelT>(exciter));
        success *= system.allocate() == 0;
        system.y().setToConst(1.0);
        system.yp().setToConst(1.0);
        success *= system.initialize() == 0;

        const auto* component  = system.getComponent("SexsPti_EXC1");
        success               *= matches("y", component->y(), {0.5, 1.5, 0.5});
        success               *= matches("yp", component->yp(), std::vector<double>(3, 0.0));

        // Inputs that the case leaves out keep their initial values.
        auto data                         = makeControllerSystem<ModelT>(exciter);
        data.device.back().signal_inputs  = {};
        success                          *= initializes(data);

        // Each value must agree with the others.
        for (const auto& [value, wrong] : std::vector<std::pair<InitialValues, double>>{{InitialValues::ec, 2.125}, {InitialValues::vref, 2.25}, {InitialValues::vs, 1.5}, {InitialValues::vuel, 0.75}, {InitialValues::voel, 1.125}, {InitialValues::efd, 2.5}})
        {
          auto invalid                                                                    = data;
          invalid.device.back().initial_values[std::string(Utilities::enum_name(value))]  = constant({wrong});
          success                                                                        *= !initializes(invalid);
        }

        // The field voltage may rest at its limits, not outside them.
        for (const auto& [limit, value, valid] : std::vector<std::tuple<Parameters, double, bool>>{{Parameters::Efdmax, 1.25, false}, {Parameters::Efdmax, 1.5, true}, {Parameters::Efdmin, 1.5, true}, {Parameters::Efdmin, 1.75, false}})
        {
          auto changed               = exciter;
          changed.parameters[limit]  = value;
          success                   *= initializes(makeControllerSystem<ModelT>(changed)) == valid;
        }

        return success.report(__func__);
      }

      /// Every documented equation, output and monitor, evaluated by hand at one state and at the limits, and the derivatives.
      TestOutcome equations()
      {
        TestStatus success = true;

        auto exciter = makeSexsPtiData();
        monitorAll(exciter);
        success *= outputsMatch<ModelT>(exciter, {{Outputs::efd, {1}}});

        SystemT system(makeControllerSystem<ModelT>(exciter));
        success *= system.allocate() == 0;

        const std::vector<double> f{
            -4.75, // -2.75 + (3.25 - 3.75) / 0.25
            0.25,  // -0.5 + (3 * (3.75 + 3 * (3.25 - 3.75)) - 0.75) / 8
            6.5,   // -3.25 - 1.25 + 2 + 2.75 + 2.25 + 4
        };
        success *= matches("f", evaluateController(system, "SexsPti_EXC1", {1.25, 2.0, 2.75, 2.25, 4.0}, {3.75, 0.75, 3.25}, {2.75, 0.5}), f);
        success *= monitorsMatch(system, 0.0, "t,SexsPti_EXC1_efd", {0.0, 0.75});

        // The field voltage moves up to its limits and not beyond them.
        for (const auto& [vtr, efd, expected] : std::vector<std::array<double, 3>>{{8.0, 3.0, 2.625}, {8.0, 4.5, 0.0}, {-8.0, 0.0, -3.0}, {-8.0, -1.0, 0.0}})
        {
          success *= isEqual(evaluateController(system, "SexsPti_EXC1", {0.0, 0.0, 0.0, 0.0, 0.0}, {vtr, efd, vtr}, {})[1], expected);
        }

        success *= jacobianMatchesResidual(system, 1.0e-6);

        return success.report(__func__);
      }

      /// The states are differential, and tolerances are per unit.
      TestOutcome solverSettings()
      {
        TestStatus success = true;

        SystemT system(makeControllerSystem<ModelT>(makeSexsPtiData()));
        success *= system.allocate() == 0;

        success *= system.tagDifferentiable() == 0;
        success *= controllerTags(system, "SexsPti_EXC1") == std::vector<bool>{true, true, false};

        success *= system.setAbsoluteTolerance(0.001) == 0;
        success *= matches("tolerance", system.getComponent("SexsPti_EXC1")->absoluteTolerance(), std::vector<double>(3, 0.001));

        return success.report(__func__);
      }

    private:
      /// Exciter at a field voltage of 1.5 with a voltage error of 0.5
      static SexsPtiDataT makeSexsPtiData()
      {
        SexsPtiDataT data;
        data.device_class          = "SexsPti";
        data.disambiguation_string = "EXC1";
        data.parameters            = {{Parameters::Ta, 0.75},
                                      {Parameters::Tb, 0.25},
                                      {Parameters::Te, 8.0},
                                      {Parameters::K, 3.0},
                                      {Parameters::Efdmax, 4.0},
                                      {Parameters::Efdmin, -0.5}};
        data.signal_outputs        = {{Outputs::efd, 5}};
        data.initial_values        = {{InitialValues::ec, constant({1.125})},
                                      {InitialValues::vref, constant({1.25})},
                                      {InitialValues::vs, constant({0.5})},
                                      {InitialValues::vuel, constant({-0.25})},
                                      {InitialValues::voel, constant({0.125})},
                                      {InitialValues::efd, constant({1.5})}};
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
