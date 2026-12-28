/**
 * @file LoadPQTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT constant-power load.
 */

#pragma once

#include <numbers>
#include <utility>
#include <vector>

#include <GridKit/Model/EMT/Component/Load/LoadPQ/LoadPQ.hpp>

#include "TestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class LoadPQTests
    {
      using ModelT        = EMT::LoadPQ<double, size_t>;
      using LoadPQDataT   = ModelT::ModelDataT;
      using Parameters    = LoadPQDataT::Parameters;
      using InitialValues = LoadPQDataT::InitialValues;

    public:
      /// Each documented condition on the parameters and the bus port is enforced.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto v    = constant({0.0, 0.0, 0.0});
        const auto load = makeLoadPQData(v);

        success *= !rejects(makeLoadPQSystem(v, {load}));
        success *= rejects(makeLoadPQSystem(constant({0.0, 0.0}), {load}));

        auto invalid = load;
        invalid.buses.clear();
        success *= rejects(makeLoadPQSystem(v, {invalid}));

        for (const auto parameter : {Parameters::Vmin, Parameters::Tv})
        {
          invalid                        = load;
          invalid.parameters[parameter]  = 0.0;
          success                       *= rejects(makeLoadPQSystem(v, {invalid}));
        }

        return success.report(__func__);
      }

      /// The voltage phasors without their mean set the measured voltage, and loads of opposite power balance each other.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        // Without the mean 1 + 2j the voltages are 8, -4 + 4j and -4 - 4j. The powers over the squared voltage are 1.5 and 0.75.
        constexpr double   SQRT3 = std::numbers::sqrt3;
        const InitialValue v{.omega = OMEGA, .values = {{9.0, 2.0}, {-3.0, 6.0}, {-3.0, -2.0}}};
        const InitialValue i{.omega = OMEGA, .values = {{-12.0, -2.0 * SQRT3}, {6.0 + 3.0 * SQRT3, SQRT3 - 6.0}, {6.0 - 3.0 * SQRT3, SQRT3 + 6.0}}};

        auto opposite = i;
        for (auto& [re, im] : opposite.values)
        {
          re = -re;
          im = -im;
        }
        auto load                        = makeLoadPQData(i);
        auto source                      = makeLoadPQData(opposite);
        source.disambiguation_string     = "LD2";
        source.parameters[Parameters::P] = -96.0;
        source.parameters[Parameters::Q] = -48.0;

        SystemT system(makeLoadPQSystem(v, {load, source}));
        success *= system.allocate() == 0;
        system.y().setToConst(1.0);
        system.yp().setToConst(1.0);
        success *= system.initialize() == 0;

        // The square is 6 at the initial time and 4 in the mean.
        success *= matches("y", system.getComponent("LoadPQ_LD1")->y(), {-12.0, 6.0 + 3.0 * SQRT3, 6.0 - 3.0 * SQRT3, 4.0});
        success *= matches("yp", system.getComponent("LoadPQ_LD1")->yp(), {16.0 * SQRT3, 48.0 - 8.0 * SQRT3, -48.0 - 8.0 * SQRT3, 8.0});

        std::swap(load.initial_values, source.initial_values);
        success *= !initializes(makeLoadPQSystem(v, {load, source}));

        return success.report(__func__);
      }

      /// Every documented equation and monitor, evaluated by hand above and below the lowest voltage, and the derivatives.
      TestOutcome equations()
      {
        TestStatus success = true;

        const auto v    = constant({0.0, 0.0, 0.0});
        auto       load = makeLoadPQData(v);
        monitorAll(load);

        SystemT system(makeLoadPQSystem(v, {load}));
        success         *= system.allocate() == 0;
        auto* component  = system.getComponent("LoadPQ_LD1");

        // Without their mean the voltages are 5, -1 and -4. The powers over the squared voltage are 2 and 1, then 6 and 3.
        constexpr double SQRT3 = std::numbers::sqrt3;
        assign(system.getBus(1)->y(), {7.0, 1.0, -2.0});
        assign(component->y(), {1.0, -2.0, 4.0, 3.0});
        assign(component->yp(), {0.5, 0.5, 0.5, 3.0});
        success *= system.evaluateResidual() == 0;
        success *= matches("f", component->getResidual(), {-11.0 - SQRT3, 4.0 + 3.0 * SQRT3, 4.0 - 2.0 * SQRT3, -4.5});
        success *= matches("bus", system.getBus(1)->getResidual(), {1.0, -2.0, 4.0});
        success *= monitorsMatch(system, 0.0, "t,LoadPQ_LD1_i[1],LoadPQ_LD1_i[2],LoadPQ_LD1_i[3],LoadPQ_LD1_vms", {0.0, 1.0, -2.0, 4.0, 48.0});

        component->y().getData()[3]  = 0.0;
        success                     *= system.evaluateResidual() == 0;
        success                     *= matches("low voltage", component->getResidual(), {-31.0 - 3.0 * SQRT3, 8.0 + 9.0 * SQRT3, 20.0 - 6.0 * SQRT3, 7.5});

        success *= jacobianMatchesResidual(system);

        return success.report(__func__);
      }

      /// Only the measured voltage is differential, and the tolerances follow the system power base and the bus base voltage.
      TestOutcome solverSettings()
      {
        TestStatus success = true;

        const auto v = constant({0.0, 0.0, 0.0});
        SystemT    system(makeLoadPQSystem(v, {makeLoadPQData(v)}));
        success *= system.allocate() == 0;

        success *= system.tagDifferentiable() == 0;
        success *= system.tag() == std::vector<bool>{false, false, false, true, false, false, false};

        // 1 kVA over 1 kV, and 1000 V^2 over 16 V^2
        success *= system.setAbsoluteTolerance(0.001) == 0;
        success *= matches("tolerance", system.getComponent("LoadPQ_LD1")->absoluteTolerance(), {1.0, 1.0, 1.0, 62.5});

        return success.report(__func__);
      }

    private:
      static SystemDataT makeLoadPQSystem(const InitialValue& v, const std::vector<LoadPQDataT>& devices)
      {
        auto data = makeSystemData(v);
        for (const auto& device : devices)
        {
          data.device.push_back(EMT::deviceData(ModelT::MANIFEST, device));
        }
        return data;
      }

      static constexpr double OMEGA = 8.0;

      /// Load of 96 W and 48 var at bus 1 with the current `i`
      static LoadPQDataT makeLoadPQData(const InitialValue& i)
      {
        LoadPQDataT data;
        data.device_class          = "LoadPQ";
        data.disambiguation_string = "LD1";
        data.parameters            = {{Parameters::P, 96.0}, {Parameters::Q, 48.0}, {Parameters::Vmin, 4.0}, {Parameters::Tv, 0.25}};
        data.buses                 = {{LoadPQDataT::Buses::bus, {1, {}}}};
        data.initial_values        = {{InitialValues::i, i}};
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
