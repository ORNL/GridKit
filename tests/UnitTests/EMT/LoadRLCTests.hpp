/**
 * @file LoadRLCTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT parallel RLC load.
 */

#pragma once

#include <vector>

#include <GridKit/Model/EMT/Component/Load/LoadRLC/LoadRLCData.hpp>

#include "TestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class LoadRLCTests
    {
      using LoadRLCDataT  = EMT::LoadRLCData<double, size_t>;
      using Parameters    = LoadRLCDataT::Parameters;
      using InitialValues = LoadRLCDataT::InitialValues;

    public:
      /// Each documented condition on the parameters and the bus port is enforced.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto v    = constant({0.0, 0.0});
        auto       load = makeLoadRLCData(constant({0.0, 0.0}));
        load.initial_values.clear();

        success *= !rejects(makeLoadSystem(v, load));
        success *= rejects(makeLoadSystem(constant({0.0}), load));

        auto invalid = load;
        invalid.buses.clear();
        success *= rejects(makeLoadSystem(v, invalid));

        invalid = load;
        invalid.parameters.erase(Parameters::num_phases);
        success *= rejects(makeLoadSystem(v, invalid));

        // A load without one of the branches is valid. A branch has a positive value for each phase.
        for (const auto branch : {Parameters::R, Parameters::L, Parameters::C})
        {
          auto changed = load;
          changed.parameters.erase(branch);
          success *= !rejects(makeLoadSystem(v, changed));
          for (const auto& values : {std::vector{1.0}, std::vector{1.0, 0.0}, std::vector{1.0, -1.0}})
          {
            changed.parameters[branch]  = values;
            success                    *= rejects(makeLoadSystem(v, changed));
          }
        }

        return success.report(__func__);
      }

      /// The inductors have the part of the current that the other branches leave.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        // At 4 rad/s the resistor, inductor and capacitor currents are -2, 2j and -4j in phase 1, and -j, -1 and 2 in phase 2.
        const InitialValue v{.omega = 4.0, .values = {{4.0, 0.0}, {0.0, 4.0}}};
        auto               load = makeLoadRLCData({.omega = 4.0, .values = {{-2.0, -2.0}, {1.0, -1.0}}});

        SystemT system(makeLoadSystem(v, load));
        success         *= system.allocate() == 0;
        auto* component  = system.getComponent("LoadRLC_LD1");
        success         *= system.getBus(1)->initialize() == 0;
        success         *= component->initialize() == 0;
        success         *= matches("y", component->y(), {0.0, -1.0});
        success         *= matches("yp", component->yp(), {-8.0, 0.0});
        success         *= system.evaluateResidual() == 0;
        success         *= matches("f", component->getResidual(), {0.0, 0.0});

        // A wrong real part of the inductor current still gives the same initial derivative.
        auto wrong                                           = load;
        wrong.initial_values[InitialValues::i].values[0][0] += 1.0;
        SystemT inconsistent(makeLoadSystem(v, wrong));
        success *= inconsistent.allocate() == 0;
        success *= inconsistent.getComponent("LoadRLC_LD1")->initialize() < 0;

        auto    dc = makeLoadRLCData(constant({1.0, -2.0}));
        SystemT steady(makeLoadSystem(constant({0.0, 0.0}), dc));
        success        *= steady.allocate() == 0;
        auto& inductor  = *steady.getComponent("LoadRLC_LD1");
        success        *= inductor.initialize() == 0;
        success        *= matches("DC current", inductor.y(), {1.0, -2.0});
        success        *= matches("DC derivative", inductor.yp(), {0.0, 0.0});
        SystemT energized(makeLoadSystem(constant({1.0, 0.0}), dc));
        success *= energized.allocate() == 0;
        success *= energized.getComponent("LoadRLC_LD1")->initialize() < 0;

        // Without inductors, the resistors and the capacitors must have all of the current.
        load.parameters.erase(Parameters::L);
        SystemT mismatched(makeLoadSystem(v, load));
        success *= mismatched.allocate() == 0;
        success *= mismatched.getComponent("LoadRLC_LD1")->initialize() != 0;

        load.initial_values[InitialValues::i] = InitialValue{.omega = 4.0, .values = {{-2.0, -4.0}, {2.0, -1.0}}};
        SystemT matched(makeLoadSystem(v, load));
        success *= matched.allocate() == 0;
        success *= matched.getComponent("LoadRLC_LD1")->initialize() == 0;

        // A load at phase 2 has the voltage of that phase.
        load            = makeLoadRLCData({.omega = 4.0, .values = {{1.0, -1.0}}});
        load.parameters = {{Parameters::num_phases, size_t{1}}, {Parameters::R, std::vector{4.0}}, {Parameters::L, std::vector{1.0}}, {Parameters::C, std::vector{0.125}}};
        load.buses      = {{EMT::LoadRLCBuses::bus, {1, {2}}}};
        monitorAll(load);
        SystemT phase(makeLoadSystem(v, load));
        success   *= phase.allocate() == 0;
        component  = phase.getComponent("LoadRLC_LD1");
        success   *= phase.getBus(1)->initialize() == 0;
        success   *= component->initialize() == 0;
        success   *= monitorsMatch(phase, 0.0, "t,LoadRLC_LD1_i_l,LoadRLC_LD1_i", {0.0, -1.0, 1.0});

        load.initial_values.clear();
        success *= !initializes(makeLoadSystem(constant({0.0, 0.0}), load));

        return success.report(__func__);
      }

      /// Every documented equation and monitor, evaluated by hand at one state, and the derivatives.
      TestOutcome equations()
      {
        TestStatus success = true;

        auto load = makeLoadRLCData(constant({0.0, 0.0}));
        monitorAll(load);

        load.buses[EMT::LoadRLCBuses::bus].phases = {3, 1};
        SystemT system(makeLoadSystem(constant({0.0, 0.0, 0.0}), load));
        success     *= system.allocate() == 0;
        auto& bus    = *system.getBus(1);
        auto& model  = *system.getComponent("LoadRLC_LD1");
        assign(bus.y(), {2.0, 9.0, 1.0});
        assign(bus.yp(), {8.0, 7.0, 4.0});
        assign(model.y(), {3.0, -1.0});
        assign(model.yp(), {2.0, 1.0});

        success *= system.evaluateResidual() == 0;
        success *= matches("bus", bus.getResidual(), {-2.5, 0.0, 1.5});
        success *= matches("load", model.getResidual(), {-2.0, -3.0});
        success *= monitorsMatch(system, 0.0, "t,LoadRLC_LD1_i_l[1],LoadRLC_LD1_i_l[2],LoadRLC_LD1_i[1],LoadRLC_LD1_i[2]", {0.0, 3.0, -1.0, 1.5, -2.5});
        success *= jacobianMatchesResidual(system);

        return success.report(__func__);
      }

      /// The voltage of a capacitor and the current of an inductor are differential, and tolerances follow the system base.
      TestOutcome solverSettings()
      {
        TestStatus success = true;

        auto    load = makeLoadRLCData(constant({0.0, 0.0}));
        SystemT system(makeLoadSystem(constant({0.0, 0.0}), load));
        success *= system.allocate() == 0;
        success *= system.tagDifferentiable() == 0;
        success *= system.tag() == std::vector<bool>{true, true, true, true};

        // 1 kV, and 1 MVA over 1 kV
        success *= system.setAbsoluteTolerance(0.001) == 0;
        success *= matches("tolerance", system.absoluteTolerance(), {1.0, 1.0, 1.0, 1.0});

        load.parameters.erase(Parameters::C);
        SystemT inductive(makeLoadSystem(constant({0.0, 0.0}), load));
        success *= inductive.allocate() == 0;
        success *= inductive.tagDifferentiable() == 0;
        for (size_t phase = 0; phase < 2; ++phase)
        {
          success *= !inductive.tag()[inductive.getBus(1)->getVariableIndex(phase)];
          success *= inductive.tag()[inductive.getComponent("LoadRLC_LD1")->getVariableIndex(phase)];
        }

        load.parameters.erase(Parameters::L);
        SystemT resistive(makeLoadSystem(constant({0.0, 0.0}), load));
        success *= resistive.allocate() == 0;
        success *= resistive.getComponent("LoadRLC_LD1")->size() == 0;
        success *= resistive.initialize() == 0;
        success *= jacobianMatchesResidual(resistive);

        return success.report(__func__);
      }

    private:
      static SystemDataT makeLoadSystem(const InitialValue& v, const LoadRLCDataT& load)
      {
        auto data = makeSystemData(v);
        data.device.push_back(EMT::deviceData(EMT::LOADRLC_MANIFEST, load));
        return data;
      }

      /// Load on bus 1 with the current `i` and different values in its two phases
      static LoadRLCDataT makeLoadRLCData(const InitialValue& i)
      {
        LoadRLCDataT data;
        data.device_class          = "LoadRLC";
        data.disambiguation_string = "LD1";
        data.parameters            = {{Parameters::num_phases, size_t{2}},
                                      {Parameters::R, std::vector{2.0, 4.0}},
                                      {Parameters::L, std::vector{0.5, 1.0}},
                                      {Parameters::C, std::vector{0.25, 0.125}}};
        data.buses                 = {{EMT::LoadRLCBuses::bus, {1, {}}}};
        data.initial_values        = {{InitialValues::i, i}};
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
