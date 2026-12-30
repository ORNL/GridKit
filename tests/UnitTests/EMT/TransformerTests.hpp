/**
 * @file TransformerTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT transformer.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>
#include <sstream>
#include <utility>
#include <variant>
#include <vector>

#include <GridKit/Model/EMT/Component/Transformer/TransformerData.hpp>

#include "TestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class TransformerTests
    {
      using TransformerDataT = EMT::TransformerData<double, size_t>;
      using Parameters       = TransformerDataT::Parameters;
      using ParameterValue   = decltype(TransformerDataT::parameters)::mapped_type;
      using InitialValues    = TransformerDataT::InitialValues;
      using Matrix           = EMT::Matrix<double>;

    public:
      /// Each documented condition on the parameters and the bus ports is enforced.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto v           = constant({0.0, 0.0, 0.0});
        auto       transformer = makeTransformerData();
        transformer.initial_values.clear();

        success *= !rejects(makeTransformerSystem(v, v, transformer));
        success *= rejects(makeTransformerSystem(constant({0.0, 0.0}), v, transformer));
        success *= rejects(makeTransformerSystem(v, constant({0.0, 0.0}), transformer));

        for (const auto port : {EMT::TransformerBuses::bus1, EMT::TransformerBuses::bus2})
        {
          auto invalid = transformer;
          invalid.buses.erase(port);
          success *= rejects(makeTransformerSystem(v, v, invalid));
        }

        for (const auto parameter : {Parameters::S, Parameters::V1, Parameters::V2, Parameters::f, Parameters::X, Parameters::I0})
        {
          auto invalid = transformer;
          invalid.parameters.erase(parameter);
          success *= rejects(makeTransformerSystem(v, v, invalid));
        }

        // The core loss takes a current of 1.5, and the magnetizing inductance is 0.5.
        const std::vector<std::pair<Parameters, ParameterValue>> invalid_values{
            {Parameters::S, -15.0},
            {Parameters::V1, 0.0},
            {Parameters::V2, 0.0},
            {Parameters::f, 0.0},
            {Parameters::tap, 0.0},
            {Parameters::R, -0.5},
            {Parameters::X, 0.0},
            {Parameters::I0, 1.5},
            {Parameters::P0, -0.5},
            {Parameters::knee, 0.0},
            {Parameters::Lsat, 0.0},
            {Parameters::Lsat, 0.5},
            {Parameters::split, -0.5},
            {Parameters::split, 1.5}};
        for (const auto& [parameter, value] : invalid_values)
        {
          auto invalid                   = transformer;
          invalid.parameters[parameter]  = value;
          success                       *= rejects(makeTransformerSystem(v, v, invalid));
        }

        // The windings of a terminal are all to ground or all between two phases.
        for (const auto& map : {Matrix{{1.0, 0.0}, {0.0, 1.0}},
                                Matrix{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 1.0}},
                                Matrix{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 0.0}},
                                Matrix{{1.0, 0.0, 0.0}, {1.0, 1.0, 0.0}, {0.0, 0.0, 1.0}},
                                Matrix{{1.0, 0.0, 0.0}, {-1.0, 1.0, 0.0}, {-1.0, 0.0, 1.0}},
                                Matrix{{1.0, 0.0, 0.0}, {0.5, 1.0, 0.0}, {0.0, 0.0, 1.0}},
                                Matrix{{1.0, 0.0, 0.0}, {-1.0, 1.0, 0.0}, {0.0, 0.0, 1.0}}})
        {
          for (const auto parameter : {Parameters::P1, Parameters::P2})
          {
            auto invalid                   = transformer;
            invalid.parameters[parameter]  = map;
            success                       *= rejects(makeTransformerSystem(v, v, invalid));
          }
        }

        return success.report(__func__);
      }

      /// A case file gives the map of a terminal by rows.
      TestOutcome caseFile()
      {
        TestStatus success = true;

        std::istringstream input(R"({
          "params": {"freq_base": 60.0, "va_base": 1.0},
          "buses": [],
          "devices": [{"class": "Transformer", "id": "T1", "params": {"P2": [[1, 0, -1], [-1, 1, 0], [0, -1, 1]]}}]
        })");
        const auto         transformer = EMT::parseSystemModelData(input).device.at(0);

        success *= std::get<Matrix>(transformer.parameters.at("P2")) == makeDelta();

        for (const std::string matrix : {"[[1], [0, 1]]", "[[1, true]]", "[[]]"})
        {
          std::istringstream malformed(R"({"params":{"freq_base":60,"va_base":1},"buses":[],
            "devices":[{"class":"Transformer","id":"T1","params":{"P2":)"
                                       + matrix + "}}]}");
          success *= throws<std::invalid_argument>([&]
                                                   { EMT::parseSystemModelData(malformed); });
        }

        return success.report(__func__);
      }

      /// The voltages and the series current set the flux linkages and the winding currents below the knee.
      TestOutcome operatingPoint()
      {
        TestStatus success = true;

        // At twice the rated frequency the node voltages are 4 + 2j and 2 - 2j. The nodes have the admittances 1.125 - 0.75j and
        // 0.375 - 0.25j to ground. The windings of terminal 1 are between two phases.
        const auto winding = balanced(4.0, 19.1, 7.575);
        const auto v2      = balanced(4.0, 8.1, -10.3);
        const auto i12     = balanced(4.0, 0.2, -0.1);

        InitialValue v1{.omega = 4.0, .values = {}};
        for (size_t phase = 0; phase < 3; ++phase)
        {
          const auto& next     = winding.values[phase];
          const auto& previous = winding.values[(phase + 2) % 3];
          v1.values.push_back({(next[0] - previous[0]) / 3.0, (next[1] - previous[1]) / 3.0});
        }

        auto transformer = makeTransformerData();
        transformer.parameters.erase(Parameters::P2);
        transformer.parameters[Parameters::P1]         = makeDelta();
        transformer.parameters[Parameters::V1]         = std::sqrt(8.0);
        transformer.parameters[Parameters::V2]         = std::sqrt(96.0);
        transformer.initial_values[InitialValues::i12] = i12;

        // The flux linkages lag the node voltages by a quarter period.
        const auto psi1 = balanced(4.0, 1.0, -2.0);
        const auto psi2 = balanced(4.0, -1.0, -1.0);
        const auto iw1  = balanced(4.0, 6.2, -0.85);
        const auto iw2  = balanced(4.0, 0.1, -2.3);

        std::vector<double> y;
        std::vector<double> yp;
        for (const auto& value : {i12, psi1, psi2, iw1, iw2})
        {
          for (const auto& [re, im] : value.values)
          {
            y.push_back(re);
            yp.push_back(-4.0 * im);
          }
        }

        SystemT system(makeTransformerSystem(v1, v2, transformer));
        success *= system.allocate() == 0;
        system.yp().setToConst(1.0);
        auto* component  = system.getComponent("Transformer_T1");
        success         *= system.getBus(1)->initialize() == 0;
        success         *= system.getBus(2)->initialize() == 0;
        success         *= component->initialize() == 0;
        success         *= matches("y", component->y(), y, ROUNDING);
        success         *= matches("yp", component->yp(), yp, ROUNDING);
        success         *= system.evaluateResidual() == 0;
        success         *= matches("f", component->getResidual(), std::vector<double>(15), ROUNDING);

        auto wrong                                             = transformer;
        wrong.initial_values[InitialValues::i12].values[0][0] += 0.1;
        SystemT inconsistent(makeTransformerSystem(v1, v2, wrong));
        success *= inconsistent.allocate() == 0;
        success *= inconsistent.getComponent("Transformer_T1")->initialize() < 0;

        // With R = 0 the split can change without changing the node voltages.
        // Both connections are wye. The peak voltage bases are 4 V and 8 V, with tap 2.
        transformer.parameters.erase(Parameters::P1);
        transformer.parameters[Parameters::V1] = std::sqrt(24.0);
        transformer.parameters[Parameters::R]  = 0.0;
        const auto primary                     = balanced(4.0, 16.0, 8.0);
        const auto secondary                   = balanced(4.0, 8.0, -8.0);
        const auto saturates                   = [&](double knee, double split)
        {
          transformer.parameters[Parameters::knee]  = knee;
          transformer.parameters[Parameters::split] = split;
          SystemT saturated(makeTransformerSystem(primary, secondary, transformer));
          saturated.allocate();
          saturated.getBus(1)->initialize();
          saturated.getBus(2)->initialize();
          return saturated.getComponent("Transformer_T1")->initialize() != 0;
        };
        success *= !saturates(3.0, 0.75);
        success *= saturates(2.0, 0.75);
        success *= !saturates(2.0, 0.0);
        success *= saturates(1.0, 0.0);

        // Equal node voltages give zero leakage drop. A nonzero DC current
        // would still have the wrong frequency, and a DC voltage would drive flux.
        const auto ac                                  = balanced(4.0, 4.0, 0.0);
        const auto dc                                  = constant({4.0, 4.0, 4.0});
        transformer.initial_values[InitialValues::i12] = constant({0.1, 0.0, 0.0});
        SystemT mixed(makeTransformerSystem(ac, ac, transformer));
        success *= mixed.allocate() == 0;
        success *= mixed.getComponent("Transformer_T1")->initialize() < 0;

        const auto dead                                = constant({0.0, 0.0, 0.0});
        transformer.initial_values[InitialValues::i12] = dead;
        SystemT steady(makeTransformerSystem(dc, dc, transformer));
        success *= steady.allocate() == 0;
        success *= steady.getComponent("Transformer_T1")->initialize() < 0;

        transformer  = makeTransformerData();
        success     *= initializes(makeTransformerSystem(dead, dead, transformer));
        SystemT compact(makeTransformerSystem(dead, dead, transformer), SystemT::Network::compact);
        success *= compact.allocate() == 0;
        success *= compact.initialize() == 0;
        success *= jacobianMatchesResidual(compact);
        transformer.initial_values.clear();
        success *= !initializes(makeTransformerSystem(dead, dead, transformer));

        return success.report(__func__);
      }

      /// Every documented equation and monitor, evaluated by hand at one state, and the derivatives.
      TestOutcome equations()
      {
        TestStatus success = true;

        auto transformer = makeTransformerData();
        monitorAll(transformer);

        transformer.buses[EMT::TransformerBuses::bus1].phases = {3, 1, 2};
        transformer.buses[EMT::TransformerBuses::bus2].phases = {2, 3, 1};

        // The rated power of 15 VA is a quarter of the system base.
        const auto v    = constant({0.0, 0.0, 0.0});
        auto       data = makeTransformerSystem(v, v, transformer);
        data.va_base    = 60.0;
        SystemT system(data);
        success *= system.allocate() == 0;

        // In winding order the two terminals see (12, -20, 32) and (24, 8, 48).
        auto& bus1  = *system.getBus(1);
        auto& bus2  = *system.getBus(2);
        auto& model = *system.getComponent("Transformer_T1");
        assign(bus1.y(), {-20.0, 32.0, 12.0});
        assign(bus2.y(), {48.0, 24.0, 8.0});
        assign(model.y(), {0.5, -0.5, 1.0, 4.0, 1.0, -5.0, -4.0, 5.0, 1.0, 8.0, -8.0, 16.0, 8.0, -16.0, 16.0});
        assign(model.yp(), {0.5, 1.0, -0.5, 2.0, -2.0, 4.0, -2.0, 4.0, 6.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0});

        success *= system.evaluateResidual() == 0;
        success *= matches("bus 1", bus1.getResidual(), {20.0, -40.0, -20.0}, ROUNDING);
        success *= matches("bus 2", bus2.getResidual(), {-40.0, 10.0, 30.0}, ROUNDING);
        success *= matches("transformer", model.getResidual(), {
                                                                   -2.5, // -5 * 0.5 + 2 - 2
                                                                   -3.0,
                                                                   6.5,
                                                                   1.0, // -2 / 2 + 3 - 0.125 * 8
                                                                   -3.0,
                                                                   4.0,
                                                                   3.0, // 2 / 2 + 2 * (2 - 0.125 * 8)
                                                                   -8.0,
                                                                   -1.0,
                                                                   5.25, // -8 + 0.5 + 0.75 * (14 + 1.5 * 2)
                                                                   4.5,
                                                                   -24.75,
                                                                   -14.5, // -8 + 2 * (-0.5 + 0.25 * (-14 + 1.5 * 2))
                                                                   23.5,
                                                                   -15.5,
                                                               },
                           ROUNDING);
        // i12, psi1, psi2, e1, e2, im1, im2, iw1, iw2
        success *= monitorsMatch(system, 0.0, "t,Transformer_T1_i12[1],Transformer_T1_i12[2],Transformer_T1_i12[3],"
                                              "Transformer_T1_psi1[1],Transformer_T1_psi1[2],Transformer_T1_psi1[3],"
                                              "Transformer_T1_psi2[1],Transformer_T1_psi2[2],Transformer_T1_psi2[3],"
                                              "Transformer_T1_e1[1],Transformer_T1_e1[2],Transformer_T1_e1[3],"
                                              "Transformer_T1_e2[1],Transformer_T1_e2[2],Transformer_T1_e2[3],"
                                              "Transformer_T1_im1[1],Transformer_T1_im1[2],Transformer_T1_im1[3],"
                                              "Transformer_T1_im2[1],Transformer_T1_im2[2],Transformer_T1_im2[3],"
                                              "Transformer_T1_iw1[1],Transformer_T1_iw1[2],Transformer_T1_iw1[3],"
                                              "Transformer_T1_iw2[1],Transformer_T1_iw2[2],Transformer_T1_iw2[3]",
                                 {0.0, 0.5, -0.5, 1.0, 4.0, 1.0, -5.0, -4.0, 5.0, 1.0, 2.0, -4.0, 6.0, 2.0, -6.0, 2.0, 1.875, -1.875, 3.75, 1.125, -2.125, 2.25, 2.0, -2.0, 4.0, 2.0, -4.0, 4.0},
                                 ROUNDING);
        success *= jacobianMatchesResidual(system);

        return success.report(__func__);
      }

      /// The series current and the flux linkages are differential, and tolerances are per unit.
      TestOutcome solverSettings()
      {
        TestStatus success = true;

        const auto v = constant({0.0, 0.0, 0.0});
        SystemT    system(makeTransformerSystem(v, v, makeTransformerData()));
        success *= system.allocate() == 0;

        const auto&       model = *system.getComponent("Transformer_T1");
        std::vector<bool> differential(system.size(), false);
        for (size_t j = 0; j < 9; ++j)
        {
          differential[model.getVariableIndex(j)] = true;
        }
        success *= system.tagDifferentiable() == 0;
        success *= system.tag() == differential;

        success *= system.setAbsoluteTolerance(0.001) == 0;
        success *= matches("tolerance", system.getComponent("Transformer_T1")->absoluteTolerance(), std::vector<double>(15, 0.001));

        return success.report(__func__);
      }

      TestOutcome windings()
      {
        TestStatus success                  = true;
        using Bus                           = EMT::TransformerBuses;
        auto t                              = makeTransformerData();
        t.parameters[Parameters::num_cores] = size_t{1};
        t.parameters.erase(Parameters::P2);
        t.parameters[Parameters::R]          = 0.0;
        t.parameters[Parameters::tap]        = 1.0;
        t.parameters[Parameters::V1]         = std::sqrt(2.0);
        t.parameters[Parameters::V2]         = std::sqrt(0.5);
        t.initial_values[InitialValues::i12] = constant({0.0});

        const InitialValue v1{2.0, {{2.0, 0.0}}};
        const InitialValue v2{2.0, {{1.0, 0.0}, {-1.0, 0.0}}};
        t.buses[Bus::bus2].phases = {1};
        SystemT single(makeTransformerSystem(v1, v2, t));
        success *= single.allocate() == 0;
        success *= single.getComponent("Transformer_T1")->initialize() == 0;
        success *= single.getComponent("Transformer_T1")->size() == 5;
        success *= jacobianMatchesResidual(single);

        // One core, split secondary. Both windings share a bus with opposite polarities.
        t.parameters[Parameters::V3]         = std::sqrt(0.5);
        t.parameters[Parameters::P3]         = Matrix{{-1.0}};
        t.parameters[Parameters::X13]        = 8.0;
        t.parameters[Parameters::X23]        = 6.0;
        t.buses[Bus::bus3]                   = {2, {2}};
        t.initial_values[InitialValues::i13] = constant({0.0});
        SystemT split(makeTransformerSystem(v1, v2, t));
        success      *= split.allocate() == 0;
        success      *= split.getBus(1)->initialize() == 0;
        success      *= split.getBus(2)->initialize() == 0;
        auto* device  = split.getComponent("Transformer_T1");
        success      *= device->initialize() == 0;
        success      *= device->size() == 8;
        success      *= split.evaluateResidual() == 0;
        success      *= matches("f", device->getResidual(), std::vector<double>(8), ROUNDING);
        success      *= jacobianMatchesResidual(split);

        t.parameters[Parameters::X23]  = 100.0;
        success                       *= rejects(makeTransformerSystem(v1, v2, t));
        t.parameters[Parameters::X23]  = 6.0;
        t.buses.erase(Bus::bus3);
        success *= rejects(makeTransformerSystem(v1, v2, t));

        // Independent unbalanced cores at rated frequency with no leakage drop.
        auto bank = makeTransformerData();
        bank.parameters.erase(Parameters::P2);
        bank.parameters[Parameters::V2]  = bank.parameters.at(Parameters::V1);
        bank.parameters[Parameters::R]   = 0.0;
        bank.parameters[Parameters::tap] = 1.0;
        const InitialValue v{2.0, {{1.0, 0.0}, {0.0, 0.5}, {0.25, 0.5}}};
        SystemT            unbalanced(makeTransformerSystem(v, v, bank));
        success *= unbalanced.allocate() == 0;
        success *= unbalanced.getComponent("Transformer_T1")->initialize() == 0;
        return success.report(__func__);
      }

    private:
      static SystemDataT makeTransformerSystem(const InitialValue& v1, const InitialValue& v2, const TransformerDataT& transformer)
      {
        auto data = makeSystemData(v1);
        data.bus.push_back(makeBusData(2, v2));
        data.device.push_back(EMT::deviceData(EMT::TRANSFORMER_MANIFEST, transformer));
        return data;
      }

      /// Rounding of the square roots in the ratings and of terms that cancel, at most 1.2e-15
      static constexpr double ROUNDING = 2.0e-15;

      /// Connection of each winding between two phases
      static Matrix makeDelta()
      {
        return {{1.0, 0.0, -1.0}, {-1.0, 1.0, 0.0}, {0.0, -1.0, 1.0}};
      }

      /// Wye to delta transformer between buses 1 and 2 without a current, whose rated frequency is 2 rad/s.
      /// The peak bases are 4 V and 2.5 A at terminal 1, and 8 V and 1.25 A at terminal 2.
      static TransformerDataT makeTransformerData()
      {
        TransformerDataT data;
        data.device_class          = "Transformer";
        data.disambiguation_string = "T1";
        data.parameters            = {{Parameters::S, 15.0},
                                      {Parameters::V1, std::sqrt(24.0)},
                                      {Parameters::V2, std::sqrt(32.0)},
                                      {Parameters::f, std::numbers::inv_pi},
                                      {Parameters::P2, makeDelta()},
                                      {Parameters::tap, 2.0},
                                      {Parameters::R, 0.25},
                                      {Parameters::X, 10.0},
                                      {Parameters::I0, 2.5},
                                      {Parameters::P0, 22.5},
                                      {Parameters::knee, 3.0},
                                      {Parameters::Lsat, 0.125},
                                      {Parameters::split, 0.75}};
        data.buses                 = {{EMT::TransformerBuses::bus1, {1, {}}}, {EMT::TransformerBuses::bus2, {2, {}}}};
        data.initial_values        = {{InitialValues::i12, constant({0.0, 0.0, 0.0})}};
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
