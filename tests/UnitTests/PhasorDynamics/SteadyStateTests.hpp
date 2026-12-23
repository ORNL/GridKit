#pragma once

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include <GridKit/Model/OptimalPowerFlow/Limit/Limit.hpp>
#include <GridKit/Model/OptimalPowerFlow/SystemModel.hpp>
#include <GridKit/Model/OptimalPowerFlow/Target/Target.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENROU/Genrou.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModel.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelData.hpp>
#include <GridKit/Model/SteadyState.hpp>
#include <GridKit/Testing/Testing.hpp>
#include <GridKit/Utilities/MapFromCsr.hpp>

namespace GridKit
{
  namespace Testing
  {
    namespace OPF = GridKit::OptimalPowerFlow;
    namespace PD  = GridKit::PhasorDynamics;

    /**
     * @brief Steady state of a two-bus PhasorDynamics case with targets and limits
     *
     * A machine with saturation and its controls at bus 1 supplies a load at bus 2.
     */
    class SteadyStateTests
    {
      using RealT        = double;
      using IdxT         = size_t;
      using DataT        = PD::SystemModelData<RealT, IdxT>;
      using SystemT      = PD::SystemModel<RealT, IdxT>;
      using SteadyStateT = Model::SteadyState<SystemT>;
      using ComponentT   = OPF::Component<RealT, IdxT>;
      using ModelT       = OPF::SystemModel<RealT, IdxT>;

    public:
      /// Each quantity in the objective of its target and the constraint of its limit
      TestOutcome quantities()
      {
        TestStatus success = true;

        SystemT system(caseData());
        system.setInputVariables();
        success *= system.allocate() == 0;

        ModelT model(components(system));
        success *= model.allocate() == 0 && model.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }

        const IdxT voltage = voltageIndex(system);
        const IdxT current = currentIndex(system);

        RealT* x        = model.x().getData();
        x[voltage]      = 0.6;
        x[voltage + 1]  = 0.8;
        x[current]      = 2.0;
        x[current + 1]  = 1.0;
        success        *= model.evaluateObjective() == 0 && model.evaluateConstraints() == 0;

        // Targets of 0.5 for 0.6, 1.0, 2.0, and 1.0
        success *= isEqual(model.f(), 0.5 * (0.01 + 0.25 + 2.25 + 0.25), TOLERANCE);

        const RealT* g  = model.g().getData() + system.size();
        success        *= isEqual(g[0], 0.6, TOLERANCE);
        success        *= isEqual(g[1], 1.0, TOLERANCE);
        success        *= isEqual(g[2], 2.0, TOLERANCE);
        success        *= isEqual(g[3], 1.0, TOLERANCE);

        for (IdxT row = system.size(); row < model.sizeConstraints(); ++row)
        {
          success *= model.gLower().getData()[row] == 0.9 && model.gUpper().getData()[row] == 1.1;
        }

        return success.report(__func__);
      }

      /// The derivatives equal central differences away from rest
      TestOutcome derivatives()
      {
        TestStatus success = true;

        SystemT system(caseData());
        system.setInputVariables();
        success *= system.allocate() == 0;

        ModelT model(components(system));
        success *= model.allocate() == 0 && model.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }

        std::vector<RealT> point(model.x().getData(), model.x().getData() + model.size());
        for (IdxT j = 0; j < point.size(); ++j)
        {
          point[j] += 0.05 * std::sin(static_cast<RealT>(j) + 1.0);
        }

        std::vector<RealT> lambda(model.sizeConstraints());
        for (IdxT i = 0; i < lambda.size(); ++i)
        {
          lambda[i] = std::cos(static_cast<RealT>(i));
        }

        std::copy(point.begin(), point.end(), model.x().getData());
        std::copy(lambda.begin(), lambda.end(), model.lambda().getData());
        success *= model.evaluateJacobian() == 0 && model.evaluateHessian(1.0) == 0;
        success *= model.evaluateGradient() == 0;

        const std::vector<RealT> gradient(model.gradient().getData(), model.gradient().getData() + model.size());

        const auto jacobian = MapFromCsr(model.getCsrJacobian());
        const auto hessian  = MapFromCsr(model.getCsrHessian());

        constexpr RealT step{1.0e-6};
        constexpr RealT tolerance{1.0e-5};
        for (IdxT col = 0; col < point.size(); ++col)
        {
          auto above  = point;
          auto below  = point;
          above[col] += step;
          below[col] -= step;

          success *= isEqual(gradient[col], (objective(model, above) - objective(model, below)) / (2.0 * step), tolerance);

          const auto g_above = constraints(model, above);
          const auto g_below = constraints(model, below);
          for (IdxT row = 0; row < lambda.size(); ++row)
          {
            const RealT difference  = (g_above[row] - g_below[row]) / (2.0 * step);
            success                *= isEqual(entry(jacobian, row, col), difference, tolerance);
          }

          const auto gradient_above = weightedGradient(model, above, lambda);
          const auto gradient_below = weightedGradient(model, below, lambda);
          for (IdxT row = col; row < point.size(); ++row)
          {
            const RealT difference  = (gradient_above[row] - gradient_below[row]) / (2.0 * step);
            success                *= isEqual(entry(hessian, row, col), difference, tolerance);
          }
        }

        return success.report(__func__);
      }

      /// A tracked state satisfies the equations where it starts, without an objective or a solution
      TestOutcome feasibility(const std::filesystem::path& state_file)
      {
        TestStatus success = true;

        // `name.state.json` belongs to `name.case.json`
        const std::string name = state_file.stem().stem().string();

        auto data = PD::parseSystemModelData(state_file.parent_path() / (name + ".case.json"));
        PD::applyState(state_file, data);
        data.monitor_sink.clear();

        SystemT system(data);
        system.setInputVariables();
        success *= system.allocate() == 0;

        std::vector<std::unique_ptr<ComponentT>> list;
        list.push_back(std::make_unique<SteadyStateT>(&system));

        ModelT model(std::move(list));
        success *= model.allocate() == 0 && model.initialize() == 0;
        success *= model.evaluateObjective() == 0 && model.evaluateConstraints() == 0;
        success *= model.f() == 0.0;

        RealT        largest{0.0};
        const RealT* g = model.g().getData();
        for (IdxT row = 0; row < model.sizeConstraints(); ++row)
        {
          largest = std::max(largest, std::abs(g[row]));
        }
        std::cout << name << ": largest residual " << largest << '\n';
        success *= largest < FEASIBILITY;

        return success.report(name.c_str());
      }

    private:
      static constexpr RealT TOLERANCE{1.0e-15};
      static constexpr RealT FEASIBILITY{1.0e-6};

      /// First variable of the machine bus voltage
      static IdxT voltageIndex(SystemT& system)
      {
        return system.getBus(1)->getVariableIndices()[0];
      }

      /// First variable of the machine current
      static IdxT currentIndex(SystemT& system)
      {
        return system.getComponent("Genrou_GN1")->getVariableIndex(static_cast<IdxT>(PD::GenrouInternalVariables::IR));
      }

      /// Steady state of `system` with a target and a limit on each quantity at the machine
      static std::vector<std::unique_ptr<ComponentT>> components(SystemT& system)
      {
        std::vector<std::unique_ptr<ComponentT>> list;
        list.push_back(std::make_unique<SteadyStateT>(&system));

        const IdxT voltage = voltageIndex(system);
        const IdxT current = currentIndex(system);
        addTerms<OPF::VariableValue>(list, "value", voltage);
        addTerms<OPF::VoltageMagnitude>(list, "Vm", voltage);
        addTerms<OPF::ActivePower>(list, "p", voltage, current);
        addTerms<OPF::ReactivePower>(list, "q", voltage, current);
        return list;
      }

      template <typename QuantityT, typename... IndicesT>
      static void addTerms(std::vector<std::unique_ptr<ComponentT>>& list, const std::string& name, IndicesT... variables)
      {
        ComponentT& steady_state = *list.front();
        auto        target       = std::make_unique<OPF::Target<RealT, IdxT, QuantityT>>(OPF::TargetData<RealT>{"target " + name, 0.5});
        auto        limit        = std::make_unique<OPF::Limit<RealT, IdxT, QuantityT>>(OPF::LimitData<RealT>{"limit " + name, 0.9, 1.1});

        IdxT port = 0;
        ((target->connect(port, steady_state, {variables, 0}), limit->connect(port, steady_state, {variables, 0}), ++port), ...);
        list.push_back(std::move(target));
        list.push_back(std::move(limit));
      }

      /// Operating point with a machine current of 0.5 at 1.0 p.u. voltage. The machine is rated at twice the system base.
      static DataT caseData()
      {
        std::istringstream stream(R"({
          "header": {"format_version": 0.2, "format_revision": 0, "case_name": "TwoBus", "case_description": "", "case_comments": ""},
          "params": {"freq_base": 60.0, "va_base": 1.0e8},
          "buses": [{"number": 1, "class": "Bus", "name": "Bus_1", "params": {"kv": 100.0}},
                    {"number": 2, "class": "Bus", "name": "Bus_2", "params": {"kv": 100.0}}],
          "signals": [{"signal_id": 1, "name": "pmech"}, {"signal_id": 2, "name": "efd"}, {"signal_id": 3, "name": "speed"}],
          "devices": [
            {"class": "Branch", "id": "BR1", "ports": {"bus1": 1, "bus2": 2}, "params": {"R": 0.0, "X": 0.1, "G": 0.0, "B": 0.0}},
            {"class": "Genrou", "id": "GN1", "ports": {"bus": 1, "pmech": 1, "efd": 2, "speed": 3}, "params": {"S10": 0.1, "S12": 0.5, "mva": 200.0}},
            {"class": "Tgov1", "id": "GV1", "ports": {"pmech": 1, "speed": 3}, "params": {"Trate": 100.0, "R": 0.05, "T1": 0.5, "T2": 1.0, "T3": 2.0, "Pvmax": 1.0, "Pvmin": 0.0, "Dt": 0.0}},
            {"class": "SexsPti", "id": "EX1", "ports": {"bus": 1, "efd": 2}, "params": {"Ta": 1.0, "Tb": 8.0, "Te": 0.05, "K": 100.0, "Efdmax": 5.0, "Efdmin": -4.0}},
            {"class": "LoadZIP", "id": "LD1", "ports": {"bus": 2}, "params": {"alphaI": 0.3, "alphaP": 0.2}}]
        })");

        auto data = PD::parseSystemModelData(stream);

        data.bus[1].initial_values[PD::BusInitialValues::Vr]         = 1.0;
        data.bus[1].initial_values[PD::BusInitialValues::Vi]         = -0.05;
        data.genrou[0].initial_values[PD::GenrouInitialValues::ir]   = 0.5;
        data.loadzip[0].initial_values[PD::LoadZIPInitialValues::ir] = -0.5;
        return data;
      }

      /// Entry of a sparse matrix, zero where it has none
      static RealT entry(const std::vector<std::map<IdxT, RealT>>& matrix, IdxT row, IdxT col)
      {
        const auto found = matrix[row].find(col);
        if (found == matrix[row].end())
        {
          return 0.0;
        }
        return found->second;
      }

      static RealT objective(ModelT& model, const std::vector<RealT>& point)
      {
        std::copy(point.begin(), point.end(), model.x().getData());
        model.evaluateObjective();
        return model.f();
      }

      static std::vector<RealT> constraints(ModelT& model, const std::vector<RealT>& point)
      {
        std::copy(point.begin(), point.end(), model.x().getData());
        model.evaluateConstraints();
        return std::vector<RealT>(model.g().getData(), model.g().getData() + model.sizeConstraints());
      }

      /// Gradient of the objective and the constraints weighted by `lambda`
      static std::vector<RealT> weightedGradient(ModelT& model, const std::vector<RealT>& point, const std::vector<RealT>& lambda)
      {
        std::copy(point.begin(), point.end(), model.x().getData());
        model.evaluateGradient();
        model.evaluateJacobian();

        std::vector<RealT> gradient(model.gradient().getData(), model.gradient().getData() + point.size());
        const auto         jacobian = MapFromCsr(model.getCsrJacobian());
        for (IdxT row = 0; row < jacobian.size(); ++row)
        {
          for (const auto& [col, value] : jacobian[row])
          {
            gradient[col] += lambda[row] * value;
          }
        }
        return gradient;
      }
    };
  } // namespace Testing
} // namespace GridKit
