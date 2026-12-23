#pragma once

#include <algorithm>
#include <cmath>
#include <map>
#include <sstream>
#include <vector>

#include <GridKit/Model/PhasorDynamics/SystemModel.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelData.hpp>
#include <GridKit/Model/SteadyState.hpp>
#include <GridKit/Testing/Testing.hpp>
#include <GridKit/Utilities/MapFromCsr.hpp>

namespace GridKit
{
  namespace Testing
  {
    namespace PD = GridKit::PhasorDynamics;

    /**
     * @brief Steady state of a two-bus PhasorDynamics case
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

    public:
      /// The derivatives equal central differences away from rest
      TestOutcome derivatives()
      {
        TestStatus success = true;

        SystemT      system(caseData());
        SteadyStateT steady_state(&system);
        success *= steady_state.allocate() == 0;
        if (!success)
        {
          return success.report(__func__);
        }

        for (IdxT j = 0; j < steady_state.size(); j += 2)
        {
          steady_state.hold(j, 0.5);
        }

        std::vector<RealT> point(steady_state.x().getData(), steady_state.x().getData() + steady_state.size());
        for (IdxT j = 0; j < point.size(); ++j)
        {
          point[j] += 0.05 * std::sin(static_cast<RealT>(j) + 1.0);
        }

        std::vector<RealT> lambda(steady_state.sizeConstraints());
        for (IdxT i = 0; i < lambda.size(); ++i)
        {
          lambda[i] = std::cos(static_cast<RealT>(i));
        }

        std::copy(point.begin(), point.end(), steady_state.x().getData());
        std::copy(lambda.begin(), lambda.end(), steady_state.lambda().getData());
        success *= steady_state.evaluateJacobian() == 0 && steady_state.evaluateHessian(1.0) == 0;
        success *= steady_state.evaluateGradient() == 0;

        const std::vector<RealT> gradient(steady_state.gradient().getData(), steady_state.gradient().getData() + steady_state.size());

        const auto jacobian = MapFromCsr(steady_state.getCsrJacobian());
        const auto hessian  = MapFromCsr(steady_state.getCsrHessian());

        constexpr RealT step{1.0e-6};
        constexpr RealT tolerance{1.0e-5};
        for (IdxT col = 0; col < point.size(); ++col)
        {
          auto above  = point;
          auto below  = point;
          above[col] += step;
          below[col] -= step;

          success *= isEqual(gradient[col], (objective(steady_state, above) - objective(steady_state, below)) / (2.0 * step), tolerance);

          const auto g_above = constraints(steady_state, above);
          const auto g_below = constraints(steady_state, below);
          for (IdxT row = 0; row < lambda.size(); ++row)
          {
            const RealT difference  = (g_above[row] - g_below[row]) / (2.0 * step);
            success                *= isEqual(entry(jacobian, row, col), difference, tolerance);
          }

          const auto gradient_above = weightedGradient(steady_state, above, lambda);
          const auto gradient_below = weightedGradient(steady_state, below, lambda);
          for (IdxT row = col; row < point.size(); ++row)
          {
            const RealT difference  = (gradient_above[row] - gradient_below[row]) / (2.0 * step);
            success                *= isEqual(entry(hessian, row, col), difference, tolerance);
          }
        }

        return success.report(__func__);
      }

    private:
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

      static RealT objective(SteadyStateT& steady_state, const std::vector<RealT>& point)
      {
        std::copy(point.begin(), point.end(), steady_state.x().getData());
        steady_state.evaluateObjective();
        return steady_state.f();
      }

      static std::vector<RealT> constraints(SteadyStateT& steady_state, const std::vector<RealT>& point)
      {
        std::copy(point.begin(), point.end(), steady_state.x().getData());
        steady_state.evaluateConstraints();
        return std::vector<RealT>(steady_state.g().getData(), steady_state.g().getData() + steady_state.sizeConstraints());
      }

      /// Gradient of the objective and the constraints weighted by `lambda`
      static std::vector<RealT> weightedGradient(SteadyStateT& steady_state, const std::vector<RealT>& point, const std::vector<RealT>& lambda)
      {
        std::copy(point.begin(), point.end(), steady_state.x().getData());
        steady_state.evaluateGradient();
        steady_state.evaluateJacobian();

        std::vector<RealT> gradient(steady_state.gradient().getData(), steady_state.gradient().getData() + point.size());
        const auto         jacobian = MapFromCsr(steady_state.getCsrJacobian());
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
