#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <stdexcept>

#include <GridKit/Model/PhasorDynamics/AssembleJacobian.hpp>
#include <GridKit/Solver/SteadyState/Kinsol.hpp>

#include "SteadyStateLayout.hpp"

namespace GridKit::PhasorDynamics
{
  void SteadyState::checkReferences(const std::vector<std::optional<RealT>>& fixed) const
  {
    std::set<IdxT> visited;
    for (const auto& [first, bus] : buses_)
    {
      if (visited.contains(first))
      {
        continue;
      }
      bool              referenced = false;
      std::vector<IdxT> pending{first};
      while (!pending.empty())
      {
        const auto number = pending.back();
        pending.pop_back();
        if (visited.insert(number).second)
        {
          const auto& b  = buses_.at(number);
          const auto& vr = fixed[b.vr];
          const auto& vi = fixed[b.vi];
          // A zero Cartesian coordinate also fixes the reference axis.
          if (angle_references_.contains(number) || (vr && vi && std::hypot(*vr, *vi) > 0.0)
              || (vr && !vi && *vr == 0.0) || (vi && !vr && *vi == 0.0))
          {
            referenced = true;
          }
          pending.insert(pending.end(), b.neighbors.begin(), b.neighbors.end());
        }
      }
      if (!referenced)
      {
        throw std::invalid_argument(std::format("Island containing bus {} needs a voltage angle reference", first));
      }
    }
  }

  SteadyState::Solution SteadyState::solve(RealT tolerance) const
  {
    if (!(std::isfinite(tolerance) && tolerance > 0))
    {
      throw std::invalid_argument("Steady-state tolerance must be finite and positive");
    }
    auto fixed = fixed_;
    for (const auto& [number, bus] : buses_)
    {
      if (bus.slack)
      {
        fixed[bus.vr] = fixed[bus.vr].value_or(guesses_[bus.vr]);
        fixed[bus.vi] = fixed[bus.vi].value_or(guesses_[bus.vi]);
      }
    }
    checkReferences(fixed);

    const auto         invalid = INVALID_INDEX<IdxT>;
    auto               values  = guesses_;
    std::vector<IdxT>  unknowns, columns(values.size(), invalid);
    std::vector<RealT> x;
    for (IdxT i = 0; i < values.size(); ++i)
    {
      if (fixed[i])
        values[i] = *fixed[i];
      else
      {
        columns[i] = x.size();
        unknowns.push_back(i);
        x.push_back(values[i]);
      }
    }

    struct Local
    {
      SteadyStateBlock&  block;
      std::vector<IdxT>  variables, equations, derivative_columns;
      std::vector<RealT> point, residual;

      explicit Local(SteadyStateBlock& block)
        : block(block), variables(block.y)
      {
        variables.insert(variables.end(), block.wb.begin(), block.wb.end());
        variables.insert(variables.end(), block.ws.begin(), block.ws.end());
        point.resize(variables.size());
        residual.resize(block.rows.size());
      }

      void gather(const std::vector<RealT>& values)
      {
        for (size_t j = 0; j < variables.size(); ++j)
          point[j] = values[variables[j]];
      }

      const RealT* wb() const
      {
        return block.wb.empty() ? nullptr : point.data() + block.y.size();
      }

      const RealT* ws() const
      {
        return block.ws.empty() ? nullptr : point.data() + block.y.size() + block.wb.size();
      }
    };

    std::vector<Local>            components;
    std::vector<std::string_view> equation_names;
    IdxT                          capacity{};
    for (const auto& block : blocks_)
    {
      auto& local = components.emplace_back(*block);
      local.gather(values);
      block->residual(local.point.data(), local.wb(), local.ws(), local.residual.data());
      for (IdxT j = 0; j < local.variables.size(); ++j)
        local.derivative_columns.push_back(columns[local.variables[j]]);
      for (IdxT i = 0; i < block->rows.size(); ++i)
      {
        const auto& row    = block->rows[i];
        IdxT        number = invalid;
        if (row.enabled)
        {
          if (std::any_of(row.variables.begin(), row.variables.end(), [&](IdxT j)
                          { return !fixed[j]; }))
          {
            number = equation_names.size();
            equation_names.push_back(row.name);
          }
          else if (!(std::abs(local.residual[i]) <= tolerance))
            throw std::invalid_argument("Specified values violate " + row.name);
        }
        local.equations.push_back(number);
      }
      capacity = std::max(capacity, local.variables.size() * block->rows.size());
    }
    if (equation_names.size() < unknowns.size())
      throw std::invalid_argument("Missing steady-state specification");
    if (equation_names.size() > unknowns.size())
      throw std::invalid_argument("Too many steady-state specifications");
    auto scatter = [&](Values trial)
    {
      for (IdxT j = 0; j < trial.size(); ++j)
        values[unknowns[j]] = trial[j];
    };
    auto residual = [&](Values trial, std::span<RealT> f)
    {
      scatter(trial);
      for (auto& local : components)
      {
        local.gather(values);
        local.block.residual(local.point.data(), local.wb(), local.ws(), local.residual.data());
        for (IdxT i = 0; i < local.equations.size(); ++i)
        {
          if (local.equations[i] == invalid)
            continue;
          if (!std::isfinite(local.residual[i]))
            return 1;
          f[local.equations[i]] = local.residual[i];
        }
      }
      return 0;
    };

    if (!x.empty())
    {
      using Solver = AnalysisManager::Sundials::Kinsol<RealT, IdxT>;
      using Matrix = LinearAlgebra::CsrMatrix<RealT, IdxT>;
      // Declared row dependencies also reserve derivatives that vanish at
      // the initial guess and become nonzero at later Newton iterates.
      auto pattern = [&](auto add)
      {
        const RealT zero{};
        for (const auto& local : components)
        {
          for (size_t i = 0; i < local.equations.size(); ++i)
          {
            const auto row = local.equations[i];
            if (row == invalid)
              continue;
            for (auto id : local.block.rows[i].variables)
            {
              const auto col = columns[id];
              if (col != invalid)
                add(IdxT{1}, &row, &col, &zero);
            }
          }
        }
      };
      Matrix* csr{};
      assembleJacobian(x.size(), pattern, csr);
      std::unique_ptr<Matrix> matrix(csr);
      std::vector<IdxT>       rows(capacity), cols(capacity);
      std::vector<RealT>      entries(capacity);
      auto                    jacobian = [&](Values trial)
      {
        scatter(trial);
        int  status{};
        auto evaluate = [&](auto add)
        {
          for (auto& local : components)
          {
            local.gather(values);
            auto&       block   = local.block;
            const auto* indices = local.derivative_columns.data();
            IdxT        nnz{};
            block.jacobian(local.equations.data(), indices, block.wb.empty() ? nullptr : indices + block.y.size(), block.ws.empty() ? nullptr : indices + block.y.size() + block.wb.size(), local.point.data(), local.wb(), local.ws(), rows.data(), cols.data(), entries.data(), nnz);
            if (!std::all_of(entries.begin(), entries.begin() + static_cast<std::ptrdiff_t>(nnz), [](RealT v)
                             { return std::isfinite(v); }))
            {
              status = 1;
              return;
            }
            add(nnz, rows.data(), cols.data(), entries.data());
          }
        };
        assembleJacobian(x.size(), evaluate, csr);
        return status;
      };
      Solver::solve(x, residual, *csr, jacobian, tolerance, equation_names);
      scatter(x);
    }
    for (auto& local : components)
    {
      local.gather(values);
      if (!local.block.valid(local.point.data(), local.wb(), local.ws()))
        throw std::runtime_error(local.block.check);
    }
    auto data = data_;
    writeValues(data, values);
    return {std::move(data), std::move(values)};
  }
} // namespace GridKit::PhasorDynamics
