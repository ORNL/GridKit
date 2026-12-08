#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <stdexcept>

#include <sundials/sundials_dense.h>

#include <GridKit/Solver/SteadyState/Kinsol.hpp>

#include "SteadyState.hpp"

namespace GridKit::PhasorDynamics
{
  namespace
  {
    // KINSOL may accept an exact starting guess before forming a Jacobian.
    // Check independence of the specifications even on a warm start.
    void checkJacobian(std::span<const size_t> unknowns, const std::vector<std::string>& names, std::vector<double>& values, const auto& rows)
    {
      const size_t n = unknowns.size();
      if (n == 0)
      {
        return;
      }

      const double                     step = std::cbrt(std::numeric_limits<double>::epsilon());
      std::vector<std::vector<double>> jac(n, std::vector<double>(n));
      std::vector<double*>             columns(n);
      std::vector<size_t>              position(values.size(), n);
      for (size_t j = 0; j < n; ++j)
      {
        position[unknowns[j]] = j;
        columns[j]            = jac[j].data();
      }
      for (size_t i = 0; i < n; ++i)
      {
        const auto& row   = *rows[i];
        double      scale = 0;
        for (size_t index : row.variables)
        {
          const size_t j = position[index];
          if (j == n)
          {
            continue;
          }
          const double value = values[index];
          const double h     = step * std::max(1.0, std::abs(value));
          values[index]      = value + h;
          const double plus  = row.evaluate(values);
          values[index]      = value - h;
          const double minus = row.evaluate(values);
          values[index]      = value;
          jac[j][i]          = (plus - minus) / (2 * h);
          if (!std::isfinite(jac[j][i]))
          {
            throw std::runtime_error("Nonfinite steady-state Jacobian in " + row.name);
          }
          scale = std::max(scale, std::abs(jac[j][i]));
        }
        if (scale == 0.0)
        {
          throw std::runtime_error("Singular steady-state Jacobian in " + row.name);
        }
        for (auto& column : jac)
        {
          column[i] /= scale;
        }
      }

      const auto                size = static_cast<sunindextype>(n);
      std::vector<sunindextype> pivots(n);
      const auto                singular = SUNDlsMat_denseGETRF(columns.data(), size, size, pivots.data());
      for (size_t j = 0; j < n; ++j)
      {
        // Central differences have relative error of order step squared.
        if (singular == static_cast<sunindextype>(j + 1) || std::abs(jac[j][j]) <= step * step)
        {
          throw std::runtime_error("Singular steady-state Jacobian near " + names[unknowns[j]]);
        }
      }
    }
  } // namespace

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

    auto               values = guesses_;
    std::vector<IdxT>  unknowns;
    std::vector<RealT> x;
    for (IdxT i = 0; i < fixed.size(); ++i)
    {
      if (fixed[i])
      {
        values[i] = *fixed[i];
      }
      else
      {
        unknowns.push_back(i);
        x.push_back(values[i]);
      }
    }
    std::vector<const Equation*> rows;
    for (const auto& eq : equations_)
    {
      if (std::any_of(eq.variables.begin(), eq.variables.end(), [&](IdxT i)
                      { return !fixed[i]; }))
      {
        rows.push_back(&eq);
      }
      else if (!(std::abs(eq.evaluate(values)) <= tolerance))
      {
        throw std::invalid_argument("Specified values violate " + eq.name);
      }
    }

    // Match each equation to a distinct unknown using the declared row dependencies.
    std::vector<std::optional<IdxT>> matched(values.size());
    auto                             match = [&](auto& self, IdxT row, std::vector<bool>& seen) -> bool
    {
      for (IdxT i : rows[row]->variables)
      {
        if (!fixed[i] && !seen[i])
        {
          seen[i] = true;
          if (!matched[i] || self(self, *matched[i], seen))
          {
            matched[i] = row;
            return true;
          }
        }
      }
      return false;
    };
    for (IdxT row = 0; row < rows.size(); ++row)
    {
      std::vector<bool> seen(values.size());
      if (!match(match, row, seen))
      {
        throw std::invalid_argument("No independent unknown for " + rows[row]->name);
      }
    }
    for (IdxT i : unknowns)
    {
      if (!matched[i])
      {
        throw std::invalid_argument("Missing steady-state specification for " + names_[i]);
      }
    }

    auto residual = [&](Values trial, std::span<RealT> f)
    {
      for (IdxT j = 0; j < trial.size(); ++j)
      {
        values[unknowns[j]] = trial[j];
      }
      for (IdxT j = 0; j < rows.size(); ++j)
      {
        f[j] = rows[j]->evaluate(values);
        if (!std::isfinite(f[j]))
        {
          return 1;
        }
      }
      return 0;
    };
    AnalysisManager::Sundials::Kinsol<RealT, IdxT>::solve(x, residual, tolerance);
    for (IdxT j = 0; j < x.size(); ++j)
    {
      values[unknowns[j]] = x[j];
    }
    for (const auto& [message, valid] : checks_)
    {
      if (!valid(values))
      {
        throw std::runtime_error(message);
      }
    }
    checkJacobian(unknowns, names_, values, rows);
    auto data = data_;
    writeValues(data, values);
    return {std::move(data), std::move(values)};
  }
} // namespace GridKit::PhasorDynamics
