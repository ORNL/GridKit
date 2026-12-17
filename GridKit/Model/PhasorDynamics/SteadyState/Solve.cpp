#include <klu.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>

#include <GridKit/Solver/SteadyState/Kinsol.hpp>

#include "ComponentState.hpp"

namespace GridKit::PhasorDynamics::steady
{
  using BusType = SteadyState::DataT::BusDataT::BusType;

  // The reduced DC matrix is symmetric. KLU expects compressed columns.
  static bool solveDC(const std::vector<std::map<size_t, double>>& B, std::vector<double>& rhs)
  {
    std::vector<int64_t> columns{0}, rows;
    std::vector<double>  values;
    for (const auto& column : B)
    {
      for (const auto& [i, value] : column)
      {
        rows.push_back(static_cast<int64_t>(i));
        values.push_back(value);
      }
      columns.push_back(static_cast<int64_t>(rows.size()));
    }

    if (values.empty())
      return false;

    const auto   n = static_cast<int64_t>(B.size());
    klu_l_common common;
    klu_l_defaults(&common);
    auto* symbolic = klu_l_analyze(n, columns.data(), rows.data(), &common);
    if (!symbolic)
      return false;

    auto*      numeric = klu_l_factor(columns.data(), rows.data(), values.data(), symbolic, &common);
    const bool solved  = numeric && klu_l_solve(symbolic, numeric, n, 1, rhs.data(), &common);
    klu_l_free_numeric(&numeric, &common);
    klu_l_free_symbolic(&symbolic, &common);
    return solved && std::all_of(rhs.begin(), rhs.end(), [](double angle)
                                 { return std::isfinite(angle); });
  }

  // Estimate missing bus voltages without changing any AC specifications.
  void System::guessVoltageAngles(const std::map<size_t, double>& reference)
  {
    if (lines.empty() || reference.empty())
      return;

    std::map<size_t, size_t> index;
    bool                     needs_guess = false;
    for (const auto& [number, bus] : buses)
    {
      if (bus.type != BusType::DEFAULT && bus.type != BusType::SLACK)
        return;
      if (reference.contains(number))
        continue;

      index.emplace(number, index.size());
      const auto& vr  = variables[bus.vr];
      const auto& vi  = variables[bus.vi];
      needs_guess    |= (!vr.fixed && !vr.seed) || (!vi.fixed && !vi.seed);
    }
    if (!needs_guess)
      return;

    std::vector<double> power(index.size());
    for (const auto& [id, number] : terminals)
    {
      if (reference.contains(number))
        continue;
      const auto target = active_power.find(id);
      if (target == active_power.end())
        return;
      power[index.at(number)] += target->second;
    }

    // Pij = (theta_i - theta_j - phase) / (X * tap). Solve relative to a reference angle.
    const auto                            offset = reference.begin()->second;
    std::vector<std::map<size_t, double>> B(index.size());
    auto                                  add = [&](size_t from, size_t to, double b, double phase)
    {
      if (reference.contains(from))
        return;
      const auto i  = index.at(from);
      B[i][i]      += b;
      power[i]     += b * phase;
      if (reference.contains(to))
        power[i] += b * (reference.at(to) - offset);
      else
        B[i][index.at(to)] -= b;
    };
    for (const auto& line : lines)
    {
      const auto tap   = variables[line.tap].value();
      const auto phase = variables[line.phase].value();
      if (line.x == 0.0 || tap <= 0.0)
        return;

      const auto b = 1.0 / (line.x * tap);
      add(line.from, line.to, b, phase);
      add(line.to, line.from, b, -phase);
    }

    // The AC problem may still be solvable when the DC approximation is singular.
    auto angles_dc = std::move(power);
    if (!solveDC(B, angles_dc))
      return;

    for (const auto& [number, i] : index)
    {
      const auto& bus         = buses.at(number);
      const auto  angle       = angles_dc[i] + offset;
      variables[bus.vr].guess = std::cos(angle);
      variables[bus.vi].guess = std::sin(angle);
    }
  }

  void System::balance()
  {
    for (const auto& [number, bus] : buses)
    {
      if (bus.type == BusType::SLACK)
        continue;

      for (size_t axis = 0; axis < 2; ++axis)
      {
        const auto output = bus.outputs[axis];
        if (bus.type == BusType::SIGNAL_VOLTAGE_IN && !output)
          continue;

        std::vector<size_t> fields;
        for (const auto& current : bus.currents)
          fields.push_back(current[axis]);
        const auto n = fields.size();
        if (output)
          fields.push_back(*output);
        if (fields.empty())
          continue;

        equations.push_back({std::format("Bus {}.{}", number, axis ? "ii" : "ir"), std::move(fields), [n, output](const double* x)
                             { return std::accumulate(x, x + n, 0.0) - (output ? x[n] : 0.0); },
                             [n, output](const double*, double* g)
                             {
                               std::fill_n(g, n, 1.0);
                               if (output)
                                 g[n] = -1.0;
                             }});
      }
    }
  }

  std::map<size_t, double> System::referenceAngles()
  {
    auto             reference = angles;
    std::set<size_t> visited;
    for (const auto& [first, bus] : buses)
    {
      if (visited.contains(first))
        continue;
      bool                referenced = false;
      std::vector<size_t> pending{first};
      while (!pending.empty())
      {
        const auto number = pending.back();
        pending.pop_back();
        if (!visited.insert(number).second)
          continue;

        const auto& b  = buses.at(number);
        const auto& vr = variables[b.vr];
        auto&       vi = variables[b.vi];
        if (vr.fixed == 0.0 && vi.fixed == 0.0)
          throw std::invalid_argument(std::format("Zero voltage at bus {}", number));

        // A single zero Cartesian coordinate also fixes the reference axis.
        if ((vr.fixed && vi.fixed) || vr.fixed == 0.0 || vi.fixed == 0.0)
        {
          if (vr.fixed == 0.0 && !vi.fixed && !vi.seed && !angles.contains(number))
            vi.guess = 1.0;
          reference.emplace(number, std::atan2(vi.value(), vr.value()));
        }
        referenced |= reference.contains(number);
        pending.insert(pending.end(), b.neighbors.begin(), b.neighbors.end());
      }
      if (!referenced)
        throw std::invalid_argument(std::format("Island containing bus {} needs a voltage angle reference", first));
    }
    return reference;
  }

  std::vector<double> System::solve(double tolerance)
  {
    using Solver           = AnalysisManager::Sundials::Kinsol<double, size_t>;
    constexpr auto invalid = INVALID_INDEX<size_t>;

    guessVoltageAngles(referenceAngles());
    std::vector<double> values, x;
    std::vector<size_t> unknowns, columns(variables.size(), invalid);
    for (size_t i = 0; i < variables.size(); ++i)
    {
      const auto& v = variables[i];
      values.push_back(v.value());
      if (!v.fixed)
      {
        columns[i] = x.size();
        unknowns.push_back(i);
        x.push_back(values.back());
      }
    }

    // Reserve every dependency, including derivatives that vanish at flat start.
    struct Row
    {
      const Equation&     equation;
      std::vector<size_t> positions;
    };

    std::vector<Row>              rows;
    std::vector<size_t>           rowptr{0}, colind;
    std::vector<std::string_view> names;
    std::vector<double>           point, gradient;
    auto                          gather = [&](const Equation& eq)
    {
      for (size_t j = 0; j < eq.fields.size(); ++j)
        point[j] = values[eq.fields[j]];
    };
    auto check = [&](const Equation& eq)
    {
      gather(eq);
      const double f = eq.residual(point.data());
      if (!(std::abs(f) <= tolerance))
        throw std::runtime_error(std::format("Specified values violate {} (residual {})", eq.name, f));
    };

    for (const auto& eq : equations)
    {
      if (point.size() < eq.fields.size())
        point.resize(eq.fields.size());

      const auto start = rowptr.back();
      for (auto id : eq.fields)
        if (columns[id] != invalid)
          colind.push_back(columns[id]);
      if (colind.size() == start)
      {
        check(eq);
        continue;
      }

      auto begin = colind.begin() + static_cast<std::ptrdiff_t>(start);
      std::sort(begin, colind.end());
      colind.erase(std::unique(begin, colind.end()), colind.end());
      rowptr.push_back(colind.size());
      names.push_back(eq.name);
      auto& row = rows.emplace_back(Row{eq, {}});
      row.positions.reserve(eq.fields.size());
      for (auto id : eq.fields)
      {
        const auto col = columns[id];
        row.positions.push_back(col == invalid ? invalid : static_cast<size_t>(std::lower_bound(begin, colind.end(), col) - colind.begin()));
      }
    }
    if (rows.size() != x.size())
      throw std::invalid_argument(std::format("{} steady-state specifications ({} equations, {} unknowns)",
                                              rows.size() < x.size() ? "Missing" : "Too many",
                                              rows.size(),
                                              x.size()));

    auto scatter = [&](std::span<const double> trial)
    {
      for (size_t i = 0; i < trial.size(); ++i)
        values[unknowns[i]] = trial[i];
    };

    if (!x.empty())
    {
      Solver::CsrMatrixT        matrix(x.size(), x.size(), colind.size());
      const std::vector<double> zeros(colind.size());
      if (matrix.copyDataFrom(rowptr.data(), colind.data(), zeros.data(), memory::HOST, memory::HOST))
        throw std::runtime_error("Failed to allocate steady-state Jacobian");
      gradient.resize(point.size());

      auto residual = [&](std::span<const double> trial, std::span<double> f)
      {
        scatter(trial);
        for (size_t i = 0; i < rows.size(); ++i)
        {
          const auto& eq = rows[i].equation;
          gather(eq);
          f[i] = eq.residual(point.data());
          if (!std::isfinite(f[i]))
            return 1;
        }
        return 0;
      };

      auto jacobian = [&](std::span<const double> trial)
      {
        scatter(trial);
        auto* entries = matrix.getValues();
        std::fill_n(entries, matrix.getNnz(), 0.0);
        for (const auto& row : rows)
        {
          gather(row.equation);
          row.equation.gradient(point.data(), gradient.data());
          for (size_t j = 0; j < row.positions.size(); ++j)
          {
            const auto slot = row.positions[j];
            if (slot == invalid)
              continue;
            if (!std::isfinite(gradient[j]))
              return 1;
            entries[slot] += gradient[j];
          }
        }
        return 0;
      };
      Solver::solve(x, residual, matrix, jacobian, tolerance, names);
      scatter(x);
    }

    for (const auto& eq : equations)
      check(eq);
    for (const auto& [number, angle] : angles)
    {
      const auto& b = buses.at(number);
      if (!(values[b.vr] * std::cos(angle) + values[b.vi] * std::sin(angle) > 0.0))
        throw std::runtime_error(std::format("Bus {} voltage is on the opposite angle branch", number));
    }
    return values;
  }
} // namespace GridKit::PhasorDynamics::steady
