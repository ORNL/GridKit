#pragma once

#include <algorithm>
#include <map>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>
#include <GridKit/Model/OptimalPowerFlow/CooBuffer.hpp>
#include <GridKit/Model/OptimalPowerFlow/SystemModel.hpp>
#include <GridKit/Testing/Testing.hpp>

namespace GridKit
{
  namespace Testing
  {
    namespace OPF = GridKit::OptimalPowerFlow;

    using EntryMap = std::map<std::pair<size_t, size_t>, double>;

    template <typename scalar_type>
    void setVariables(OPF::SystemModel<scalar_type, size_t>& system,
                      std::span<const double>                values)
    {
      using ScalarT = scalar_type;

      if (values.size() != system.size())
      {
        throw std::invalid_argument("Incorrect number of test variables");
      }
      ScalarT* x = system.x().getData();
      for (size_t j = 0; j < system.size(); ++j)
      {
        x[j] = values[j];
        if constexpr (std::is_same_v<ScalarT, DependencyTracking::Variable>)
        {
          x[j].setVariableNumber(j);
        }
      }
      system.x().setDataUpdated();
    }

    template <typename scalar_type>
    void setMultipliers(OPF::SystemModel<scalar_type, size_t>& system,
                        std::span<const double>                values)
    {
      if (values.size() != system.sizeConstraints())
      {
        throw std::invalid_argument("Incorrect number of test multipliers");
      }
      std::copy(values.begin(), values.end(), system.lambda().getData());
      system.lambda().setDataUpdated();
    }

    inline EntryMap sum(const OPF::CooBuffer<double, size_t>& entries)
    {
      EntryMap result;
      for (size_t k = 0; k < entries.nnz; ++k)
      {
        result[{entries.rows.getData()[k], entries.cols.getData()[k]}] += entries.values.getData()[k];
      }
      return result;
    }

    inline auto pattern(const OPF::CooBuffer<double, size_t>& entries)
    {
      return std::pair{
          std::vector<size_t>(entries.rows.getData(), entries.rows.getData() + entries.nnz),
          std::vector<size_t>(entries.cols.getData(), entries.cols.getData() + entries.nnz)};
    }

    inline auto pattern(LinearAlgebra::CsrMatrix<double, size_t>& matrix)
    {
      return std::pair{
          std::vector<size_t>(matrix.getRowData(), matrix.getRowData() + matrix.getNumRows() + 1),
          std::vector<size_t>(matrix.getColData(), matrix.getColData() + matrix.getNnz())};
    }

    inline bool matches(const EntryMap& actual, const EntryMap& expected, double tolerance)
    {
      return actual.size() == expected.size()
             && std::equal(actual.begin(), actual.end(), expected.begin(), [tolerance](const auto& a, const auto& b)
                           { return a.first == b.first && isEqual(a.second, b.second, tolerance); });
    }
  } // namespace Testing
} // namespace GridKit
