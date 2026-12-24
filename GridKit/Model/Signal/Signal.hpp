/**
 * @file Signal.hpp
 * @brief Read-only connection to a solver variable or system input.
 */

#pragma once

#include <cassert>
#include <cstddef>
#include <span>
#include <stdexcept>

#include <GridKit/Constants.hpp>

namespace GridKit
{
  namespace Model
  {
    /// A signal refers to consecutive entries in the current system vectors.
    template <typename index_type>
    class Signal
    {
    public:
      using IdxT = index_type;

      /// Connect to a range of solver variables starting at global index first.
      static Signal variable(IdxT first, IdxT size = 1)
      {
        return Signal(Source::variable, first, size);
      }

      /// Connect to a range of system inputs supplied independently of the solver.
      static Signal input(IdxT first, IdxT size = 1)
      {
        return Signal(Source::input, first, size);
      }

      IdxT size() const noexcept
      {
        return size_;
      }

      /// Global variable index of entry k, or INVALID_INDEX for a system input.
      IdxT variableIndex(IdxT k = 0) const noexcept
      {
        assert(k >= 0 && k < size_);
        return source_ == Source::variable ? first_ + k : INVALID_INDEX<IdxT>;
      }

      /// Read entry k from the current values or their time derivatives.
      template <typename ScalarT>
      const ScalarT& read(std::span<const ScalarT> variables,
                          std::span<const ScalarT> inputs,
                          IdxT                     k = 0) const noexcept
      {
        assert(k >= 0 && k < size_);
        const auto data = source_ == Source::variable ? variables : inputs;
        const auto i    = static_cast<std::size_t>(first_ + k);
        assert(i < data.size());
        return data[i];
      }

    private:
      enum class Source
      {
        variable,
        input
      };

      Signal(Source source, IdxT first, IdxT size)
        : source_(source),
          first_(first),
          size_(size)
      {
        if (first < 0 || size <= 0 || first > INVALID_INDEX<IdxT> - size)
        {
          throw std::invalid_argument("Invalid signal range");
        }
      }

      Source source_;
      IdxT   first_;
      IdxT   size_;
    };
  } // namespace Model
} // namespace GridKit
