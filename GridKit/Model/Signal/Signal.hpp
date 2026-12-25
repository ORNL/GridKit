/**
 * @file Signal.hpp
 * @brief Signal connections to system vectors.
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
    /**
     * @brief Read-only connection to a solver variable or system input.
     *
     * A signal refers to one or more consecutive entries in the system
     * vectors. The system owns the values and determines their ordering.
     * A valid range has positive size and all indices in `[0, INVALID_INDEX)`.
     *
     * @tparam index_type Type of system indices.
     */
    template <typename index_type>
    class Signal
    {
    private:
      using IdxT = index_type;

      enum class Source
      {
        VARIABLE,
        INPUT
      };

    public:
      /**
       * @brief Connect to a range of solver variables.
       *
       * @param[in] first Global index of the first variable.
       * @param[in] size Number of consecutive variables.
       * @return A signal referring to the variables.
       * @throws std::invalid_argument If the range is invalid.
       */
      static Signal variable(IdxT first, IdxT size = 1)
      {
        return Signal(Source::VARIABLE, first, size);
      }

      /**
       * @brief Connect to system inputs supplied independently of the solver.
       *
       * @param[in] first Index of the first entry in the input vector.
       * @param[in] size Number of consecutive inputs.
       * @return A signal referring to the inputs.
       * @throws std::invalid_argument If the range is invalid.
       */
      static Signal input(IdxT first, IdxT size = 1)
      {
        return Signal(Source::INPUT, first, size);
      }

      /// @return Number of entries in the signal.
      IdxT size() const noexcept
      {
        return size_;
      }

      /**
       * @param[in] k Entry within the signal.
       * @return Global variable index or `INVALID_INDEX` for a system input.
       * @pre `0 <= k < size()`.
       */
      IdxT variableIndex(IdxT k = 0) const noexcept
      {
        assert(k >= 0 && k < size_);
        if (source_ == Source::VARIABLE)
        {
          return first_ + k;
        }
        return INVALID_INDEX<IdxT>;
      }

      /**
       * @brief Read an entry from the current system vectors.
       *
       * @tparam scalar_type Scalar type of the supplied vectors.
       * @param[in] variables Solver variables or their time derivatives.
       * @param[in] inputs System inputs or their time derivatives.
       * @param[in] k Entry within the signal.
       * @return Reference to the requested entry in the selected vector.
       * @pre `0 <= k < size()`.
       * @pre The selected vector contains the requested entry.
       */
      template <typename scalar_type>
      const scalar_type& read(std::span<const scalar_type> variables,
                              std::span<const scalar_type> inputs,
                              IdxT                         k = 0) const noexcept
      {
        assert(k >= 0 && k < size_);
        auto data = inputs;
        if (source_ == Source::VARIABLE)
        {
          data = variables;
        }
        const auto i = static_cast<std::size_t>(first_ + k);
        assert(i < data.size());
        return data[i];
      }

    private:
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
