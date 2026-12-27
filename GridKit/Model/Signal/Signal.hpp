/**
 * @file Signal.hpp
 * @brief Scalar and vector signal connections.
 */

#pragma once

#include <cassert>
#include <stdexcept>

#include <GridKit/Constants.hpp>

namespace GridKit
{
  namespace Model
  {
    /**
     * @brief A signal identifies a range of consecutive indices.
     *
     * Each model determines what the indices refer to.
     * A valid range has positive size and all indices in `[0, INVALID_INDEX)`.
     *
     * @tparam index_type Type of system indices.
     */
    template <typename index_type>
    class Signal
    {
    private:
      using IdxT = index_type;

    public:
      /**
       * @param[in] offset Index of the first entry.
       * @param[in] size Number of entries in the signal.
       * @throws std::invalid_argument If the range is invalid.
       */
      explicit Signal(IdxT offset, IdxT size = 1)
        : offset_(offset),
          size_(size)
      {
        if (offset < 0 || size <= 0 || offset > INVALID_INDEX<IdxT> - size)
        {
          throw std::invalid_argument("Invalid signal range");
        }
      }

      /// @return Number of entries in the signal.
      IdxT size() const noexcept
      {
        return size_;
      }

      /**
       * @param[in] k Entry within the signal.
       * @return Index of entry `k` in the model.
       * @pre `0 <= k < size()`.
       */
      IdxT index(IdxT k = 0) const noexcept
      {
        assert(k >= 0 && k < size_);
        return offset_ + k;
      }

    private:
      IdxT offset_;
      IdxT size_;
    };
  } // namespace Model
} // namespace GridKit
