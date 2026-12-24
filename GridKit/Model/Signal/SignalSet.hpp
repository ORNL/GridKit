/**
 * @file SignalSet.hpp
 * @brief Signal lookup by ID during system assembly.
 */

#pragma once

#include <format>
#include <stdexcept>
#include <unordered_map>

#include <GridKit/Model/Signal/Signal.hpp>

namespace GridKit
{
  namespace Model
  {
    /**
     * @brief Match signals to ports by ID during system assembly.
     *
     * Each signal ID has one source and may have multiple readers.
     *
     * @tparam index_type Type of signal IDs and system indices.
     */
    template <typename index_type>
    class SignalSet
    {
    private:
      using IdxT    = index_type;
      using SignalT = Signal<IdxT>;

    public:
      /**
       * @brief Register a signal source.
       *
       * @param[in] id Signal ID.
       * @param[in] signal Connection to a solver variable or system input.
       * @throws std::invalid_argument If the ID already has a source.
       */
      void add(IdxT id, SignalT signal)
      {
        if (!signals_.emplace(id, signal).second)
        {
          throw std::invalid_argument(
              std::format("Multiple sources for signal {}", id));
        }
      }

      /**
       * @brief Get the signal for a port.
       *
       * @param[in] id Signal ID.
       * @param[in] expected_size Number of entries required by the port.
       * @return A copy of the connection, independent of this set.
       * @throws std::invalid_argument If the source is missing or the sizes
       *         differ.
       */
      SignalT get(IdxT id, IdxT expected_size = 1) const
      {
        const auto it = signals_.find(id);
        if (it == signals_.end())
        {
          throw std::invalid_argument(
              std::format("No source for signal {}", id));
        }

        if (it->second.size() != expected_size)
        {
          throw std::invalid_argument(
              std::format("Signal {} has size {}, expected {}",
                          id,
                          it->second.size(),
                          expected_size));
        }

        return it->second;
      }

    private:
      std::unordered_map<IdxT, SignalT> signals_;
    };
  } // namespace Model
} // namespace GridKit
