/**
 * @file SignalSet.hpp
 * @brief Signal lookup by ID during system assembly.
 */

#pragma once

#include <stdexcept>
#include <string>
#include <unordered_map>

#include <GridKit/Model/Signal/Signal.hpp>

namespace GridKit
{
  namespace Model
  {
    /// Each signal ID has one source and may have multiple readers.
    template <typename index_type>
    class SignalSet
    {
    public:
      using IdxT    = index_type;
      using SignalT = Signal<IdxT>;

      void add(IdxT id, SignalT signal)
      {
        if (!signals_.emplace(id, signal).second)
        {
          throw std::invalid_argument("Multiple sources for signal " + std::to_string(id));
        }
      }

      /// Get the signal for a port that expects size entries.
      SignalT get(IdxT id, IdxT size = 1) const
      {
        const auto it = signals_.find(id);
        if (it == signals_.end())
        {
          throw std::invalid_argument("No source for signal " + std::to_string(id));
        }
        if (it->second.size() != size)
        {
          throw std::invalid_argument("Wrong size for signal " + std::to_string(id));
        }
        return it->second;
      }

    private:
      std::unordered_map<IdxT, SignalT> signals_;
    };
  } // namespace Model
} // namespace GridKit
