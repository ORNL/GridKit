/**
 * @file ComponentData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Data of EMT components.
 */

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <format>
#include <map>
#include <span>
#include <stdexcept>
#include <string_view>
#include <tuple>
#include <vector>

#include <GridKit/Constants.hpp>
#include <GridKit/Model/ComponentManifest.hpp>
#include <GridKit/Model/Parameter.hpp>
#include <GridKit/Utilities/Enum.hpp>

namespace GridKit
{
  namespace EMT
  {
    using Model::ComponentManifest;
    using Model::Parameter;

    template <typename T>
    using Matrix = std::vector<std::vector<T>>;

    /// Real and imaginary parts
    template <typename RealT>
    using Pair = std::array<RealT, 2>;

    template <typename RealT>
    inline constexpr RealT INITIAL_STATE_TOLERANCE = static_cast<RealT>(1e-9);

    /// A real output can be a prescribed constant or an instantaneous value.
    enum class InitialDerivative
    {
      waveform, ///< Zero for constants, or the derivative of a supplied phasor
      model,    ///< The model determines the derivative of a real value
    };

    /// Real values (omega = 0) or peak phasors at the initial time.
    template <typename RealT>
    struct InitialValue
    {
      RealT                            omega{ZERO<RealT>}; ///< Angular frequency [rad/s]
      std::vector<std::complex<RealT>> values;

      int initialize(std::span<RealT> y, std::span<RealT> yp) const
      {
        if (values.size() != y.size() || values.size() != yp.size())
        {
          return 1;
        }
        for (size_t entry = 0; entry < values.size(); ++entry)
        {
          y[entry]  = values[entry].real();
          yp[entry] = -omega * values[entry].imag();
          if (!std::isfinite(y[entry]) || !std::isfinite(yp[entry]))
          {
            return 1;
          }
        }
        return 0;
      }

      bool matches(const InitialValue& other) const
      {
        if (values.size() != other.values.size())
        {
          return false;
        }
        for (size_t entry = 0; entry < values.size(); ++entry)
        {
          const RealT scale = std::max({ONE<RealT>, std::abs(values[entry]), std::abs(other.values[entry])});
          const RealT error = omega == other.omega ? std::abs(values[entry] - other.values[entry])
                                                   : std::max(std::abs(values[entry]), std::abs(other.values[entry]));
          if (!std::isfinite(scale) || !(error <= INITIAL_STATE_TOLERANCE<RealT> * scale))
          {
            return false;
          }
        }
        return true;
      }

      /// A phasor always prescribes the derivative. Model-derived rates must be finite.
      bool matches(std::span<const RealT> y, std::span<const RealT> yp, InitialDerivative derivative = InitialDerivative::waveform) const
      {
        if (values.size() != y.size() || values.size() != yp.size())
        {
          return false;
        }
        const bool prescribed = omega != ZERO<RealT> || derivative == InitialDerivative::waveform;
        for (size_t entry = 0; entry < values.size(); ++entry)
        {
          const RealT magnitude   = std::abs(values[entry]);
          const RealT value_error = std::abs(y[entry] - values[entry].real());
          const RealT rate_error  = std::abs(yp[entry] + omega * values[entry].imag());
          if (!std::isfinite(omega * magnitude) || !std::isfinite(yp[entry])
              || !(value_error <= INITIAL_STATE_TOLERANCE<RealT> * std::max(ONE<RealT>, magnitude))
              || (prescribed && !(rate_error <= INITIAL_STATE_TOLERANCE<RealT> * std::max(ONE<RealT>, omega * magnitude))))
          {
            return false;
          }
        }
        return true;
      }
    };

    /// Require the declared number of entries for each initial value.
    template <typename KeyT, typename RealT>
    const InitialValue<RealT>& requireInitialValue(const std::map<KeyT, InitialValue<RealT>>& values, KeyT key, size_t size)
    {
      const auto entry = values.find(key);
      if (entry == values.end() || entry->second.values.size() != size)
      {
        throw std::invalid_argument(std::format("Initial value '{}' needs {} entries", Utilities::enum_name(key), size));
      }
      return entry->second;
    }

    /// Read a value from the state installed on a model.
    template <typename DataT>
    const auto& requireInitialValue(const DataT& data, typename DataT::InitialValues key, size_t size)
    {
      return requireInitialValue(data.initial_values, key, size);
    }

    /// Require one real entry.
    template <typename KeyT, typename RealT>
    RealT requireInitialScalar(const std::map<KeyT, InitialValue<RealT>>& values, KeyT key)
    {
      const auto& value = requireInitialValue(values, key, 1);
      if (value.omega != ZERO<RealT>)
      {
        throw std::invalid_argument(std::format("Initial value '{}' requires a number", Utilities::enum_name(key)));
      }
      return value.values.front().real();
    }

    /// Require one real entry for each initial value of `KeyT`.
    template <typename KeyT, typename RealT>
    void requireInitialScalars(const std::map<KeyT, InitialValue<RealT>>& values)
    {
      for (const KeyT key : Utilities::enum_values<KeyT>())
      {
        requireInitialScalar(values, key);
      }
    }

    /// Read a number from the state installed on a model.
    template <typename DataT>
    auto requireInitialScalar(const DataT& data, typename DataT::InitialValues key)
    {
      return requireInitialScalar(data.initial_values, key);
    }
  } // namespace EMT
} // namespace GridKit
