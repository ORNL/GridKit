/**
 * @file EnumMap.hpp
 * @author superwhiskers <whiskerdev@protonmail.com>
 * @brief Mapping of enum variants to values.
 */

#pragma once

#include <array>
#include <cassert>

#include <GridKit/Utilities/Enum.hpp>

namespace GridKit
{
  namespace Utilities
  {
    /// Mapping of enum variants to values.
    template <SizedEnum key_type, typename value_type>
    class EnumMap
    {
    public:
      using ValueT = value_type;
      using KeyT   = key_type;
      EnumMap()    = default;

      /// The size of this mapping.
      static constexpr auto size() noexcept -> std::size_t
      {
        return enum_size<KeyT>();
      }

      /// Overload permitting mutable indexing into the map by a key.
      auto operator[](KeyT key) -> ValueT&
      {
        assert(contained_within<KeyT>(key));
        return inner_[static_cast<std::size_t>(key)];
      }

      /// Overload permitting indexing into the map by a key.
      auto operator[](KeyT key) const -> const ValueT&
      {
        assert(contained_within<KeyT>(key));
        return inner_[static_cast<std::size_t>(key)];
      }

      /// Checked mutable indexing into the map by a key.
      template <KeyT key>
        requires(contained_within<KeyT>(key))
      auto get() -> ValueT&
      {
        return inner_[static_cast<std::size_t>(key)];
      }

      /// Checked indexing into the map by a key.
      template <KeyT key>
        requires(contained_within<KeyT>(key))
      auto get() const -> const ValueT&
      {
        return inner_[static_cast<std::size_t>(key)];
      }

    private:
      /// Internal mapping storage.
      std::array<ValueT, size()> inner_{};
    };
  } // namespace Utilities
} // namespace GridKit
