#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <optional>
#include <span>
#include <string_view>

namespace GridKit::PhasorDynamics
{
  /// Names in declaration order. The matching enum value is the field index.
  using FieldNames = std::span<const std::string_view>;

  struct DeviceManifest
  {
    std::string_view class_name;
    FieldNames       parameters;
    FieldNames       buses;
    FieldNames       inputs;
    FieldNames       outputs;
    FieldNames       monitors;
    FieldNames       initial_values;
  };

  inline std::optional<size_t> fieldIndex(FieldNames fields, std::string_view name)
  {
    const auto it = std::ranges::find(fields, name);
    if (it == fields.end())
    {
      return std::nullopt;
    }
    return static_cast<size_t>(it - fields.begin());
  }

  /// Keep the name tables with the compiled model. No enum reflection is
  /// required in the case, state or monitor readers.
  template <const auto& manifest>
  struct ManifestFields
  {
    static_assert(manifest.complete());

    template <typename Entry, size_t N>
    static consteval auto names(const std::array<Entry, N>& entries)
    {
      std::array<std::string_view, N> result{};
      for (size_t i = 0; i < N; ++i)
      {
        result[i] = entries[i].name();
      }
      return result;
    }

    static constexpr auto parameters     = names(manifest.parameters);
    static constexpr auto buses          = names(manifest.buses);
    static constexpr auto inputs         = names(manifest.inputs);
    static constexpr auto outputs        = names(manifest.outputs);
    static constexpr auto monitors       = names(manifest.monitors);
    static constexpr auto initial_values = names(manifest.initial_values);

    static constexpr DeviceManifest value{
        manifest.class_name, parameters, buses, inputs, outputs, monitors, initial_values};
  };
} // namespace GridKit::PhasorDynamics
