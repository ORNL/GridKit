#pragma once

#include <algorithm>
#include <cstddef>
#include <optional>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <variant>
#include <vector>

namespace GridKit::PhasorDynamics
{
  /// One device in a case. Slots follow the model's manifest. An empty
  /// slot distinguishes an omitted value from an explicit zero or false.
  template <typename real_type, typename index_type>
  struct DeviceData
  {
    using RealT  = real_type;
    using IdxT   = index_type;
    using ValueT = std::variant<std::string, bool, RealT, IdxT>;

    std::string device_class;
    std::string disambiguation_string;

    std::vector<std::optional<ValueT>> parameters;
    std::vector<std::optional<IdxT>>   buses;
    std::vector<std::optional<IdxT>>   signal_inputs;
    std::vector<std::optional<IdxT>>   signal_outputs;
    std::vector<std::optional<ValueT>> initial_values;
    std::vector<size_t>                monitored_variables;

    template <typename Manifest>
    DeviceData(const Manifest& manifest, std::string id)
      : device_class(manifest.class_name),
        disambiguation_string(std::move(id)),
        parameters(manifest.parameters.size()),
        buses(manifest.buses.size()),
        signal_inputs(manifest.inputs.size()),
        signal_outputs(manifest.outputs.size()),
        initial_values(manifest.initial_values.size())
    {
    }

    std::string label() const
    {
      return device_class + "_" + disambiguation_string;
    }

    bool operator==(const DeviceData&) const = default;
  };

  /// A typed handle into a system's device list. Indices survive subsequent
  /// additions, including reallocation of the vector.
  template <typename DeviceT, typename Manifest>
  class DeviceEditor
  {
    using ValueT = typename DeviceT::ValueT;
    using IdxT   = typename DeviceT::IdxT;

  public:
    DeviceEditor(std::vector<DeviceT>& devices, size_t index)
      : devices_(devices), index_(index)
    {
    }

    void set(typename Manifest::Parameters key, ValueT value)
    {
      devices_.at(index_).parameters.at(static_cast<size_t>(key)) = std::move(value);
    }

    void set(typename Manifest::Buses key, IdxT id)
    {
      devices_.at(index_).buses.at(static_cast<size_t>(key)) = id;
    }

    void set(typename Manifest::SignalInputs key, IdxT id)
    {
      devices_.at(index_).signal_inputs.at(static_cast<size_t>(key)) = id;
    }

    void set(typename Manifest::SignalOutputs key, IdxT id)
    {
      devices_.at(index_).signal_outputs.at(static_cast<size_t>(key)) = id;
    }

    void set(typename Manifest::InitialValues key, ValueT value)
    {
      devices_.at(index_).initial_values.at(static_cast<size_t>(key)) = std::move(value);
    }

    void monitor(typename Manifest::MonitorableVariables key)
    {
      const auto index = static_cast<size_t>(key);
      if (index >= std::tuple_size_v<decltype(Manifest::monitors)>)
      {
        throw std::out_of_range("Invalid device monitor index");
      }
      auto&      variables = devices_.at(index_).monitored_variables;
      const auto it        = std::lower_bound(variables.begin(), variables.end(), index);
      if (it == variables.end() || *it != index)
      {
        variables.insert(it, index);
      }
    }

  private:
    std::vector<DeviceT>& devices_;
    size_t                index_;
  };
} // namespace GridKit::PhasorDynamics
