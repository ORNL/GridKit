#pragma once

#include <cstddef>
#include <functional>
#include <memory>
#include <span>
#include <string_view>

#include <GridKit/Model/PhasorDynamics/DeviceData.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceManifest.hpp>
#include <GridKit/ScalarTraits.hpp>

namespace GridKit::Signals
{
  template <typename, typename>
  class SignalConnectorSet;
}

namespace GridKit::PhasorDynamics
{
  template <typename, typename>
  class BusBase;
  template <typename, typename>
  class Component;

  /// Metadata and factory for a single device class. Factories are compiled
  /// with the model and run only during system construction.
  template <typename ScalarT, typename IdxT>
  struct DeviceEntry
  {
    using DataT     = DeviceData<typename ScalarTraits<ScalarT>::RealT, IdxT>;
    using BusLookup = std::function<BusBase<ScalarT, IdxT>*(IdxT)>;
    using SignalsT  = Signals::SignalConnectorSet<ScalarT, IdxT>;

    const DeviceManifest& manifest;
    std::unique_ptr<Component<ScalarT, IdxT>> (*create)(const DataT&, const BusLookup&, SignalsT&);
  };

  template <template <typename, typename> class Model, typename ScalarT, typename IdxT>
  DeviceEntry<ScalarT, IdxT> deviceEntry();

  /// The table order fixes the order of devices in system vectors.
  template <typename ScalarT, typename IdxT>
  std::span<const DeviceEntry<ScalarT, IdxT>> deviceLibrary();

  /// Case, state and monitor readers share the same names and field indices.
  const DeviceManifest& findManifest(std::string_view name);
} // namespace GridKit::PhasorDynamics
