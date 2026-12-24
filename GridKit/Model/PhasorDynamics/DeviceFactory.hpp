#pragma once

#include <GridKit/Model/PhasorDynamics/DeviceLibrary.hpp>

namespace GridKit::PhasorDynamics
{
  template <template <typename, typename> class Model, typename ScalarT, typename IdxT>
  DeviceEntry<ScalarT, IdxT> deviceEntry()
  {
    using ModelT = Model<ScalarT, IdxT>;
    using Entry  = DeviceEntry<ScalarT, IdxT>;
    return {ManifestFields<ModelT::manifest>::value,
            [](const typename Entry::DataT&     device,
               const typename Entry::BusLookup& lookup_bus,
               typename Entry::SignalsT&        signals) -> std::unique_ptr<Component<ScalarT, IdxT>>
            {
              const auto data      = ModelT::manifest.view(device);
              auto       component = std::make_unique<ModelT>(data);
              if constexpr (!ModelT::manifest.buses.empty())
              {
                component->getBusPorts().connect(data, lookup_bus);
              }
              if constexpr (!ModelT::manifest.inputs.empty() || !ModelT::manifest.outputs.empty())
              {
                component->getPorts().connect(data, signals);
              }
              return component;
            }};
  }
} // namespace GridKit::PhasorDynamics
