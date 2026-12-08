#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentLibrary.hpp>
#include <GridKit/Model/PhasorDynamics/ComponentRegistry.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /**
     * @brief Construct the registry with the built-in component library
     */
    template <typename scalar_type, typename index_type>
    ComponentRegistry<scalar_type, index_type>::ComponentRegistry()
    {
      ComponentLibrary<scalar_type, index_type>::forEach(
          [this]<class Model, class Data>(std::type_identity<Model>, std::type_identity<Data>, const auto& manifest)
          {
            this->template add<Model, Data>(manifest);
          });
    }

    /**
     * @brief The registry of this scalar type
     */
    template <typename scalar_type, typename index_type>
    ComponentRegistry<scalar_type, index_type>& ComponentRegistry<scalar_type, index_type>::instance()
    {
      static ComponentRegistry registry;
      return registry;
    }

    /**
     * @brief Return the entry of a device class, or nullptr if it is not registered
     */
    template <typename scalar_type, typename index_type>
    const typename ComponentRegistry<scalar_type, index_type>::EntryT*
    ComponentRegistry<scalar_type, index_type>::find(std::string_view device_class) const
    {
      const EntryT* entry = nullptr;
      const auto    it    = entries_.find(device_class);
      if (it != entries_.end())
      {
        entry = &it->second;
      }
      return entry;
    }

    /**
     * @brief Return the entry of a device class
     */
    template <typename scalar_type, typename index_type>
    const typename ComponentRegistry<scalar_type, index_type>::EntryT&
    ComponentRegistry<scalar_type, index_type>::at(std::string_view device_class) const
    {
      const EntryT* entry = find(device_class);
      if (entry == nullptr)
      {
        Utilities::Logger::error() << "Unknown device class " << device_class << "\n";
        throw std::runtime_error("ComponentRegistry lookup failed");
      }
      return *entry;
    }
  } // namespace PhasorDynamics
} // namespace GridKit
