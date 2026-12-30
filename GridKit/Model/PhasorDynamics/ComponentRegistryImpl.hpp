#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentLibrary.hpp>
#include <GridKit/Model/PhasorDynamics/ComponentRegistry.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /**
     * @brief Construct the registry with the models of `ComponentLibrary`
     */
    template <typename scalar_type, typename index_type>
    ComponentRegistry<scalar_type, index_type>::ComponentRegistry()
    {
      const auto add_model = [this]<class model_type, class model_data_type>(
                                 std::type_identity<model_type>,
                                 std::type_identity<model_data_type>,
                                 const auto& manifest)
      {
        this->template add<model_type, model_data_type>(manifest);
      };

      ComponentLibrary<ScalarT, IdxT>::forEach(add_model);
    }

    /**
     * @brief The registry of this scalar type
     *
     * @return Registry holding the library models and the models added so far
     */
    template <typename scalar_type, typename index_type>
    ComponentRegistry<scalar_type, index_type>&
    ComponentRegistry<scalar_type, index_type>::instance()
    {
      static ComponentRegistry registry;
      return registry;
    }

    /**
     * @brief Entry of a device class
     *
     * @param[in] device_class - Class name, as in the model's manifest
     *
     * @return Manifest names and create function of the class
     *
     * @throws std::runtime_error if no model is added under this name
     */
    template <typename scalar_type, typename index_type>
    const typename ComponentRegistry<scalar_type, index_type>::Entry&
    ComponentRegistry<scalar_type, index_type>::at(std::string_view device_class) const
    {
      const auto entry = entries_.find(device_class);
      if (entry == entries_.end())
      {
        Utilities::Logger::error() << "Invalid device class: \"" << device_class
                                   << "\"\n";
        throw std::runtime_error("ComponentRegistry::at failed");
      }
      return entry->second;
    }
  } // namespace PhasorDynamics
} // namespace GridKit
