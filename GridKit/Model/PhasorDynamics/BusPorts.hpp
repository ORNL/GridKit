#pragma once

#include <concepts>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/BusPort.hpp>
#include <GridKit/Model/PhasorDynamics/ModelData.hpp>
#include <GridKit/Utilities/EnumMap.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Set of buses connected to a component.
    template <typename scalar_type, typename index_type, ModelData model_data_type>
    class BusPorts : public Utilities::EnumMap<typename model_data_type::Buses,
                                               BusPort<scalar_type, index_type>>
    {
      using ScalarT    = scalar_type;
      using ModelDataT = model_data_type;
      using IdxT       = index_type;
      using BusEnumT   = ModelDataT::Buses;
      using BusT       = BusBase<ScalarT, IdxT>;

    public:
      template <typename find_fn>
        requires std::is_invocable_r_v<BusT*, find_fn, IdxT>
      void connect(const model_data_type& data, find_fn&& find)
      {
        for (auto bus : Utilities::enum_values<BusEnumT>())
        {
          if (data.buses.contains(bus))
          {
            (*this)[bus].connect(find(data.buses.at(bus)));
          }
        }
      }

      void verify(Model::ConfigurationChecks& checks, const SystemModel<ScalarT, IdxT>* system) const
      {
        for (auto key : Utilities::enum_values<BusEnumT>())
        {
          const auto& port = (*this)[key];
          if (!port.connected())
          {
            checks.fail(std::format("bus port '{}' is required", Utilities::enum_name(key)));
          }
          else if (system != nullptr && !port.visibleFrom(system))
          {
            checks.fail(std::format("bus port '{}' connects outside this system and its ancestors", Utilities::enum_name(key)));
          }
        }
      }
    };
  } // namespace PhasorDynamics
} // namespace GridKit
