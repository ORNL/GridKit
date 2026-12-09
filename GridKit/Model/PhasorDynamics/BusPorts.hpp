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
    template <typename scalar_type, ModelData model_data_type>
    class BusPorts : public Utilities::EnumMap<typename model_data_type::Buses,
                                               BusPort<scalar_type,
                                                       typename model_data_type::IdxT>>
    {
      using ScalarT    = scalar_type;
      using ModelDataT = model_data_type;
      using IdxT       = ModelDataT::IdxT;
      using BusEnumT   = ModelDataT::Buses;
      using BusT       = BusBase<ScalarT, IdxT>;

    public:
      template <typename find_fn>
        requires std::is_invocable_r_v<BusT*, find_fn, IdxT>
      void connect(const model_data_type& data, find_fn&& find)
      {
        for (const auto& [bus, id] : data.buses)
        {
          (*this)[bus].connect(find(id));
        }
      }

      /// Number of bus current entries, two per port
      static constexpr IdxT sizeCurrents()
      {
        return 2 * static_cast<IdxT>(BusPorts::size());
      }

      /// Connect the current h[offset + 2k] + j h[offset + 2k + 1] of port k to its bus.
      void connectCurrents(IdxT offset) const
      {
        for (auto terminal : Utilities::enum_values<BusEnumT>())
        {
          if ((*this)[terminal].connected())
          {
            (*this)[terminal]->connectCurrent(offset + 2 * static_cast<IdxT>(terminal));
          }
        }
      }

      void verify(Model::ConfigurationChecks& checks) const
      {
        for (auto terminal : Utilities::enum_values<BusEnumT>())
        {
          if (!(*this)[terminal].connected())
          {
            checks.fail(std::format("bus port '{}' is required",
                                    Utilities::enum_name(terminal)));
          }
        }
      }
    };
  } // namespace PhasorDynamics
} // namespace GridKit
