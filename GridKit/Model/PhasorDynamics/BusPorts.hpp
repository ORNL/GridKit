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
    template <typename scalar_type, ModelData model_data_type, typename terminal_type = BusBase<scalar_type, typename model_data_type::IdxT>>
    class BusPorts : public Utilities::EnumMap<typename model_data_type::Buses,
                                               BusPort<scalar_type,
                                                       typename model_data_type::IdxT,
                                                       terminal_type>>
    {
      using ModelDataT = model_data_type;
      using BusEnumT   = ModelDataT::Buses;
      using BusT       = terminal_type;

    public:
      template <typename find_fn>
        requires std::is_invocable_r_v<BusT*, find_fn, const typename ModelDataT::TerminalId&>
      void connect(const model_data_type& data, find_fn&& find)
      {
        for (const auto& [bus, id] : data.buses)
        {
          (*this)[bus].connect(find(id));
        }
      }

      void verify(Model::ConfigurationChecks& checks) const
      {
        for (auto terminal : Utilities::enum_values<BusEnumT>())
        {
          if (!(*this)[terminal].connected())
          {
            checks.fail(std::format("terminal port '{}' is required",
                                    Utilities::enum_name(terminal)));
          }
        }
      }
    };
  } // namespace PhasorDynamics
} // namespace GridKit
