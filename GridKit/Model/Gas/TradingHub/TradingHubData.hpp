#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit::Gas
{
  enum class TradingHubSignalOutputs : size_t
  {
    p
  };

  enum class TradingHubMonitorableVariables : size_t
  {
    p
  };

  enum class TradingHubInitialValues : size_t
  {
    p
  };

  template <typename RealT, typename IdxT>
  using TradingHubData = PhasorDynamics::ComponentData<RealT, IdxT, Utilities::EmptyEnum, Utilities::EmptyEnum, Utilities::EmptyEnum, TradingHubSignalOutputs, TradingHubMonitorableVariables, TradingHubInitialValues>;

  inline constexpr PhasorDynamics::ComponentManifest<
      Utilities::EmptyEnum,
      Utilities::EmptyEnum,
      Utilities::EmptyEnum,
      TradingHubSignalOutputs,
      TradingHubMonitorableVariables,
      TradingHubInitialValues>
      TRADING_HUB_MANIFEST{
          .class_name     = "TradingHub",
          .description    = "Gas trading hub",
          .parameters     = {},
          .buses          = {},
          .inputs         = {},
          .outputs        = {{
              {TradingHubSignalOutputs::p, "Pressure"},
          }},
          .monitors       = {{
              {TradingHubMonitorableVariables::p, "p.u.", "Pressure"},
          }},
          .initial_values = {{
              {TradingHubInitialValues::p, "p.u.", "Pressure"},
          }},
      };
  static_assert(TRADING_HUB_MANIFEST.complete());
} // namespace GridKit::Gas
