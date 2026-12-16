#pragma once

#include <GridKit/Model/Gas/Junction/JunctionData.hpp>

namespace GridKit::Gas
{
  using TradingHubSignalOutputs        = JunctionSignalOutputs;
  using TradingHubMonitorableVariables = JunctionMonitorableVariables;
  using TradingHubInitialValues        = JunctionInitialValues;

  template <typename RealT, typename IdxT>
  using TradingHubData = JunctionData<RealT, IdxT>;

  inline constexpr auto TRADING_HUB_MANIFEST = []
  {
    auto manifest        = JUNCTION_MANIFEST;
    manifest.class_name  = "TradingHub";
    manifest.description = "Gas trading hub";
    return manifest;
  }();
  static_assert(TRADING_HUB_MANIFEST.complete());
} // namespace GridKit::Gas
