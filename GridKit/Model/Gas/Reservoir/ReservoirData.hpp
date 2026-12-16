#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit::Gas
{
  enum class ReservoirSignalOutputs : size_t
  {
    p
  };

  enum class ReservoirMonitorableVariables : size_t
  {
    p,
    m
  };

  enum class ReservoirInitialValues : size_t
  {
    p
  };

  template <typename RealT, typename IdxT>
  using ReservoirData = PhasorDynamics::ComponentData<RealT, IdxT, Utilities::EmptyEnum, Utilities::EmptyEnum, Utilities::EmptyEnum, ReservoirSignalOutputs, ReservoirMonitorableVariables, ReservoirInitialValues>;

  inline constexpr PhasorDynamics::ComponentManifest<
      Utilities::EmptyEnum,
      Utilities::EmptyEnum,
      Utilities::EmptyEnum,
      ReservoirSignalOutputs,
      ReservoirMonitorableVariables,
      ReservoirInitialValues>
      RESERVOIR_MANIFEST{
          .class_name     = "Reservoir",
          .description    = "Constant-pressure gas boundary",
          .parameters     = {},
          .buses          = {},
          .inputs         = {},
          .outputs        = {{
              {ReservoirSignalOutputs::p, "Pressure"},
          }},
          .monitors       = {{
              {ReservoirMonitorableVariables::p, "p.u.", "Pressure"},
              {ReservoirMonitorableVariables::m, "p.u.", "Supplied mass flow"},
          }},
          .initial_values = {{
              {ReservoirInitialValues::p, "p.u.", "Pressure"},
          }},
      };
  static_assert(RESERVOIR_MANIFEST.complete());
} // namespace GridKit::Gas
