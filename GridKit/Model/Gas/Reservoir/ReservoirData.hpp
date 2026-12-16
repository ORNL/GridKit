#pragma once

#include <cstddef>

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit::Gas
{
  enum class ReservoirSignalOutputs : size_t
  {
    p ///< Optional pressure output [p.u.]
  };

  enum class ReservoirMonitorableVariables : size_t
  {
    p, ///< Pressure [p.u.]
    m  ///< Supplied mass flow [p.u.]
  };

  enum class ReservoirInitialValues : size_t
  {
    p ///< Prescribed pressure [p.u.]
  };

  /// Prescribed pressure, output and monitors for a reservoir.
  template <typename real_type, typename index_type>
  using ReservoirData = PhasorDynamics::ComponentData<
      real_type,
      index_type,
      Utilities::EmptyEnum,
      Utilities::EmptyEnum,
      Utilities::EmptyEnum,
      ReservoirSignalOutputs,
      ReservoirMonitorableVariables,
      ReservoirInitialValues>;

  using ReservoirManifest = PhasorDynamics::ComponentManifest<
      Utilities::EmptyEnum,
      Utilities::EmptyEnum,
      Utilities::EmptyEnum,
      ReservoirSignalOutputs,
      ReservoirMonitorableVariables,
      ReservoirInitialValues>;

  inline constexpr ReservoirManifest RESERVOIR_MANIFEST{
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
