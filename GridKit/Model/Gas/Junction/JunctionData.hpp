#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit::Gas
{
  enum class JunctionSignalOutputs : size_t
  {
    p
  };

  enum class JunctionMonitorableVariables : size_t
  {
    p
  };

  enum class JunctionInitialValues : size_t
  {
    p
  };

  template <typename RealT, typename IdxT>
  using JunctionData = PhasorDynamics::ComponentData<RealT, IdxT, Utilities::EmptyEnum, Utilities::EmptyEnum, Utilities::EmptyEnum, JunctionSignalOutputs, JunctionMonitorableVariables, JunctionInitialValues>;

  inline constexpr PhasorDynamics::ComponentManifest<
      Utilities::EmptyEnum,
      Utilities::EmptyEnum,
      Utilities::EmptyEnum,
      JunctionSignalOutputs,
      JunctionMonitorableVariables,
      JunctionInitialValues>
      JUNCTION_MANIFEST{
          .class_name     = "Junction",
          .description    = "Gas junction with mass-flow balance",
          .parameters     = {},
          .buses          = {},
          .inputs         = {},
          .outputs        = {{
              {JunctionSignalOutputs::p, "Pressure"},
          }},
          .monitors       = {{
              {JunctionMonitorableVariables::p, "p.u.", "Pressure"},
          }},
          .initial_values = {{
              {JunctionInitialValues::p, "p.u.", "Pressure"},
          }},
      };
  static_assert(JUNCTION_MANIFEST.complete());
} // namespace GridKit::Gas
