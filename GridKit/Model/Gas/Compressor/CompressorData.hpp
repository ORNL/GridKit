#pragma once

#include <string>

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>
#include <GridKit/Utilities/EnumMap.hpp>

namespace GridKit::Gas
{
  enum class CompressorNodes : size_t
  {
    node
  };

  enum class CompressorSignalOutputs : size_t
  {
    p
  };

  enum class CompressorMonitorableVariables : size_t
  {
    p,
    m
  };

  enum class CompressorInitialValues : size_t
  {
    alpha
  };

  template <typename RealT, typename IdxT>
  struct CompressorData : PhasorDynamics::ComponentData<RealT, IdxT, Utilities::EmptyEnum, Utilities::EmptyEnum, Utilities::EmptyEnum, CompressorSignalOutputs, CompressorMonitorableVariables, CompressorInitialValues>
  {
    using Nodes = CompressorNodes;
    Utilities::EnumMap<Nodes, std::string> nodes;
  };

  inline constexpr PhasorDynamics::ComponentManifest<
      Utilities::EmptyEnum,
      Utilities::EmptyEnum,
      Utilities::EmptyEnum,
      CompressorSignalOutputs,
      CompressorMonitorableVariables,
      CompressorInitialValues>
      COMPRESSOR_MANIFEST{
          .class_name     = "Compressor",
          .description    = "Fixed pressure ratio",
          .parameters     = {},
          .buses          = {},
          .inputs         = {},
          .outputs        = {{
              {CompressorSignalOutputs::p, "Pressure"},
          }},
          .monitors       = {{
              {CompressorMonitorableVariables::p, "p.u.", "Pressure"},
              {CompressorMonitorableVariables::m, "p.u.", "Discharged mass flow"},
          }},
          .initial_values = {{
              {CompressorInitialValues::alpha, "-", "Discharge-to-suction pressure ratio"},
          }},
      };
  static_assert(COMPRESSOR_MANIFEST.complete());
} // namespace GridKit::Gas
