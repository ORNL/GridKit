#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit::Gas
{
  enum class CompressorBuses : size_t
  {
    junction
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
  using CompressorData = PhasorDynamics::ComponentData<RealT, IdxT, Utilities::EmptyEnum, CompressorBuses, Utilities::EmptyEnum, CompressorSignalOutputs, CompressorMonitorableVariables, CompressorInitialValues, std::string>;

  inline constexpr PhasorDynamics::ComponentManifest<
      Utilities::EmptyEnum,
      CompressorBuses,
      Utilities::EmptyEnum,
      CompressorSignalOutputs,
      CompressorMonitorableVariables,
      CompressorInitialValues>
      COMPRESSOR_MANIFEST{
          .class_name     = "Compressor",
          .description    = "Fixed pressure ratio",
          .parameters     = {},
          .buses          = {{
              {CompressorBuses::junction, "Suction junction"},
          }},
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
