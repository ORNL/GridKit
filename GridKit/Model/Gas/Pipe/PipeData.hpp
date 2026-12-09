#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit::Gas
{
  enum class PipeParameters : size_t
  {
    L,
    D,
    lambda,
    a,
    b1,
    b2,
    dxmax
  };

  enum class PipeBuses : size_t
  {
    junction1,
    junction2
  };

  enum class PipeMonitorableVariables : size_t
  {
    m1,
    m2,
    linepack
  };

  template <typename RealT, typename IdxT>
  using PipeData = PhasorDynamics::ComponentData<RealT, IdxT, PipeParameters, PipeBuses, Utilities::EmptyEnum, Utilities::EmptyEnum, PipeMonitorableVariables, Utilities::EmptyEnum, std::string>;

  inline constexpr PhasorDynamics::ComponentManifest<
      PipeParameters,
      PipeBuses,
      Utilities::EmptyEnum,
      Utilities::EmptyEnum,
      PipeMonitorableVariables,
      Utilities::EmptyEnum>
      PIPE_MANIFEST{
          .class_name     = "Pipe",
          .description    = "Isothermal gas pipe",
          .parameters     = {{
              {PipeParameters::L, "m", "L", "Pipe length"},
              {PipeParameters::D, "m", "D", "Pipe diameter"},
              {PipeParameters::lambda, "-", "\\lambda", "Darcy friction factor"},
              {PipeParameters::a, "m/s", "a", "Reference isothermal speed of sound"},
              {PipeParameters::b1, "-", "b_1", "First density coefficient"},
              {PipeParameters::b2, "1/Pa", "b_2", "Second density coefficient"},
              {PipeParameters::dxmax, "m", "\\Delta x^{\\max}", "Maximum segment length"},
          }},
          .buses          = {{
              {PipeBuses::junction1, "Junction 1 terminal"},
              {PipeBuses::junction2, "Junction 2 terminal"},
          }},
          .inputs         = {},
          .outputs        = {},
          .monitors       = {{
              {PipeMonitorableVariables::m1, "p.u.", "Flow into junction 1"},
              {PipeMonitorableVariables::m2, "p.u.", "Flow into junction 2"},
              {PipeMonitorableVariables::linepack, "kg", "Gas mass in the pipe"},
          }},
          .initial_values = {},
      };
  static_assert(PIPE_MANIFEST.complete());
} // namespace GridKit::Gas
