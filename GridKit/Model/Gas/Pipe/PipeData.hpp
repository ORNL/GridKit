#pragma once

#include <string>

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>
#include <GridKit/Utilities/EnumMap.hpp>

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

  enum class PipeNodes : size_t
  {
    node1,
    node2
  };

  enum class PipeMonitorableVariables : size_t
  {
    mout1,
    mout2,
    linepack
  };

  template <typename RealT, typename IdxT>
  struct PipeData : PhasorDynamics::ComponentData<RealT,
                                                  IdxT,
                                                  PipeParameters,
                                                  Utilities::EmptyEnum,
                                                  Utilities::EmptyEnum,
                                                  Utilities::EmptyEnum,
                                                  PipeMonitorableVariables,
                                                  Utilities::EmptyEnum>
  {
    using Nodes = PipeNodes;
    Utilities::EnumMap<Nodes, std::string> nodes;
  };

  inline constexpr PhasorDynamics::ComponentManifest<
      PipeParameters,
      Utilities::EmptyEnum,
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
          .buses          = {},
          .inputs         = {},
          .outputs        = {},
          .monitors       = {{
              {PipeMonitorableVariables::mout1, "p.u.", "Outflow at terminal 1"},
              {PipeMonitorableVariables::mout2, "p.u.", "Outflow at terminal 2"},
              {PipeMonitorableVariables::linepack, "kg", "Gas mass in the pipe"},
          }},
          .initial_values = {},
      };
  static_assert(PIPE_MANIFEST.complete());
} // namespace GridKit::Gas
